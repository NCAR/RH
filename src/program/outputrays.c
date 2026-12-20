/* ------- file: -------------------------- outputrays.c -------------

	   The rays of a run (Q-80 b, [[output.rays]]): after the outputs
	   of the run are written, one ray state per direction of the list
	   is built from the state of the run (raystate.c), run and
	   freed, and writes its file to the output directory of the run.
	   Peak memory is the run and one ray. The run's own state is not
	   changed by the rays; its J is lent to each in turn.

	   Before the run does any work, rhCheckRayNames checks the file
	   names the rays will have: no two the same, none that is an output
	   of the run (the fixed names and those the configuration names are
	   checked by the reader as well; here also the names derived from
	   the species, atom.<ID>.out and so on, which are known once the
	   models are read, and the default names of the directions).

	   A stop request (a signal or the stop file, polled as between two
	   iterations) before a ray skips it and the ones after it, with a
	   warning: the run ended on request, and so does its program. A
	   failing ray is reported, the rest skipped, and the run ends with
	   the status of that error (RH_EXIT_FATAL) after its statistics are
	   written; the outputs of the run itself are complete by then.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "statistics.h"
#include "inputs.h"
#include "error.h"
#include "program.h"
#include "state.h"
#include "geometryprogram.h"
#include "outputpath.h"
#include "spectrum.h"
#include "h5writers.h"

#define RAY_FILE_SIZE (RAY_NAME_SIZE + 8) /* a name and ".asc" */

/* ------- begin -------------------------- rayFiles.c --------------- */

/* The files a ray writes: its own, and in 1-D with ascii_table the table
   (name.asc: the name of the direction by default, as ever) -- ----- */

static int rayFiles(const GeometryProgram *gp, const RayOptions *ray, char file[2][RAY_FILE_SIZE])
{
	int n = 0;

	if (ray->name[0] != '\0')
		snprintf(file[n], RAY_FILE_SIZE, "%s", ray->name);
	else
		gp->ray_file_name(ray, file[n], RAY_FILE_SIZE);
	n++;
	if (ray->ascii_table && gp->topology == ONE_D_PLANE) {
		snprintf(file[n], RAY_FILE_SIZE, "%.63s.asc", file[0]);
		n++;
	}
	return n;
}
/* ------- end ---------------------------- rayFiles.c --------------- */

/* ------- begin -------------------------- rhCheckRayNames.c ------- */

static void atomFile(char *out, size_t size, const char *pattern1, const char *pattern2, const char *ID)
{
	snprintf(out, size, (ID[1] == ' ') ? pattern1 : pattern2, ID);
}

static bool_t isSpeciesOutput(const RHState *rh, const char *file)
{
	char name[MAX_LINE_SIZE];
	int  n;

	for (n = 0; n < rh->model->Natom; n++) {
		const Atom              *atom = &rh->model->atoms[n];
		int                      k;
		static const char *const pattern[5][2] = {{"atom.%.1s.out", "atom.%.2s.out"},
												  {"pops.%.1s.out", "pops.%.2s.out"},
												  {"radrate.%.1s.out", "radrate.%.2s.out"},
												  {"collrate.%.1s.out", "collrate.%.2s.out"},
												  {"damping.%.1s.out", "damping.%.2s.out"}};

		for (k = 0; k < 5; k++) {
			atomFile(name, sizeof(name), pattern[k][0], pattern[k][1], atom->ID);
			if (!strcmp(file, name)) return TRUE;
		}
	}
	for (n = 0; n < rh->model->Nmolecule; n++) {
		snprintf(name, sizeof(name), "pops_mol.%s.out", rh->model->molecules[n].ID);
		if (!strcmp(file, name)) return TRUE;
	}
	return FALSE;
}

/* --- Every file the configuration names, input or output, against the
	   file of a ray (resolved: the ray goes to output.dir, the outputs
	   too, the inputs and the stores are relative to the working
	   directory). The same file is the same path, or the same inode. Where
	   it is in the state: restart.*, storage.*.file, the stop file, the
	   log, the input data, the lists of species and Kurucz files, the
	   configuration itself, and the outputs -- ------------------- */

static bool_t samePath(const char *a, const char *b)
{
	struct stat sa, sb;

	while (a[0] == '.' && a[1] == '/') a += 2;
	while (b[0] == '.' && b[1] == '/') b += 2;
	if (!strcmp(a, b)) return TRUE;
	return stat(a, &sa) == 0 && stat(b, &sb) == 0 && sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino;
}

typedef struct {
	RHState    *rh;
	const char *rayPath, *rayFile;
	int         ray;
	rh_status   status;
} NameCheck;

static void against(NameCheck *C, const char *what, const char *name, bool_t isOutput)
{
	char path[OUTPUT_PATH_LENGTH];

	if (C->status != RH_OK || name == NULL || name[0] == '\0' || !strcmp(name, "none")) return;
	if (isOutput) {
		if (rhOutputPath(C->rh, "rhCheckRayNames", name, path, sizeof(path)) != RH_OK) {
			ClearError(C->rh);
			return;
		}
		name = path;
	}
	if (samePath(C->rayPath, name))
		C->status = Fail(C->rh, RH_E_INPUT, "rhCheckRayNames",
						 "output.rays[%d]: the file \"%s\" (%s) is %s of the configuration (%s): a ray would overwrite it",
						 C->ray + 1, C->rayFile, C->rayPath, what, name);
}

static rh_status checkNamedFiles(RHState *rh, const char *rayFile, int ray)
{
	const InputData *in = &rh->options->input;
	char             rayPath[OUTPUT_PATH_LENGTH];
	NameCheck        C = {rh, rayPath, rayFile, ray, RH_OK};
	int              n;

	RH_TRY(rhOutputPath(rh, "rhCheckRayNames", rayFile, rayPath, sizeof(rayPath)));
	against(&C, "an input file", rh->commandline.inputFile, FALSE);
	against(&C, "the log file", rh->commandline.logName, FALSE);
	against(&C, "the stop file", rh->options->stopFile, FALSE);
	against(&C, "an input file", in->atmos_input, FALSE);
	against(&C, "an input file", in->abund_input, FALSE);
	against(&C, "an input file", in->wavetable_input, FALSE);
	against(&C, "an input file", in->Stokes_input, FALSE);
	against(&C, "an input file", in->KuruczData, FALSE);
	against(&C, "an input file", in->pfData, FALSE);
	against(&C, "an input file", in->fudgeData, FALSE);
	against(&C, "an input file", in->Itop, FALSE);
	against(&C, "an input file", in->HminusBfData, FALSE);
	against(&C, "an input file", in->GauntFfData, FALSE);
	against(&C, "an input file", in->nonIceFile, FALSE);
	for (n = 0; n < 3; n++) against(&C, "an input file", in->BarklemData[n], FALSE);
	against(&C, "a restart file", in->JRestartFile, FALSE);
	against(&C, "a restart file", in->ImuRestartFile, FALSE);
	against(&C, "a restart file", in->JgasRestartFile, FALSE);
	against(&C, "a store file", in->background_File, FALSE);
	against(&C, "a store file", in->background_ray_File, FALSE);
	against(&C, "an output file", in->atmos_output, TRUE);
	against(&C, "an output file", in->spectrum_output, TRUE);
	against(&C, "an output file", in->geometry_output, TRUE);
	against(&C, "an output file", in->opac_output, TRUE);
	against(&C, "an output file", in->JFile, TRUE);
	against(&C, "an output file", in->JgasFile, TRUE);
	against(&C, "an output file", in->resultFile, TRUE);
	against(&C, "an output file", in->stateFile, TRUE);
	against(&C, "an output file", in->diagnosticsFile, TRUE);
	against(&C, "an output file", in->raysFile, TRUE);
	for (n = 0; n < rh->options->atoms.count; n++) {
		const SpeciesEntry *e = &rh->options->atoms.entry[n];

		against(&C, "an atom file", e->file, FALSE);
		against(&C, "a populations file", e->populations_file, FALSE);
		against(&C, "a radiative rates file", e->radrate_file, FALSE);
	}
	for (n = 0; n < rh->options->molecules.count; n++) {
		against(&C, "a molecule file", rh->options->molecules.entry[n].file, FALSE);
		against(&C, "a populations file", rh->options->molecules.entry[n].populations_file, FALSE);
	}
	for (n = 0; n < rh->options->kurucz.count && rh->options->kurucz.file != NULL; n++)
		against(&C, "a Kurucz line list", rh->options->kurucz.file[n], FALSE);
	return C.status;
}

rh_status rhCheckRayNames(RHState *rh, const GeometryProgram *gp)
{
	const char       routineName[] = "rhCheckRayNames";
	const RayList   *list          = &rh->options->outputRays;
	const InputData *in            = &rh->options->input;
	const char      *configured[11];
	char             file[2][RAY_FILE_SIZE], other[2][RAY_FILE_SIZE];
	int              n, m, i, j, Nfile, Nother, c = 0;

	configured[c++] = in->atmos_output;
	configured[c++] = in->geometry_output;
	configured[c++] = in->spectrum_output;
	if (strcmp(in->opac_output, "none") != 0) configured[c++] = in->opac_output;
	if (in->JFile[0] != '\0') configured[c++] = in->JFile;
	if (in->JgasFile[0] != '\0') configured[c++] = in->JgasFile;
	if (in->resultFile[0] != '\0') configured[c++] = in->resultFile;
	if (in->stateFile[0] != '\0') configured[c++] = in->stateFile;
	if (in->diagnosticsFile[0] != '\0') configured[c++] = in->diagnosticsFile;
	if (in->raysFile[0] != '\0') configured[c++] = in->raysFile;
	configured[c] = NULL;

	for (n = 0; n < list->count; n++) {
		Nfile = rayFiles(gp, &list->entry[n], file);
		for (i = 0; i < Nfile; i++) {
			const char *bad = (list->entry[n].name[0] != '\0' && i == 0) ? rayNameProblem(file[i], configured, in->raysFile[0] != '\0') : NULL;

			if (bad == NULL && isSpeciesOutput(rh, file[i])) bad = "is the name of an output of the run";
			if (bad != NULL)
				return Fail(rh, RH_E_INPUT, routineName, "output.rays[%d]: the file \"%s\" %s", n + 1, file[i], bad);
			RH_TRY(checkNamedFiles(rh, file[i], n));
			for (m = 0; m < n; m++) {
				Nother = rayFiles(gp, &list->entry[m], other);
				for (j = 0; j < Nother; j++)
					if (!strcmp(file[i], other[j]))
						return Fail(rh, RH_E_INPUT, routineName,
									"output.rays[%d] and output.rays[%d] write the same file, \"%s\": give them names"
									" (output.rays[n].name) or other directions",
									m + 1, n + 1, file[i]);
			}
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhCheckRayNames.c ------- */

/* ------- begin -------------------------- rhCheckH5Names.c ------- */

/* --- The HDF5 files against the other files of the run (before the
	   run's work, as the names of the rays): a name that is also an XDR
	   output, the J, Jgas or J20 file, a ray file's default, the
	   statistics, an analysis file of a species or a scratch file of the
	   stores would overwrite it or be overwritten. Resolved paths:
	   the outputs are in output.dir, the scratch files in storage.dir -- */

static rh_status h5Clash(RHState *rh, const char *key, const char *name, const char *what, const char *other)
{
	return Fail(rh, RH_E_INPUT, "rhCheckH5Names", "output.%s = \"%s\" is the name of %s (%s): they would overwrite each other",
				key, name, what, other);
}

rh_status rhCheckH5Names(RHState *rh)
{
	const InputData         *in     = &rh->options->input;
	static const char *const key[4] = {"result_file", "state_file", "diagnostics_file", "rays_file"};
	const char              *h5[4]  = {in->resultFile, in->stateFile, in->diagnosticsFile, in->raysFile};
	char                     path[OUTPUT_PATH_LENGTH], other[OUTPUT_PATH_LENGTH], j20[OUTPUT_PATH_LENGTH];
	int                      k, n;

	for (k = 0; k < 4; k++) {
		const char *out[16];
		const char *what[16];
		int         c = 0, len;

		if (h5[k][0] == '\0') continue;
		RH_TRY(rhOutputPath(rh, "rhCheckH5Names", h5[k], path, sizeof(path)));

		/* --- The output files of the run, in output.dir -- ------------ */

		what[c] = "an output of the run", out[c++] = in->atmos_output;
		what[c] = "an output of the run", out[c++] = in->geometry_output;
		what[c] = "an output of the run", out[c++] = in->spectrum_output;
		what[c] = "an output of the run", out[c++] = FLUX_DOT_OUT;
		what[c] = "an output of the run", out[c++] = "input.out";
		what[c] = "an output of the run", out[c++] = MOLECULAR_CONCENTRATION_FILE;
		what[c] = "an output of the run", out[c++] = "metals.out";
		what[c] = "an output of the run", out[c++] = "brs.out";
		what[c] = "an output of the run", out[c++] = "asrs.out";
		if (strcmp(in->opac_output, "none") != 0) what[c] = "an output of the run", out[c++] = in->opac_output;
		if (in->JFile[0] != '\0') what[c] = "the J file", out[c++] = in->JFile;
		if (in->JgasFile[0] != '\0') what[c] = "the Jgas file", out[c++] = in->JgasFile;
		if (rh->options->outputStats) what[c] = "the statistics file", out[c++] = STATS_DOT_OUT;
		for (n = 0; n < c; n++) {
			RH_TRY(rhOutputPath(rh, "rhCheckH5Names", out[n], other, sizeof(other)));
			if (samePath(path, other)) return h5Clash(rh, key[k], h5[k], what[n], other);
		}
		if (in->JFile[0] != '\0') {
			RH_TRY(rhOutputPath(rh, "rhCheckH5Names", in->JFile, other, sizeof(other)));
			RH_TRY(rhJ20Path(rh, "rhCheckH5Names", other, j20, sizeof(j20)));
			if (samePath(path, j20)) return h5Clash(rh, key[k], h5[k], "the J20 file", j20);
		}
		for (n = 0; n < 4; n++)
			if (n != k && h5[n][0] != '\0' && !strcmp(h5[k], h5[n])) return h5Clash(rh, key[k], h5[k], "another HDF5 file of the run", key[n]);
		if (isSpeciesOutput(rh, h5[k])) return h5Clash(rh, key[k], h5[k], "an output of a species", h5[k]);

		/* --- The scratch files of the stores, in storage.dir -- ------- */

		c        = 0;
		out[c++] = in->background_File;
		out[c++] = in->background_ray_File;
		out[c++] = IMU_FILENAME;
		if (!strncmp(h5[k], "PRD_", 4) && (len = (int) strlen(h5[k])) > 8 && !strcmp(h5[k] + len - 4, ".dat")) out[c++] = h5[k];
		for (n = 0; n < c; n++) {
			if (out[n][0] == '\0' || !strcmp(out[n], "none")) continue;
			RH_TRY(rhStoragePath(rh, "rhCheckH5Names", out[n], other, sizeof(other)));
			if (samePath(path, other)) return h5Clash(rh, key[k], h5[k], "a scratch file of the stores", other);
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhCheckH5Names.c ------- */

/* ------- begin -------------------------- rhRunOutputRays.c ------- */

static rh_status runRays(RHState *main, const GeometryProgram *gp, bool_t fromState)
{
	const RayList *list = &main->options->outputRays;
	RHState       *ray;
	rh_status      status;
	bool_t         stopped;
	int            n;

	if (list->count == 0) return RH_OK;
	RH_TRY(rhRaysH5Begin(main)); /* rays.h5, to which every ray adds its group (Q-99) */
	for (n = 0; n < list->count; n++) {
		main->stop.quiet = TRUE; /* the warning below says it */
		stopped          = StopAtBoundary(main);
		main->stop.quiet = FALSE;
		if (stopped) {
			Warning(main, "rhRunOutputRays", "Stopped on request (%s): not running the %d remaining rays of output.rays",
					(main->stop.reason != NULL) ? main->stop.reason : "stop request", list->count - n);
			return rhRaysH5End(main, FALSE); /* an incomplete rays.h5 is not left behind */
		}
		if ((status = rhStateCreate(main->model->topology, NULL, NULL, &ray)) != RH_OK) return status;

		if ((status = stageTimer(main, 1, STAGE_START, NULL)) != RH_OK) {
			rhStateDestroy(ray);
			return status;
		}
		Message(main, "\nRay %d of %d\n", n + 1, list->count);
		if (fromState) {
			status = rhRayStateFrom(ray, main, gp, &list->entry[n]);
			if (status == RH_OK) status = rhRunRayFrom(ray, main, gp);
		} else {
			status = rhRayStateFromFiles(ray, main, gp, &list->entry[n]);
			if (status == RH_OK) status = rhRunRayFiles(ray, gp);
		}
		if (status != RH_OK) {
			/* --- The error of the ray is the error of the run -- ---- */

			status = Fail(main, ray->error.code, (ray->error.routine != NULL) ? ray->error.routine : "rhRunOutputRays",
						  "output.rays[%d]: %s", n + 1, (ray->error.message != NULL) ? ray->error.message : "(no message)");
			ClearError(ray);
			rhRayStateFree(ray, gp);
			rhStateDestroy(ray);
			{
				rh_status ignored = rhRaysH5End(main, FALSE); /* (removes the file: nothing that can fail) */

				(void) ignored;
			}
			return status;
		}
		rhRayStateFree(ray, gp);
		rhStateDestroy(ray);
		RH_TRY(stageTimer(main, 1, STAGE_POLL, "Ray"));
	}
	return rhRaysH5End(main, TRUE);
}
rh_status rhRunOutputRays(RHState *main, const GeometryProgram *gp)
{
	return runRays(main, gp, TRUE);
}

/* --- Ray mode with [[output.rays]]: the state main is as the input made
	   it and stays the source of the options; every direction is run in
	   a state of its own, from the files of the earlier run -- ------- */

rh_status rhRunRayList(RHState *main, const GeometryProgram *gp)
{
	RH_TRY(rhCheckRayNames(main, gp));
	return runRays(main, gp, FALSE);
}
/* ------- end ---------------------------- rhRunOutputRays.c ------- */

/* ------- end ---------------------------- outputrays.c ------------ */
