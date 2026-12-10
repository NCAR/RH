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

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "statistics.h"
#include "inputs.h"
#include "error.h"
#include "program.h"
#include "state.h"
#include "geometryprogram.h"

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

	for (n = 0; n < rh->model.Natom; n++) {
		const Atom              *atom = &rh->model.atoms[n];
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
	for (n = 0; n < rh->model.Nmolecule; n++) {
		snprintf(name, sizeof(name), "pops_mol.%s.out", rh->model.molecules[n].ID);
		if (!strcmp(file, name)) return TRUE;
	}
	return FALSE;
}

rh_status rhCheckRayNames(RHState *rh, const GeometryProgram *gp)
{
	const char       routineName[] = "rhCheckRayNames";
	const RayList   *list          = &rh->options.outputRays;
	const InputData *in            = &rh->model.input;
	const char      *configured[7];
	char             file[2][RAY_FILE_SIZE], other[2][RAY_FILE_SIZE];
	int              n, m, i, j, Nfile, Nother, c = 0;

	configured[c++] = in->atmos_output;
	configured[c++] = in->geometry_output;
	configured[c++] = in->spectrum_output;
	if (strcmp(in->opac_output, "none") != 0) configured[c++] = in->opac_output;
	if (in->JFile[0] != '\0') configured[c++] = in->JFile;
	if (in->JgasFile[0] != '\0') configured[c++] = in->JgasFile;
	configured[c] = NULL;

	for (n = 0; n < list->count; n++) {
		Nfile = rayFiles(gp, &list->entry[n], file);
		for (i = 0; i < Nfile; i++) {
			const char *bad = (list->entry[n].name[0] != '\0' && i == 0) ? rayNameProblem(file[i], configured) : NULL;

			if (bad == NULL && isSpeciesOutput(rh, file[i])) bad = "is the name of an output of the run";
			if (bad != NULL)
				return Fail(rh, RH_E_INPUT, routineName, "output.rays[%d]: the file \"%s\" %s", n + 1, file[i], bad);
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

/* ------- begin -------------------------- rhRunOutputRays.c ------- */

static rh_status runRays(RHState *main, const GeometryProgram *gp, bool_t fromState)
{
	const RayList *list = &main->options.outputRays;
	RHState       *ray;
	rh_status      status;
	int            n;

	for (n = 0; n < list->count; n++) {
		if (StopAtBoundary(main)) {
			Warning(main, "rhRunOutputRays", "Stopped on request: not running the %d remaining rays of output.rays",
					list->count - n);
			return RH_OK;
		}
		ray = (RHState *) calloc(1, sizeof(RHState));
		if (ray == NULL) return Fail(main, RH_E_NOMEM, "rhRunOutputRays", "No memory for the state of ray %d", n + 1);

		stageTimer(main, 1, STAGE_START, NULL);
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
			free(ray);
			return status;
		}
		rhRayStateFree(ray, gp);
		free(ray);
		stageTimer(main, 1, STAGE_POLL, "Ray");
	}
	return RH_OK;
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
