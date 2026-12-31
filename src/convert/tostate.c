/* ------- file: -------------------------- tostate.c ------------------

	   rh-convert --to-state (rh_convert, Q-107): see tostate.h. The readers
	   of the restart files are the ones a legacy restart uses
	   (restartfiles.c, popsrestart.c, jgasfile.c); what is new here are the
	   checks of the files against the inputs, the byte order of J, the
	   records of what was read (/provenance/converted), and the stop
	   before initScatter.

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "alloc.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"
#include "h5writers.h"
#include "tostate.h"
#include "legacyrestart.h"

#define INPUT_DOT_OUT "input.out"

/* ------- begin -------------------------- checks ----------------- */

/* --- A check that failed: an error unless --force, which goes on, says so and records it in the file -- ---- */

static rh_status failed(RHState *rh, ToState *ts, const char *check, const char *detail)
{
	char outcome[768];

	if (!rh->commandline.toStateForce)
		return Fail(rh, RH_E_DATA, "rh --to-state", "%s (--force goes on regardless and records it in the state file)", detail);
	Warning(rh, "rh --to-state", "%s: going on (--force); the state file records it", detail);
	ts->forced = TRUE;
	snprintf(outcome, sizeof outcome, "failed, forced: %s", detail);
	h5ProvenanceConvertedCheck(rh, check, outcome);
	return RH_OK;
}

static bool_t hostIsBigEndian(void)
{
	const uint16_t one = 1;

	return *(const unsigned char *) &one == 0;
}

/* --- input.out (writeinput_xdr.c): three flags, two enums, the metallicity, background_polarization and big_endian, 36
	   bytes of XDR -- ------------------------------------------- */

static rh_status checkByteOrder(RHState *rh, ToState *ts)
{
	FILE  *fp;
	XDR    xdrs;
	int    v[5], bpol, big = -1;
	double metallicity;
	bool_t ok;
	char   outcome[160], detail[256];

	ts->swap = FALSE;
	if ((fp = fopen(INPUT_DOT_OUT, "r")) == NULL) {
		snprintf(detail, sizeof detail,
				 "Cannot open %s (%s): the byte order of J.dat is recorded there only, and the host's is assumed", INPUT_DOT_OUT,
				 RH_STRERROR(errno));
		return failed(rh, ts, "byte_order", detail);
	}
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	ok = xdr_vector(&xdrs, (char *) v, 5, sizeof(int), (xdrproc_t) rh_xdr_int) && xdr_double(&xdrs, &metallicity) &&
		 xdr_int(&xdrs, &bpol) && xdr_int(&xdrs, &big) && (big == 0 || big == 1);
	xdr_destroy(&xdrs);
	fclose(fp);
	if (!ok) {
		snprintf(detail, sizeof detail, "Cannot read the byte order of J.dat from %s (not the 36 bytes of a keyword run's input.out)",
				 INPUT_DOT_OUT);
		return failed(rh, ts, "byte_order", detail);
	}
	ts->haveInput   = TRUE;
	ts->mo          = v[0];
	ts->prd         = v[1];
	ts->xrd         = v[2];
	ts->startJ      = v[3];
	ts->stokes      = v[4];
	ts->metallicity = metallicity;
	ts->bpol        = bpol;
	ts->swap        = (big != 0) != hostIsBigEndian();
	snprintf(outcome, sizeof outcome, "passed: %s records big_endian = %d, this machine %d%s", INPUT_DOT_OUT, big, hostIsBigEndian() ? 1 : 0,
			 ts->swap ? " (J, J20 and Jgas swapped)" : "");
	h5ProvenanceConvertedCheck(rh, "byte_order", outcome);
	h5ProvenanceConvertedFile(rh, "input", INPUT_DOT_OUT);
	return RH_OK;
}

/* --- J.dat, J20.out and Jgas.dat hold Nspect records of Nspace doubles and nothing else: the readers fail on a short
	   file only, so a file of another run with more wavelengths would pass. Never forced -- ---------------------- */

static rh_status exactSize(RHState *rh, const char *path, bool_t *present)
{
	struct stat st;
	long long   want = (long long) rh->model->spectrum.Nspect * (long long) rh->atmos->Nspace * (long long) sizeof(double);

	*present = (stat(path, &st) == 0);
	if (!*present) return RH_OK; /* (the reader says so, or, for Jgas.dat, does without it as a legacy run does) */
	if ((long long) st.st_size != want)
		return Fail(rh, RH_E_DATA, "rh --to-state",
					"%s has %lld bytes, this run needs %lld (%d wavelengths of %d depth points, doubles): the file is of another run",
					path, (long long) st.st_size, want, rh->model->spectrum.Nspect, rh->atmos->Nspace);
	return RH_OK;
}

static rh_status checkSizes(RHState *rh)
{
	const InputData *in = &rh->options->input;
	char             path[OUTPUT_PATH_LENGTH];
	bool_t           present;

	RH_TRY(exactSize(rh, in->JRestartFile, &present));
	if (in->backgr_pol) {
		RH_TRY(legacyJ20Path(rh, "rh --to-state", in->JRestartFile, path, sizeof(path)));
		RH_TRY(exactSize(rh, path, &present));
	}
	if (rh->model->NPRDactive > 0 && in->PRD_angle_dep == PRD_ANGLE_APPROX && in->JgasRestartFile[0] != '\0')
		RH_TRY(exactSize(rh, in->JgasRestartFile, &present));
	return RH_OK;
}

/* --- spectrum.out (writespect_xdr.c): Nspect, the wavelengths (air if the run had VACUUM_TO_AIR, which is the forward map
	   of the grid and so bitwise the same here), then the intensities -- ------------------------------------ */

static rh_status checkGrid(RHState *rh, ToState *ts)
{
	const char *path   = rh->options->input.spectrum_output;
	int         Nspect = rh->model->spectrum.Nspect, nfile = 0;
	double     *file = NULL, *now = NULL;
	FILE       *fp;
	XDR         xdrs;
	bool_t      ok;
	char        detail[640];

	if (!strcmp(path, "none") || (fp = fopen(path, "r")) == NULL) {
		snprintf(detail, sizeof detail, "Cannot check the wavelength grid: %s is not there (SPECTRUM_OUTPUT = %s)", path, path);
		return failed(rh, ts, "grid", detail);
	}
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	ok = xdr_int(&xdrs, &nfile) && nfile == Nspect;
	if (ok) {
		file = (double *) mallocOrAbort((size_t) Nspect * sizeof(double));
		ok   = xdr_vector(&xdrs, (char *) file, (u_int) Nspect, sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	if (!ok) {
		snprintf(detail, sizeof detail, "The wavelength grid differs: %s has %d wavelengths (or cannot be read), the model built from the inputs %d",
				 path, nfile, Nspect);
		free(file);
		return failed(rh, ts, "grid", detail);
	}
	if (rh->model->spectrum.vacuum_to_air) {
		now = (double *) mallocOrAbort((size_t) Nspect * sizeof(double));
		vacuum_to_air(Nspect, rh->model->spectrum.lambda, now);
	}
	ok = memcmp(file, now ? now : rh->model->spectrum.lambda, (size_t) Nspect * sizeof(double)) == 0;
	free(file);
	free(now);
	if (!ok) {
		snprintf(detail, sizeof detail,
				 "The wavelength grid differs: the wavelengths of %s are not those of the model built from the inputs (%d wavelengths each)",
				 path, Nspect);
		return failed(rh, ts, "grid", detail);
	}
	h5ProvenanceConvertedCheck(rh, "grid", "passed: Nspect and the wavelengths of spectrum.out equal the grid built from the inputs, bit for bit");
	h5ProvenanceConvertedFile(rh, "spectrum", path);
	return RH_OK;
}

/* --- atmos.out (writeatmos_xdr.c): Nlevel of hydrogen, Nelem, moving, then T, ne and vturb. T and vturb are not
	   changed by a run; ne is, where it is iterated or follows the hydrostatic equilibrium -- ---------------- */

static bool_t sameDoubles(const double *a, const double *b, int n)
{
	return memcmp(a, b, (size_t) n * sizeof(double)) == 0;
}

static rh_status checkAtmosphere(RHState *rh, ToState *ts)
{
	const char *path   = rh->options->input.atmos_output;
	int         Nspace = rh->atmos->Nspace, Nlevel = 0, Nelem = 0, moving = 0;
	bool_t      neFixed = (rh->options->input.solve_ne == NONE && !rh->options->input.hydrostatic);
	double     *T = NULL, *ne = NULL, *vturb = NULL;
	FILE       *fp;
	XDR         xdrs;
	bool_t      ok;
	const char *what = NULL;
	char        detail[640];

	if (!strcmp(path, "none") || (fp = fopen(path, "r")) == NULL) {
		snprintf(detail, sizeof detail, "Cannot check the atmosphere: %s is not there (ATMOS_OUTPUT = %s)", path, path);
		return failed(rh, ts, "atmosphere", detail);
	}
	T     = (double *) mallocOrAbort((size_t) Nspace * sizeof(double));
	ne    = (double *) mallocOrAbort((size_t) Nspace * sizeof(double));
	vturb = (double *) mallocOrAbort((size_t) Nspace * sizeof(double));
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	ok = xdr_int(&xdrs, &Nlevel) && xdr_int(&xdrs, &Nelem) && xdr_int(&xdrs, &moving) &&
		 xdr_vector(&xdrs, (char *) T, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double) &&
		 xdr_vector(&xdrs, (char *) ne, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double) &&
		 xdr_vector(&xdrs, (char *) vturb, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
	xdr_destroy(&xdrs);
	fclose(fp);
	if (!ok)
		what = "cannot be read (a file of another run, or too short)";
	else if (Nlevel != rh->model->H->Nlevel || Nelem != rh->model->Nelem)
		what = "has another number of hydrogen levels or elements";
	else if (!sameDoubles(T, rh->atmos->T, Nspace))
		what = "has another temperature";
	else if (!sameDoubles(vturb, rh->atmos->vturb, Nspace))
		what = "has another microturbulence";
	else if (neFixed && !sameDoubles(ne, rh->atmos->ne, Nspace))
		what = "has another electron density (not iterated in this run)";
	free(T);
	free(ne);
	free(vturb);
	if (what != NULL) {
		snprintf(detail, sizeof detail, "The atmosphere differs: %s %s than the atmosphere built from the inputs (%d depth points)", path, what, Nspace);
		return failed(rh, ts, "atmosphere", detail);
	}
	h5ProvenanceConvertedCheck(rh, "atmosphere",
							   neFixed ? "passed: T, vturb and ne of atmos.out equal the atmosphere built from the inputs, bit for bit"
									   : "passed: T and vturb of atmos.out equal the atmosphere built from the inputs, bit for bit (ne is iterated or hydrostatic: not compared)");
	h5ProvenanceConvertedFile(rh, "atmos", path);
	return RH_OK;
}

/* --- The files of the results: result.h5 is written when all are there. Without one (and --force) the state file is
	   written alone; with the results only to convert there is nothing to do -- ----------------------- */

static rh_status checkResultFiles(RHState *rh, ToState *ts)
{
	const InputData *in      = &rh->options->input;
	const char      *name[5] = {in->spectrum_output, in->atmos_output, in->geometry_output, FLUX_DOT_OUT, INPUT_DOT_OUT};
	char             detail[400];
	int              n;

	ts->haveResults = TRUE;
	for (n = 0; n < 5; n++) {
		if (!strcmp(name[n], "none") || access(name[n], R_OK) != 0) {
			if (rh->commandline.toStateResultsOnly)
				return Fail(rh, RH_E_DATA, "rh --to-state",
							"Nothing to convert: %s is not there, and neither is J.dat (the results only could not be written either)", name[n]);
			snprintf(detail, sizeof detail, "%s is not there: result.h5 is not written (the state file is)", name[n]);
			ts->haveResults = FALSE;
			return failed(rh, ts, "result_files", detail);
		}
	}
	return RH_OK;
}

rh_status rhToStateCheck(RHState *rh, ToState *ts)
{
	const char *why = NULL;

	ts->forced = ts->swap = ts->haveInput = ts->haveResults = FALSE;
	ts->Nrays                                               = 0;
	ts->rayName                                             = NULL;

	/* --- The restart files cannot be converted when J.dat is not there (it is large, and often deleted) or when the Imu of
		   a keyword run, which has no header and which state.h5 does not hold, would be needed (F-17): the results only
		   are converted. The model starts as a new run's, so that initSolution allocates what the results are put into -- */

	if (rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
		why = "PRD_ANGLE_DEP with active PRD lines restarts from Imu.dat, which state.h5 does not hold (F-17)";
	else if (access(rh->options->input.JRestartFile, R_OK) != 0)
		why = "J.dat is not there";
	rh->commandline.toStateResultsOnly = (why != NULL);
	if (why != NULL) {
		int n;

		Message(rh, "rh --to-state: %s: converting the results to %s only (no state file)\n", why, rh->commandline.toResultFile);
		rh->options->input.startJ             = NEW_J;
		rh->options->input.stateFile[0]       = '\0';
		rh->options->input.JgasRestartFile[0] = '\0';
		for (n = 0; n < rh->model->Natom; n++)
			if (rh->model->atoms[n].initial_solution == OLD_POPULATIONS) rh->model->atoms[n].initial_solution = LTE_POPULATIONS;
		for (n = 0; n < rh->model->Nmolecule; n++)
			if (rh->model->molecules[n].initial_solution == OLD_POPULATIONS) rh->model->molecules[n].initial_solution = LTE_POPULATIONS;
	} else {
		RH_TRY(checkSizes(rh));
	}
	RH_TRY(checkByteOrder(rh, ts));
	RH_TRY(rhToResultCheckInput(rh, ts));
	RH_TRY(checkGrid(rh, ts));
	RH_TRY(checkAtmosphere(rh, ts));
	RH_TRY(checkResultFiles(rh, ts));
	return RH_OK;
}
/* ------- end ---------------------------- checks ----------------- */

/* ------- begin -------------------------- recordFiles ------------ */

/* --- The files the restart read, with their hashes: J, J20, Jgas, the populations of the active atoms and molecules
	   that start from them, the radiative rates, molecules.out (NON_ICE) -- ------------------------------ */

static void recordFiles(RHState *rh, bool_t jgasRead)
{
	const InputData *in = &rh->options->input;
	char             path[OUTPUT_PATH_LENGTH], role[96], ID[ATOM_ID_WIDTH + 1], ratesfile[32];
	int              n;

	h5ProvenanceConvertedFile(rh, "J", in->JRestartFile);
	if (in->backgr_pol && legacyJ20Path(rh, "rh --to-state", in->JRestartFile, path, sizeof(path)) == RH_OK)
		h5ProvenanceConvertedFile(rh, "J20", path);
	ClearError(rh);
	if (jgasRead) h5ProvenanceConvertedFile(rh, "Jgas", in->JgasRestartFile);
	for (n = 0; n < rh->options->atoms.count && n < rh->model->Natom; n++) {
		const SpeciesEntry *e    = &rh->options->atoms.entry[n];
		const Atom         *atom = &rh->model->atoms[n];

		h5Trim(atom->ID, ID, sizeof ID);
		if (e->active && e->initial == OLD_POPULATIONS && e->populations_file != NULL) {
			snprintf(role, sizeof role, "pops_%s", ID);
			h5ProvenanceConvertedFile(rh, role, e->populations_file);
		}
		if (radrateRestartNeeded(rh, atom)) {
			const char *file = e->radrate_file;

			if (file == NULL) {
				snprintf(ratesfile, sizeof ratesfile, (atom->ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", atom->ID);
				file = ratesfile;
			}
			snprintf(role, sizeof role, "radrate_%s", ID);
			h5ProvenanceConvertedFile(rh, role, file);
		}
	}
	for (n = 0; n < rh->options->molecules.count; n++) {
		const SpeciesEntry *e = &rh->options->molecules.entry[n];

		if (!e->active || e->initial != OLD_POPULATIONS || e->populations_file == NULL) continue;
		snprintf(role, sizeof role, "pops_mol_%d", n);
		h5ProvenanceConvertedFile(rh, role, e->populations_file);
	}
	if (in->NonICE && in->nonIceFile[0] != '\0') h5ProvenanceConvertedFile(rh, "molecules", in->nonIceFile);
}
/* ------- end ---------------------------- recordFiles ------------ */

/* ------- begin -------------------------- rhToStateFinish -------- */

static void swapDoubles(double *x, size_t n)
{
	unsigned char *p = (unsigned char *) x, t;
	size_t         k;
	int            i;

	for (k = 0; k < n; k++, p += 8)
		for (i = 0; i < 4; i++) {
			t        = p[i];
			p[i]     = p[7 - i];
			p[7 - i] = t;
		}
}

static void swapMatrix(RHState *rh, double **m)
{
	if (m != NULL) swapDoubles(m[0], (size_t) rh->model->spectrum.Nspect * (size_t) rh->atmos->Nspace);
}

rh_status rhToStateFinish(RHState *rh, const GeometryProgram *gp, ToState *ts)
{
	H5Pending h5set;
	rh_status status;
	int       n;
	bool_t    resultsOnly = rh->commandline.toStateResultsOnly;

	if (!resultsOnly) {
		recordFiles(rh, rh->solver->radiation.Jgas_restart != NULL);
		if (ts->swap) {
			swapMatrix(rh, rh->solver->radiation.J_restart);
			swapMatrix(rh, rh->solver->radiation.J20_restart);
			swapMatrix(rh, rh->solver->radiation.Jgas_restart);
		}
	}

	/* --- What initScatter does first, and no more (it goes on to iterate the background scattering, which rewrites J): the
		   populations and J adopted, the radiative rates restored. For the results only: a new run's arrays -- ------- */

	RH_TRY(initSolution(rh));
	if (!resultsOnly && rh->model->NPRDactive > 0 && rh->options->input.startJ == OLD_J) {
		for (n = 0; n < rh->model->Natom; n++) {
			Atom *atom = &rh->model->atoms[n];

			if (atom->active && radrateRestartNeeded(rh, atom)) RH_TRY(restoreRadRate(rh, atom));
		}
	}

	/* --- The results: what can be checked is, before the provenance says whether a check was forced -- */

	if (ts->haveResults) {
		RH_TRY(rhToResultSpectrum(rh, ts));
		RH_TRY(rhToResultCheckGeometry(rh, ts));
		RH_TRY(rhToResultCheckFlux(rh, ts));
	}
	RH_TRY(rhToRaysCheck(rh, gp, ts)); /* the ray files of ray mode (Q-110) */
	h5ProvenanceConverted(rh, ts->forced);

	memset(&h5set, 0, sizeof h5set);
	status = RH_OK;
	if (!resultsOnly) status = rhWriteStateH5(rh, &h5set);
	if (status == RH_OK && ts->haveResults) status = rhToResultWrite(rh, ts, &h5set);
	if (status == RH_OK) status = rhToRaysWrite(rh, gp, ts, &h5set);
	if (status == RH_OK)
		status = rhPublishH5(rh, &h5set);
	else
		rhDiscardH5(&h5set);
	if (status == RH_OK && ts->Nrays > 0)
		Message(rh, "Wrote the ray file %s from the %d ray file%s of the keyword run%s\n", rh->commandline.toRaysFile, ts->Nrays, (ts->Nrays == 1) ? "" : "s",
				ts->forced ? " (--force: a check failed, see /provenance/converted)" : "");
	rhToRaysFree(ts);
	RH_TRY(status);
	if (!resultsOnly)
		Message(rh, "Wrote the state file %s from the restart files of the keyword run%s\n", rh->options->input.stateFile,
				ts->forced ? " (--force: a check failed, see /provenance/converted)" : "");
	if (ts->haveResults)
		Message(rh, "Wrote the result file %s from the results of the keyword run%s\n", rh->options->input.resultFile,
				ts->forced ? " (--force: a check failed, see /provenance/converted)" : "");
	return RH_OK;
}
/* ------- end ---------------------------- rhToStateFinish -------- */
