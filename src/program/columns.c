/* ------- file: -------------------------- columns.c ------------------

	   The geometry "columns" of rh (Q-89): the columns of the cube of an
	   RH 1.5D atmosphere, each solved as a plane_1d atmosphere. The
	   program builds the model once (from the first column's kind of
	   atmosphere: the cube is checked for moving and polarized, once,
	   before the model is built), and then, for every column of the
	   selection, in snake order (x outer; y forward on even rows of x,
	   backward on odd rows, so that neighbours stay adjacent), sets the
	   column's atmosphere on one solver state, starts it cold, solves
	   and synthesizes, and writes the spectrum and the record of the
	   column to columns.h5 (h5columns.h). One solver, one thread (the
	   threads and the warm start come in part 2).

	   The calls are those of the four steps of setatmos.h on a state
	   made on the model, as the test driver sharedmodel and the API
	   make one. The reader of the cube and this loop return statuses and
	   never end the program: a column that fails is recorded (status,
	   the error code and message, copied before the error is cleared),
	   written as NaN, and the run goes on; max_failures ends the run
	   after that many.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "statistics.h"
#include "constant.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "options.h"
#include "state.h"
#include "solver.h"
#include "geometryprogram.h"
#include "atmosio.h"
#include "species.h"
#include "setatmos.h"
#include "modelbuild.h"
#include "outputpath.h"
#include "statsio.h"
#include "h5cube.h"
#include "h5columns.h"

#define ROUTINE "rhRunColumns"

/* ------- begin -------------------------- scratch ---------------- */

/* The arrays of the descriptor of a column, made once (nz depths) */

typedef struct {
	int      nz;
	double  *mem, *dscale, *ne, *vel, *vturb, *nH, *B, *gamma, *chi;
	double **nHrows;
} ColumnScratch;

static rh_status scratchInit(RHState *rh, ColumnScratch *sc, int nz)
{
	size_t    n = (size_t) nz;
	rh_status status;

	memset(sc, 0, sizeof *sc);
	sc->nz = nz;
	if ((status = RH_MALLOC(rh, sc->mem, 5 * n + N_HYDROGEN_MULTI * n + 3 * n)) != RH_OK) return status;
	sc->dscale = sc->mem;
	sc->ne     = sc->dscale + n;
	sc->vel    = sc->ne + n;
	sc->vturb  = sc->vel + n;
	sc->nH     = sc->vturb + n;
	sc->B      = sc->nH + N_HYDROGEN_MULTI * n;
	sc->gamma  = sc->B + n;
	sc->chi    = sc->gamma + n;
	if ((status = RH_MALLOC(rh, sc->nHrows, N_HYDROGEN_MULTI)) != RH_OK) {
		free(sc->mem);
		memset(sc, 0, sizeof *sc);
		return status;
	}
	for (int j = 0; j < N_HYDROGEN_MULTI; j++) sc->nHrows[j] = sc->nH + (size_t) j * n;
	return RH_OK;
}

static void scratchFree(ColumnScratch *sc)
{
	free(sc->mem);
	free(sc->nHrows);
	memset(sc, 0, sizeof *sc);
}

/* the column of the cube (SI) as the 1-D reader's descriptor (the units of the MULTI file: the height in
   km on a geometric scale, v and vturb in km/s, n in cm^-3, log10 g in cgs), as the API makes it from its
   SI descriptor; the field as B, gamma_B and chi_B. Only the arrays are written; they stay the scratch's */

static void columnInput(const CubeColumn *col, const CubeInfo *ci, const ColumnsOptions *co, const char *cubeName, int ix, int iy,
						bool_t useField, ColumnScratch *sc, RHAtmosInput *in)
{
	int          nz = col->nz, k, j;
	Atmos1DData *d  = &in->atmos;

	memset(in, 0, sizeof *in);
	snprintf(d->ID, sizeof d->ID, "%s t=%d x=%d y=%d", cubeName, ci->snapshotNumber, ix, iy);
	snprintf(d->scaleStr, sizeof d->scaleStr, "HEIGHT");
	d->gravity = co->gravity;
	d->Ndep    = nz;
	d->NnH     = nz;
	for (k = 0; k < nz; k++) {
		sc->dscale[k] = col->z[k] / KM_TO_M;
		sc->ne[k]     = col->ne[k] * (CM_TO_M * CM_TO_M * CM_TO_M);
		sc->vel[k]    = col->vz[k] / KM_TO_M;
		sc->vturb[k]  = col->vturb[k] * co->vturbMultiplier / KM_TO_M;
	}
	if (col->nhydr == 6) {
		for (j = 0; j < N_HYDROGEN_MULTI; j++)
			for (k = 0; k < nz; k++) sc->nHrows[j][k] = col->nH[(size_t) j * (size_t) nz + (size_t) k] * (CM_TO_M * CM_TO_M * CM_TO_M);
	} else {
		/* (the total hydrogen density in the first row, with background.hydrogen_lte the populations are those of LTE) */
		for (k = 0; k < nz; k++) sc->nHrows[0][k] = col->nH[k] * (CM_TO_M * CM_TO_M * CM_TO_M);
		for (j = 1; j < N_HYDROGEN_MULTI; j++)
			for (k = 0; k < nz; k++) sc->nHrows[j][k] = 0.0;
	}
	d->dscale = sc->dscale;
	d->T      = col->T;
	d->ne     = sc->ne;
	d->vel    = sc->vel;
	d->vturb  = sc->vturb;
	d->nH     = sc->nHrows;
	if (useField) {
		for (k = 0; k < nz; k++) {
			double Bh = hypot(col->Bx[k], col->By[k]), B = hypot(Bh, col->Bz[k]);

			sc->B[k]     = B;
			sc->gamma[k] = (B > 0.0) ? acos(col->Bz[k] / B) : 0.0;
			sc->chi[k]   = (Bh > 0.0) ? atan2(col->By[k], col->Bx[k]) : 0.0;
		}
		in->field.present = TRUE;
		in->field.B       = sc->B;
		in->field.gamma_B = sc->gamma;
		in->field.chi_B   = sc->chi;
	}
}
/* ------- end ---------------------------- scratch ---------------- */

/* ------- begin -------------------------- columnState ------------ */

/* The state of the solver: on the model, as sharedmodel and the API make one. A failure is recorded in the
   builder, with the state's message */

static void adoptError(RHState *rh, RHState *cs, rh_status status, const char *what)
{
	(void) Fail(rh, status, ROUTINE, "%s: %s", what, (cs->error.message != NULL) ? cs->error.message : "(no message)");
	ClearError(cs);
}

static void freeColumnState(RHState *cs, const GeometryProgram *gp)
{
	if (cs == NULL) return;
	rhFreeProgramState(cs, gp);
	rhStateDestroy(cs);
}

static rh_status makeColumnState(RHState *builder, const GeometryProgram *gp, RHState **out)
{
	RHState               *cs;
	const GeometryProgram *g;
	rh_status              status;

	*out                 = NULL;
	cs                   = rhStateCreateOn(builder->model);
	cs->atmos->grid      = (struct Grid *) calloc(1, gp->grid_size);
	cs->solver->geometry = (struct Geometry *) calloc(1, gp->geometry_size);
	if (cs->atmos->grid == NULL || cs->solver->geometry == NULL) {
		free(cs->atmos->grid);
		free(cs->solver->geometry);
		cs->atmos->grid      = NULL;
		cs->solver->geometry = NULL;
		rhStateDestroy(cs);
		return Fail(builder, RH_E_NOMEM, ROUTINE, "No memory for the grid and the geometry of a column");
	}
	if ((status = rhSelectGeometry(cs, &g)) != RH_OK) goto failed;
	g->link_geometry(cs);
	cs->commandline       = builder->commandline;
	cs->commandline.quiet = TRUE; /* the loop says what happened to each column */
	if ((status = optionsApplyState(cs)) != RH_OK) goto failed;
	SetFPEtraps(cs);
	cs->run.Nthreads              = 1;
	cs->solver->radiation.updateJ = TRUE;
	if ((status = rhAttachStores(cs)) != RH_OK) goto failed;
	if ((status = g->init_rays(cs)) != RH_OK) goto failed; /* the rays are the model's */
	installStop(cs);
	*out = cs;
	return RH_OK;

failed:
	adoptError(builder, cs, status, "making the solver of the columns");
	freeColumnState(cs, gp);
	return status;
}
/* ------- end ---------------------------- columnState ------------ */

/* ------- begin -------------------------- settings --------------- */

/* The configuration of the run that the geometry changes: the stores are in memory, no analysis, restart or
   other output file (the reader refused a configuration that asks for one), and the HDF5 files of an
   ordinary run are not written; before the model is built, which keeps the options -- ----- */

static void forceMemory(RHState *rh)
{
	InputData *in = &rh->options->input;

	in->background_store = BG_STORE_MEMORY;
	in->prd_store        = PRD_STORE_MEMORY;
	in->imu_store        = IMU_STORE_MEMORY;
	in->outputBRS        = FALSE;
	in->outputMetals     = FALSE;
	in->outputMolecules  = FALSE;
	in->JFile[0]         = '\0';
	in->JgasFile[0]      = '\0';
	in->resultFile[0] = in->stateFile[0] = in->diagnosticsFile[0] = in->raysFile[0] = '\0';
}

static rh_status checkColumnsFileName(RHState *rh, char *path, size_t size)
{
	const InputData *in = &rh->options->input;
	char             other[OUTPUT_PATH_LENGTH];

	RH_TRY(rhOutputPath(rh, ROUTINE, in->columnsFile, path, size));
	if (rh->options->outputStats) {
		RH_TRY(rhOutputPath(rh, ROUTINE, STATS_DOT_OUT, other, sizeof other));
		if (!strcmp(path, other))
			return Fail(rh, RH_E_INPUT, ROUTINE, "output.columns_file = \"%s\" is the name of the statistics file (output.stats): they would overwrite each other",
						in->columnsFile);
	}
	return RH_OK;
}
/* ------- end ---------------------------- settings --------------- */

/* ------- begin -------------------------- rhRunColumns ----------- */

typedef struct {
	RHState               *rh, *cs;
	const GeometryProgram *gp;
	CubeReader            *cube;
	const CubeInfo        *ci;
	const ColumnsOptions  *co;
	ColumnsFile           *file;
	CubeColumn             col;
	ColumnScratch          sc;
	bool_t                 polarized;
	const char            *cubeName;
} Loop;

/* One column: the record of what became of it, and (when it converged or stopped at the iteration limit) its
   spectrum written. Returns RH_OK unless the file failed, which is a failure of the run */

/* the message on one line: runs of white space (the newlines of the messages of the solver) become one blank */

static void flatten(char *text)
{
	char  *w     = text;
	bool_t blank = FALSE;

	for (const char *r = text; *r != '\0'; r++) {
		if (*r == '\n' || *r == '\t' || *r == ' ') {
			blank = TRUE;
			continue;
		}
		if (blank && w != text) *w++ = ' ';
		blank = FALSE;
		*w++  = *r;
	}
	*w = '\0';
}

static void solveColumn(Loop *L, int cx, int cy, ColumnRecord *rec)
{
	RHState         *cs = L->cs;
	RHAtmosInput     input;
	RHSetAtmosParams params;
	RHSolveParams    solve = {.NmaxIter = L->rh->options->input.NmaxIter, .iterLimit = L->rh->options->input.iterLimit};
	RHSynthRequest   synth = {.stokes_full = TRUE};
	rh_status        status;
	int              ix = cubeIndexX(L->cube, cx), iy = cubeIndexY(L->cube, cy);
	const char      *what = "reading the column";

	memset(rec, 0, sizeof *rec);
	rec->status = COLUMN_FAILED;
	rec->niter  = -1;
	memset(&params, 0, sizeof params);

	status = cubeReadColumn(cs, L->cube, cx, cy, L->polarized, &L->col);
	if (status == RH_OK) {
		columnInput(&L->col, L->ci, L->co, L->cubeName, ix, iy, L->polarized, &L->sc, &input);
		what   = "setting the atmosphere";
		status = rhSetAtmos(cs, &input, &params);
	}
	if (status == RH_OK) {
		what   = "starting the solution";
		status = rhInit(cs, RH_INIT_COLD);
	}
	if (status == RH_OK) {
		what   = "solving";
		status = rhSolve(cs, &solve);
	}
	if (status == RH_OK && cs->solver->outer.info.outcome != SOLVE_STOPPED) {
		what   = "synthesizing the spectrum";
		status = rhSynthesize(cs, &synth);
	}
	{
		const SolveInfo *info = &cs->solver->outer.info;

		if (info->outcome != SOLVE_NOT_RUN) {
			rec->niter      = info->niter;
			rec->lastChange = info->lastChange;
			rec->seconds    = info->seconds;
		}
		if (status == RH_OK) {
			rec->status = (info->outcome == SOLVE_CONVERGED) ? COLUMN_CONVERGED : (info->outcome == SOLVE_LIMIT) ? COLUMN_LIMIT
																			  : (info->outcome == SOLVE_STOPPED) ? COLUMN_STOPPED
																												 : COLUMN_FAILED;
			if (rec->status == COLUMN_STOPPED) snprintf(rec->message, sizeof rec->message, "stopped on request%s", StopReasonText(cs));
		} else if (status == RH_E_STOPPED) {
			rec->status    = COLUMN_STOPPED;
			rec->errorCode = (int) status;
			snprintf(rec->message, sizeof rec->message, "stopped on request");
		} else {
			rec->status    = COLUMN_FAILED;
			rec->errorCode = (int) status;
			snprintf(rec->message, sizeof rec->message, "%s: %s", what, (cs->error.message != NULL) ? cs->error.message : "(no message)");
		}
	}
	if (status != RH_OK) ClearError(cs);
	flatten(rec->message);
	if (status == RH_OK && rec->status != COLUMN_STOPPED) {
		const Radiation *rad    = &cs->solver->radiation;
		bool_t           stokes = L->polarized && rad->Stokes_Q != NULL && (cs->atmos->Stokes || cs->options->input.backgr_pol);

		columnsFileColumn(L->file, cx, cy, rec, rad->I[0], stokes ? rad->Stokes_Q[0] : NULL, stokes ? rad->Stokes_U[0] : NULL,
						  stokes ? rad->Stokes_V[0] : NULL);
	} else {
		columnsFileColumn(L->file, cx, cy, rec, NULL, NULL, NULL, NULL);
	}
}

static const char *statusText(int s)
{
	return (s == COLUMN_CONVERGED) ? "converged" : (s == COLUMN_LIMIT) ? "iteration limit"
											   : (s == COLUMN_FAILED)  ? "failed"
											   : (s == COLUMN_STOPPED) ? "stopped"
																	   : "not run";
}

static rh_status loopColumns(Loop *L, bool_t *complete)
{
	RHState *rh = L->rh;
	int      nx = L->ci->nxSel, ny = L->ci->nySel, total = nx * ny, done = 0, nfail = 0, cx, step;

	*complete = TRUE;
	for (cx = 0; cx < nx; cx++) {
		for (step = 0; step < ny; step++) {
			int          cy = (cx % 2 == 0) ? step : ny - 1 - step;
			ColumnRecord rec;

			if (rhStopPending(rh)) {
				Warning(rh, ROUTINE, "Stopped on request: %d of the %d columns have not been run", total - done, total);
				SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
				*complete = FALSE;
				return RH_OK;
			}
			solveColumn(L, cx, cy, &rec);
			done++;
			if (columnsFileFailed(L->file)) return Fail(rh, RH_E_DATA, ROUTINE, "Unable to write the columns file (see the message of the write)");
			Message(rh, "Column %d of %d (x = %d, y = %d): %s", done, total, cubeIndexX(L->cube, cx), cubeIndexY(L->cube, cy), statusText(rec.status));
			if (rec.status == COLUMN_FAILED || rec.status == COLUMN_STOPPED || rec.niter >= 0)
				Message(rh, ", %d iterations, last change %.3g, %.3g s", rec.niter, rec.lastChange, rec.seconds);
			Message(rh, "\n");
			if (rec.message[0] != '\0') Message(rh, "  %s\n", rec.message);
			if (rec.status != COLUMN_CONVERGED) SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
			if (rec.status == COLUMN_STOPPED) {
				Warning(rh, ROUTINE, "Stopped on request: %d of the %d columns have not been run", total - done, total);
				*complete = FALSE;
				return RH_OK;
			}
			if (rec.status == COLUMN_FAILED) {
				nfail++;
				if (L->co->maxFailures > 0 && nfail >= L->co->maxFailures) {
					Warning(rh, ROUTINE, "columns.max_failures = %d columns have failed: the run stops, %d of the %d columns have not been run",
							L->co->maxFailures, total - done, total);
					*complete = FALSE;
					return RH_OK;
				}
			}
		}
	}
	return RH_OK;
}

rh_status rhRunColumns(RHState *rh, const GeometryProgram *gp)
{
	const ColumnsOptions *co = &rh->options->columns;
	InputData            *in = &rh->options->input;
	Loop                  L;
	char                  path[OUTPUT_PATH_LENGTH];
	const char           *base;
	bool_t                moving, complete = FALSE, hasField;
	rh_status             status, closing;

	memset(&L, 0, sizeof L);
	L.rh = rh;
	L.co = co;
	RH_TRY(rhCheckOutputDir(rh));
	RH_TRY(checkColumnsFileName(rh, path, sizeof path));
	forceMemory(rh);
	rh->solver->radiation.updateJ = TRUE;
	stageTimer(rh, 1, STAGE_START, NULL);

	/* --- The cube, checked, and what the model needs to know of its atmospheres: whether any of them moves
		   (one pass over the velocities of the selection) and whether they have a field -- ------- */

	RH_TRY(rhReadData(rh));
	RH_TRY(rhAttachStores(rh));
	RH_TRY(cubeOpen(rh, ROUTINE, in->atmos_input, co, in->H_LTE, &L.cube));
	L.ci = cubeInfo(L.cube);
	if (in->StokesMode != NO_STOKES && !L.ci->hasB) {
		status = Fail(rh, RH_E_INPUT, ROUTINE,
					  "polarization.mode asks for polarization, but the cube %s has no magnetic field (has_B is 0): set polarization.mode = \"none\"",
					  in->atmos_input);
		goto done;
	}
	hasField = (in->StokesMode != NO_STOKES);
	if (L.ci->hasB && !hasField)
		Warning(rh, ROUTINE, "The cube %s has a magnetic field (has_B = 1), which is ignored: polarization.mode is \"none\"", in->atmos_input);
	L.polarized = hasField;
	if ((status = cubeScanTurbulence(rh, L.cube)) != RH_OK) goto done;
	if ((status = cubeScanMoving(rh, L.cube, rh->model->vmacro_tresh, &moving)) != RH_OK) goto done;

	/* --- The model, once -- ------------------------------------------ */

	if ((status = rhModelBuildBegin(rh)) != RH_OK) goto done;
	rhSetGridFlags(rh, moving, L.polarized);
	if ((status = rhReadPopsRestart(rh)) != RH_OK) goto done;
	if ((status = rhModelBuildEnd(rh)) != RH_OK) goto done;
	Message(rh, "\n -- columns: %s, snapshot %d: %d x %d columns of %d depth points; %s%s\n\n", in->atmos_input, L.ci->snapshot, L.ci->nxSel, L.ci->nySel,
			L.ci->nz, moving ? "moving" : "static", L.polarized ? ", polarized" : "");

	/* --- The file and the solver -- ----------------------------------- */

	base       = strrchr(in->atmos_input, '/');
	L.cubeName = (base != NULL) ? base + 1 : in->atmos_input;
	if ((status = columnsFileOpen(rh, path, L.ci, L.cubeName, cubeX(L.cube), cubeY(L.cube), co, L.polarized, &L.file)) != RH_OK) goto done;
	if ((status = makeColumnState(rh, gp, &L.cs)) != RH_OK) goto discard;
	if ((status = scratchInit(rh, &L.sc, L.ci->nz)) != RH_OK) goto done;

	/* --- The columns: the file is flushed after each, so that a killed run leaves a readable columns.h5.tmp -- */

	status = loopColumns(&L, &complete);
	if (status != RH_OK) goto discard;
	closing = columnsFileClose(rh, L.file, complete);
	L.file  = NULL;
	status  = closing;
	if (status == RH_OK) Message(rh, "\n -- columns: %s written\n", path);
	goto done;

discard:
	columnsFileDiscard(L.file);
	L.file = NULL;
done:
	scratchFree(&L.sc);
	cubeColumnFree(&L.col);
	cubeClose(L.cube);
	freeColumnState(L.cs, gp);
	if (status == RH_OK) {
		stageTimer(rh, 1, STAGE_POLL, "Columns");
		rhFinishStats(rh);
	}
	return status;
}
/* ------- end ---------------------------- rhRunColumns ----------- */
