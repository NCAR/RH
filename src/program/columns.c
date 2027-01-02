/* ------- file: -------------------------- columns.c ------------------

	   The geometry "columns" of rh (Q-89): the columns of the cube of an
	   RH 1.5D atmosphere, each solved as a plane_1d atmosphere. The
	   program builds the model once (from the first column's kind of
	   atmosphere: the cube is checked for moving and polarized, once,
	   before the model is built), and then, for every column of the
	   selection, in snake order (x outer; y forward on even rows of x,
	   backward on odd rows, so that neighbours stay adjacent), sets the
	   column's atmosphere on a solver state, starts it cold (or warm,
	   from the previous column of its block: columns.warm_start),
	   solves and synthesizes, and writes the spectrum and the record
	   of the column to columns.h5 (h5columns.h).

	   run.threads = T solvers, each its own RHState (Nthreads = 1) on
	   the one model, each on a thread of its own (Q-88 made that
	   possible). The assignment is static: the columns in snake order
	   are cut into T contiguous blocks of nearly equal size, block k
	   to solver k, which runs it in order; so the chain of a warm run
	   and every cold result are the same for every run with the same T
	   (and the cold results for every T). One program mutex holds the
	   HDF5 calls (the reads of the cube, the writes of columns.h5), one
	   the log (a column's lines are one block). The stop (a signal, the
	   stop file, max_failures) is one atomic request that every state
	   reads (SetStopRequest); each solver looks at it before every
	   column and the solve in flight stops at its next boundary.

	   The calls are those of the four steps of setatmos.h on a state
	   made on the model, as the test driver sharedmodel and the API
	   make one. The reader of the cube and this loop return statuses and
	   never end the program: a column that fails is recorded (status,
	   the error code and message, copied before the error is cleared),
	   written as NaN, and the run goes on; max_failures ends the run
	   after that many.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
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
#include "build.h"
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
#include "depthgrid.h"

#define ROUTINE "rhRunColumns"

/* ------- begin -------------------------- scratch ---------------- */

/* The arrays of the descriptor of a column, made once (nz depths) */

typedef struct {
	int     nz;
	double *mem, *dscale, *ne, *vel, *vturb, *nH, *B, *gamma, *chi;
	double *height, *tau500;       /* what the column that was set has (recorded with a depth cut or refinement, Q-171, Q-172): nz values each */
	double *T, *tauSet, *nHtotSet; /* T of the refined column (the cube's column is the descriptor's T otherwise); tau500 and the total hydrogen
									  density of the preliminary set-up (Q-172) */
	double **nHrows;
} ColumnScratch;

static rh_status scratchInit(RHState *rh, ColumnScratch *sc, int nz)
{
	size_t    n = (size_t) nz;
	rh_status status;

	memset(sc, 0, sizeof *sc);
	sc->nz = nz;
	if ((status = RH_MALLOC(rh, sc->mem, 5 * n + N_HYDROGEN_MULTI * n + 3 * n + 2 * n + 3 * n)) != RH_OK) return status;
	sc->dscale   = sc->mem;
	sc->ne       = sc->dscale + n;
	sc->vel      = sc->ne + n;
	sc->vturb    = sc->vel + n;
	sc->nH       = sc->vturb + n;
	sc->B        = sc->nH + N_HYDROGEN_MULTI * n;
	sc->gamma    = sc->B + n;
	sc->chi      = sc->gamma + n;
	sc->height   = sc->chi + n;
	sc->tau500   = sc->height + n;
	sc->T        = sc->tau500 + n;
	sc->tauSet   = sc->T + n;
	sc->nHtotSet = sc->tauSet + n;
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

/* ------- begin -------------------------- depthCut --------------- */

/* atmosphere.depth_cut.t_max (Q-171): the column's descriptor is cut before it is set. The arrays are moved down in place
   (the scratch's, and the cube column's T that the descriptor aliases: the column is read again for the next one), and a
   cut column is never longer than nz, so the scratch fits. A failure is the column's (RH_E_DATA, the message of the cut) */

static bool_t depthCutOn(const RHState *rh)
{
	return isfinite(rh->options->input.depthCutTmax);
}

/* the columns file records the depth grid of every column when the grid is changed (cut or refined) */

static bool_t depthGridOn(const RHState *rh)
{
	return depthCutOn(rh) || rh->options->input.depthRefine;
}

static rh_status cutColumn(RHState *cs, RHAtmosInput *input, ColumnRecord *rec)
{
	DepthCut  cut;
	rh_status status = RH_OK;

	if (!depthGridOn(cs)) return RH_OK;
	cut.first = 0;
	if (depthCutOn(cs)) status = rhDepthCut(cs, input, cs->options->input.depthCutTmax, &cut);
	if (status == RH_OK) {
		rec->depthCut = cut.first;
		rec->ndep     = input->atmos.Ndep;
	}
	return status;
}

/* the height and tau500 of the column that was set, into the scratch g (NaN after the last point), for the record */

static void columnGrid(const GeometryProgram *gp, RHState *cs, ColumnScratch *g, ColumnRecord *rec)
{
	const double *height, *tau;
	int           n, k;

	if (!depthGridOn(cs) || gp->depth_scales == NULL) return;
	n = gp->depth_scales(cs, &height, &tau);
	if (n < 1 || n > g->nz) return;
	for (k = 0; k < g->nz; k++) {
		g->height[k] = (k < n) ? height[k] : (double) NAN;
		g->tau500[k] = (k < n) ? tau[k] : (double) NAN;
	}
	rec->height = g->height;
	rec->tau500 = g->tau500;
}
/* ------- end ---------------------------- depthCut --------------- */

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

static rh_status makeColumnState(RHState *builder, const GeometryProgram *gp, atomic_int *stopRequest, RHState **out)
{
	RHState               *cs;
	const GeometryProgram *g;
	rh_status              status;

	*out = NULL;
	RH_TRY(rhStateCreateOn(builder->model, &cs));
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
	SetStopRequest(cs, stopRequest);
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

/* What the solvers share: read-only (the builder, the cube, the options), or behind a mutex (the file, the log),
   or atomic (the stop, the counts) */

typedef struct {
	RHState               *rh; /* the builder: the model, the options; its messages under logLock */
	const GeometryProgram *gp;
	CubeReader            *cube;
	const CubeInfo        *ci;
	const ColumnsOptions  *co;
	ColumnsFile           *file;
	bool_t                 polarized, warm;
	const char            *cubeName;
	int                    nx, ny, total;
	int                    nrun;    /* the columns to solve: all of them, or (re-run) those that did not converge */
	int                   *order;   /* their positions in the snake, in order (nrun) */
	int                    pass;    /* 0: the first run; n: the n-th re-run */
	pthread_mutex_t        ioLock;  /* the HDF5 calls: the reads of the cube, the writes of the file */
	pthread_mutex_t        logLock; /* the lines of the log */
	atomic_int             stop;    /* rh_stop_request: what every state reads */
	atomic_int             nfail, nunconverged, ndone, nstopped, maxHit, fileFailed;
	double                 prelimSeconds; /* the time of the preliminary set-ups of the depth refinement (Q-172), and their number: under logLock */
	int                    prelimCount;
} Shared;

/* One solver: its state, its scratch and its block of the snake */

typedef struct {
	Shared       *S;
	RHState      *cs;
	CubeColumn    col;
	ColumnScratch sc;
	ColumnScratch rs;           /* the refined column, max(nz, points) values (Q-172) */
	int           first, count; /* the block: positions first .. first + count - 1 of S->order */
} Worker;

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

/* ------- begin -------------------------- depthRefine ------------ */

/* atmosphere.depth_refine (Q-172): the cut descriptor is set as it is in the solver's state (the preliminary set-up: tau500 and
   the hydrogen density), and refined into the worker's second scratch, the descriptor then pointing into it. The time of the set-up is
   added to the total of the run. A failure is the column's (RH_E_DATA) */

static bool_t depthRefineOn(const RHState *rh)
{
	return rh->options->input.depthRefine;
}

/* a descriptor over the arrays of a scratch (nz values each) */

static void scratchInput(ColumnScratch *sc, bool_t field, RHAtmosInput *out)
{
	memset(out, 0, sizeof *out);
	out->atmos.dscale = sc->dscale;
	out->atmos.T      = sc->T;
	out->atmos.ne     = sc->ne;
	out->atmos.vel    = sc->vel;
	out->atmos.vturb  = sc->vturb;
	out->atmos.nH     = sc->nHrows;
	if (field) {
		out->field.B       = sc->B;
		out->field.gamma_B = sc->gamma;
		out->field.chi_B   = sc->chi;
	}
}

static rh_status refineColumn(Worker *W, RHState *cs, RHAtmosInput *input, ColumnRecord *rec, bool_t keepForWarm)
{
	Shared          *S  = W->S;
	const InputData *in = &cs->options->input;
	RHAtmosInput     out;
	double           seconds = 0.0;
	rh_status        status;

	if (!depthRefineOn(cs)) return RH_OK;
	/* (keepForWarm: the preliminary set-up is the set that replaces the previous column, and captures its solution for the
	   warm start (Q-173); the set that follows, with no solve in between, keeps what was captured) */
	status = rhDepthRefinePrepare(cs, input, keepForWarm, W->sc.tauSet, W->sc.nHtotSet, &seconds);
	pthread_mutex_lock(&S->logLock);
	S->prelimSeconds += seconds;
	S->prelimCount++;
	pthread_mutex_unlock(&S->logLock);
	if (status != RH_OK) return status;
	scratchInput(&W->rs, input->field.present, &out);
	status = rhDepthRefine(cs, input, rhDepthRefinePoints(in, input->atmos.Ndep), in->depthRefineTauMax, in->depthRefineTWeight, W->sc.tauSet, W->sc.nHtotSet, &out);
	if (status != RH_OK) return status;
	*input    = out;
	rec->ndep = out.atmos.Ndep;
	return RH_OK;
}

/* ------- end ---------------------------- depthRefine ------------ */

/* One column: the record of what became of it, and (when it converged or stopped at the iteration limit) its
   spectrum written. previous: the position of the column to warm start from, or -1 for a cold start. The file
   failing is noticed by the caller */

static void solveColumn(Worker *W, int cx, int cy, int previous, ColumnRecord *rec)
{
	Shared          *S  = W->S;
	RHState         *cs = W->cs;
	RHAtmosInput     input;
	RHSetAtmosParams params;
	RHSolveParams    solve = {.NmaxIter = S->rh->options->input.NmaxIter, .iterLimit = S->rh->options->input.iterLimit};
	RHSynthRequest   synth = {.stokes_full = TRUE};
	rh_status        status;
	int              ix = cubeIndexX(S->cube, cx), iy = cubeIndexY(S->cube, cy);
	const char      *what = "reading the column";

	memset(rec, 0, sizeof *rec);
	rec->status   = COLUMN_FAILED;
	rec->niter    = -1;
	rec->previous = previous;
	rec->pass     = S->pass;
	rec->depthCut = rec->ndep = -1;
	memset(&params, 0, sizeof params);
	params.keepForWarm = (previous >= 0);

	pthread_mutex_lock(&S->ioLock);
	status = cubeReadColumn(cs, S->cube, cx, cy, S->polarized, &W->col);
	pthread_mutex_unlock(&S->ioLock);
	if (status == RH_OK) {
		columnInput(&W->col, S->ci, S->co, S->cubeName, ix, iy, S->polarized, &W->sc, &input);
		what   = "cutting the depth scale";
		status = cutColumn(cs, &input, rec);
	}
	if (status == RH_OK) {
		what   = "refining the depth grid";
		status = refineColumn(W, cs, &input, rec, previous >= 0);
	}
	if (status == RH_OK) {
		what   = "setting the atmosphere";
		status = rhSetAtmos(cs, &input, &params);
		if (status == RH_OK) columnGrid(S->gp, cs, depthRefineOn(cs) ? &W->rs : &W->sc, rec);
	}
	if (status == RH_OK) {
		what   = "starting the solution";
		status = rhInit(cs, (previous >= 0) ? RH_INIT_WARM : RH_INIT_COLD);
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
	pthread_mutex_lock(&S->ioLock);
	if (status == RH_OK && rec->status != COLUMN_STOPPED) {
		const Radiation *rad    = &cs->solver->radiation;
		bool_t           stokes = S->polarized && rad->Stokes_Q != NULL && (cs->atmos->Stokes || cs->options->input.backgr_pol);

		columnsFileColumn(S->file, cx, cy, rec, rad->I[0], stokes ? rad->Stokes_Q[0] : NULL, stokes ? rad->Stokes_U[0] : NULL,
						  stokes ? rad->Stokes_V[0] : NULL);
	} else {
		columnsFileColumn(S->file, cx, cy, rec, NULL, NULL, NULL, NULL);
	}
	if (columnsFileFailed(S->file)) atomic_store(&S->fileFailed, 1);
	pthread_mutex_unlock(&S->ioLock);
}

static const char *statusText(int s)
{
	return (s == COLUMN_CONVERGED) ? "converged" : (s == COLUMN_LIMIT) ? "iteration limit"
											   : (s == COLUMN_FAILED)  ? "failed"
											   : (s == COLUMN_STOPPED) ? "stopped"
																	   : "not run";
}

/* the column's lines, one block under the log lock */

static void logColumn(Shared *S, int cx, int cy, const ColumnRecord *rec)
{
	char   text[COLUMN_MESSAGE_WIDTH + 400];
	size_t n = 0;
	int    done;

	pthread_mutex_lock(&S->logLock);
	done = atomic_fetch_add(&S->ndone, 1) + 1;
	n += (size_t) snprintf(text + n, sizeof text - n, "Column %d of %d (x = %d, y = %d): %s", done, S->nrun, cubeIndexX(S->cube, cx), cubeIndexY(S->cube, cy),
						   statusText(rec->status));
	if (rec->status == COLUMN_FAILED || rec->status == COLUMN_STOPPED || rec->niter >= 0)
		n += (size_t) snprintf(text + n, sizeof text - n, ", %d iterations, last change %.3g, %.3g s", rec->niter, rec->lastChange, rec->seconds);
	n += (size_t) snprintf(text + n, sizeof text - n, "\n");
	if (rec->message[0] != '\0' && n < sizeof text) snprintf(text + n, sizeof text - n, "  %s\n", rec->message);
	Message(S->rh, "%s", text);
	pthread_mutex_unlock(&S->logLock);
}

/* the stop request: set once (the first reason stays), read by every state */

static void requestStop(Shared *S)
{
	atomic_store_explicit(&S->stop, RH_STOP_AT_BOUNDARY, memory_order_relaxed);
}

/* The position p of the snake (x outer; y forward on even x, backward on odd) as the column of the selection */

static void snakeAt(const Shared *S, int p, int *cx, int *cy)
{
	int step = p % S->ny;

	*cx = p / S->ny;
	*cy = (*cx % 2 == 0) ? step : S->ny - 1 - step;
}

/* one solver's block, in order; its chain: the next column starts from the last one when that completed */

static void *runBlock(void *arg)
{
	Worker *W        = (Worker *) arg;
	Shared *S        = W->S;
	int     previous = -1, p;

	for (p = W->first; p < W->first + W->count; p++) {
		int          cx, cy;
		ColumnRecord rec;

		if (atomic_load_explicit(&S->stop, memory_order_relaxed) != RH_RUN) break;
		if (rhStopPending(S->rh)) {
			requestStop(S);
			break;
		}
		snakeAt(S, S->order[p], &cx, &cy);
		solveColumn(W, cx, cy, S->warm ? previous : -1, &rec);
		logColumn(S, cx, cy, &rec);
		if (rec.status != COLUMN_CONVERGED) atomic_fetch_add(&S->nunconverged, 1);
		if (S->warm && (rec.status == COLUMN_CONVERGED || rec.status == COLUMN_LIMIT))
			previous = cx * S->ny + cy;
		else
			previous = -1;
		if (atomic_load(&S->fileFailed)) {
			requestStop(S);
			break;
		}
		if (rec.status == COLUMN_STOPPED) {
			atomic_fetch_add(&S->nstopped, 1);
			requestStop(S);
			break;
		}
		if (rec.status == COLUMN_FAILED) {
			int nfail = atomic_fetch_add(&S->nfail, 1) + 1;

			if (S->co->maxFailures > 0 && nfail >= S->co->maxFailures) {
				atomic_store(&S->maxHit, 1);
				requestStop(S);
				break;
			}
		}
	}
	return NULL;
}

/* the scratch of a worker: the column as the cube has it, and with a refinement the refined one, as long as the larger of the two grids */

static rh_status workerScratch(RHState *rh, Worker *W, int nz)
{
	RH_TRY(scratchInit(rh, &W->sc, nz));
	if (rh->options->input.depthRefine) RH_TRY(scratchInit(rh, &W->rs, columnsFileDepthMax(&rh->options->input, nz)));
	return RH_OK;
}

static void freeWorker(Worker *W, const GeometryProgram *gp)
{
	scratchFree(&W->sc);
	scratchFree(&W->rs);
	cubeColumnFree(&W->col);
	freeColumnState(W->cs, gp);
	W->cs = NULL;
}

/* T solvers on T threads (the first block on the calling thread when T = 1), then the join */

static rh_status startWorkers(Shared *S, Worker *W, int T)
{
	pthread_t tid[T > 1 ? T : 1];
	int       started = 0, k;
	rh_status status  = RH_OK;

	if (T == 1) {
		runBlock(&W[0]);
		return RH_OK;
	}
	for (k = 0; k < T; k++) {
		if (pthread_create(&tid[k], NULL, runBlock, &W[k]) != 0) {
			requestStop(S);
			status = Fail(S->rh, RH_E_NOMEM, ROUTINE, "Unable to start the thread of solver %d of %d", k + 1, T);
			break;
		}
		started++;
	}
	for (k = 0; k < started; k++) pthread_join(tid[k], NULL);
	return status;
}

/* the workers, and with a depth refinement the time of the preliminary set-ups (Q-172) in the log */

static rh_status runWorkers(Shared *S, Worker *W, int T)
{
	rh_status status = startWorkers(S, W, T);

	if (S->rh->options->input.depthRefine && S->prelimCount > 0)
		Message(S->rh, " -- columns: depth refinement: the preliminary set-ups of %d columns took %.3f s in all (%.4f s per column)\n", S->prelimCount, S->prelimSeconds,
				S->prelimSeconds / S->prelimCount);
	return status;
}

rh_status rhRunColumns(RHState *rh, const GeometryProgram *gp)
{
	const ColumnsOptions *co = &rh->options->columns;
	InputData            *in = &rh->options->input;
	Shared                S;
	Worker               *W = NULL;
	char                  path[OUTPUT_PATH_LENGTH];
	const char           *base;
	CubeReader           *cube = NULL;
	bool_t                moving, complete = FALSE, hasField;
	int                   T = in->Nthreads, k;
	rh_status             status, closing;

	memset(&S, 0, sizeof S);
	S.rh   = rh;
	S.gp   = gp;
	S.co   = co;
	S.warm = co->warmStart && !co->rerun;
	pthread_mutex_init(&S.ioLock, NULL);
	pthread_mutex_init(&S.logLock, NULL);
	atomic_init(&S.stop, RH_RUN);
	if (T < 1) T = 1;
	if (S.warm && in->PRD_angle_dep == PRD_ANGLE_DEP) {
		status = Fail(rh, RH_E_INPUT, ROUTINE,
					  "columns.warm_start = true with prd.angle_dependence = \"full\": the warm start does not carry the angle-dependent"
					  " PRD state (Imu) from one column to the next; use columns.warm_start = false or another prd.angle_dependence");
		goto done;
	}
	if ((status = rhCheckOutputDir(rh)) != RH_OK) goto done;
	if ((status = checkColumnsFileName(rh, path, sizeof path)) != RH_OK) goto done;
	forceMemory(rh);
	/* (the model and the solvers are made for one thread each: the T threads are the solvers; the run reports T) */
	in->Nthreads                  = 1;
	rh->run.Nthreads              = 1;
	rh->solver->radiation.updateJ = TRUE;
	RH_TRY_GOTO(status, done, stageTimer(rh, 1, STAGE_START, NULL));

	/* --- The cube, checked, and what the model needs to know of its atmospheres: whether any of them moves
		   (one pass over the velocities of the selection) and whether they have a field -- ------- */

	if ((status = rhReadData(rh)) != RH_OK) goto done;
	if ((status = rhAttachStores(rh)) != RH_OK) goto done;
	if ((status = cubeOpen(rh, ROUTINE, in->atmos_input, co, in->H_LTE, &cube)) != RH_OK) goto done;
	S.cube = cube;
	S.ci   = cubeInfo(cube);
	if (in->StokesMode != NO_STOKES && !S.ci->hasB) {
		status = Fail(rh, RH_E_INPUT, ROUTINE,
					  "polarization.mode asks for polarization, but the cube %s has no magnetic field (has_B is 0): set polarization.mode = \"none\"",
					  in->atmos_input);
		goto done;
	}
	hasField = (in->StokesMode != NO_STOKES);
	if (S.ci->hasB && !hasField)
		Warning(rh, ROUTINE, "The cube %s has a magnetic field (has_B = 1), which is ignored: polarization.mode is \"none\"", in->atmos_input);
	S.polarized = hasField;
	S.nx        = S.ci->nxSel;
	S.ny        = S.ci->nySel;
	S.total     = S.nx * S.ny;
	if ((status = cubeScanTurbulence(rh, cube)) != RH_OK) goto done;
	if ((status = cubeScanMoving(rh, cube, rh->model->vmacro_tresh, &moving)) != RH_OK) goto done;

	/* --- The model, once -- ------------------------------------------ */

	if ((status = rhModelBuildBegin(rh)) != RH_OK) goto done;
	rhSetGridFlags(rh, moving, S.polarized);
	if ((status = rhReadPopsRestart(rh)) != RH_OK) goto done;
	if ((status = rhModelBuildEnd(rh)) != RH_OK) goto done;
	rh->run.Nthreads = T;
	Message(rh, "\n -- columns: %s, snapshot %d: %d x %d columns of %d depth points; %s%s\n", in->atmos_input, S.ci->snapshot, S.nx, S.ny, S.ci->nz,
			moving ? "moving" : "static", S.polarized ? ", polarized" : "");

	/* --- The file; the columns to solve: all of them, or (re-run) those that did not converge -- ------- */

	base       = strrchr(in->atmos_input, '/');
	S.cubeName = (base != NULL) ? base + 1 : in->atmos_input;
	if (co->rerun) {
		if ((status = columnsFileReopen(rh, path, S.ci, co, S.polarized, &S.file)) != RH_OK) goto done;
		S.pass = columnsFilePass(S.file);
		if (co->warmStart) Message(rh, " -- columns: columns.warm_start is ignored in a re-run: the columns start cold\n");
	} else if ((status = columnsFileOpen(rh, path, S.ci, S.cubeName, cubeX(cube), cubeY(cube), co, S.polarized, &S.file)) != RH_OK) {
		goto done;
	}
	if ((status = RH_MALLOC(rh, S.order, (size_t) S.total)) != RH_OK) goto discard;
	for (k = 0; k < S.total; k++) {
		int cx, cy;

		snakeAt(&S, k, &cx, &cy);
		if (!co->rerun || columnsFileStatus(S.file, cx, cy) != COLUMN_CONVERGED) S.order[S.nrun++] = k;
	}
	if (co->rerun)
		Message(rh, " -- columns: re-run, pass %d of %s: %d of the %d columns did not converge%s\n", S.pass, path, S.nrun, S.total,
				(S.nrun == 0) ? ": nothing to re-run" : "");
	if (T > S.nrun) {
		if (S.nrun > 0) Message(rh, " -- columns: run.threads = %d is more than the %d columns to solve: using %d solvers\n", T, S.nrun, S.nrun);
		T                = S.nrun;
		rh->run.Nthreads = (T > 0) ? T : 1;
	}
	Message(rh, " -- columns: %d solver%s%s\n\n", T, (T != 1) ? "s" : "", S.warm ? ", warm chain" : ", cold starts");
	if ((status = RH_CALLOC(rh, W, (T > 0) ? T : 1)) != RH_OK) goto discard;
	for (k = 0; k < T; k++) {
		int base_ = S.nrun / T, rem = S.nrun % T;

		W[k].S     = &S;
		W[k].count = base_ + (k < rem ? 1 : 0);
		W[k].first = k * base_ + (k < rem ? k : rem);
		if ((status = makeColumnState(rh, gp, &S.stop, &W[k].cs)) != RH_OK) goto discard;
		if ((status = workerScratch(rh, &W[k], S.ci->nz)) != RH_OK) goto discard;
	}

	/* --- The columns: the file is flushed after each, so that a killed run leaves a readable columns.h5.tmp -- */

	if (T > 0) status = runWorkers(&S, W, T);
	if (status == RH_OK && atomic_load(&S.fileFailed)) status = Fail(rh, RH_E_DATA, ROUTINE, "Unable to write the columns file (see the message of the write)");
	if (status != RH_OK) goto discard;
	if (co->rerun) {
		/* (the columns of the file, not only those of this pass) */
		complete = columnsFileAllRun(S.file);
		if (!complete) {
			if (atomic_load(&S.maxHit))
				Warning(rh, ROUTINE, "columns.max_failures = %d columns have failed: the re-run stops, %d of the %d columns to solve have not been run", co->maxFailures,
						S.nrun - atomic_load(&S.ndone), S.nrun);
			else
				Warning(rh, ROUTINE, "Stopped on request: %d of the %d columns to solve have not been run", S.nrun - atomic_load(&S.ndone), S.nrun);
		}
		if (columnsFileNotConverged(S.file) > 0) SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
	} else {
		complete = (atomic_load(&S.ndone) == S.total && atomic_load(&S.nstopped) == 0);
		if (!complete) {
			if (atomic_load(&S.maxHit))
				Warning(rh, ROUTINE, "columns.max_failures = %d columns have failed: the run stops, %d of the %d columns have not been run", co->maxFailures,
						S.total - atomic_load(&S.ndone), S.total);
			else
				Warning(rh, ROUTINE, "Stopped on request: %d of the %d columns have not been run", S.total - atomic_load(&S.ndone), S.total);
		}
		if (!complete || atomic_load(&S.nunconverged) > 0) SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
	}
	closing = columnsFileClose(rh, S.file, complete);
	S.file  = NULL;
	status  = closing;
	if (status == RH_OK) Message(rh, "\n -- columns: %s written\n", path);
	goto done;

discard:
	columnsFileDiscard(S.file);
	S.file = NULL;
done:
	if (W != NULL) {
		for (k = 0; k < T; k++) freeWorker(&W[k], gp);
		free(W);
	}
	free(S.order);
	cubeClose(cube);
	pthread_mutex_destroy(&S.ioLock);
	pthread_mutex_destroy(&S.logLock);
	if (status == RH_OK) {
		RH_TRY(stageTimer(rh, 1, STAGE_POLL, "Columns"));
		rhFinishStats(rh);
	}
	return status;
}
/* ------- end ---------------------------- rhRunColumns ----------- */
