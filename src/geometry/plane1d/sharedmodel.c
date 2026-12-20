/* ------- file: -------------------------- sharedmodel.c -----------

	   Test driver: two solvers on one model, with different
	   atmospheres and interleaved calls (Q-87 a). The API of Q-87 b
	   shares a model between solvers; until now only sequential runs
	   on a shared model were exercised (twosolves, mode shared).

	   The driver is a client of the core: it builds the model once (the
	   rh_io readers of the options and the files, rhModelBuildBegin and
	   rhModelBuildEnd), makes the descriptors of two atmospheres and
	   uses nothing of src/program but the command line and the
	   floating-point traps. No file is written: the background and the
	   PRD weights are kept in memory, and no writer is attached.

	   1. Reference: a state on the model sets atmosphere 1, initializes,
		  solves and synthesizes; its I, J and the populations of the
		  active atoms are copied; another state does the same for
		  atmosphere 2 (sequentially, as twosolves mode shared, whose
		  files are those of rh). Both are freed.
	   2. Two new states P and Q on the model, interleaved: set P(1),
		  set Q(2), init P, init Q, solve P, solve Q, synthesize Q,
		  synthesize P. Their I, J and populations must equal those of
		  the reference to the bit: the model is read-only, and what
		  depends on the atmosphere is each state's own.

	   The atmosphere 1 is that of the keyword file (ATMOS_FILE,
	   STOKES_INPUT); atmosphere 2 is named by RH_SHARED_ATMOS and
	   RH_SHARED_STOKES, as RH_TWO_SOLVES_ATMOS of twosolves. The command
	   line is that of rhf1d. Output: "sharedmodel: ..." lines on stderr;
	   exit status 0 when both agree, 1 when not, 70 on an error, 64 on a
	   usage error.
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "geometryprogram.h"
#include "spectrum.h"
#include "statistics.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "state.h"
#include "atmosio.h"
#include "species.h"
#include "setatmos.h"
#include "atmosinput.h"
#include "modelbuild.h"
#include "options.h"
#include "fileloader.h"

#define NSTATE 4

static Grid                   grid[NSTATE];
static Geometry               geometry[NSTATE];
static RHState               *state[NSTATE];
static const GeometryProgram *gp;
static AtmosReader            reader;
static RHAtmosInput           input[2];

typedef struct {
	double *I, *J, *n;
	size_t  nI, nJ, nn;
} Result;

/* ------- begin -------------------------- makeState.c ------------- */

static RHState *makeState(int i, RHState *builder)
{
	RHState *rh;

	if (rhStateCreateOn(builder->model, &rh) != RH_OK) {
		fprintf(stderr, "sharedmodel: no memory for the state\n");
		exit(RH_EXIT_FATAL);
	}

	state[i]             = rh;
	rh->atmos->grid      = &grid[i];
	rh->solver->geometry = &geometry[i];
	ExitOnError(rh, rhSelectGeometry(rh, &gp));
	gp->link_geometry(rh);
	rh->commandline = builder->commandline;
	ExitOnError(rh, optionsApplyState(rh));
	SetFPEtraps(rh);
	rh->solver->radiation.updateJ = TRUE;
	ExitOnError(rh, rhAttachStores(rh));
	ExitOnError(rh, gp->init_rays(rh)); /* the rays are the model's: made, returns at once */
	return rh;
}

static void freeState(int i)
{
	RHState *rh = state[i];

	if (rh == NULL) return;
	gp->free_geometry(rh, rh->solver->geometry);
	gp->free_grid(rh);
	freeRun(rh);
	rhStateDestroy(rh);
	memset(&geometry[i], 0, sizeof(geometry[i]));
	memset(&grid[i], 0, sizeof(grid[i]));
	state[i] = NULL;
}
/* ------- end ---------------------------- makeState.c ------------- */

/* ------- begin -------------------------- steps.c ---------------- */

static void setAtmos(RHState *rh, int which)
{
	RHSetAtmosParams params = {.analyze = FALSE, .afterBuild = parseNonIceHook};

	ExitOnError(rh, rhSetAtmos(rh, &input[which], &params));
}

static void init(RHState *rh)
{
	ExitOnError(rh, rhInit(rh, RH_INIT_COLD));
}

static void solve(RHState *rh)
{
	RHSolveParams p = {.NmaxIter = rh->options->input.NmaxIter, .iterLimit = rh->options->input.iterLimit};

	ExitOnError(rh, rhSolve(rh, &p));
}

static void synthesize(RHState *rh)
{
	RHSynthRequest r = {.stokes_full = TRUE};

	ExitOnError(rh, rhSynthesize(rh, &r));
}

static void copyResult(RHState *rh, Result *r)
{
	int nact, k;

	r->nI = (size_t) rh->model->spectrum.Nspect * (size_t) rh->model->rays.Nrays;
	r->nJ = (size_t) rh->model->spectrum.Nspect * (size_t) rh->atmos->Nspace;
	r->I  = (double *) malloc(r->nI * sizeof(double));
	r->J  = (double *) malloc(r->nJ * sizeof(double));
	memcpy(r->I, rh->solver->radiation.I[0], r->nI * sizeof(double));
	memcpy(r->J, rh->solver->radiation.J[0], r->nJ * sizeof(double));
	r->nn = 0;
	for (nact = 0; nact < rh->model->Nactiveatom; nact++)
		r->nn += (size_t) rh->model->activeatoms[nact]->Nlevel * (size_t) rh->atmos->Nspace;
	r->n = (double *) malloc(r->nn * sizeof(double));
	for (nact = 0, k = 0; nact < rh->model->Nactiveatom; nact++) {
		const Atom *atom = rh->model->activeatoms[nact];
		size_t      n    = (size_t) atom->Nlevel * (size_t) rh->atmos->Nspace;

		memcpy(r->n + k, atomState(rh, atom)->n[0], n * sizeof(double));
		k += (int) n;
	}
}

static int same(const char *name, const Result *a, const Result *b)
{
	int ok = a->nI == b->nI && a->nJ == b->nJ && a->nn == b->nn && memcmp(a->I, b->I, a->nI * sizeof(double)) == 0 &&
			 memcmp(a->J, b->J, a->nJ * sizeof(double)) == 0 && memcmp(a->n, b->n, a->nn * sizeof(double)) == 0;

	fprintf(stderr, "sharedmodel: %s: I (%zu), J (%zu) and populations (%zu) %s the solo run\n", name, a->nI, a->nJ, a->nn,
			ok ? "identical to" : "DIFFER from");
	return ok;
}
/* ------- end ---------------------------- steps.c ---------------- */

int main(int argc, char *argv[])
{
	RHState    *builder;
	Result      ref[2], got[2];
	int         ok;
	char        atmos1[MAX_VALUE_LENGTH], stokes1[MAX_VALUE_LENGTH];
	const char *atmos2  = getenv("RH_SHARED_ATMOS");
	const char *stokes2 = getenv("RH_SHARED_STOKES");

	if (atmos2 == NULL || stokes2 == NULL || strlen(atmos2) >= MAX_VALUE_LENGTH || strlen(stokes2) >= MAX_VALUE_LENGTH) {
		fprintf(stderr, "sharedmodel: RH_SHARED_ATMOS and RH_SHARED_STOKES name the second atmosphere\n");
		return RH_EXIT_USAGE;
	}

	/* --- The model, once: the options and the files, the grid flags
		   from atmosphere 1, the model; then the descriptor of
		   atmosphere 2 (the options of the builder are its own copy) -- */

	if (rhStateCreate(ONE_D_PLANE, &grid[0], &geometry[0], &builder) != RH_OK) {
		fprintf(stderr, "sharedmodel: no memory for the state\n");
		return RH_EXIT_FATAL;
	}
	rhIoWriteInstallHooks(builder);
	rhUseFileLoader(builder);
	state[0] = builder;
	ExitOnError(builder, rhSelectGeometry(builder, &gp));
	gp->link_geometry(builder);
	memset(&reader, 0, sizeof(reader));
	ExitOnError(builder, setOptions(builder, argc, argv, STATUS_RUN));
	SetFPEtraps(builder);
	ExitOnError(builder, readInput(builder));
	builder->solver->radiation.updateJ       = TRUE;
	builder->options->input.background_store = BG_STORE_MEMORY;
	builder->options->input.prd_store        = PRD_STORE_MEMORY;
	builder->options->input.imu_store        = IMU_STORE_MEMORY;
	builder->options->input.outputBRS        = FALSE;
	ExitOnError(builder, rhReadData(builder));
	ExitOnError(builder, rhAttachStores(builder));
	ExitOnError(builder, rhModelBuildBegin(builder));
	ExitOnError(builder, rhParseAtmosInput(builder, &reader, &input[0]));
	rhSetModelGridFlags(builder, &input[0]);
	ExitOnError(builder, rhReadPopsRestart(builder));
	ExitOnError(builder, rhModelBuildEnd(builder));
	ExitOnError(builder, rhParseBoundaryInput(builder, &input[0]));

	ExitOnError(builder, rhStateOwnOptions(builder));
	strcpy(atmos1, builder->options->input.atmos_input);
	strcpy(stokes1, builder->options->input.Stokes_input);
	strcpy(builder->options->input.atmos_input, atmos2);
	strcpy(builder->options->input.Stokes_input, stokes2);
	ExitOnError(builder, rhParseAtmosInput(builder, &reader, &input[1]));
	ExitOnError(builder, rhParseBoundaryInput(builder, &input[1]));
	strcpy(builder->options->input.atmos_input, atmos1);
	strcpy(builder->options->input.Stokes_input, stokes1);

	/* --- 1. The reference: each atmosphere alone, one after the other -- */

	{
		RHState *s = makeState(1, builder);

		setAtmos(s, 0);
		init(s);
		solve(s);
		synthesize(s);
		copyResult(s, &ref[0]);
		freeState(1);
		s = makeState(1, builder);
		setAtmos(s, 1);
		init(s);
		solve(s);
		synthesize(s);
		copyResult(s, &ref[1]);
		freeState(1);
	}

	/* --- 2. Two states, interleaved -- ----------------------------- */

	{
		RHState *P = makeState(2, builder), *Q = makeState(3, builder);

		setAtmos(P, 0);
		setAtmos(Q, 1);
		init(P);
		init(Q);
		solve(P);
		solve(Q);
		synthesize(Q);
		synthesize(P);
		copyResult(P, &got[0]);
		copyResult(Q, &got[1]);
	}
	ok = same("P (atmosphere 1)", &got[0], &ref[0]);
	ok = same("Q (atmosphere 2)", &got[1], &ref[1]) && ok;
	if (ref[0].nJ == ref[1].nJ) {
		fprintf(stderr, "sharedmodel: the two atmospheres have the same size: the test is not telling them apart\n");
		ok = 0;
	}

	rhFreeAtmosInput(builder, &input[0]);
	rhFreeAtmosInput(builder, &input[1]);
	atmosReaderClose(&reader);
	for (int k = 0; k < 2; k++) {
		free(ref[k].I), free(ref[k].J), free(ref[k].n);
		free(got[k].I), free(got[k].J), free(got[k].n);
	}
	freeState(2);
	freeState(3);
	freeState(0);
	freeTables();
	return ok ? 0 : 1;
}
