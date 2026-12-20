/* ------- file: -------------------------- stoptest.c --------------

	   Test driver of the stop path (Q-52, tests/e2e/stop_path.py).

	   --------------------------                      ----------RH-- */

/* --- rh up to the end of Iterate, with a poll function of its own
	   in place of the file named by run.stop_file, chosen by the environment variable
	   RH_STOP_TEST:

		 boundary:K  stop at the K-th iteration boundary
					 (RH_STOP_AT_BOUNDARY, what STOP_RH does);
		 sweep:K:M   after the K-th boundary, RH_STOP_NOW at the M-th
					 poll in a sweep (default 1: before the first
					 wavelength; larger: in the middle of the sweep);
		 g:K:M       after the K-th boundary, RH_STOP_NOW at the M-th
					 poll between evaluations of G (default 1);

	   A stop now that is pending (requested after the K-th boundary,
	   not yet seen at its point because the solver does not poll
	   there, as NG with HYDROSTATIC) is answered at the next boundary,
	   as a client that keeps asking to stop would;
		 unset       no stop.

	   It prints what Iterate returned and how often each point was
	   polled, then writes the HDF5 files (result.h5, state.h5: the
	   populations of the active atoms, J and the spectrum as Iterate
	   left them, without a final formal solution; rhWriteOutputsH5).
	   Exit status 0 when Iterate returned RH_OK or RH_E_STOPPED. The
	   run is that of the TOML configuration named by -i (Q-122:
	   run.toml; the driver no longer reads keyword files). --  -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "geometryprogram.h"
#include "spectrum.h"
#include "background.h"
#include "statistics.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "atmosio.h"
#include "atmosread.h"
#include "solver.h"
#include "fileloader.h"

enum StopMode { MODE_NONE,
				MODE_BOUNDARY,
				MODE_SWEEP,
				MODE_G };

typedef struct {
	enum StopMode mode;
	long          K, M, Nboundary, Ng, Nsweep, Nafter;
} StopTest;

/* --- Global variables --                             -------------- */

static Grid                   grid_data;
static Geometry               geometry_data;
static RHState               *rh;     /* rhStateCreate, in main */
static const GeometryProgram *gp;     /* of the topology of rh (rhSelectGeometry) */
static AtmosReader            reader; /* the atmosphere file between the atmosphere and the boundary (Q-74 c) */

/* ------- begin -------------------------- testPoll.c -------------- */

static rh_stop_request testPoll(void *data, rh_stop_point where)
{
	StopTest *t = (StopTest *) data;

	switch (where) {
	case RH_STOP_BOUNDARY:
		t->Nboundary++;
		if (t->mode == MODE_BOUNDARY) return (t->Nboundary == t->K) ? RH_STOP_AT_BOUNDARY : RH_RUN;
		return (t->mode != MODE_NONE && t->Nboundary > t->K) ? RH_STOP_NOW : RH_RUN;
	case RH_STOP_BETWEEN_G:
		t->Ng++;
		if (t->mode == MODE_G && t->Nboundary >= t->K && ++t->Nafter >= t->M) return RH_STOP_NOW;
		return RH_RUN;
	case RH_STOP_IN_SWEEP:
		t->Nsweep++;
		if (t->mode == MODE_SWEEP && t->Nboundary >= t->K && ++t->Nafter >= t->M)
			return RH_STOP_NOW;
		return RH_RUN;
	}
	return RH_RUN;
}
/* ------- end ---------------------------- testPoll.c -------------- */

/* ------- begin -------------------------- stoptest.c -------------- */

int main(int argc, char *argv[])
{
	bool_t      analyze, equilibria_only;
	const char *spec = getenv("RH_STOP_TEST");
	char        mode[16];
	rh_status   status;
	StopTest    test = {MODE_NONE, 0, 1, 0, 0, 0, 0};

	if (spec != NULL && sscanf(spec, "%15[a-z]:%ld:%ld", mode, &test.K, &test.M) >= 2) {
		if (!strcmp(mode, "boundary"))
			test.mode = MODE_BOUNDARY;
		else if (!strcmp(mode, "sweep"))
			test.mode = MODE_SWEEP;
		else if (!strcmp(mode, "g"))
			test.mode = MODE_G;
	}
	if (spec != NULL && test.mode == MODE_NONE) {
		fprintf(stderr, "stoptest: RH_STOP_TEST = \"%s\": want boundary:K, sweep:K[:M] or g:K[:M]\n",
				spec);
		return RH_EXIT_USAGE;
	}

	if (rhStateCreate(ONE_D_PLANE, &grid_data, &geometry_data, &rh) != RH_OK) {
		fprintf(stderr, "stoptest: no memory for the state\n");
		return RH_EXIT_FATAL;
	}
	rhIoWriteInstallHooks(rh);
	rhUseFileLoader(rh);
	ExitOnError(rh, rhSelectGeometry(rh, &gp));
	gp->link_geometry(rh);
	ExitOnError(rh, setOptions(rh, argc, argv, STATUS_PLAIN));
	SetFPEtraps(rh);
	ExitOnError(rh, readInput(rh)); /* -i run.toml (Q-122: the drivers read TOML) */
	rh->solver->radiation.updateJ = TRUE;

	ExitOnError(rh, rhReadData(rh));
	ExitOnError(rh, rhAttachStores(rh));
	ExitOnError(rh, rhAttachAnalysisWriter(rh));
	ExitOnError(rh, gp->init_rays(rh));
	ExitOnError(rh, readAbundance(rh));
	atmosReaderInit(&reader);
	ExitOnError(rh, rhReadAtmosphere(rh, gp, &reader)); /* parsed, built, NON_ICE decoded (Q-74 b, c) */
	if (rh->atmos->Stokes) ExitOnError(rh, gp->Bproject(rh));
	ExitOnError(rh, rhReadPopsRestart(rh));
	ExitOnError(rh, readAtomicModels(rh));
	ExitOnError(rh, readMolecularModels(rh));
	ExitOnError(rh, SortLambda(rh));
	ExitOnError(rh, buildBackgroundLines(rh));
	rh->model->built = TRUE;          /* the sequence of rhModelBuildEnd, with the restart reader between the steps */
	ExitOnError(rh, solverSetup(rh)); /* the model is built: the state's records and the arrays of its atmosphere (Q-85 a4) */
	ExitOnError(rh, atmosArrays(rh));
	ExitOnError(rh, rhReadBoundary(rh, gp, &reader));
	ExitOnError(rh, Background(rh, analyze = TRUE, equilibria_only = FALSE));
	ExitOnError(rh, gp->convert_scales(rh, rh->solver->geometry));
	ExitOnError(rh, getProfiles(rh));
	ExitOnError(rh, rhReadRestart(rh));
	ExitOnError(rh, initSolution(rh));
	ExitOnError(rh, rhReadRadrateRestart(rh));
	ExitOnError(rh, initScatter(rh));

	/* --- This driver's poll in place of STOP_RH --  -------------- */

	SetStopPoll(rh, testPoll, &test);
	status = Iterate(rh, rh->options->input.NmaxIter, rh->options->input.iterLimit);
	printf("stoptest: Iterate returned %s; polls: boundary %ld, between G %ld,"
		   " in sweep %ld; Nspect %d\n",
		   (status == RH_OK) ? "RH_OK" : (status == RH_E_STOPPED) ? "RH_E_STOPPED"
																  : "another status",
		   test.Nboundary, test.Ng, test.Nsweep, rh->model->spectrum.Nspect);
	{
		/* --- How Iterate ended (the solve info, Q-87 a), for the test to read against the log -- */

		static const char *const outcome[] = {"NOT_RUN", "CONVERGED", "LIMIT", "STOPPED", "FAILED"};
		const SolveInfo         *info      = &rh->solver->outer.info;

		printf("stoptest: solve info: outcome=%s converged=%d niter=%d change=%.4E\n", outcome[info->outcome], (int) info->converged,
			   info->niter, info->lastChange);
	}
	if (status == RH_E_STOPPED) {
		printf("stoptest: recorded by %s: %s\n", rh->error.routine, rh->error.message);
		ClearError(rh);
	} else
		ExitOnError(rh, status);
	fflush(stdout);

	ExitOnError(rh, rhWriteOutputsH5(rh));
	/* --- Everything freed, as a client of the library would (Q-68) */

	atmosReaderClose(&reader);
	gp->free_geometry(rh, rh->solver->geometry);

	gp->free_grid(rh);
	rhStateDestroy(rh);
	freeTables();
	return 0;
}
/* ------- end ---------------------------- stoptest.c -------------- */
