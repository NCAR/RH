/* ------- file: -------------------------- test_entry.c ------------

	   The rules of the entry points rhSetAtmos, rhInit, rhSolve and
	   rhSynthesize (setatmos.h, Q-87 a) that need no model: what they
	   refuse, with which status, and that each starts by forgetting a
	   recorded error. The flags of the state (atmosReady, initDone,
	   solveDone) are set by hand, which is what the calls do; a full
	   sequence with a model is the e2e test two_solves.

	   -- NULL parameters or request: RH_E_INPUT;
	   -- no atmosphere: RH_E_STATE from rhInit, rhSolve, rhSynthesize;
	   -- rhSolve and rhSynthesize without rhInit since the last
		  rhSetAtmos: RH_E_STATE;
	   -- a second rhSolve without rhInit: RH_E_STATE; rhSynthesize may
		  be repeated;
	   -- a refused rhInit (unknown mode, warm start with nothing kept)
		  keeps the state as it was: initDone, solveDone, the solve info;
	   -- rhSetAtmos without a descriptor: RH_E_INPUT; a refused
		  descriptor (checkInput) keeps the old atmosphere and its
		  solution; rhSetAtmosFinish without a boundary hook or with
		  keepForWarm: RH_E_INPUT, on a 1-D geometry RH_E_STATE;
	   -- every one of them starts with ClearError: the record after a
		  refusal is the refusal, not the error before it.
	   --                                              -------------- */

#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "setatmos.h"
#include "atom.h"
#include "solver.h"
#include "geometryprogram.h"
#include "check.h"

static const char *message(void)
{
	return rh->error.message ? rh->error.message : "";
}

static rh_status noHook(RHState *r, void *data)
{
	(void) r;
	(void) data;
	return RH_OK;
}

static void reset(void)
{
	ClearError(rh);
	rh->solver->atmosReady = rh->solver->atmosFailed = FALSE;
	rh->solver->initDone = rh->solver->solveDone = FALSE;
	rh->solver->solutionValid                    = FALSE;
	rh->solver->outer.info                       = (SolveInfo) {0};
}

int main(void)
{
	RHSolveParams  solve = {.NmaxIter = 1, .iterLimit = 1e-2};
	RHSynthRequest synth = {.stokes_full = FALSE};

	/* --- NULL arguments -- ---------------------------------------- */

	reset();
	CHECK(rhSolve(rh, NULL) == RH_E_INPUT && rh->error.code == RH_E_INPUT, "rhSolve(NULL) is RH_E_INPUT");
	CHECK(rhSynthesize(rh, NULL) == RH_E_INPUT, "rhSynthesize(NULL) is RH_E_INPUT");
	CHECK(rhSetAtmos(rh, NULL, NULL) == RH_E_INPUT, "rhSetAtmos without a descriptor is RH_E_INPUT");
	{
		RHSetAtmosParams p = {.keepForWarm = TRUE};

		CHECK(rhSetAtmosFinish(rh, &p, noHook, NULL) == RH_E_INPUT && strstr(message(), "keepForWarm"),
			  "rhSetAtmosFinish with keepForWarm is RH_E_INPUT: %s", message());
		CHECK(rhSetAtmosFinish(rh, &p, NULL, NULL) == RH_E_INPUT && strstr(message(), "boundary hook"),
			  "rhSetAtmosFinish with a NULL hook is RH_E_INPUT, before the other rules: %s", message());
		CHECK(rhSetAtmosFinish(rh, NULL, NULL, NULL) == RH_E_INPUT && strstr(message(), "boundary hook"),
			  "rhSetAtmosFinish with a NULL hook and no parameters: %s", message());
	}

	/* --- A set needs a geometry and a built model; a warm start the J of the solve before -- */

	{
		static RHAtmosInput    dummy;
		const GeometryProgram *saved = rh->solver->gprog;

		CHECK(rhSetAtmos(rh, &dummy, NULL) == RH_E_STATE && strstr(message(), "not built"), "rhSetAtmos on an unbuilt model: %s", message());
		CHECK(rhSetAtmosFinish(rh, NULL, noHook, NULL) == RH_E_STATE && strstr(message(), "not built"),
			  "rhSetAtmosFinish on an unbuilt model: %s", message());
		rh->solver->gprog = NULL;
		CHECK(rhSetAtmos(rh, &dummy, NULL) == RH_E_STATE && strstr(message(), "No geometry"), "rhSetAtmos without a geometry: %s", message());
		rh->solver->gprog = saved;
		ClearError(rh);
		CHECK(initSolutionWarm(rh) == RH_E_STATE && strstr(message(), "mean intensity"), "a warm start without J: %s", message());
		ClearError(rh);
	}

	/* --- No atmosphere -- ----------------------------------------- */

	reset();
	CHECK(rhInit(rh, RH_INIT_COLD) == RH_E_STATE && strstr(message(), "has not been called"), "rhInit without an atmosphere: %s", message());
	CHECK(rhSolve(rh, &solve) == RH_E_STATE, "rhSolve without an atmosphere is RH_E_STATE");
	CHECK(rhSynthesize(rh, &synth) == RH_E_STATE, "rhSynthesize without an atmosphere is RH_E_STATE");
	rh->solver->atmosFailed = TRUE;
	CHECK(rhSolve(rh, &solve) == RH_E_STATE && strstr(message(), "failed"), "after a failed set: %s", message());

	/* --- An atmosphere but no rhInit -- --------------------------- */

	reset();
	rh->solver->atmosReady = TRUE;
	CHECK(rhSolve(rh, &solve) == RH_E_STATE && strstr(message(), "rhInit"), "rhSolve without rhInit: %s", message());
	CHECK(!rh->solver->solveDone, "a refused rhSolve is not a solve");
	CHECK(rhSynthesize(rh, &synth) == RH_E_STATE && strstr(message(), "rhInit"), "rhSynthesize without rhInit: %s", message());

	/* --- A refused rhInit keeps what the state was: a solved state
		   stays solved (an unknown mode; a warm start with nothing kept) -- */

	rh->solver->initDone      = TRUE;
	rh->solver->solveDone     = TRUE;
	rh->solver->solutionValid = TRUE;
	rh->solver->outer.info    = (SolveInfo) {.outcome = SOLVE_CONVERGED, .converged = TRUE, .niter = 5, .lastChange = 1e-4};
	CHECK(rhInit(rh, (enum RHInitMode) 7) == RH_E_INPUT && rh->solver->initDone && rh->solver->solveDone && rh->solver->solutionValid &&
			  rh->solver->outer.info.niter == 5,
		  "an unknown mode: RH_E_INPUT, and the state is as it was");
	rh->solver->warm.captured = FALSE;
	CHECK(rhInit(rh, RH_INIT_WARM) == RH_E_STATE && rh->solver->initDone && rh->solver->solveDone && rh->solver->solutionValid &&
			  rh->solver->outer.info.outcome == SOLVE_CONVERGED,
		  "a warm start with nothing kept: RH_E_STATE, and the state is as it was: %s", message());

	/* --- A refused descriptor keeps the old atmosphere and its solution
		   (checkInput runs before anything is cleared); a state with a
		   1-D geometry refuses rhSetAtmosFinish -- ------------------- */

	{
		static GeometryProgram gp1d = {.topology = ONE_D_PLANE, .name = "unit-1d"};
		static RHAtmosInput    bad;
		const GeometryProgram *saved    = rh->solver->gprog;
		const enum Topology    savedTop = rh->model->topology;
		const bool_t           savedB   = rh->model->built;

		rh->solver->gprog   = &gp1d;
		rh->model->topology = ONE_D_PLANE;
		rh->model->built    = TRUE;
		CHECK(rhSetAtmosFinish(rh, NULL, noHook, NULL) == RH_E_STATE && strstr(message(), "1-D"), "rhSetAtmosFinish on a 1-D geometry: %s", message());
		CHECK(rhSetAtmos(rh, &bad, NULL) == RH_E_INPUT && strstr(message(), "depth points") && rh->solver->initDone && rh->solver->solveDone &&
				  rh->solver->solutionValid && rh->solver->outer.info.outcome == SOLVE_CONVERGED && !rh->solver->atmosFailed,
			  "a refused descriptor keeps the state: %s", message());
		rh->solver->gprog   = saved;
		rh->model->topology = savedTop;
		rh->model->built    = savedB;
	}

	/* --- A second rhSolve -- -------------------------------------- */

	reset();
	rh->solver->atmosReady = TRUE;
	rh->solver->initDone   = TRUE;
	rh->solver->solveDone  = TRUE;
	CHECK(rhSolve(rh, &solve) == RH_E_STATE && strstr(message(), "second"), "a second rhSolve: %s", message());

	/* --- rhSynthesize may be repeated after a solve: solveDone does not
		   stop it. (The model of the unit tests has no spectrum: the
		   loop has nothing to do, and the second call must be as good
		   as the first) -- --------------------------------------- */

	{
		rh_status first   = rhSynthesize(rh, &synth), second;
		bool_t    refused = (first == RH_E_STATE && (strstr(message(), "second") || strstr(message(), "rhInit")));

		ClearError(rh);
		second = rhSynthesize(rh, &synth);
		CHECK(!refused && second == first && !(second == RH_E_STATE && (strstr(message(), "second") || strstr(message(), "rhInit"))),
			  "rhSynthesize after a solve is not refused for the solve (%d, %d: %s)", (int) first, (int) second, message());
		ClearError(rh);
	}

	/* --- ClearError first: the record is that of the refusal -- --- */

	reset();
	(void) Fail(rh, RH_E_DATA, "earlier", "an error from before");
	CHECK(rhSolve(rh, NULL) == RH_E_INPUT && rh->error.code == RH_E_INPUT && strstr(message(), "before") == NULL,
		  "rhSolve forgets the earlier error (%s)", message());
	(void) Fail(rh, RH_E_DATA, "earlier", "an error from before");
	CHECK(rhSynthesize(rh, NULL) == RH_E_INPUT && strstr(message(), "before") == NULL, "rhSynthesize forgets the earlier error");
	(void) Fail(rh, RH_E_DATA, "earlier", "an error from before");
	CHECK(rhInit(rh, RH_INIT_COLD) == RH_E_STATE && strstr(message(), "before") == NULL, "rhInit forgets the earlier error");
	(void) Fail(rh, RH_E_DATA, "earlier", "an error from before");
	CHECK(rhSetAtmos(rh, NULL, NULL) == RH_E_INPUT && strstr(message(), "before") == NULL, "rhSetAtmos forgets the earlier error");
	reset();

	return check_summary("test_entry");
}
/* ------- end ---------------------------- test_entry.c ------------ */
