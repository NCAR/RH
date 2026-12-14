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
	   -- an unknown init mode: RH_E_INPUT, and it leaves initDone clear;
	   -- rhSetAtmos without a descriptor: RH_E_INPUT; rhSetAtmosFinish
		  with keepForWarm: RH_E_INPUT;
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
#include "geometryprogram.h"
#include "check.h"

static const char *message(void)
{
	return rh->error.message ? rh->error.message : "";
}

static void reset(void)
{
	ClearError(rh);
	rh->solver->atmosReady = rh->solver->atmosFailed = FALSE;
	rh->solver->initDone = rh->solver->solveDone = FALSE;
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

		CHECK(rhSetAtmosFinish(rh, &p, NULL, NULL) == RH_E_INPUT && strstr(message(), "keepForWarm"),
			  "rhSetAtmosFinish with keepForWarm is RH_E_INPUT: %s", message());
	}

	/* --- A set needs a geometry and a built model; a warm start the J of the solve before -- */

	{
		static RHAtmosInput    dummy;
		const GeometryProgram *saved = rh->solver->gprog;

		CHECK(rhSetAtmos(rh, &dummy, NULL) == RH_E_STATE && strstr(message(), "not built"), "rhSetAtmos on an unbuilt model: %s", message());
		CHECK(rhSetAtmosFinish(rh, NULL, NULL, NULL) == RH_E_STATE && strstr(message(), "not built"),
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

	/* --- An unknown mode of rhInit clears initDone -- ------------- */

	rh->solver->initDone = TRUE;
	CHECK(rhInit(rh, (enum RHInitMode) 7) == RH_E_INPUT && !rh->solver->initDone && !rh->solver->solveDone,
		  "an unknown mode: RH_E_INPUT, and the state is not initialized");

	/* --- A second rhSolve -- -------------------------------------- */

	reset();
	rh->solver->atmosReady = TRUE;
	rh->solver->initDone   = TRUE;
	rh->solver->solveDone  = TRUE;
	CHECK(rhSolve(rh, &solve) == RH_E_STATE && strstr(message(), "second"), "a second rhSolve: %s", message());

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
