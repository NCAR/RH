/* ------- file: -------------------------- tostaterun.c ------------

	   The sequence of --to-state (Q-107; src/convert, library rh_convert,
	   Q-120): the model and the atmosphere of the keyword run as a run
	   builds them (rhProgramBuild, rh_program_build), the checks of the
	   files of the old run against what is built (rhToStateCheck, as a hook
	   after rhSetAtmos), the restart files read as a restart reads them,
	   and state.h5, the results and the ray files written (rhToStateFinish).
	   It stops where a restart would start to iterate. rh-convert calls it
	   (main.c), and rh --convert --to-state, which is the same code (run.c).

	   --------------------------                      ----------RH-- */

#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "atmosread.h"
#include "atmosinput.h"
#include "build.h"
#include "tostate.h"

/* ------- begin -------------------------- rhConvertToState.c ------ */

static rh_status checkFilesHook(RHState *rh, void *user)
{
	return rhToStateCheck(rh, (ToState *) user); /* the files of the old run against the inputs (Q-107) */
}

static rh_status toStateBody(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx, RHAtmosInput *input)
{
	ToState       toState;
	RHBuildParams params = {.mode = RUN_MODE_TOSTATE, .afterSetAtmos = checkFilesHook, .user = &toState};

	RH_TRY(rhProgramReadData(rh));
	RH_TRY(rhProgramBuild(rh, gp, ctx, input, &params));
	if (!rh->commandline.toStateResultsOnly) {
		RH_TRY(rhReadRestart(rh));        /* Jgas, J, J20, the Imu in memory: read here, not by the core (Q-77) */
		RH_TRY(rhReadRadrateRestart(rh)); /* the radiative rates of a restart, which initScatter restores */
	}
	return rhToStateFinish(rh, gp, &toState); /* state.h5, before initScatter rewrites J */
}

rh_status rhConvertToState(RHState *rh, const GeometryProgram *gp)
{
	AtmosReader  ctx;
	RHAtmosInput input;
	rh_status    status;

	atmosReaderInit(&ctx);
	memset(&input, 0, sizeof(input));
	status = toStateBody(rh, gp, &ctx, &input);
	rhFreeAtmosInput(rh, &input);
	atmosReaderClose(&ctx);
	return status;
}
/* ------- end ---------------------------- rhConvertToState.c ------ */
