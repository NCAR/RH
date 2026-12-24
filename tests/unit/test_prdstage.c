/* ------- file: -------------------------- test_prdstage.c ----------

	   The decisions of the staged angle-dependent PRD (prdstage.c,
	   F-33): whether a solve starts angle-averaged (prdStageWanted),
	   when the averaged stage ends (prdSwitchDecision: below X
	   ITER_LIMIT, or forced after PRD_STAGE_MAX_ITERS iterations or when
	   fewer than PRD_STAGE_ROOM remain), and whether an iteration may
	   declare the run converged (prdMayStop).
	   --                                              -------------- */

#include <math.h>

#include "rh.h"
#include "state.h"
#include "check.h"

int main(void)
{
	const double lim = 1e-4;

	/* --- Which solves are staged: full, X > 0, no xrd, no OLD_J -- --- */

	CHECK(prdStageWanted(TRUE, 10.0, FALSE, FALSE), "full, X = 10: staged");
	CHECK(!prdStageWanted(TRUE, 0.0, FALSE, FALSE), "X = 0: angle-dependent from the start");
	CHECK(!prdStageWanted(FALSE, 10.0, FALSE, FALSE), "not full: nothing to stage");
	CHECK(!prdStageWanted(TRUE, 10.0, TRUE, FALSE), "prd.xrd: not staged");
	CHECK(!prdStageWanted(TRUE, 10.0, FALSE, TRUE), "a start from OLD_J: not staged");

	/* --- r below X ITER_LIMIT switches; the limit itself does not -- --- */

	CHECK(prdSwitchDecision(5e-4, TRUE, 10.0, lim, 3, 90) == PRD_SWITCH_RESIDUAL, "r = 5 ITER_LIMIT < 10 ITER_LIMIT: switch");
	CHECK(prdSwitchDecision(1e-3, TRUE, 10.0, lim, 3, 90) == PRD_SWITCH_NONE, "r = X ITER_LIMIT: stays");
	CHECK(prdSwitchDecision(2e-3, TRUE, 10.0, lim, 3, 90) == PRD_SWITCH_NONE, "r above X ITER_LIMIT: stays");
	CHECK(prdSwitchDecision(5e-3, TRUE, 100.0, lim, 3, 90) == PRD_SWITCH_RESIDUAL, "X = 100: the threshold scales");
	CHECK(prdSwitchDecision(5e-5, TRUE, 0.1, lim, 1, 90) == PRD_SWITCH_NONE, "X = 0.1: r = 0.5 ITER_LIMIT is above 0.1 ITER_LIMIT");
	CHECK(prdSwitchDecision(5e-6, TRUE, 0.1, lim, 1, 90) == PRD_SWITCH_RESIDUAL, "X = 0.1: r = 0.05 ITER_LIMIT switches");

	/* --- No change measure: no residual switch -- ------------------ */

	CHECK(prdSwitchDecision(0.0, FALSE, 10.0, lim, 3, 90) == PRD_SWITCH_NONE, "r not valid: stays");
	CHECK(prdSwitchDecision(NAN, TRUE, 10.0, lim, 3, 90) == PRD_SWITCH_NONE, "r = NaN: stays");

	/* --- Forced: 30 iterations of the stage, or fewer than 10 left -- --- */

	CHECK(prdSwitchDecision(1.0, TRUE, 10.0, lim, PRD_STAGE_MAX_ITERS - 1, 90) == PRD_SWITCH_NONE, "29 iterations: stays");
	CHECK(prdSwitchDecision(1.0, TRUE, 10.0, lim, PRD_STAGE_MAX_ITERS, 90) == PRD_SWITCH_FORCED_ITERS, "30 iterations: forced");
	CHECK(prdSwitchDecision(1.0, TRUE, 10.0, lim, 5, PRD_STAGE_ROOM) == PRD_SWITCH_NONE, "10 iterations left: stays");
	CHECK(prdSwitchDecision(1.0, TRUE, 10.0, lim, 5, PRD_STAGE_ROOM - 1) == PRD_SWITCH_FORCED_ROOM, "9 iterations left: forced");
	CHECK(prdSwitchDecision(1.0, TRUE, 10.0, lim, 5, 0) == PRD_SWITCH_FORCED_ROOM, "none left: forced");
	CHECK(prdSwitchDecision(1.0, TRUE, 10.0, lim, PRD_STAGE_MAX_ITERS, 3) == PRD_SWITCH_FORCED_ITERS, "both: the iterations are named first");
	CHECK(prdSwitchDecision(1e-5, TRUE, 10.0, lim, PRD_STAGE_MAX_ITERS, 3) == PRD_SWITCH_RESIDUAL, "r below the threshold is the reason when it holds");
	CHECK(prdSwitchDecision(1.0, FALSE, 10.0, lim, PRD_STAGE_MAX_ITERS, 90) == PRD_SWITCH_FORCED_ITERS, "no r: forced after 30 iterations all the same");

	/* --- May the iteration declare convergence -- ------------------ */

	CHECK(!prdMayStop(PRD_STAGE_AVERAGED, 0, 5), "not while angle-averaged");
	CHECK(!prdMayStop(PRD_STAGE_AVERAGED, 1, 50), "not while angle-averaged, whatever the count");
	CHECK(prdMayStop(PRD_STAGE_FULL, 0, 1), "not an angle-dependent PRD run: always");
	CHECK(prdMayStop(PRD_STAGE_FULL, 1, 1), "angle-dependent from the start: always");
	CHECK(!prdMayStop(PRD_STAGE_FULL, 12, 1), "after a switch: not at the first iteration");
	CHECK(!prdMayStop(PRD_STAGE_FULL, 12, PRD_STAGE_MIN_FULL - 1), "after a switch: not at the second");
	CHECK(prdMayStop(PRD_STAGE_FULL, 12, PRD_STAGE_MIN_FULL), "after a switch: at the third (the measured ones counted with this)");
	CHECK(prdMayStop(PRD_STAGE_FULL, 2, 40), "after a switch: later");

	return check_summary("test_prdstage");
}
