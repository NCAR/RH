/* ------- file: -------------------------- test_solveinfo.c --------

	   solveInfoSet and solveInfoEnd (solver.h, Q-87 a): how the info of
	   a solve is written by the outer solvers at their cleanup. The
	   outcomes that need a failing solve (FAILED, and STOPPED by
	   RH_E_STOPPED inside an iteration) are tested here, on the calls
	   the four solvers make, because no cheap trigger makes a solver
	   fail; the e2e tests two_solves (CONVERGED, LIMIT, N_MAX_ITER = 0)
	   and stop_path (STOPPED at a boundary and now) run the real ones.

	   -- success: the info the solver set stays;
	   -- a failure before the solver wrote anything: FAILED with the
		  iteration count and change the solver passes (the last
		  iteration that measured a change, and that change);
	   -- a failure after the outcome was set (the final background of
		  the state): FAILED, count and change kept;
	   -- RH_E_STOPPED: STOPPED;
	   -- --------------------------------------------------------- */

#include "rh.h"
#include "error.h"
#include "state.h"
#include "solver.h"
#include "check.h"

int main(void)
{
	SolveInfo *info = &rh->solver->outer.info;

	*info = (SolveInfo) {0};
	CHECK(info->outcome == SOLVE_NOT_RUN && !info->converged, "a zeroed info is NOT_RUN");

	solveInfoSet(rh, SOLVE_CONVERGED, 7, 3.5e-5);
	solveInfoEnd(rh, RH_OK, 99, 99.0);
	CHECK(info->outcome == SOLVE_CONVERGED && info->converged && info->niter == 7 && info->lastChange == 3.5e-5,
		  "RH_OK keeps the info of the solver");

	*info = (SolveInfo) {0};
	solveInfoEnd(rh, RH_E_DATA, 4, 2.5e-3);
	CHECK(info->outcome == SOLVE_FAILED && !info->converged && info->niter == 4 && info->lastChange == 2.5e-3,
		  "a failure in iteration 5 (4 measured): FAILED, 4, its change");

	*info = (SolveInfo) {0};
	solveInfoEnd(rh, RH_E_DATA, 0, 0.0);
	CHECK(info->outcome == SOLVE_FAILED && info->niter == 0 && info->lastChange == 0.0, "a failure before the first measurement: FAILED, 0, 0");

	solveInfoSet(rh, SOLVE_CONVERGED, 7, 3.5e-5);
	solveInfoEnd(rh, RH_E_DATA, 1, 1.0);
	CHECK(info->outcome == SOLVE_FAILED && !info->converged && info->niter == 7 && info->lastChange == 3.5e-5,
		  "a failure after the solver set the outcome: FAILED, its count and change");

	*info = (SolveInfo) {0};
	solveInfoEnd(rh, RH_E_STOPPED, 2, 1.0e-2);
	CHECK(info->outcome == SOLVE_STOPPED && !info->converged && info->niter == 2 && info->lastChange == 1.0e-2,
		  "RH_E_STOPPED inside an iteration: STOPPED, count and change given");

	*info = (SolveInfo) {0};
	return check_summary("test_solveinfo");
}
/* ------- end ---------------------------- test_solveinfo.c -------- */
