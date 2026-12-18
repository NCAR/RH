/* ------- file: -------------------------- stop.c ------------------

	   Stopping a solve (Q-52, docs/LIBRARY.md C11).

	   --------------------------                      ----------RH-- */

/* --- The client of the library may install a poll function, which
	   the library calls at three kinds of point (rh_stop_point, rh.h):

		 RH_STOP_BOUNDARY   between iterations of the outer solver,
							where the STOP_RH file used to be read;
		 RH_STOP_BETWEEN_G  before each evaluation of the map G of the
							solvers FIXED_POINT, ANDERSON and
							NEWTON_KRYLOV;
		 RH_STOP_IN_SWEEP   between the wavelengths of the formal
							solution of a sweep.

	   The poll answers RH_RUN, RH_STOP_AT_BOUNDARY or RH_STOP_NOW. At a
	   boundary any stop request ends the iterations as the STOP_RH file
	   did: the solver finishes, its state is the output of a run that
	   did not converge, and the exit flag RH_EXIT_NOT_CONVERGED is set.
	   Between G evaluations and in a sweep only RH_STOP_NOW stops: the
	   evaluation or sweep in flight is dropped, the solver puts its last
	   completed iterate back into the state arrays and returns
	   RH_E_STOPPED, recorded with Fail like any status that is not
	   RH_OK (so the client reads the message, and clears it with
	   ClearError before the next solve).

	   The in-sweep and between-G points are polled only while a solver
	   that can go back to its last completed iterate runs (rh->stop.armed:
	   the G solvers for their iteration loop, including the error
	   estimates in it but not errorTestFinal and the evaluations after
	   the loop; the default solver for the formal solution of each
	   iteration, except with HYDROSTATIC = TRUE, where a stop between
	   iterations skips the last hydrostatic step on purpose (N-16) and
	   a stop now waits for the next boundary). In a sweep with several
	   threads only the thread of the first slice polls; the others stop
	   at their next wavelength once the stop is recorded, as after a
	   failure. So one solver never calls the poll from two threads at
	   once, but it may call it from a thread other than the client's,
	   and solvers that share an env (Q-88) call it concurrently.

	   The env also has an atomic request (rh_env_request_stop, set from
	   any thread or a signal handler until the client clears it). It is
	   read before the poll at every point: at a boundary any request
	   stops and the poll is not asked; in a sweep or between G
	   evaluations the poll is asked unless the request is RH_STOP_NOW,
	   and the stronger answer wins.

	   What a stop now leaves besides the iterate (none of it is part of
	   the iterate): the radiative rates Rij/Rji partly accumulated (one
	   thread) or zero in the shared arrays (several, not merged); Jgas
	   partly accumulated, endJgas not run; the background-scattering
	   flags, kappa and the choice of the linear solver updated only for
	   the wavelengths solved, and its statistics not reset (they would
	   show in the next sweep's message); the work and CPU counters of
	   the dropped sweep. With SOLVE_NE = ITERATION the background (LTE
	   populations, opacities, collision and fixed rates, chemical
	   equilibrium) is that of the dropped evaluation: the G solvers'
	   final BackgroundOfState does not run, and cannot in the cleanup
	   (the parallel loops do no work while an error or stop is
	   recorded), so the client recomputes it, after ClearError, before
	   it uses the state.

	   A stopped solve cannot be resumed on the same instance yet: the
	   solvers free Gamma at the end and Iterate does not allocate it
	   again (phase 4, split lifetimes); so ClearError is needed before
	   the next call, but does not make a second Iterate work.

	   A stop recorded with Fail does not hide an error: a worker's
	   failure that comes at the same moment replaces it (error.c), and
	   the solver then takes the error path, without the step back.

	   The cost: each polled wavelength calls StopPoll and, while armed,
	   the poll function (two calls); the programs' poll returns at once
	   there.

	   No poll installed: no stop. The programs install a poll that
	   asks for a stop on a signal (SIGINT, SIGTERM, SIGUSR1) or the
	   stop file, at boundaries only (src/program/stop.c, Q-79); it
	   names the cause in rh->stop.reason, which the messages of a
	   stopped solver say.
	   --                                              -------------- */

#include <stdio.h>

#include "rh.h"
#include "error.h"
#include "state.h"

/* ------- begin -------------------------- SetStopPoll.c ----------- */

void SetStopPoll(RHState *rh, rh_stop_poll poll, void *data)
{
	rh->stop.poll = poll;
	rh->stop.data = data;
}
/* ------- end ---------------------------- SetStopPoll.c ----------- */

/* ------- begin -------------------------- SetStopRequest.c ------- */

void SetStopRequest(RHState *rh, const atomic_int *request)
{
	rh->stop.request = request;
}
/* ------- end ---------------------------- SetStopRequest.c ------- */

/* ------- begin -------------------------- StopRequested.c --------- */

static rh_stop_request stopRequested(const RHState *rh)
{
	/* --- The env's atomic request (Q-88): set by any thread, or a
		   signal handler, until the client clears it -- ----------- */

	if (rh->stop.request == NULL) return RH_RUN;
	return (rh_stop_request) atomic_load_explicit(rh->stop.request, memory_order_relaxed);
}
/* ------- end ---------------------------- StopRequested.c --------- */

/* ------- begin -------------------------- StopAtBoundary.c -------- */

bool_t StopAtBoundary(RHState *rh)
{
	/* --- Between iterations: any stop request ends them. The env's
		   request first: the poll is called only if it is RH_RUN -- */

	if (stopRequested(rh) != RH_RUN) return TRUE;
	if (rh->stop.poll == NULL) return FALSE;
	return rh->stop.poll(rh->stop.data, RH_STOP_BOUNDARY) != RH_RUN;
}
/* ------- end ---------------------------- StopAtBoundary.c -------- */

/* ------- begin -------------------------- StopReasonText.c ------- */

const char *StopReasonText(RHState *rh)
{
	/* --- " (reason)" for the message "Stopped on request%s", or "" -- */

	if (rh->stop.reason != NULL)
		/* --- A name too long for the buffer is cut, not the closing
			   parenthesis: " (" + name + ")" + NUL -- -------------- */

		snprintf(rh->stop.reasonText, sizeof(rh->stop.reasonText), " (%.*s)",
				 (int) sizeof(rh->stop.reasonText) - 4, rh->stop.reason);
	else
		rh->stop.reasonText[0] = '\0';
	return rh->stop.reasonText;
}
/* ------- end ---------------------------- StopReasonText.c ------- */

/* ------- begin -------------------------- StopPoll.c -------------- */

rh_status StopPoll(RHState *rh, rh_stop_point where, const char *routineName)
{
	/* --- Between G evaluations or in a sweep: RH_E_STOPPED when the
		   poll asks to stop now and the running solver can go back to
		   its last completed iterate --                -------------- */

	rh_stop_request req;

	if (!rh->stop.armed) return RH_OK;
	req = stopRequested(rh);
	if (req != RH_STOP_NOW) {
		/* --- The poll is asked unless the request is already the
			   strongest; the stronger answer wins -- ------------- */

		if (rh->stop.poll == NULL) return RH_OK;
		if (rh->stop.poll(rh->stop.data, where) == RH_STOP_NOW) req = RH_STOP_NOW;
	}
	if (req != RH_STOP_NOW) return RH_OK;

	return Fail(rh, RH_E_STOPPED, routineName, "Stopped on request %s",
				(where == RH_STOP_IN_SWEEP) ? "in the formal solution"
											: "between evaluations of G");
}
/* ------- end ---------------------------- StopPoll.c -------------- */
