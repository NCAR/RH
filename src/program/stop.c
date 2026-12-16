/* ------- file: -------------------------- stop.c ------------------

	   The programs' stop request: a signal or the stop file (Q-52,
	   Q-79 b).

	   --------------------------                      ----------RH-- */

/* --- A run stops at the end of an iteration when a signal (SIGINT,
	   SIGTERM or SIGUSR1; signals.c) has been received, or when the stop
	   file (run.stop_file; STOP_RH for a keyword file, suggested by Jo
	   Bruls, KIS) is present in its directory. The library asks at its
	   stop points (src/runtime/stop.c); the signal and the file are
	   looked at only between iterations, so the cost and the behaviour
	   of a run are those of the old StopRequested. The poll names the
	   cause in rh->stop.reason, which the message of the solver says --  */

#include <signal.h>
#include <unistd.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "solver.h"
#include "statistics.h"
#include "program.h"

/* The signal received, 0 if none: set by the handler of signals.c, read
   by the poll. It stays set (a stopped run ends) */

volatile sig_atomic_t rhStopSignal         = 0;
volatile sig_atomic_t rhStopCheckpointMode = 0;

/* ------- begin -------------------------- signalName.c ------------ */

static const char *signalName(int sig)
{
	switch (sig) {
	case SIGINT: return "SIGINT";
	case SIGTERM: return "SIGTERM";
	case SIGUSR1: return "SIGUSR1";
	default: return "a signal";
	}
}
/* ------- end ---------------------------- signalName.c ------------ */

static bool_t checkpointDue(RHState *rh);

/* --- With a [checkpoint] table a stop request stops the solve now, at any poll point of the solver (Q-114): the library
	   goes back to the last boundary, which is what the checkpoint holds, so a preempted run (SIGTERM, then SIGKILL after
	   the grace period) need not wait for the end of an iteration. The stop file is looked for at most every 0.2 s in a
	   sweep (a signal costs a load). The poll warns once -- ---------------------------------------------------- */

static rh_stop_request stopNow(RHState *rh, int sig)
{
	static double lastFile = 0.0;
	static bool_t told     = FALSE;
	const char   *why      = NULL;

	if (!rh->options->checkpoint.present || rhCheckpointRun.writing || !rh->solver->outer.iter.active) return RH_RUN;
	if (sig != 0) {
		why = signalName(sig);
	} else if (rh->options->stopFile[0] != '\0') {
		double t = wallClock();

		if (t - lastFile < 0.2) return RH_RUN;
		lastFile = t;
		if (access(rh->options->stopFile, F_OK) == 0) why = rh->options->stopFile;
	}
	if (why == NULL) return RH_RUN;
	rh->stop.reason = why;
	if (!told && !rh->stop.quiet) {
		told = TRUE;
		Warning(rh, "StopRequested", "Stopping now (a checkpoint is written) because %s %s", why, (sig != 0) ? "was received" : "is present");
	}
	return RH_STOP_NOW;
}

/* ------- begin -------------------------- stopPoll.c -------------- */

static rh_stop_request stopPoll(void *data, rh_stop_point where)
{
	RHState *rh  = (RHState *) data;
	int      sig = rhStopSignal;

	if (where != RH_STOP_BOUNDARY) return stopNow(rh, sig);

	/* --- A signal first, then the file, which is read from the state at
		   every call (the order of installation does not matter) -- ---- */

	if (sig != 0) {
		rh->stop.reason = signalName(sig);
		if (!rh->stop.quiet)
			Warning(rh, "StopRequested", "Stopping iterations because %s was received", rh->stop.reason);
		return RH_STOP_AT_BOUNDARY;
	}
	if (rh->options->stopFile[0] != '\0' && access(rh->options->stopFile, F_OK) == 0) {
		rh->stop.reason = rh->options->stopFile;
		if (!rh->stop.quiet)
			Warning(rh, "StopRequested", "Stopping iterations because file %s is present", rh->options->stopFile);
		return RH_STOP_AT_BOUNDARY;
	}
	if (checkpointDue(rh)) return RH_STOP_AT_BOUNDARY; /* (solve, write, go on: checkpoint.c) */
	return RH_RUN;
}
/* ------- end ---------------------------- stopPoll.c -------------- */

/* ------- begin -------------------------- rhCheckpointDue.c ------ */

/* --- The periodic checkpoint of the program (Q-113, checkpoint.c): at the boundary of the iteration that every
	   [checkpoint] every_iterations completes the poll asks the solve to stop, and says it is a checkpoint -- ---- */

CheckpointRun rhCheckpointRun;

/* the iterations completed at the boundary the poll is at: Anderson and the fixed point have begun iteration niter,
   Newton-Krylov has measured base point niter */
static int completed(const RHState *rh)
{
	const SolverIter *it = &rh->solver->outer.iter;

	return (rh->options->input.solver == SOLVER_NEWTON_KRYLOV) ? it->niter : it->niter - 1;
}

int rhCompletedIterations(const RHState *rh)
{
	return completed(rh);
}

static bool_t checkpointDue(RHState *rh)
{
	const CheckpointOptions *ck = &rh->options->checkpoint;
	int                      n;

	if (!rhCheckpointRun.active || ck->everyIterations <= 0 || !rh->solver->outer.iter.active) return FALSE;
	n = completed(rh);
	if (n <= 0 || n % ck->everyIterations != 0 || n == rhCheckpointRun.last) return FALSE;
	rh->stop.checkpoint = TRUE;
	rh->stop.reason     = "checkpoint";
	return TRUE;
}
/* ------- end ---------------------------- rhCheckpointDue.c ------ */

/* ------- begin -------------------------- rhStopPending.c -------- */

bool_t rhStopPending(RHState *rh)
{
	return rhStopSignal != 0 || (rh->options->stopFile[0] != '\0' && access(rh->options->stopFile, F_OK) == 0);
}
/* ------- end ---------------------------- rhStopPending.c -------- */

/* ------- begin -------------------------- installStop.c ----------- */

void installStop(RHState *rh)
{
	SetStopPoll(rh, stopPoll, rh);
}
/* ------- end ---------------------------- installStop.c ----------- */
