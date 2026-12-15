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
#include "program.h"

/* The signal received, 0 if none: set by the handler of signals.c, read
   by the poll. It stays set (a stopped run ends) */

volatile sig_atomic_t rhStopSignal = 0;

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

/* ------- begin -------------------------- stopPoll.c -------------- */

static rh_stop_request stopPoll(void *data, rh_stop_point where)
{
	RHState *rh  = (RHState *) data;
	int      sig = rhStopSignal;

	if (where != RH_STOP_BOUNDARY) return RH_RUN;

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
	return RH_RUN;
}
/* ------- end ---------------------------- stopPoll.c -------------- */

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
