/* ------- file: -------------------------- signals.c ---------------

	   The signals that stop a run (Q-79 b).

	   --------------------------                      ----------RH-- */

/* --- SIGINT, SIGTERM and SIGUSR1 ask a run to stop at the end of the
	   next iteration, as the stop file does: the handler records the
	   signal (rhStopSignal, stop.c), says so on stderr at once (one fixed
	   line per signal: the run may be hours from its next boundary) and
	   puts the default action back for every signal it handles, so a
	   second one of any of the three kills the run. Only async-signal-safe
	   calls (write, sigaction) and a sig_atomic_t store are in the
	   handler. SA_RESTART: a system call in the main thread (a read of
	   the input) is not interrupted. A signal that is ignored when the
	   program starts (a job started with nohup) stays ignored and is not
	   handled, nor reset. With a [checkpoint] table (rhStopCheckpointMode)
	   the stop is a stop now (stop.c) and the line says so (Q-114) --  ----------- */

#include <signal.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "program.h"

static const int signals[] = {SIGINT, SIGTERM, SIGUSR1};
#define N_SIGNALS ((int) (sizeof(signals) / sizeof(signals[0])))

static volatile sig_atomic_t handled[N_SIGNALS]; /* installed here */

/* ------- begin -------------------------- stopHandler.c ----------- */

static void say(const char *text)
{
	ssize_t n = write(STDERR_FILENO, text, strlen(text));

	(void) n;
}

static void stopHandler(int sig)
{
	struct sigaction dfl;
	int              n;

	rhStopSignal = sig;

	/* --- The default actions first, then the message: a reader of the
		   message knows that the next signal kills -- ---------------- */

	memset(&dfl, 0, sizeof(dfl));
	dfl.sa_handler = SIG_DFL;
	sigemptyset(&dfl.sa_mask);
	for (n = 0; n < N_SIGNALS; n++)
		if (handled[n]) sigaction(signals[n], &dfl, NULL);

	if (rhStopCheckpointMode) {
		/* --- A run with [checkpoint]: it stops now, goes back to the last boundary and writes a checkpoint; a signal that
			   comes while it writes is held (checkpoint.c) -- ------------- */

		switch (sig) {
		case SIGINT: say("rh: SIGINT received: stopping now and writing a checkpoint (a second signal before the write begins kills the run)\n"); break;
		case SIGTERM: say("rh: SIGTERM received: stopping now and writing a checkpoint (a second signal before the write begins kills the run)\n"); break;
		case SIGUSR1: say("rh: SIGUSR1 received: stopping now and writing a checkpoint (a second signal before the write begins kills the run)\n"); break;
		default: break;
		}
		return;
	}
	switch (sig) {
	case SIGINT:
		say("rh: SIGINT received: stopping at the next iteration boundary (send again to stop now)\n");
		break;
	case SIGTERM:
		say("rh: SIGTERM received: stopping at the next iteration boundary (send again to stop now)\n");
		break;
	case SIGUSR1:
		say("rh: SIGUSR1 received: stopping at the next iteration boundary (send again to stop now)\n");
		break;
	default: break;
	}
}
/* ------- end ---------------------------- stopHandler.c ----------- */

/* ------- begin -------------------------- installSignals.c ------- */

void installSignals(void)
{
	struct sigaction action, old;
	int              n;

	memset(&action, 0, sizeof(action));
	action.sa_handler = stopHandler;
	action.sa_flags   = SA_RESTART;
	sigemptyset(&action.sa_mask);
	for (n = 0; n < N_SIGNALS; n++) {
		if (sigaction(signals[n], NULL, &old) == 0 && old.sa_handler == SIG_IGN) continue;
		handled[n] = 1;
		sigaction(signals[n], &action, NULL);
	}
}
/* ------- end ---------------------------- installSignals.c ------- */
