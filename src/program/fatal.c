/* ------- file: -------------------------- fatal.c -----------------

	   The end of a run on an error, on the program side (Q-60): the
	   library returns its errors (error.h) and calls no exit(); the
	   programs and tools end the process here. Moved from
	   runtime/error.c.

	   --------------------------                      ----------RH-- */

#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "program.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- Error.c ----------------- */

/* --- The end of a run on an error: the message to the log file and
	   to stderr, and exit with status RH_EXIT_FATAL -- -------------- */

static _Noreturn void terminate(RHState *rh, const char *routineName,
								const char *text)
{
	FILE *fp = logFile(rh);

	fprintf(fp, "\a\n\n-TERMINATING_ERROR in routine %s\n %s \n Exiting.....\n",
			routineName, text);
	if (fp != stderr)
		fprintf(stderr,
				"\a\n\n-TERMINATING_ERROR in routine %s\n %s \n Exiting.....\n",
				routineName, text);
	exit(RH_EXIT_FATAL);
}

/* --- A fatal error of a program or tool: it always ends the run
	   (Q-16; ERROR_LEVEL_1, which once meant "try to continue", is
	   gone) --                                        -------------- */

void Error(RHState *rh, enum errorlevel level, const char *routineName,
		   const char *format, ...)
{
	char    buf[MAX_MESSAGE_LENGTH], *text;
	va_list ap;

	va_start(ap, format);
	text = formatMessage(buf, sizeof(buf), format, ap);
	va_end(ap);

	(void) level;
	terminate(rh, routineName, text);
}
/* ------- end ---------------------------- Error.c ----------------- */

/* ------- begin -------------------------- ExitOnError.c ----------- */

/* --- How a program turns the status of a library call into the end
	   of the run: a status other than RH_OK ends it with the recorded
	   error, printed as Error() prints it --          -------------- */

void ExitOnError(RHState *rh, rh_status status)
{
	if (status == RH_OK) return;

	if (atomic_load(&rh->error.failState) >= 2) /* an error or a stop */
		terminate(rh, rh->error.routine ? rh->error.routine : "(no memory for the name)",
				  rh->error.message ? rh->error.message : "(no memory for the message)");
	else {
		char text[MAX_MESSAGE_LENGTH];

		snprintf(text, sizeof(text),
				 "Status %d without a recorded error (a bug in RH)", (int) status);
		terminate(rh, "ExitOnError", text);
	}
}
/* ------- end ---------------------------- ExitOnError.c ----------- */
