/* ------- file: -------------------------- Error.c -----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Dec 23 14:47:16 2008 --

	   --------------------------                      ----------RH-- */

/* --- Messages and warnings (Log, through the macros Message and
	   Warning of error.h), errors that return (Fail and its
	   companions, Q-51) and broken invariants (AssertFailed). What
	   ends the process (Error, ExitOnError) is on the program side,
	   src/program/fatal.c (Q-60): the library calls no exit() --  */

#include <sched.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- formatMessage.c --------- */

/* --- The message formatted into buf (of size bufsize), or into
	   allocated memory if it is longer: no length limit (B-14, B-41).
	   Free the result with freeMessage. A buffer per call, not a
	   global, so that threads can report at the same time (T-1).
	   --                                              -------------- */

char *formatMessage(char *buf, size_t bufsize, const char *format, va_list ap)
{
	va_list ap2;
	char   *text;
	int     length;

	va_copy(ap2, ap);
	length = vsnprintf(buf, bufsize, format, ap2);
	va_end(ap2);
	if (length < 0) return strcpy(buf, " (message could not be formatted)");
	if ((size_t) length < bufsize) return buf;

	if ((text = malloc((size_t) length + 1)) == NULL) return buf;
	vsnprintf(text, (size_t) length + 1, format, ap);
	return text;
}

void freeMessage(char *text, char *buf)
{
	if (text != buf) free(text);
}
/* ------- end ---------------------------- formatMessage.c --------- */

/* ------- begin -------------------------- logFile.c --------------- */

FILE *logFile(RHState *rh)
{
	return (rh->commandline.logfile) ? rh->commandline.logfile : stderr;
}
/* ------- end ---------------------------- logFile.c --------------- */

/* ------- begin -------------------------- Log.c ------------------- */

/* --- A message (MESSAGE) or a warning (WARNING); an error level is
	   reported as an error, without ending the run (the programs' fatal
	   errors go through Error, src/program/fatal.c). Each message is written with one call, so that
	   the messages of threads do not mix --           -------------- */

void Log(RHState *rh, enum errorlevel level, const char *routineName,
		 const char *format, ...)
{
	char    buf[MAX_MESSAGE_LENGTH], *text;
	va_list ap;

	va_start(ap, format);
	if (level == MESSAGE) {
		if (!rh->commandline.quiet) {
			if (rh->logHook.fn == NULL) {
				vfprintf(logFile(rh), format, ap);
			} else {
				text = formatMessage(buf, sizeof(buf), format, ap);
				rh->logHook.fn(rh->logHook.data, (int) level, NULL, text);
				freeMessage(text, buf);
			}
		}
	} else {
		text = formatMessage(buf, sizeof(buf), format, ap);
		if (rh->logHook.fn == NULL)
			fprintf(logFile(rh), "\n-%s in routine %s\n %s\n",
					(level == WARNING) ? "WARNING" : "ERROR", routineName, text);
		else
			rh->logHook.fn(rh->logHook.data, (int) level, routineName, text);
		freeMessage(text, buf);
	}
	va_end(ap);
}
/* ------- end ---------------------------- Log.c ------------------- */

/* ------- begin -------------------------- Fail.c ------------------ */

/* --- Fail never aborts (Q-103): when a copy of the routine name or of
	   the message cannot be made, the record points at a constant text.
	   These are never freed (freeErrorText) -- ------------------- */

static char fallbackRoutine[] = "(out of memory)";
static char fallbackMessage[] = "(the message could not be kept: out of memory)";

static char *keepText(const char *text, char *fallback)
{
	char *copy = strdup(text);

	return (copy != NULL) ? copy : fallback;
}

static void freeErrorText(char *text)
{
	if (text != fallbackRoutine && text != fallbackMessage) free(text);
}

/* --- Records an error and returns its code (error.h). The first
	   caller to move failState from 0 to 1 writes the record and then
	   sets it to 2, or to 3 for a stop (RH_E_STOPPED); any other caller,
	   also in another thread at the same moment, only returns its code.
	   Except that an error replaces a recorded stop (Q-52): it moves
	   failState from 3 to 1 and writes its own record, so a stop that
	   wins the race with a failing worker does not hide the failure; a
	   stop never replaces an error. A caller that finds a record being
	   written (1) waits for it --                    -------------- */

rh_status Fail(RHState *rh, rh_status code, const char *routineName,
			   const char *format, ...)
{
	char    buf[MAX_MESSAGE_LENGTH], *text;
	int     state;
	va_list ap;

	for (;;) {
		state = 0;
		if (atomic_compare_exchange_strong(&rh->error.failState, &state, 1)) break;
		if (state == 1) { /* another record is being written */
			sched_yield();
			continue;
		}
		if (state != 3 || code == RH_E_STOPPED) return code;

		/* --- An error replaces the recorded stop --  -------------- */

		if (atomic_compare_exchange_strong(&rh->error.failState, &state, 1)) {
			freeErrorText(rh->error.routine);
			freeErrorText(rh->error.message);
			break;
		}
	}
	va_start(ap, format);
	text = formatMessage(buf, sizeof(buf), format, ap);
	va_end(ap);

	rh->error.code    = code;
	rh->error.routine = keepText(routineName ? routineName : "", fallbackRoutine);
	rh->error.message = keepText(text, fallbackMessage);
	freeMessage(text, buf);

	atomic_store(&rh->error.failState, (code == RH_E_STOPPED) ? 3 : 2);
	return code;
}

bool_t Failed(RHState *rh)
{
	return atomic_load(&rh->error.failState) != 0;
}

void ClearError(RHState *rh)
{
	freeErrorText(rh->error.message);
	freeErrorText(rh->error.routine);
	rh->error.message = NULL;
	rh->error.routine = NULL;
	rh->error.code    = RH_OK;
	atomic_store(&rh->error.failState, 0);
}
/* ------- end ---------------------------- Fail.c ------------------ */

/* ------- begin -------------------------- AssertFailed.c ---------- */

/* --- A broken invariant (RH_ASSERT): a bug in RH. The message, the
	   condition and where it is go to the log file and to stderr, and
	   the process aborts --                           -------------- */

void AssertFailed(RHState *rh, const char *condition, const char *file, int line,
				  const char *routineName, const char *format, ...)
{
	char        buf[MAX_MESSAGE_LENGTH], *text;
	const char *src = strstr(file, "src/");
	va_list     ap;

	va_start(ap, format);
	text = formatMessage(buf, sizeof(buf), format, ap);
	va_end(ap);

	if (src) file = src;
	if (rh && rh->commandline.logfile && rh->commandline.logfile != stderr)
		fprintf(rh->commandline.logfile,
				"\a\n\n-INTERNAL_ERROR in routine %s\n %s \n"
				" A bug in RH: %s is false (%s:%d)\n Aborting.....\n",
				routineName, text, condition, file, line);
	fprintf(stderr,
			"\a\n\n-INTERNAL_ERROR in routine %s\n %s \n"
			" A bug in RH: %s is false (%s:%d)\n Aborting.....\n",
			routineName, text, condition, file, line);
	fflush(NULL);
	abort();
}
/* ------- end ---------------------------- AssertFailed.c ---------- */

/* ------- begin -------------------------- rhStrerror.c ----------- */

/* --- The two strerror_r: the GNU variant returns the text (in buf or a
	   constant), the XSI variant returns 0 or an error number and fills
	   buf. _Generic picks the handler from the type strerror_r returns,
	   so no feature-test macro decides which one the library declares.
	   -- ------------------------------------------------------------ */

static const char *strerrorGnu(char *result, char *buf, size_t len, int errnum)
{
	(void) buf;
	(void) len;
	(void) errnum;
	return result;
}

static const char *strerrorXsi(int rc, char *buf, size_t len, int errnum)
{
	if (rc != 0 || buf[0] == '\0') snprintf(buf, len, "Unknown error %d", errnum);
	return buf;
}

const char *rhStrerror(int errnum, char *buf, size_t len)
{
	buf[0] = '\0';
	return _Generic(strerror_r(errnum, buf, len), char *: strerrorGnu, default: strerrorXsi)(
		strerror_r(errnum, buf, len), buf, len, errnum);
}
/* ------- end ---------------------------- rhStrerror.c ----------- */

/* ------- begin -------------------------- ExitStatus.c ------------ */

/* --- Problems of a completed run, see error.h --     -------------- */

void SetExitFlag(RHState *rh, int flag)
{
	/* --- Only bits 1-63: higher statuses mean failure -- ---------- */

	rh->error.exitFlags |= (flag & 63);
}

int ExitStatus(RHState *rh)
{
	return rh->error.exitFlags;
}
/* ------- end ---------------------------- ExitStatus.c ------------ */
