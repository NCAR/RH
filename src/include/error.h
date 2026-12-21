/* ---------------------------------------- error.h -----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Dec  8 14:57:23 1999 --

	   --------------------------                      ----------RH-- */

#ifndef RH_ERROR_H
#define RH_ERROR_H

#include <stdarg.h>
#include <stdatomic.h>
#include <stddef.h>
#include "rh.h"

/* --- Defines error numbers, messages and associated actions -- ---- */

/* ------- begin -------------------------- error.h ----------------- */

enum errorlevel { MESSAGE,
				  WARNING,
				  ERROR_LEVEL_2 };

/* --- Exit status of rh (and the test drivers):

		 0        the run completed and converged
		 1 - 63   the run completed, with problems: a bitmask (several
				  can occur together; the output files are written)
					1  populations not converged (N_MAX_ITER reached,
					   or stopped with STOP_RH)
				  (PRD, chemical-equilibrium and hydrostatic convergence
				  are not checked yet)
		 64       usage error (EX_USAGE in sysexits.h): an unknown
				  option, a missing option argument or an argument
				  the program does not take (Q-61); see --help
		 70       fatal error (EX_SOFTWARE in sysexits.h): the run
				  stopped, see the TERMINATING_ERROR message
		 75       stopped and restartable (EX_TEMPFAIL in sysexits.h): a
				  stop request (signal or stop file) in a run with
				  [checkpoint] wrote checkpoint.h5 and no output; rh
				  --restart continues it (Q-114). Not a flag: the
				  program returns it itself
		 128 + n  killed by signal n, e.g. 136 for a trapped floating-
				  point exception (SIGFPE)

	   Bits are set with SetExitFlag() during the run; main() returns
	   ExitStatus(). --                                -------------- */

#define RH_EXIT_NOT_CONVERGED 1
#define RH_EXIT_USAGE         64
#define RH_EXIT_FATAL         70
#define RH_EXIT_TEMPFAIL      75

/* --- Messages and warnings (Q-48, Q-49):

	   Message(rh, format, ...)                a message, unless the
												   command line asks for quiet
	   Warning(rh, routine, format, ...)       a warning

	   The fatal errors of the programs and tools, Error(), and
	   ExitOnError() are on the program side (src/program/program.h,
	   Q-60): the library returns its errors (below) and calls no
	   exit().

	   The format is a printf format, which the compiler checks against
	   the arguments. Message and Warning are macros over Log(), the one
	   function that writes messages and warnings (from phase 6 it hands
	   them to the caller's callback). Macros and not inline functions:
	   C cannot pass `...` on, and gcc and clang never inline a function
	   with a variable argument list. --               -------------- */

typedef struct RHState RHState;

/* --- The log hook (Q-87 a): where Log hands its text when a client set
	   one, instead of writing the log file. fn(data, level, tag,
	   fragment): level is an enum errorlevel; for a MESSAGE tag is NULL
	   and fragment the text as formatted (a piece of a line: no header,
	   and a newline only where the format has one); for a WARNING or an
	   error level tag is the routine and fragment the text without the
	   "-WARNING in routine" header. A quiet state gives no messages to
	   the hook either. The hook may be called from worker threads (as
	   Log is), and must not call back into the library. rh->logHook,
	   zero (no hook) unless set -- ------------------------------- */

typedef struct RHLogHook {
	void (*fn)(void *data, int level, const char *tag, const char *fragment);
	void *data;
} RHLogHook;

void Log(RHState *rh, enum errorlevel level, const char *routineName,
		 const char *format, ...) __attribute__((format(printf, 4, 5)));

/* --- Where the log goes: rh->commandline.logfile, or stderr while none
	   is set (before the program has read its command line, or a
	   library client that set none; B-88) --          -------------- */

FILE *logFile(RHState *rh);

/* --- The text of a format and its arguments, in buf (of size
	   bufsize) or, when it is longer, in allocated memory; free it with
	   freeMessage. For Log, Fail, AssertFailed and the programs' Error
	   --                                              -------------- */

char *formatMessage(char *buf, size_t bufsize, const char *format, va_list ap);
void  freeMessage(char *text, char *buf);

#define Message(rh, ...) Log((rh), MESSAGE, NULL, __VA_ARGS__)
#define Warning(rh, routineName, ...) \
	Log((rh), WARNING, (routineName), __VA_ARGS__)

/* --- The text of an errno value, re-entrant (Q-91): strerror() may
	   share one static buffer between threads. rhStrerror puts the text
	   in buf (of size len > 0) or returns a constant string, whichever
	   the C library's strerror_r does (glibc's GNU variant returns a
	   char *, the XSI variant of POSIX and macOS an int; both are
	   handled), and never returns NULL. RH_STRERROR(errnum) is the
	   call with an anonymous buffer of the enclosing block, for use in
	   the argument list of Fail, Warning or fprintf; capture errno
	   before any call that can change it --          -------------- */

#define RH_STRERROR_LEN 128

const char *rhStrerror(int errnum, char *buf, size_t len);

#define RH_STRERROR(errnum) rhStrerror((errnum), (char[RH_STRERROR_LEN]) {0}, RH_STRERROR_LEN)

void SetExitFlag(RHState *rh, int flag);
int  ExitStatus(RHState *rh);

/* --- Errors that return (Q-51, docs/LIBRARY.md 3.6). A function that
	   can fail returns an rh_status; one that computes a value returns
	   the status, and the value through an out-parameter. The codes are
	   those of the API (LIBRARY.md 4), rh_status in rh.h:

		 RH_E_INPUT     the configuration is invalid
		 RH_E_DATA      a data file is missing, unreadable or invalid
		 RH_E_NUMERIC   a numerical procedure failed
		 RH_E_TRIAL     the outer solver's trial point is invalid
		 RH_E_NOMEM     an allocation failed
		 RH_E_STOPPED   the caller asked the solver to stop
		 RH_E_STATE     a call in the wrong state (the API)
		 RH_E_INTERNAL  reserved for the API

	   Fail(rh, code, routine, format, ...)
		   records the error in rh->error and returns code, as in
		   return Fail(rh, RH_E_DATA, routineName, "...", ...);
		   The first error is kept, also when worker threads fail at
		   the same time; later ones only return their code. A stop
		   (RH_E_STOPPED, Q-52) never replaces an error, and an error
		   replaces a recorded stop.
	   RH_TRY(call)
		   passes a failure of call on: returns its status from the
		   function that contains it unless it is RH_OK.
	   RH_TRY_GOTO(status, label, call)
		   as RH_TRY, for a function that holds memory or files: stores
		   the status of call in status and, unless it is RH_OK, jumps
		   to label, where the function frees what it holds and returns
		   status.
	   ExitOnError(rh, status)   (src/program/program.h)
		   how a program ends the run on a failed call: when status is
		   not RH_OK, prints the recorded error as Error() does and
		   exits with RH_EXIT_FATAL.
	   RH_ASSERT(rh, condition, routine, format, ...)
		   an invariant: false only through a bug in RH. Prints the
		   message, the condition and where it is, and aborts, also in
		   Release builds. Not for anything that input or data can
		   cause.
	   Failed(rh)      whether an error is recorded (workers poll it to
					   stop early)
	   ClearError(rh)  forgets the recorded error (not while threads run).
					   A client calls it after a failure or a stop
					   before it calls the library again: a call that
					   finds an error recorded is a bug today (RH_ASSERT
					   in solveSpectrum; RH_E_STATE in the API of phase
					   6). It does not make the state usable again: a
					   failed or stopped solve cannot be resumed on the
					   same instance yet (phase 4)
	   --                                              -------------- */

rh_status Fail(RHState *rh, rh_status code, const char *routineName,
			   const char *format, ...) __attribute__((format(printf, 4, 5)));
bool_t    Failed(RHState *rh);
void      ClearError(RHState *rh);

_Noreturn void AssertFailed(RHState *rh, const char *condition, const char *file,
							int line, const char *routineName, const char *format, ...)
	__attribute__((format(printf, 6, 7)));

#define RH_TRY(call)                       \
	do {                                   \
		rh_status rh_try_status_ = (call); \
		if (rh_try_status_ != RH_OK)       \
			return rh_try_status_;         \
	} while (0)

#define RH_TRY_GOTO(status, label, call)  \
	do {                                  \
		if (((status) = (call)) != RH_OK) \
			goto label;                   \
	} while (0)

#define RH_ASSERT(rh, condition, routineName, ...)             \
	do {                                                       \
		if (!(condition))                                      \
			AssertFailed((rh), #condition, __FILE__, __LINE__, \
						 (routineName), __VA_ARGS__);          \
	} while (0)

/* --- Problems of the run so far (SetExitFlag), and the recorded
	   error (Fail): its part of RHState (rh->error, Q-46). failState is
	   0 with no error, 1 while Fail records one, 2 once an error is
	   recorded, 3 once a stop (RH_E_STOPPED) is, which an error may
	   still replace --                               -------------- */

typedef struct {
	int        exitFlags;
	atomic_int failState;
	rh_status  code;
	char      *routine; /* allocated by Fail, freed by ClearError: */
	char      *message; /* any length (argv[0] is a routine name) */
} ErrorState;

#endif /* RH_ERROR_H */

/* ------- end ---------------------------- error.h ----------------- */
