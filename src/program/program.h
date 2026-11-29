/* ------- file: -------------------------- program.h ---------------

	   The program side of RH (Q-60): what ends the process and what
	   reads the command line. Compiled into each program and tool by
	   rh_program (CMakeLists.txt), never into librh.a, which returns its
	   errors (error.h) and calls no exit() (the ctest test librh_no_exit
	   checks it). In phase 5 the one rh program keeps its main here.

	   --------------------------                      ----------RH-- */

#ifndef __PROGRAM_H__
#define __PROGRAM_H__

#include "rh.h"
#include "error.h"
#include "inputs.h"

/* --- fatal.c --                                      -------------- */

/* --- Error(rh, level, routine, format, ...)
		   a fatal error of a program or tool, level ERROR_LEVEL_1 or _2
		   alike (Q-16): prints the message as a TERMINATING_ERROR to
		   the log file and to stderr, and exits with RH_EXIT_FATAL.
	   ExitOnError(rh, status)
		   how a program ends the run on a failed library call: when
		   status is not RH_OK, prints the error the library recorded
		   (Fail) as Error() does and exits with RH_EXIT_FATAL.
		   --                                          -------------- */

_Noreturn void Error(RHState *rh, enum errorlevel level,
					 const char *routineName, const char *format, ...)
	__attribute__((format(printf, 4, 5)));
void ExitOnError(RHState *rh, rh_status status);

/* --- options.c and parse.c: RH's command line (-input, -logfile,
	   -quiet, -showkeywords, -help) --                -------------- */

#define CHECK_OPTION(option, name, length) \
	(strncmp(option, name, MAX((size_t) (length), strlen(option))) == 0)

typedef struct {
	char   name[MAX_KEYWORD_LENGTH];
	int    minlength;
	bool_t value_required;
	char   value[MAX_VALUE_LENGTH];
	void  *pointer;
	rh_status (*setValue)(RHState *rh, char *value, void *pointer);
	char message[MAX_VALUE_LENGTH];
} Option;

RH_NODISCARD rh_status setOptions(RHState *rh, int argc, char *argv[]);
RH_NODISCARD rh_status parse(RHState *rh, int argc, char *argv[], int Noption,
							 Option *theOptions);

/* --- gcheckparse.c: the options of the gcheck programs (gchecks.c,
	   solver.h) --                                     -------------- */

struct GCheckOptions;
void gcheckParse(int *argc, char *argv[], struct GCheckOptions *opt);

#endif /* !__PROGRAM_H__ */

/* ------- end ---------------------------- program.h --------------- */
