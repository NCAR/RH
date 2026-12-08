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

/* --- options.c: RH's command line, GNU options read with getopt_long
	   (Q-61): -h/--help, -i/--input=FILE, -l/--logfile=FILE, -q/--quiet,
	   -s/--show-keywords, --show-config, --convert, -V/--version, and for the gcheck programs their
	   options (--steps, --lag, --ecnoise, --necn, --fd, --fdmax,
	   --perturb).

	   setOptions(rh, argc, argv, statuses)
	   setOptionsGCheck(rh, argc, argv, opt)   (the gcheck programs)
		   set rh->commandline from the command line and open the log
		   file (RH_E_DATA if it cannot be opened). --help and
		   --version print and exit 0; a usage error (unknown option,
		   missing argument, any other argument) prints getopt's message
		   and exits with RH_EXIT_USAGE; a bad gcheck value prints its
		   message and exits with RH_EXIT_FATAL. statuses says which
		   exit statuses --help lists: STATUS_RUN for the programs that
		   return the flags of a run (ExitStatus: rhf1d, rhsc2d,
		   rhsc3d, gcheck), STATUS_PLAIN for the others (0, 64, 70).
	   parseCommandLine(rh, argc, argv, table, opt, &logfileName)
		   reads the command line and says what it asks for, without
		   printing the help or exiting (the unit test); table says
		   which options (OPTIONS_PLAIN, _GCHECK, or _RH, the one
		   program, which takes the input file as an argument, the
		   gcheck options without checking their values, and --geometry
		   and --mode); opt NULL for the plain table.
	   exitUnlessRun(action, argv, table, statuses) and
	   openProgram(rh, logfileName) are the two halves of setOptions,
	   which rhProgramMain calls apart, with the state made in between.
	   setOptions and setOptionsGCheck also install the programs' stop
	   request, the file STOP_RH (stopfile.c, Q-52). --  ------------ */

struct GCheckOptions;

enum ProgramStatuses { STATUS_RUN,
					   STATUS_PLAIN };

/* --- Which options a program takes: the base, the base and the gcheck
	   options (the gcheck programs), or those of the one program rh (the
	   base, --geometry, --mode, the gcheck options, and the input file as
	   an argument) -- ----------------------------------------------- */

enum OptionTable { OPTIONS_PLAIN,
				   OPTIONS_GCHECK,
				   OPTIONS_RH };

enum CommandLineAction { CL_RUN,
						 CL_HELP,
						 CL_VERSION,
						 CL_USAGE,
						 CL_BAD_VALUE };

RH_NODISCARD rh_status setOptions(RHState *rh, int argc, char *argv[],
								  enum ProgramStatuses statuses);
RH_NODISCARD rh_status setOptionsGCheck(RHState *rh, int argc, char *argv[],
										struct GCheckOptions *opt);
enum CommandLineAction parseCommandLine(RHState *rh, int argc, char *argv[],
										enum OptionTable table, struct GCheckOptions *gcheck,
										const char **logfileName);
enum CommandLineAction checkGCheckOptions(const struct GCheckOptions *gcheck);
void                   exitUnlessRun(enum CommandLineAction action, char *argv[],
									 enum OptionTable table, enum ProgramStatuses statuses);
RH_NODISCARD rh_status openProgram(RHState *rh, const char *logfileName);

/* --- run.c: the one main of the programs (Q-73 b). rhProgramMain is the
	   whole of a program: the command line, the state with the geometry
	   of the run, the input, the run or the gcheck sequence, the output
	   and the frees. It exits as the programs did (ExitOnError, exit
	   after --show-keywords, --show-config and --convert) and returns
	   ExitStatus(rh) for a completed run. The programs differ by their
	   ProgramSpec only: rhf1d, rhsc2d and rhsc3d and the three gcheck
	   programs have a geometry and a mode fixed; rh takes them from
	   the command line (--geometry, --mode) or from run.geometry and
	   run.mode of a TOML input. rhRunProgram is the sequence that
	   follows the input, by mode -- -------------------------------- */

struct GeometryProgram;

typedef struct ProgramSpec {
	bool_t               fromInput; /* geometry and mode come from the command line or the input */
	enum Topology        topology;  /* the fixed geometry (not fromInput) */
	enum RunMode         mode;      /* the fixed mode (not fromInput) */
	enum OptionTable     table;
	enum ProgramStatuses statuses;
} ProgramSpec;

int rhProgramMain(int argc, char *argv[], const ProgramSpec *spec);

RH_NODISCARD rh_status rhRunProgram(RHState *rh, const struct GeometryProgram *gp,
									enum RunMode mode, const struct GCheckOptions *opt);

/* --- ray.c: ray mode (Q-73 c), the sequence of the solveray programs:
	   the model of an earlier run, one ray, the spectrum written to the
	   file of the ray. rhRunProgram calls it for the mode ray -- ---- */

RH_NODISCARD rh_status rhRunRay(RHState *rh, const struct GeometryProgram *gp);

/* --- stopfile.c: a run stops at the end of an iteration when the file
	   STOP_RH is present (the poll of SetStopPoll, src/runtime/stop.c;
	   only between iterations) --                    -------------- */

void installStopFile(RHState *rh);

#endif /* !__PROGRAM_H__ */

/* ------- end ---------------------------- program.h --------------- */
