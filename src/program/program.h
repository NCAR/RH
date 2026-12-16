/* ------- file: -------------------------- program.h ---------------

	   The program side of RH (Q-60): what ends the process and what
	   reads the command line. Compiled into each program and tool by
	   rh_program (CMakeLists.txt), never into librh.a, which returns its
	   errors (error.h) and calls no exit() (the ctest test librh_no_exit
	   checks it). In phase 5 the one rh program keeps its main here.

	   --------------------------                      ----------RH-- */

#ifndef __PROGRAM_H__
#define __PROGRAM_H__

#include <signal.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "atmosio.h"

/* --- fatal.c --                                      -------------- */

/* --- Error(rh, level, routine, format, ...)
		   a fatal error of a program or tool (level ERROR_LEVEL_2;
		   ERROR_LEVEL_1 is gone, Q-16): prints the message as a TERMINATING_ERROR to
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
	   -s/--show-keywords, --show-config, --convert, -V/--version, and for gcheck mode its
	   options (--steps, --lag, --ecnoise, --necn, --fd, --fdmax,
	   --perturb).

	   setOptions(rh, argc, argv, statuses)
		   (the test drivers; rh uses the two halves below) set
		   rh->commandline from the command line and open the log
		   file (RH_E_DATA if it cannot be opened). --help and
		   --version print and exit 0; a usage error (unknown option,
		   missing argument, any other argument) prints getopt's message
		   and exits with RH_EXIT_USAGE; a bad gcheck value prints its
		   message and exits with RH_EXIT_FATAL. statuses says which
		   exit statuses --help lists: STATUS_RUN for the programs that
		   return the flags of a run (ExitStatus: rh, twosolves),
		   STATUS_PLAIN for the others (0, 64, 70).
	   parseCommandLine(rh, argc, argv, table, opt, &logfileName)
		   reads the command line and says what it asks for, without
		   printing the help or exiting (the unit test); table says
		   which options (OPTIONS_PLAIN, _GCHECK, or _RH, the
		   program rh, which takes the input file as an argument, the
		   gcheck options without checking their values, and --geometry
		   and --mode); opt NULL for the plain table.
	   exitUnlessRun(action, argv, table, statuses) and
	   openProgram(rh, logfileName) are the two halves of setOptions,
	   which rhProgramMain calls apart, with the state made in between.
	   setOptions also installs the programs' stop
	   request: a signal or the stop file (stop.c, Q-52, Q-79 b). --  ---- */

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
	   ExitStatus(rh) for a completed run (0 in ray mode). The geometry
	   and the mode come from the command line (--geometry, --mode) or
	   from run.geometry and run.mode of a TOML input. rhRunProgram is
	   the sequence that follows the input, by mode -- -------------- */

struct GeometryProgram;

int rhProgramMain(int argc, char *argv[]);

/* rhProgramMain with a step after a completed run of mode run (after its
   outputs, before the state is freed): after(rh, gp, arg) is called with the
   state of the run; a status other than RH_OK ends the program as an error
   of the run does (the error is in rh). For the test driver of the ray
   state (raystatetest.c); NULL: rhProgramMain */

int rhProgramMainWith(int argc, char                                                                     *argv[],
					  rh_status (*after)(RHState *rh, const struct GeometryProgram *gp, void *arg), void *arg);

/* The end of a run or a ray (Q-79): the Time line and, if the run asks
   for it (rh->options->outputStats), stats.toml in the output directory.
   Not called after an error. */
void rhFinishStats(RHState *rh);

/* --- The read-only check (Q-85 a3, readonlyreport.c): with the
	   environment variable RH_READONLY_CHECK set, prints the checksums
	   of the options and of the model (state.h) to stderr -- ------- */

void rhReadOnlyReport(RHState *rh, const char *when);

RH_NODISCARD rh_status rhRunProgram(RHState *rh, const struct GeometryProgram *gp,
									enum RunMode mode, const struct GCheckOptions *opt);

/* --- ray.c: ray mode (Q-73 c), the sequence of the solveray programs:
	   the model of an earlier run, one ray, the spectrum written to the
	   file of the ray. rhRunProgram calls runRayBody for the mode ray
	   with its reader context (Q-74 c: the atmosphere file of 2-D and
	   3-D, which a run closes at its end; ray mode in 3-D never reads
	   the boundary, so the file stays open until then); rhRunRay is
	   the same with a context of its own -- ----------------------- */

/* --- Where ray mode takes what it restarts from (Q-80 a): the files of an
	   earlier run (RESTART_FILES: ray mode, as it always was) or the state
	   of a main run in this process (RESTART_STATE: the ray state of
	   raystate.c). Each fills the same four slots before the core uses
	   them: the populations of the ACTIVE species (the entries of the
	   species lists, before the models are built), J, J20 and Jgas
	   (radiation.*_restart, before initSolution), the radiative rates
	   (radrate_restart of the atom's solver record, between initSolution and initScatter); the
	   Imu is not filled from a state (angle-dependent PRD, N-78). The
	   static background is recomputed in both, into the memory store.
	   A state source also gives the ray its n_e and n_Htot (and the depth
	   scale of a hydrostatic run), which a ray run from files makes anew.
	   src NULL: RESTART_FILES -- --------------------------------------- */

enum RestartKind { RESTART_FILES,
				   RESTART_STATE };

typedef struct RestartSource {
	enum RestartKind kind;
	const RHState   *from; /* RESTART_STATE: the main run's state, read, never changed (J and J20 are lent) */
} RestartSource;

RH_NODISCARD rh_status runRayBody(RHState *rh, const struct GeometryProgram *gp, AtmosReader *ctx,
								  const RestartSource *src);
RH_NODISCARD rh_status rhRunRay(RHState *rh, const struct GeometryProgram *gp);

/* --- raystate.c (Q-80 a): the ray run as a state of its own, built from
	   the state of a main run in this process, which it leaves as it was.
	   rhRayStateFrom makes the state *ray (a fresh one, from rhStateCreate;
	   free it with rhRayStateFree and then rhStateDestroy) for the
	   direction dir: the options of main
	   (the lists copied: the two states share no pointer but the log
	   file), mode ray, and what a ray run from the state needs (the
	   populations and the J of main, n_e: solve_ne NONE; the stores in
	   memory; no restart files, no output of J, background or analysis, no
	   stats.toml). It reads nothing. rhRunRayFrom does what ray mode does
	   with RESTART_STATE: rhReadData, rhAttachStores, runRayBody; it writes
	   the file of the ray in the output directory of ray. rhRayStateFree
	   frees the state whatever it holds; also after a failed
	   rhRayStateFrom or rhRunRayFrom, once the error in ray has been read
	   (it clears it). main is a state of the same geometry, as run mode left
	   it: after the writers, before it is freed. Two states of
	   this kind and main can be alive at once -- ------------------------- */

RH_NODISCARD rh_status rhRayStateFrom(RHState *ray, const RHState *main, const struct GeometryProgram *gp,
									  const RayOptions *dir);
RH_NODISCARD rh_status rhRunRayFrom(RHState *ray, const RHState *main, const struct GeometryProgram *gp);
void                   rhRayStateFree(RHState *ray, const struct GeometryProgram *gp);

/* Ray mode with [[output.rays]] (Q-80 b): the state of a direction from the
   state main as parsed (the configuration of the ray run, one direction per
   ray state), whose files it reads (RESTART_FILES). Free it with rhRayStateFree */

RH_NODISCARD rh_status rhRayStateFromFiles(RHState *ray, const RHState *main, const struct GeometryProgram *gp,
										   const RayOptions *dir);
RH_NODISCARD rh_status rhRunRayFiles(RHState *ray, const struct GeometryProgram *gp);

/* The fills of a RESTART_STATE ray (runRayBody calls them where the
   files are read otherwise) */

RH_NODISCARD rh_status rhRestartAtmosphere(RHState *ray, const RHState *from, const struct GeometryProgram *gp);
RH_NODISCARD rh_status rhRestartPops(RHState *ray, const RHState *from);
RH_NODISCARD rh_status rhRestartJ(RHState *ray, const RHState *from);
RH_NODISCARD rh_status rhRestartRates(RHState *ray, const RHState *from);

/* --- outputrays.c (Q-80 b): [[output.rays]] of a run. rhCheckRayNames (after
	   the models are read, before the run's work) checks the file names of
	   the rays against each other and the outputs of the run. rhRunOutputRays
	   (after the run's outputs) runs the rays of the state rh, one ray state
	   at a time: on a stop request it skips the rest with a warning (RH_OK), on
	   a failing ray it records that ray's error in rh and returns it -- ------ */

RH_NODISCARD rh_status rhCheckRayNames(RHState *rh, const struct GeometryProgram *gp);
/* The names of the HDF5 files against the other files of the run (the XDR outputs, J, Jgas, the
   statistics, the files of the species, the scratch files), before the run's work */
RH_NODISCARD rh_status rhCheckH5Names(RHState *rh);
RH_NODISCARD rh_status rhRunOutputRays(RHState *rh, const struct GeometryProgram *gp);
RH_NODISCARD rh_status rhRunRayList(RHState *rh, const struct GeometryProgram *gp); /* ray mode: from files */

/* The free path of rhProgramMain (geometry, grid, the run), for a state
   made like its own: not the per-process tables (freeTables), which the
   last state of the process frees */

void rhFreeProgramState(RHState *rh, const struct GeometryProgram *gp);

/* --- stop.c, signals.c (Q-52, Q-79 b): a run stops at the end of an
	   iteration when a signal has been received (SIGINT, SIGTERM or
	   SIGUSR1) or the stop file named by rh->options->stopFile (run.stop_file,
	   STOP_RH for a keyword file; empty: none) is present. The poll of
	   SetStopPoll (src/runtime/stop.c; only between iterations) names the
	   cause in rh->stop.reason. installStop installs the poll; installSignals
	   the handlers (rh, in run mode), which record the signal in rhStopSignal
	   and put back the default action, so that a second one kills the run.
	   A signal that arrives after the last iteration boundary (the final
	   solution, the output) is not acted on: the run ends with its own
	   status -- -------------------------------------------------- */

extern volatile sig_atomic_t rhStopSignal;

void installStop(RHState *rh);
void installSignals(void);

/* Whether a stop has been asked for: a signal was received or the stop file is there (what the poll of installStop
   looks at, for a loop that has no iteration of its own to ask at: the columns of rhRunColumns) */
bool_t rhStopPending(RHState *rh);

/* --- checkpoint.c (Q-113): the checkpoints of a run, [checkpoint] every_iterations, and rh --restart. The state of the
	   program's one run is rhCheckpointRun (defined in stop.c with the poll that asks for the periodic checkpoint, so
	   that every program that links the poll has it): active, the run keeps segments ([checkpoint] or --restart);
	   last, the iterations completed at the last checkpoint written or restored from. rhCheckpointBegin before the
	   solve; rhCheckpointRestore in place of rhInit for --restart (compares, restores, carries the segments), else
	   rhCheckpointFresh after rhInit; rhSolveProgram is rhSolve with the checkpoints -- ------------------------ */

typedef struct {
	bool_t active;
	int    last;
	int    Nwrite;
	double seconds;
	bool_t stopped; /* a stop request ended the run with a checkpoint (Q-114): no final solution, no outputs, exit 75 */
	bool_t writing; /* the checkpoint of a stop is being written: the poll does not ask to stop again */
} CheckpointRun;

/* A stop request (signal or stop file) in a run with a [checkpoint] table stops the solve now (the library goes back to
   the last boundary) and the program writes the checkpoint; rhStopCheckpointMode is set by rh before the handlers are
   installed, and makes them say so (signals.c) */
extern volatile sig_atomic_t rhStopCheckpointMode;
int                          rhCompletedIterations(const RHState *rh);

extern CheckpointRun rhCheckpointRun;

struct RHSolveParams;
void                   rhCheckpointBegin(RHState *rh);
void                   rhCheckpointFresh(RHState *rh);
RH_NODISCARD rh_status rhCheckpointRestore(RHState *rh);
RH_NODISCARD rh_status rhSolveProgram(RHState *rh, const struct RHSolveParams *solve);

/* --- columns.c (Q-89): the geometry "columns", run mode: the columns of an RH 1.5D cube, each as a plane_1d
	   atmosphere (the model built by rh, which has read the input), the spectra in columns.h5. Returns the status
	   of the run (the failure of a column is not one) -- ------------------------------------------- */

RH_NODISCARD rh_status rhRunColumns(RHState *rh, const struct GeometryProgram *gp);

/* --- fpehandler.c: floating-point exception traps (FE_INVALID,
	   FE_DIVBYZERO, FE_OVERFLOW) and a handler for the SIGFPE they raise
	   that prints a backtrace; called by the programs, which own the
	   process's signals and floating-point environment (Q-79 b). Where the
	   C library cannot enable traps it says so -- ------------------- */

void SetFPEtraps(RHState *rh);

#endif /* !__PROGRAM_H__ */

/* ------- end ---------------------------- program.h --------------- */
