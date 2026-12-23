/* ------- file: -------------------------- statistics.h ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Jan 24 15:57:13 2000 --

	   --------------------------                      ----------RH-- */

#ifndef RH_STATISTICS_H
#define RH_STATISTICS_H

#include <time.h>
#include "rh.h"

/* --- Run statistics, kept in memory (Q-79): the stage timer sums
	   the time of each stage of a run, per label, for the program to
	   write (stats.toml, rh_io); the core touches no file. A stage is
	   timed at one of N_TIME_LEVELS nesting levels: STAGE_START sets
	   the start of the level, STAGE_POLL adds the time since that
	   start to the entry {level, label}: count (polls), wall and cpu
	   (sums). Wall is CLOCK_MONOTONIC, cpu the CPU time of the
	   process (all threads), as clock() was. The entries are in
	   first-seen order and cumulative over the run (every solve, every
	   atmosphere): their number is that of the distinct labels, so the
	   record does not grow with iterations or solves. Called by the
	   main thread only: the parallel sections are timed from outside,
	   around the threads. --                          -------------- */

#define N_TIME_LEVELS      5
#define STAGE_LABEL_LENGTH 64

enum StageAction { STAGE_START,
				   STAGE_POLL };

typedef struct {
	char   label[STAGE_LABEL_LENGTH]; /* cut to fit */
	int    level;
	long   count;     /* polls */
	double wall, cpu; /* seconds since the start of the level, summed over the polls */
} StageEntry;

typedef struct {
	/* --- The wall clock at the start of the program (set by the
		   program, 0 for a client that does not) -- ---------------- */

	double startWall;

	/* --- The start of each level (stageTimer) and the entries, a
		   growing array freed by freeRun -- ------------------------- */

	double      levelWall[N_TIME_LEVELS], levelCPU[N_TIME_LEVELS];
	StageEntry *stage;
	int         Nstage, capacity;
} ProgramStats;

/* --- Associated function prototypes --               -------------- */

/* The CPU time of the process in seconds (CLOCK_PROCESS_CPUTIME_ID), 0
   if the system cannot say */
double cpuClock(void);

RH_NODISCARD rh_status stageTimer(RHState *rh, int level, enum StageAction action, const char *label);

/* --- Work counters (work.c): wavelength solves per phase of the run
	   and kind of sweep, calls and wall time of Background() and
	   Hydrostatic(). Needs rh.h for bool_t --         -------------- */

enum WorkPhase { WORK_INITIAL,
				 WORK_ITERATE,
				 WORK_FINAL,
				 WORK_NPHASE };
enum WorkKind { WORK_OPERATOR,
				WORK_PLAIN,
				WORK_PRD,
				WORK_NKIND };
enum WorkTimer { WORK_BACKGROUND,
				 WORK_HYDROSTATIC,
				 WORK_ITERATION,
				 WORK_PROFILES,   /* refreshProfiles (B-155) */
				 WORK_PRDWEIGHTS, /* the builds of the PRD weights (B-155) */
				 WORK_NTIMER };

typedef struct {
	enum WorkPhase phase;
	long           sweeps[WORK_NPHASE][WORK_NKIND],
		lambda[WORK_NPHASE][WORK_NKIND], calls[WORK_NTIMER];
	double seconds[WORK_NTIMER];
	long   Nrates, Nrates_lu;      /* rate equations solved, with LU (N-31) */
	long   prd_kept;               /* angle-dependent PRD weights kept at a profile refresh instead of dropped (F-31) */
	long   prd_angle_builds;       /* builds of the angle-dependent PRD weights (PRDAngleScatter), not the angle-averaged ones (F-33) */
	long   bg_lambda[WORK_NPHASE]; /* wavelength solves of the background
										scattering iteration (N-51) */

	/* --- A solve starts the counts again (resetWork, Q-67), but the
		   Background() calls of the atmosphere's setup belong to every
		   solve on it: the counts of the setup, kept at the first solve
		   on an atmosphere --                           -------------- */

	int    setup_generation;
	int    bg_generation; /* the atmosphere Background() counts */
	long   setup_calls;
	double setup_seconds;
} WorkCounters;

double wallClock(void);
void   workPhase(RHState *rh, enum WorkPhase phase);
void   workSweep(RHState *rh, bool_t eval_operator, bool_t redistribute, int Nsolved);
void   workAdd(RHState *rh, enum WorkTimer timer, double seconds);
void   workRates(RHState *rh, long Nsolved, long Nlu);
void   workBgScatter(RHState *rh, long Nsolved);
void   printWork(RHState *rh);
void   resetWork(RHState *rh);

#endif /* RH_STATISTICS_H */

/* ------- end ---------------------------- statistics.h ------------ */
