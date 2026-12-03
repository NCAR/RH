/* ------- file: -------------------------- statistics.h ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Jan 24 15:57:13 2000 --

	   --------------------------                      ----------RH-- */

#ifndef __STATISTICS_H__
#define __STATISTICS_H__

#include <time.h>

/* --- Keep track of program statistics like CPU time and memory usage
	   (not yet implemented).
	   --                                              -------------- */

#define N_TIME_LEVELS 5

enum CPUaction { TIME_START,
				 TIME_POLL,
				 TIME_ADD };

typedef struct {
	bool_t printCPU;
	long   memory;
	FILE  *fp_CPU;
} ProgramStats;

/* --- Associated function prototypes --               -------------- */

void getCPU(RHState *rh, int level, enum CPUaction action, char *label);
void printTotalCPU(RHState *rh);

/* --- Start of each timer level of getCPU, its part of the solver
	   (rh->solver.getcpu, Q-46) --                           -------------- */

typedef struct {
	clock_t CPU[N_TIME_LEVELS];
} GetCPUState;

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
				 WORK_NTIMER };

typedef struct {
	enum WorkPhase phase;
	long           sweeps[WORK_NPHASE][WORK_NKIND],
		lambda[WORK_NPHASE][WORK_NKIND], calls[WORK_NTIMER];
	double seconds[WORK_NTIMER];
	long   Nrates, Nrates_lu;      /* rate equations solved, with LU (N-31) */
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

#endif /* !__STATISTICS_H__ */

/* ------- end ---------------------------- statistics.h ------------ */
