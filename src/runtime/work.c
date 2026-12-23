/* ------- file: -------------------------- work.c ------------------

	   Work counters for comparing solvers (SOLVER.md section 4.1, S-1).

	   --------------------------                      ----------RH-- */

/* --- Counts the unit of work of the iteration: wavelength solves (the
	   formal solution at one wavelength, all rays), split by the phase
	   of the run (initial background-scattering iteration, main
	   iteration, final solution) and by kind (with approximate
	   operator, plain, PRD sub-iteration over the PRD wavelengths only).
	   Calls of Background() and Hydrostatic() and their wall time are
	   counted separately: they do no formal solution but can be a large
	   part of the run (SOLVE_NE = ITERATION).
	   The rate equations solved (one per location and atom or molecule)
	   are counted too, with the number that had to use LU because GTH
	   elimination could not (statequil.c, N-31).

	   The counters are only touched from the main thread, between
	   sweeps, so they need no locking.
	   --                                              -------------- */

#include <stdio.h>
#include <string.h>
#include <time.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "error.h"
#include "statistics.h"
#include "state.h"

/* --- Global variables --                             -------------- */

static const char *const phaseName[WORK_NPHASE] = {"initial", "iterate", "final"};

/* ------- begin -------------------------- wallClock.c ------------- */

double wallClock(void)
{
	struct timespec ts;

	clock_gettime(CLOCK_MONOTONIC, &ts);
	return ts.tv_sec + 1.0E-9 * ts.tv_nsec;
}
/* ------- end ---------------------------- wallClock.c ------------- */

/* ------- begin -------------------------- workPhase.c ------------- */

void workPhase(RHState *rh, enum WorkPhase phase)
{
	rh->solver->work.phase = phase;
}
/* ------- end ---------------------------- workPhase.c ------------- */

/* ------- begin -------------------------- workSweep.c ------------- */

void workSweep(RHState *rh, bool_t eval_operator, bool_t redistribute, int Nsolved)
{
	enum WorkKind kind;

	kind = (redistribute) ? WORK_PRD
						  : ((eval_operator) ? WORK_OPERATOR : WORK_PLAIN);
	rh->solver->work.sweeps[rh->solver->work.phase][kind]++;
	rh->solver->work.lambda[rh->solver->work.phase][kind] += Nsolved;
}
/* ------- end ---------------------------- workSweep.c ------------- */

/* ------- begin -------------------------- workAdd.c --------------- */

void workAdd(RHState *rh, enum WorkTimer timer, double seconds)
{
	/* --- Background() is counted per atmosphere (Q-67) -- ------ */

	if (timer == WORK_BACKGROUND && rh->solver->work.bg_generation != rh->atmos->generation) {
		rh->solver->work.bg_generation            = rh->atmos->generation;
		rh->solver->work.calls[WORK_BACKGROUND]   = 0;
		rh->solver->work.seconds[WORK_BACKGROUND] = 0.0;
	}
	rh->solver->work.calls[timer]++;
	rh->solver->work.seconds[timer] += seconds;
}
/* ------- end ---------------------------- workAdd.c --------------- */

/* ------- begin -------------------------- workRates.c ------------- */

/* --- Rate equations solved (one per spatial location and atom or
	   molecule), and how many of them with LU because GTH elimination
	   could not be used (statequil.c) --              -------------- */

void workRates(RHState *rh, long Nsolved, long Nlu)
{
	rh->solver->work.Nrates += Nsolved;
	rh->solver->work.Nrates_lu += Nlu;
}
/* ------- end ---------------------------- workRates.c ------------- */

/* ------- begin -------------------------- workBgScatter.c --------- */

void workBgScatter(RHState *rh, long Nsolved)
{
	/* --- Wavelength solves of the background scattering iteration
		   (N-51), on top of those of the sweep -- ----- -------------- */

	rh->solver->work.bg_lambda[rh->solver->work.phase] += Nsolved;
}
/* ------- end ---------------------------- workBgScatter.c --------- */

/* ------- begin -------------------------- resetWork.c ------------- */

void resetWork(RHState *rh)
{
	WorkCounters *w = &rh->solver->work;

	/* --- At the start of a solve (freshSolve, Q-67): the counts of
		   the solve start from zero, those of the atmosphere's setup
		   (the Background() calls before the first solve on it) are
		   kept --                                       -------------- */

	if (w->setup_generation != rh->atmos->generation) {
		w->setup_generation = rh->atmos->generation;
		w->setup_calls      = w->calls[WORK_BACKGROUND];
		w->setup_seconds    = w->seconds[WORK_BACKGROUND];
	}
	memset(w->sweeps, 0, sizeof(w->sweeps));
	memset(w->lambda, 0, sizeof(w->lambda));
	memset(w->calls, 0, sizeof(w->calls));
	memset(w->seconds, 0, sizeof(w->seconds));
	memset(w->bg_lambda, 0, sizeof(w->bg_lambda));
	w->calls[WORK_BACKGROUND]   = w->setup_calls;
	w->seconds[WORK_BACKGROUND] = w->setup_seconds;
	w->Nrates                   = 0;
	w->Nrates_lu                = 0;
	w->prd_kept                 = 0;
	w->prd_angle_builds         = 0;
	w->phase                    = WORK_INITIAL;
}
/* ------- end ---------------------------- resetWork.c ------------- */

/* ------- begin -------------------------- printWork.c ------------- */

void printWork(RHState *rh)
{
	static const char *const kindName[WORK_NKIND] = {"operator", "plain", "PRD"};
	int                      phase, kind;

	/* --- One line per phase, a fixed format that
		   tests/analyze_run.py parses --                -------------- */

	Message(rh, "\n -- Work (wavelength solves; one formal solution = %d)\n",
			rh->model->spectrum.Nspect);
	for (phase = 0; phase < WORK_NPHASE; phase++) {
		Message(rh, "    %-8s", phaseName[phase]);
		for (kind = 0; kind < WORK_NKIND; kind++) {
			Message(rh, "  %s %ld (%ld sweeps)", kindName[kind],
					rh->solver->work.lambda[phase][kind], rh->solver->work.sweeps[phase][kind]);
		}
		Message(rh, "\n");
	}
	Message(rh, "    Background %ld calls %.3f s;  Hydrostatic %ld calls %.3f s;"
				"  Iterate %.3f s;  threads %d\n",
			rh->solver->work.calls[WORK_BACKGROUND], rh->solver->work.seconds[WORK_BACKGROUND],
			rh->solver->work.calls[WORK_HYDROSTATIC], rh->solver->work.seconds[WORK_HYDROSTATIC],
			rh->solver->work.seconds[WORK_ITERATION], rh->run.Nthreads);
	if (rh->solver->work.calls[WORK_PROFILES] > 0) {
		Message(rh, "    Profile refresh %ld calls %.3f s;  PRD weights %ld builds %.3f s\n",
				rh->solver->work.calls[WORK_PROFILES], rh->solver->work.seconds[WORK_PROFILES],
				rh->solver->work.calls[WORK_PRDWEIGHTS], rh->solver->work.seconds[WORK_PRDWEIGHTS]);
		if (rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
			Message(rh, "    PRD weights: %ld builds, %ld skipped (PRD_REBUILD_FACTOR = %g)\n",
					rh->solver->work.calls[WORK_PRDWEIGHTS], rh->solver->work.prd_kept, rh->options->input.PRD_rebuild_factor);
		if (rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
			Message(rh, "    PRD angle-dependent weights: %ld builds; angle-dependent PRD from iteration %d (PRD_ANGLE_SWITCH = %g)\n",
					rh->solver->work.prd_angle_builds, rh->solver->outer.prdFullFrom, rh->options->input.PRD_angle_switch);
	}
	if (rh->solver->work.bg_lambda[WORK_INITIAL] + rh->solver->work.bg_lambda[WORK_ITERATE] +
			rh->solver->work.bg_lambda[WORK_FINAL] >
		0) {
		Message(rh, "    Background scattering iteration: initial %ld, iterate %ld,"
					" final %ld wavelength solves\n",
				rh->solver->work.bg_lambda[WORK_INITIAL], rh->solver->work.bg_lambda[WORK_ITERATE],
				rh->solver->work.bg_lambda[WORK_FINAL]);
	}
	if (rh->solver->work.Nrates > 0) {
		Message(rh, "    Rate equations %ld solved, %ld of them with LU"
					" instead of GTH\n",
				rh->solver->work.Nrates, rh->solver->work.Nrates_lu);
	}
}
/* ------- end ---------------------------- printWork.c ------------- */
