/* ------- file: -------------------------- iterate.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek  (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 13:13:59 2024 --

	   --------------------------                      ----------RH-- */

/* --- Main iteration routine --                       -------------- */

#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "accelerate.h"
#include "error.h"
#include "statistics.h"
#include "solver.h"
#include "inputs.h"
#include "negtau.h"
#include "bgscatter.h"
#include "geometryops.h"
#include "state.h"

typedef struct {
	RHState  *rh;
	bool_t    eval_operator, redistribute;
	int       nt, Nthreads, lambda_max;
	double    dJmax;
	rh_status status;
} threadinfo;

/* --- Function prototypes --                          -------------- */

void *Formal_pthread(void *argument);

/* --- Global variables --                             -------------- */

static rh_status iterateNg(RHState *rh, int NmaxIter, double iterLimit);
static bool_t    moreIterations(RHState *rh, int niter, int NmaxIter);

/* ------- begin -------------------------- Iterate.c --------------- */

/* --- Whether the loop of iterateNg runs iteration niter: up to
	   N_MAX_ITER, and up to CR_Nstep if that is larger -- ------------ */

static bool_t moreIterations(RHState *rh, int niter, int NmaxIter)
{
	return (niter <= NmaxIter || (rh->options->input.CR_Nstep > 0 && niter <= rh->options->input.CR_Nstep));
}

rh_status Iterate(RHState *rh, int NmaxIter, double iterLimit)
{
	double    t_start;
	rh_status status;

	/* --- The main iteration with the solver selected by keyword
		   SOLVER: RH's Ng-accelerated MALI iteration (NG, the default in
		   2-D and 3-D), the fixed-point iteration of the map G (FIXED_POINT), or
		   Anderson acceleration of it (ANDERSON, the default in 1-D,
		   S-10) or inexact Newton on
		   G(x) - x (NEWTON_KRYLOV; see solver.c) --                                   -------------- */

	memset(&rh->solver->outer.info, 0, sizeof(rh->solver->outer.info)); /* NOT_RUN until a solver writes it */
	if (NmaxIter <= 0) {
		solveInfoSet(rh, SOLVE_LIMIT, 0, 0.0);
		workPhase(rh, WORK_FINAL);
		return RH_OK;
	}
	Message(rh, " -- SOLVER = %s%s\n", solverName(rh->options->input.solver),
			rh->options->input.solver_default ? " (the default)" : "");

	RH_TRY(stageTimer(rh, 1, STAGE_START, NULL));
	workPhase(rh, WORK_ITERATE);
	t_start = wallClock();

	/* --- The rate matrices live for the length of the solve: made
		   here for all four solvers, freed when it ends or stops (Q-111) -- */

	if ((status = solverGammaAlloc(rh)) != RH_OK) {
		solverGammaFree(rh);
		solveInfoEnd(rh, status, 0, 0.0);
		return status;
	}

	switch (rh->options->input.solver) {
	case SOLVER_FIXED_POINT:
		status = iterateFixedPoint(rh, NmaxIter, iterLimit);
		break;
	case SOLVER_ANDERSON:
		status = iterateAnderson(rh, NmaxIter, iterLimit);
		break;
	case SOLVER_NEWTON_KRYLOV:
		status = iterateNewton(rh, NmaxIter, iterLimit);
		break;
	default:
		status = iterateNg(rh, NmaxIter, iterLimit);
		break;
	}
	solverGammaFree(rh);
	rh->solver->outer.info.seconds = wallClock() - t_start;
	if (status != RH_OK) return status;

	workAdd(rh, WORK_ITERATION, wallClock() - t_start);
	workPhase(rh, WORK_FINAL);
	RH_TRY(stageTimer(rh, 1, STAGE_POLL, "Iteration Total"));
	return RH_OK;
}
/* ------- end ---------------------------- Iterate.c --------------- */

/* ------- begin -------------------------- iterateNg.c ------------- */

static rh_status iterateNg(RHState *rh, int NmaxIter, double iterLimit)
{
	const char   routineName[] = "Iterate";
	register int niter, nact;

	bool_t eval_operator, analyze, equilibria_only,
		converged = FALSE, stopped = FALSE, more,
		profilesStale = FALSE; /* populations updated since the last refreshProfiles (B-155) */
	int       Ngorder;
	double    dpopsmax   = 0.0, PRDiterlimit;
	int       measured   = 0; /* the iteration whose change measure lastChange is (for solveInfoEnd) */
	double    lastChange = 0.0;
	Atom     *atom;
	Molecule *molecule;
	rh_status status = RH_OK;

	/* --- Initialize structures for Ng acceleration of population
		   convergence --                                  ------------ */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		RH_TRY_GOTO(status, cleanup, NgInit(rh, atom->Nlevel * rh->atmos->Nspace, rh->options->input.Ngdelay, rh->options->input.Ngorder, rh->options->input.Ngperiod, atomState(rh, atom)->n[0], &atomState(rh, atom)->Ng_n));
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];
		Ngorder  = (rh->options->input.accelerate_mols) ? rh->options->input.Ngorder : 0;

		RH_TRY_GOTO(status, cleanup, NgInit(rh, molecule->Nv * rh->atmos->Nspace, rh->options->input.Ngdelay, Ngorder, rh->options->input.Ngperiod, moleculeState(rh, molecule)->nv[0], &moleculeState(rh, molecule)->Ng_nv));
	}

	/* --- Start of the main iteration loop --             ------------ */

	niter = 1;
	while (moreIterations(rh, niter, NmaxIter)) {

		/* --- A stop request is read once per iteration: here before the
			   first one, afterwards at the end of the previous iteration
			   (below), before its hydrostatic step -- ------------------- */

		if (niter == 1 && StopAtBoundary(rh)) {
			stopped = TRUE;
			break;
		}

		RH_TRY_GOTO(status, cleanup, stageTimer(rh, 2, STAGE_START, NULL));

		for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
			initGammaAtom(rh, rh->model->activeatoms[nact], niter);
			zeroGammaThreads(rh, rh->model->activeatoms[nact]);
		}
		for (nact = 0; nact < rh->model->Nactivemol; nact++) {
			initGammaMolecule(rh, rh->model->activemols[nact]);
			zeroGammaThreadsMolecule(rh, rh->model->activemols[nact]);
		}

		/* --- Formal solution for all wavelengths --      -------------- */

		/* --- A stop now (RH_STOP_NOW, Q-52) in this formal solution
			   returns RH_E_STOPPED with the populations and rho of the
			   last completed iteration, which change only after it; J,
			   Jgas and the radiative rates are then partly those of the
			   dropped sweep. The PRD sweeps of Redistribute are not
			   stopped: the populations have changed by then. Nor is a
			   run with HYDROSTATIC = TRUE: the previous iteration ended
			   with a hydrostatic step, which a stop between iterations
			   skips on purpose (N-16), so a stop now waits for the
			   next boundary --                              -------- */

		rh->stop.armed = !rh->model->hydrostatic;
		status         = solveSpectrum(rh, eval_operator = TRUE, FALSE, NULL);
		rh->stop.armed = FALSE;
		if (status != RH_OK) goto cleanup;

		/* --- Merge each thread's Gamma contributions (accumulated with
			   no locking during the sweep above) into the shared Gamma,
			   which already carries this iteration's collisional seed
			   from initGammaAtom/initGammaMolecule above --  ---------- */

		for (nact = 0; nact < rh->model->Nactiveatom; nact++)
			mergeGammaThreads(rh, rh->model->activeatoms[nact]);
		for (nact = 0; nact < rh->model->Nactivemol; nact++)
			mergeGammaThreadsMolecule(rh, rh->model->activemols[nact]);

		/* --- Solve statistical equilibrium equations --  -------------- */

		Message(rh, "\n -- Iteration %3d\n", niter);
		RH_TRY_GOTO(status, cleanup, updatePopulations(rh, niter, &dpopsmax));
		profilesStale            = TRUE; /* B-155 */
		measured                 = niter;
		lastChange               = dpopsmax;
		rh->solver->outer.rLast  = dpopsmax; /* F-31 */
		rh->solver->outer.rValid = TRUE;

		if (rh->model->NPRDactive > 0) {

			/* --- Redistribute intensity in PRD lines if necessary -- ---- */

			if (rh->options->input.PRDiterLimit < 0.0)
				PRDiterlimit = MAX(dpopsmax, -rh->options->input.PRDiterLimit);
			else
				PRDiterlimit = rh->options->input.PRDiterLimit;

			RH_TRY_GOTO(status, cleanup, Redistribute(rh, rh->options->input.PRD_NmaxIter, PRDiterlimit));
		}

		RH_TRY_GOTO(status, cleanup, stageTimer(rh, 2, STAGE_POLL, "Total Iteration"));

		/* --- With collisional relaxation the collision rates are scaled
			   up until iteration CR_Nstep, so populations close to LTE
			   change little and are not converged. Test for convergence
			   only from iteration CR_Nstep on, where the scaling factor is
			   1, and restart Ng acceleration after every scaled iteration
			   so that it only extrapolates from iterations of the actual
			   problem --                                   ------------ */

		if (niter < rh->options->input.CR_Nstep) {
			for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
				atom = rh->model->activeatoms[nact];
				NgFreeClear(rh, &atomState(rh, atom)->Ng_n);
				RH_TRY_GOTO(status, cleanup, NgInit(rh, atom->Nlevel * rh->atmos->Nspace, rh->options->input.Ngdelay, rh->options->input.Ngorder, rh->options->input.Ngperiod, atomState(rh, atom)->n[0], &atomState(rh, atom)->Ng_n));
			}
			for (nact = 0; nact < rh->model->Nactivemol; nact++) {
				molecule = rh->model->activemols[nact];
				Ngorder  = (rh->options->input.accelerate_mols) ? rh->options->input.Ngorder : 0;
				NgFreeClear(rh, &moleculeState(rh, molecule)->Ng_nv);
				RH_TRY_GOTO(status, cleanup, NgInit(rh, molecule->Nv * rh->atmos->Nspace, rh->options->input.Ngdelay, Ngorder, rh->options->input.Ngperiod, moleculeState(rh, molecule)->nv[0], &moleculeState(rh, molecule)->Ng_nv));
			}
		} else if (dpopsmax < iterLimit) {
			converged = TRUE;
			break;
		}
		niter++;

		/* --- Whether another iteration follows; if a stop is requested
			   none does --                               -------------- */

		more = moreIterations(rh, niter, NmaxIter);
		if (more && StopAtBoundary(rh)) {
			stopped = TRUE;
			more    = FALSE;
		}

		if (rh->options->input.solve_ne == ITERATION)
			RH_TRY_GOTO(status, cleanup,
						Background(rh, analyze = TRUE, equilibria_only = FALSE));

		if (rh->model->hydrostatic) {
			if (!rh->model->atoms[0].active) {
				status = Fail(rh, RH_E_INPUT, routineName, "Can only perform hydrostatic equilibrium"
														   " for hydrogen active");
				goto cleanup;
			}

			/* --- After the last iteration of a run that did not converge
				   (N_MAX_ITER reached, or a stop requested) skip the
				   hydrostatic step. It rescales only hydrogen to the new
				   nHtot, so the other active atoms would be off by the last
				   HSE change in the output (N-16). A converged run never
				   gets here --                                ------------ */

			if (more) RH_TRY_GOTO(status, cleanup, rh->ops->hydrostatic(rh, N_MAX_HSE_ITER, HSE_ITER_LIMIT));
		}
		if (stopped) break;

		/* --- B-155: the profiles of the lines follow the populations
			   (and n_e, nHtot) of this iteration, for the next formal
			   solution --                                 -------------- */

		if (more) {
			RH_TRY_GOTO(status, cleanup, refreshProfiles(rh));
			profilesStale = FALSE;
		}
	}

	/* --- B-155: the iterations that ended without the refresh above
		   (converged, at the limit, stopped) leave the profiles of the
		   populations before the last update: for the final formal
		   solution and the output they follow the final state -- ----- */

	rh->solver->outer.rValid = FALSE; /* F-31: rebuild the PRD weights of the final state */
	if (profilesStale) RH_TRY_GOTO(status, cleanup, refreshProfiles(rh));

	/* --- Say whether the populations converged. A run that stops at
		   N_MAX_ITER still writes its output, so make it clear that
		   this output is not a converged solution --   -------------- */

	solveInfoSet(rh, converged ? SOLVE_CONVERGED : stopped ? SOLVE_STOPPED
														   : SOLVE_LIMIT,
				 converged ? niter : niter - 1, dpopsmax);
	if (converged) {
		Message(rh, "\n -- Converged in %d iterations: max change"
					" %.4E < ITER_LIMIT = %.4E\n",
				niter, dpopsmax, iterLimit);
	} else if (stopped) {
		Warning(rh, routineName, "Stopped on request%s after %d iterations:"
								 " NOT CONVERGED.\n The output is not a converged solution",
				StopReasonText(rh), niter - 1);
		SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
	} else {
		Warning(rh, routineName, "NOT CONVERGED after %d iterations: max change"
								 " %.4E >= ITER_LIMIT = %.4E.\n The output is not a converged"
								 " solution; increase N_MAX_ITER or see what limits convergence",
				niter - 1, dpopsmax, iterLimit);
		SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
	}

cleanup:
	solveInfoEnd(rh, status, measured, lastChange); /* a failure reports the last iteration that measured a change, and that change */
	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		NgFreeClear(rh, &atomState(rh, atom)->Ng_n);
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];
		NgFreeClear(rh, &moleculeState(rh, molecule)->Ng_nv);
	}
	return status;
}
/* ------- end ---------------------------- Iterate.c --------------- */

/* ------- begin -------------------------- solveSpectrum.c --------- */

/* --- The note on the wavelengths solved linear (N-52), for the
	   background scattering line of the sweep (main thread) -- ---- */

static const char *linearNote(const BgScatterStats *bs, char *note, size_t size)
{
	note[0] = '\0';
	if (bs->Nlinear > 0)
		snprintf(note, size, " (%ld solved linear; +%ld -%ld)",
				 bs->Nlinear, bs->Nto, bs->Nback);
	return note;
}

rh_status solveSpectrum(RHState *rh, bool_t eval_operator, bool_t redistribute,
						double *dJmax_out)
{
	register int nspect, nt;

	int         lambda_max, Nsolved;
	rh_status   failure;
	double      dJ, dJmax;
	pthread_t  *thread_id;
	threadinfo *ti;

	/* --- Administers the formal solution for each wavelength. When
		   run.Nthreads > 1 the solutions are performed concurrently
		   in Nthreads threads. These are POSIX style threads.

	  See: - David R. Butenhof, Programming with POSIX threads,
			 Addison & Wesley.

		   - Multithreaded Programming Guide, http://sun.docs.com
			 (search for POSIX threads).

		   With eval_operator == TRUE and more than one thread, the
		   threads leave their Gamma contributions in their own copies
		   (rhth[nt].Gamma); the caller has to run mergeGammaThreads and
		   mergeGammaThreadsMolecule before using Gamma (Iterate does).
		   The radiative rates Rij and Rji are merged here. With one
		   thread everything is accumulated in place, as in a serial
		   code, and the merges do nothing.

		   When solveSpectrum is called with redistribute == TRUE only
		   wavelengths that have an active PRD line are solved. The
		   redistribute key is passed to the addtoRates routine via
		   Formal so that only the radiative rates of PRD lines are
		   updated. These are needed for the emission profile ratio \rho.

		   The largest relative change of J goes to dJmax_out, unless it
		   is NULL --                                    -------------- */

	/* --- No error is recorded at entry: the solvers stop on the
		   first failure or stop, and a client clears the record with
		   ClearError before it calls the library again. The entry
		   points rhSetAtmos, rhInit, rhSolve and rhSynthesize call
		   ClearError themselves (Q-87 a, B-126), so a record here is a
		   bug of RH (the workers would stop at once and the sweep
		   would seem to succeed) --                    ----------- */

	RH_ASSERT(rh, !Failed(rh), "solveSpectrum", "called with an error recorded");

	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	/* --- First zero the radiative rates --             -------------- */

	zeroRates(rh, redistribute);
	lambda_max = 0;
	dJmax      = 0.0;

	/* --- Count the wavelength solves of this sweep (S-1) --  -------- */

	if (redistribute) {
		Nsolved = 0;
		for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++)
			if (containsPRDline(rh, &rh->model->spectrum.as[nspect])) Nsolved++;
	} else
		Nsolved = rh->model->spectrum.Nspect;
	workSweep(rh, eval_operator, redistribute, Nsolved);

	/* --- Zero out J in gas parcel's frame. The PRD sub-iterations
		   re-solve only the wavelengths with a PRD line and keep the
		   contributions of the other wavelengths (N-27) -- ---------- */

	if (rh->solver->radiation.updateJ &&
		rh->options->input.PRD_angle_dep == PRD_ANGLE_APPROX &&
		rh->model->NPRDactive > 0) {
		beginJgas(rh, redistribute);
	}
	if (rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep == PRD_ANGLE_APPROX)
		RH_TRY(jgasWorkReserve(rh, (rh->run.Nthreads > 1) ? rh->run.Nthreads : 1));

	if (rh->run.Nthreads > 1) {

		/* --- Spawn run.Nthreads worker threads ONCE for this call,
			   rather than once per batch of run.Nthreads wavelengths.
			   Each thread nt processes its own strided slice of the
			   wavelength grid (nt, nt+Nthreads, nt+2*Nthreads, ...) and
			   is joined only after it has worked through all of it.

			   The earlier per-batch create/join meant spectrum.Nspect
			   pthread_create/pthread_join cycles per call to
			   solveSpectrum, regardless of run.Nthreads (batches *
			   threads-per-batch = total wavelengths, always) -- measured
			   to completely swamp any benefit from the parallelism, with
			   wall-clock time flat-to-worse as thread count increased and
			   system time (thread creation/teardown) growing by two
			   orders of magnitude from 1 to 12 threads. This reduces
			   thread creation to run.Nthreads per call. --  ---------- */

		ti        = (threadinfo *) mallocOrAbort(rh->run.Nthreads * sizeof(threadinfo));
		thread_id = (pthread_t *) mallocOrAbort(rh->run.Nthreads * sizeof(pthread_t));

		for (nt = 0; nt < rh->run.Nthreads; nt++) {
			ti[nt].rh            = rh;
			ti[nt].eval_operator = eval_operator;
			ti[nt].redistribute  = redistribute;
			ti[nt].nt            = nt;
			ti[nt].Nthreads      = rh->run.Nthreads;

			if (pthread_create(&thread_id[nt], NULL,
							   Formal_pthread, &ti[nt])) {

				/* --- Could not start the thread: do its slice here --- ---- */

				Warning(rh, "solveSpectrum",
						"Could not create a thread, running its share in the caller");
				Formal_pthread(&ti[nt]);
				thread_id[nt] = 0;
			}
		}
		failure = RH_OK;
		for (nt = 0; nt < rh->run.Nthreads; nt++) {
			if (thread_id[nt]) pthread_join(thread_id[nt], NULL);
			if (ti[nt].status != RH_OK && failure == RH_OK) failure = ti[nt].status;
			if (ti[nt].dJmax > dJmax) {
				dJmax      = ti[nt].dJmax;
				lambda_max = ti[nt].lambda_max;
			}
		}
		free(thread_id);
		free(ti);

		/* --- A worker failed: the error recorded (the first of the
			   workers'), else the status of the first worker that
			   failed --                                  -------------- */

		if (failure != RH_OK) return Failed(rh) ? rh->error.code : failure;
	} else {

		/* --- Else call the solution for wavelengths sequentially -- --- */

		for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
			if (negTauFound(rh)) break; /* the sweep is void (N-40) */
			RH_TRY(StopPoll(rh, RH_STOP_IN_SWEEP, "solveSpectrum"));
			if (!redistribute ||
				(redistribute && containsPRDline(rh, &rh->model->spectrum.as[nspect]))) {
				RH_TRY(Formal(rh, 0, nspect, eval_operator, redistribute, &dJ));
				if (dJ > dJmax) {
					dJmax      = dJ;
					lambda_max = nspect;
				}
			}
		}
	}

	/* --- Merge each thread's Rij/Rji contributions (accumulated with
		   no locking during the sweep above) into the shared Rij/Rji,
		   before anything downstream (PRDScatter, RADRATE_OUTPUT, ...)
		   reads them --                                  -------------- */

	mergeRates(rh, redistribute);

	if (rh->solver->radiation.updateJ &&
		rh->options->input.PRD_angle_dep == PRD_ANGLE_APPROX &&
		rh->model->NPRDactive > 0)
		endJgas(rh, redistribute);

	/* --- A wavelength whose total opacity was negative enough to
		   overflow the formal solution was skipped (N-40): fail with a
		   message, unless a solver is evaluating a trial point, which it
		   then rejects --                                -------------- */

	RH_TRY(negTauStop(rh));

	Message(rh, " Spectrum max delta J = %6.4E (lambda#: %d)\n",
			dJmax, lambda_max);

	/* --- The background scattering iteration of the sweep (N-51) -- */

	if (bgScatterActive(rh)) {
		BgScatterStats bs;
		char           note[64];

		bgScatterStats(rh, &bs, TRUE);
		if (bs.Niterated > 0) {
			Message(rh, "  Background scattering: %ld wavelengths iterated,"
						" %ld solves%s%s",
					bs.Niterated, bs.Nsweeps, linearNote(&bs, note, sizeof(note)),
					(bs.Nunconverged > 0) ? "" : "\n");
			if (bs.Nunconverged > 0) {
				Message(rh, "; %ld not converged at BACKGROUND_N_MAX_ITER"
							" (estimated error up to %.2E)\n",
						bs.Nunconverged, bs.rmax);
			}
			workBgScatter(rh, bs.Nsweeps);
		}
	}

	RH_TRY(stageTimer(rh, 3, STAGE_POLL,
					  (eval_operator) ? "Spectrum & Operator" : "Solve Spectrum"));

	if (dJmax_out != NULL) *dJmax_out = dJmax;
	return RH_OK;
}
/* ------- end ---------------------------- solveSpectrum.c --------- */

/* ------- begin -------------------------- Formal_pthread.c -------- */

void *Formal_pthread(void *argument)
{
	threadinfo *ti = (threadinfo *) argument;
	RHState    *rh = ti->rh;
	int         nspect;
	double      dJ;

	/* --- Thread wrapper around Formal: works through this thread's
		   strided slice of the wavelength grid. A failure of Formal
		   (recorded in rh) ends it, and the other threads stop at
		   their next wavelength. The thread of the first slice polls
		   for a stop before each of its wavelengths (Q-52), so the
		   poll is called by one thread at a time; a stop is recorded
		   like a failure and ends the others in the same way -- -- */

	ti->dJmax      = 0.0;
	ti->lambda_max = -1;
	ti->status     = RH_OK;

	for (nspect = ti->nt; nspect < rh->model->spectrum.Nspect; nspect += ti->Nthreads) {
		if (negTauFound(rh) || Failed(rh)) break; /* the sweep is void (N-40) */
		if (ti->nt == 0) {
			ti->status = StopPoll(rh, RH_STOP_IN_SWEEP, "solveSpectrum");
			if (ti->status != RH_OK) break;
		}
		if (!ti->redistribute ||
			(ti->redistribute && containsPRDline(rh, &rh->model->spectrum.as[nspect]))) {
			ti->status = Formal(rh, ti->nt, nspect, ti->eval_operator, ti->redistribute, &dJ);
			if (ti->status != RH_OK) break;
			if (dJ > ti->dJmax) {
				ti->dJmax      = dJ;
				ti->lambda_max = nspect;
			}
		}
	}

	return (NULL);
}
/* ------- end ---------------------------- Formal_pthread.c -------- */
