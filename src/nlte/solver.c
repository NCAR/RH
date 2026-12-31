/* ------- file: -------------------------- solver.c ----------------

	   The map G of docs/SOLVER.md (S-2) and the solvers that iterate
	   it: the fixed-point driver (SOLVER = FIXED_POINT) and Anderson
	   acceleration (SOLVER = ANDERSON, S-3).

	   --------------------------                      ----------RH-- */

/* --- G is one MALI iteration as a function of an explicit state
	   vector x (S-2):

	   x = (populations of the active atoms, populations of the active
				molecules, rho of every PRD line, the mean intensity J at
				all wavelengths [and J20 with background polarization]),

	   in that order, each block a copy of the contiguous array RH
	   keeps it in. G_eval(x_in, x_out) copies x_in into those arrays,
	   then does steps 1-4 of SOLVER.md section 2.1:

		 1. collisional and fixed rates into Gamma,
		 2. formal solution with the approximate operator,
		 3. statistical equilibrium for every active atom and molecule,
			without Ng,
		 4. PRD_N_MAX_ITER sub-iterations of the PRD rho, each followed
			by a formal solution of the PRD wavelengths, without Ng and
			without early exit,

	   and copies the arrays into x_out. Everything else the iteration
	   reads is either computed once at setup and never changed (the
	   atmosphere, ne, LTE populations, collision rates, background
	   opacities, line profiles, PRD weights), or recomputed from x in
	   every call before it is used (Gamma, the radiative rates, Jgas,
	   the intensity scratch files). readInput() rejects the keywords
	   that would break this (collisional relaxation, hydrostatic
	   equilibrium, SOLVE_NE = ITERATION, PRD early exit and PRD Ng).

	   The fixed-point driver iterates x <- G(x). With NG_ORDER > 0 it
	   applies RH's Ng acceleration to the populations of each atom
	   (and with NG_MOLECULES of each molecule) after G, as the default
	   solver does: NG_ORDER = 0 gives plain G, the defaults give "Ng
	   on G", the two controls of S-5.
	   --                                              -------------- */

#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "accelerate.h"
#include "inputs.h"
#include "negtau.h"
#include "error.h"
#include "statistics.h"
#include "background.h"
#include "anderson.h"
#include "newton.h"
#include "mpe.h"
#include "solver.h"
#include "state.h"

/* --- Global variables --                             -------------- */

/* --- Largest u with exp(u) finite: log(DBL_MAX) rounded down -- */

#define LOG_DBL_MAX 709.0

/* ------- begin -------------------------- addBlock.c -------------- */

static RH_NODISCARD rh_status addBlock(RHState *rh, const char *name, double *data, long N,
									   enum BlockKind kind, void *owner)
{
	StateBlock *blk;
	long        Nb = rh->solver->outer.Nblocks;

	/* --- Both arrays grow first; Nblocks counts an entry only once
		   both have room, so a failure leaves the list as it was -- -- */

	RH_TRY(RH_REALLOC(rh, rh->solver->outer.blocks, Nb + 1));
	RH_TRY(RH_REALLOC(rh, rh->solver->outer.blockStart, Nb + 2));
	blk = &rh->solver->outer.blocks[Nb];
	snprintf(blk->name, MAX_MESSAGE_LENGTH, "%s", name);
	blk->data                            = data;
	blk->N                               = N;
	blk->kind                            = kind;
	blk->owner                           = owner;
	rh->solver->outer.blockStart[0]      = 0;
	rh->solver->outer.blockStart[Nb + 1] = rh->solver->outer.blockStart[Nb] + N;
	rh->solver->outer.Nblocks++;
	rh->solver->outer.Nstate += N;
	return RH_OK;
}
/* ------- end ---------------------------- addBlock.c -------------- */

/* ------- begin -------------------------- stateInit.c ------------- */

rh_status stateInit(RHState *rh, long *Nstate)
{
	register int nact, kr;

	char        name[MAX_MESSAGE_LENGTH];
	Atom       *atom;
	Molecule   *molecule;
	AtomicLine *line;

	if (Nstate != NULL) *Nstate = 0;

	/* --- Set up the list of blocks of the state vector. Call after
		   initSolution() (populations, rho) and the allocation of J,
		   before the first G_eval. Nstate (may be NULL) receives the length of x -- ------- */

	free(rh->solver->outer.blocks);
	rh->solver->outer.blocks  = NULL;
	rh->solver->outer.Nblocks = 0;
	rh->solver->outer.Nstate  = 0;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		sprintf(name, "populations %s", atom->ID);
		RH_TRY(addBlock(rh, name, atomState(rh, atom)->n[0], (long) atom->Nlevel * rh->atmos->Nspace,
						BLOCK_ATOM, atom));
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];
		sprintf(name, "populations %s", molecule->ID);
		RH_TRY(addBlock(rh, name, moleculeState(rh, molecule)->nv[0], (long) molecule->Nv * rh->atmos->Nspace,
						BLOCK_MOLECULE, molecule));
	}
	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		for (kr = 0; kr < atom->Nline; kr++) {
			line = atom->line + kr;
			if (line->PRD) {
				sprintf(name, "rho %s %d-%d", atom->ID, line->j, line->i);
				RH_TRY(addBlock(rh, name, lineState(rh, line)->rho_prd[0], PRDRhoSize(rh, line), BLOCK_RHO, atom));
			}
		}
	}
	RH_TRY(addBlock(rh, "J", rh->solver->radiation.J[0], (long) rh->model->spectrum.Nspect * rh->atmos->Nspace, BLOCK_J,
					NULL));
	if (rh->solver->radiation.J20 != NULL)
		RH_TRY(addBlock(rh, "J20", rh->solver->radiation.J20[0], (long) rh->model->spectrum.Nspect * rh->atmos->Nspace,
						BLOCK_J20, NULL));

	if (rh->options->input.solve_ne == ITERATION)
		RH_TRY(addBlock(rh, "ne", rh->atmos->ne, rh->atmos->Nspace, BLOCK_NE, NULL));

	if (Nstate != NULL) *Nstate = rh->solver->outer.Nstate;
	return RH_OK;
}
/* ------- end ---------------------------- stateInit.c ------------- */

/* ------- begin -------------------------- stateBlocks.c ----------- */

/* --- The blocks of x, for reports per block (gchecks.c) -- ------- */

int stateNblocks(RHState *rh)
{
	return rh->solver->outer.Nblocks;
}

const char *stateBlockName(RHState *rh, int n)
{
	return rh->solver->outer.blocks[n].name;
}

long stateBlockSize(RHState *rh, int n)
{
	return rh->solver->outer.blocks[n].N;
}
/* ------- end ---------------------------- stateBlocks.c ----------- */

/* ------- begin -------------------------- stateGather.c ----------- */

void stateGather(RHState *rh, double *x)
{
	register int n;

	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		memcpy(x, rh->solver->outer.blocks[n].data, rh->solver->outer.blocks[n].N * sizeof(double));
		x += rh->solver->outer.blocks[n].N;
	}
}
/* ------- end ---------------------------- stateGather.c ----------- */

/* ------- begin -------------------------- stateScatter.c ---------- */

void stateScatter(RHState *rh, const double *x)
{
	register int n;

	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		memcpy(rh->solver->outer.blocks[n].data, x, rh->solver->outer.blocks[n].N * sizeof(double));
		x += rh->solver->outer.blocks[n].N;
	}
}
/* ------- end ---------------------------- stateScatter.c ---------- */

/* ------- begin -------------------------- setLastChange.c --------- */

/* --- The change measure of a completed iteration, the value compared
	   with ITER_LIMIT, for the next profile refresh to compare the
	   change of the PRD damping with (F-31) -- ----------------- */

static void setLastChange(RHState *rh, double dpopsmax)
{
	prdStageMeasured(rh, dpopsmax); /* and the count of the PRD stage (F-33) */
}
/* ------- end ---------------------------- setLastChange.c --------- */

/* ------- begin -------------------------- refreshFinal.c ---------- */

/* --- B-155: at the end of a solver the profiles of the lines follow
	   the state it leaves (the final iterate, or that of a stop after
	   the rollback), for the final formal solution and the output. The
	   status of the solver stays unless it was RH_OK -- ------------- */

static rh_status refreshFinal(RHState *rh, rh_status status)
{
	rh_status refreshed;

	if (status != RH_OK && status != RH_E_STOPPED) return status;
	rh->solver->outer.rValid = FALSE; /* F-31: the output's weights are those of the final state */
	refreshed                = refreshProfiles(rh);
	return (status == RH_OK) ? refreshed : status;
}
/* ------- end ---------------------------- refreshFinal.c ---------- */

/* ------- begin -------------------------- relChange.c ------------- */

static double relChange(const double *old, const double *new, long N)
{
	register long k;

	double dmax = 0.0;

	/* --- MaxChange's definition: max |new - old| / |new|, zeros of
		   new skipped --                                -------------- */

	for (k = 0; k < N; k++) {
		if (new[k]) dmax = MAX(dmax, fabs((new[k] - old[k]) / new[k]));
	}
	return dmax;
}
/* ------- end ---------------------------- relChange.c ------------- */

/* ------- begin -------------------------- residualHistory.c ------- */

/* --- The residuals of the iterations (largest relChange of the
	   populations) of one run of SOLVER = FIXED_POINT, the last
	   RES_HIST_MAX of them, for the estimate of the contraction at the
	   end of the run (N-3). Only there the residuals follow the
	   contraction of G: for ANDERSON and NEWTON_KRYLOV the same estimate
	   was measured to understate the error by up to 20 times, and is
	   not made -- ----------------------------------------------- */

static void resHistReset(RHState *rh)
{
	rh->solver->outer.NresHist = 0;
}

static void resHistAdd(RHState *rh, double r)
{
	if (rh->solver->outer.NresHist == RES_HIST_MAX) {
		memmove(rh->solver->outer.resHist, rh->solver->outer.resHist + 1, (RES_HIST_MAX - 1) * sizeof(double));
		rh->solver->outer.NresHist--;
	}
	rh->solver->outer.resHist[rh->solver->outer.NresHist++] = r;
}

static void printContraction(RHState *rh)
{
	int    m;
	double lambda, rlast;

	/* --- The geometric mean of the ratio of successive residuals
		   over the last m (at most 10) iterations. Without the
		   evidence (fewer than four iterations, no decrease) say so.
		   The residual bounds the error through the contraction:
		   error ~ r / (1 - lambda) --                   -------------- */

	m = rh->solver->outer.NresHist - 1;
	if (m < 2 || !(rh->solver->outer.resHist[0] > 0.0) || !(rh->solver->outer.resHist[rh->solver->outer.NresHist - 1] >= 0.0) ||
		!isfinite(rh->solver->outer.resHist[0]) || !isfinite(rh->solver->outer.resHist[rh->solver->outer.NresHist - 1])) {
		Message(rh, " -- Estimated contraction: no estimate (fewer than 4"
					" iterations, or no residual to compare)\n");
		return;
	}
	rlast  = rh->solver->outer.resHist[rh->solver->outer.NresHist - 1];
	lambda = pow(rlast / rh->solver->outer.resHist[0], 1.0 / m);
	if (!(lambda < 1.0)) {
		Message(rh, " -- Estimated contraction: no estimate (the residual"
					" did not decrease over the last %d iterations)\n",
				m);
		return;
	}
	Message(rh, " -- Estimated contraction %.3f per iteration (last %d"
				" iterations); the error of the populations may be up to"
				" about %.1E (residual / (1 - contraction))\n",
			lambda, m, rlast / (1.0 - lambda));
}
/* ------- end ---------------------------- residualHistory.c ------- */

/* ------- begin -------------------------- printRhoNe.c ------------ */

static long rhoNeSize(RHState *rh)
{
	register int n;

	long N = 0;

	for (n = 0; n < rh->solver->outer.Nblocks; n++)
		if (rh->solver->outer.blocks[n].kind == BLOCK_RHO || rh->solver->outer.blocks[n].kind == BLOCK_NE) N += rh->solver->outer.blocks[n].N;
	return N;
}

static void rhoNeSave(RHState *rh, const double *x, double *buf)
{
	register int n;

	/* --- The rho and ne blocks of x, one after the other, for a
		   solver that overwrites x in place --         -------------- */

	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		if (rh->solver->outer.blocks[n].kind != BLOCK_RHO && rh->solver->outer.blocks[n].kind != BLOCK_NE) continue;
		memcpy(buf, x + rh->solver->outer.blockStart[n], rh->solver->outer.blocks[n].N * sizeof(double));
		buf += rh->solver->outer.blocks[n].N;
	}
}

static void printRhoNe(RHState *rh, const double *x, const double *saved, const double *gx)
{
	register int n, nact;

	const double *old;
	double        dpops;

	/* --- Reporting only (N-3): the residual of the PRD rho blocks, one
		   per atom with PRD lines, and of ne when it is in the state,
		   relChange's measure on (x, G(x)). They are not part of the
		   ITER_LIMIT test. With saved (rhoNeSave) the old values are
		   taken from there instead of x -- ------------- */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		Atom  *atom = rh->model->activeatoms[nact];
		bool_t any  = FALSE;

		dpops = 0.0;
		old   = saved;
		for (n = 0; n < rh->solver->outer.Nblocks; n++) {
			if (rh->solver->outer.blocks[n].kind != BLOCK_RHO && rh->solver->outer.blocks[n].kind != BLOCK_NE) continue;
			if (rh->solver->outer.blocks[n].kind == BLOCK_RHO && rh->solver->outer.blocks[n].owner == (void *) atom) {
				dpops = MAX(dpops, relChange((saved) ? old : x + rh->solver->outer.blockStart[n],
											 gx + rh->solver->outer.blockStart[n], rh->solver->outer.blocks[n].N));
				any   = TRUE;
			}
			if (saved) old += rh->solver->outer.blocks[n].N;
		}
		if (any) {
			Message(rh, " rho %s: delta = %6.4E\n", atom->ID, dpops);
		}
	}
	old = saved;
	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		if (rh->solver->outer.blocks[n].kind != BLOCK_RHO && rh->solver->outer.blocks[n].kind != BLOCK_NE) continue;
		if (rh->solver->outer.blocks[n].kind == BLOCK_NE) {
			dpops = relChange((saved) ? old : x + rh->solver->outer.blockStart[n], gx + rh->solver->outer.blockStart[n],
							  rh->solver->outer.blocks[n].N);
			Message(rh, " ne: delta = %6.4E\n", dpops);
		}
		if (saved) old += rh->solver->outer.blocks[n].N;
	}
}
/* ------- end ---------------------------- printRhoNe.c ------------ */

/* ------- begin -------------------------- prdSubIterations.c ------ */

static rh_status prdSubIterations(RHState *rh, int Nsub, double *drhomax_out)
{
	register int nact, kr;

	bool_t      eval_operator, redistribute, valid;
	int         nsub;
	long        N;
	double     *old = NULL, drho, drhomax = 0.0;
	Atom       *atom;
	AtomicLine *line;
	rh_status   status = RH_OK;

	/* --- Step 4: a fixed number of sub-iterations of rho with the
		   populations fixed, no Ng, no early exit (N-4), each update
		   damped by PRD_DAMPING (N-38). Gives the largest residual of
		   rho in the last sub-iteration, the undamped change (the step
		   taken is PRD_DAMPING times it), in drhomax_out unless it is
		   NULL --                                       -------------- */

	for (nsub = 1; nsub <= Nsub; nsub++) {
		drhomax = 0.0;
		for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
			atom = rh->model->activeatoms[nact];
			for (kr = 0; kr < atom->Nline; kr++) {
				line = atom->line + kr;
				if (!line->PRD) continue;

				N = PRDRhoSize(rh, line);
				RH_TRY_GOTO(status, cleanup, RH_REALLOC(rh, old, N));
				memcpy(old, lineState(rh, line)->rho_prd[0], N * sizeof(double));

				if (prdAngleNow(rh)) /* F-33: angle-averaged at first */
					RH_TRY_GOTO(status, cleanup, PRDAngleScatter(rh, line));
				else
					RH_TRY_GOTO(status, cleanup, PRDScatter(rh, line));
				drho = PRDDamp(rh, line, old, N);
				Message(rh, "  PRD: sub-iteration %d, atom %s, line %d,"
							" delta = %6.4E\n",
						nsub, atom->ID, kr, drho);
				drhomax = MAX(drho, drhomax);

				/* --- rho <= 0 or not finite: fails, or at a trial
					   point invalidates it (N-4) --        -------------- */

				RH_TRY_GOTO(status, cleanup, PRDRhoCheck(rh, atom, kr, &valid));
				if (!valid) break; /* G_eval gives up (N-4) */
			}
			if (negTauFound(rh)) break;
		}
		if (negTauFound(rh)) break;
		RH_TRY_GOTO(status, cleanup,
					solveSpectrum(rh, eval_operator = FALSE, redistribute = TRUE, NULL));
		if (negTauFound(rh)) break; /* G_eval gives up (N-40) */
	}
	if (drhomax_out != NULL) *drhomax_out = drhomax;

cleanup:
	free(old);
	return status;
}
/* ------- end ---------------------------- prdSubIterations.c ------ */

/* ------- begin -------------------------- G_eval.c ---------------- */

rh_status G_eval(RHState *rh, const double *x_in, double *x_out, bool_t *valid)
{
	register int nact;

	bool_t eval_operator, redistribute;

	/* --- x_in and x_out may be the same array. Gives valid = FALSE,
		   with x_out left as it was, when a formal solution met a total
		   opacity negative enough to overflow (N-40). That can only
		   happen at a trial point (negTauTrial(TRUE)): anywhere else
		   solveSpectrum fails (RH_E_TRIAL). Also FALSE, in the same way,
		   when statEquil found negative or non-finite populations out
		   of its LU fallback (N-8; the state is then that of x_in
		   again), or a PRD sub-iteration gave rho <= 0 or not finite
		   (N-4). Any other failure returns its status, with the state
		   arrays partly updated. A stop now (Q-52) before it or in one
		   of its sweeps returns RH_E_STOPPED; the solver then puts its
		   last completed iterate back --                -------------- */

	*valid = FALSE;
	RH_TRY(StopPoll(rh, RH_STOP_BETWEEN_G, "G_eval"));
	stateScatter(rh, x_in);

	/* --- A trial point (an extrapolated Anderson point, a Newton
		   probe) brings its own rho: not positive and finite is invalid,
		   before the formal solution makes a negative emissivity of it
		   (N-4). The guard of the Anderson trial leaves zero and the
		   values where G's point is negative alone, and the probes of
		   Newton have none --                           -------------- */

	if (negTauInTrial(rh) && rh->model->NPRDactive > 0) {
		for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
			Atom *atom = rh->model->activeatoms[nact];

			for (int kr = 0; kr < atom->Nline; kr++) {
				bool_t rho_ok = TRUE;

				if (atom->line[kr].PRD) RH_TRY(PRDRhoCheck(rh, atom, kr, &rho_ok));
				if (!rho_ok) {
					rh->solver->outer.Gcount++;
					return RH_OK;
				}
			}
		}
	}
	/* --- 0. With ne in the state (S-2b): everything the background
		   derives from ne and the populations, from those of x_in:
		   LTE populations, collision and fixed rates, chemical
		   equilibrium, background opacities --        -------------- */

	if (rh->options->input.solve_ne == ITERATION) RH_TRY(BackgroundOfState(rh, FALSE));

	/* --- B-155: and the profiles of the lines, from the populations and
		   n_e of x_in, so that G is a function of x_in alone (an
		   Anderson trial point, a Newton probe, a resumed checkpoint).
		   Redistribution weights of the PRD lines are rebuilt by the
		   sub-iterations below --                      -------------- */

	RH_TRY(refreshProfiles(rh));

	/* --- 1. Collisional and fixed rates into Gamma -- -------------- */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		initGammaAtom(rh, rh->model->activeatoms[nact], 0);
		zeroGammaThreads(rh, rh->model->activeatoms[nact]);
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		initGammaMolecule(rh, rh->model->activemols[nact]);
		zeroGammaThreadsMolecule(rh, rh->model->activemols[nact]);
	}
	/* --- 2. Formal solution with the approximate operator -- ------- */

	RH_TRY(solveSpectrum(rh, eval_operator = TRUE, redistribute = FALSE, NULL));
	if (negTauFound(rh)) {
		rh->solver->outer.Gcount++;
		return RH_OK;
	}
	for (nact = 0; nact < rh->model->Nactiveatom; nact++)
		mergeGammaThreads(rh, rh->model->activeatoms[nact]);
	for (nact = 0; nact < rh->model->Nactivemol; nact++)
		mergeGammaThreadsMolecule(rh, rh->model->activemols[nact]);

	/* --- 3. Statistical equilibrium, no acceleration -- ------------ */

	for (nact = 0; nact < rh->model->Nactiveatom && !negTauFound(rh); nact++)
		RH_TRY(statEquil(rh, rh->model->activeatoms[nact], rh->options->input.isum));
	for (nact = 0; nact < rh->model->Nactivemol && !negTauFound(rh); nact++)
		RH_TRY(statEquilMolecule(rh, rh->model->activemols[nact], 0));
	if (negTauFound(rh)) { /* bad LU populations (N-8) */

		/* --- statEquil has overwritten the populations: put the state
			   of x_in back, as it is when the formal solution gives up -- */

		stateScatter(rh, x_in);
		rh->solver->outer.Gcount++;
		return RH_OK;
	}

	/* --- 4. PRD sub-iterations --                     -------------- */

	if (rh->model->NPRDactive > 0) RH_TRY(prdSubIterations(rh, rh->options->input.PRD_NmaxIter, NULL));
	if (negTauFound(rh)) {
		stateScatter(rh, x_in); /* rho of the sub-iterations goes too */
		rh->solver->outer.Gcount++;
		return RH_OK;
	}

	/* --- 5. With ne in the state: ne from charge conservation with
		   the new populations, Newton from the ne of x_in -- ------- */

	if (rh->options->input.solve_ne == ITERATION) {
		RH_TRY(Solve_ne_OfState(rh, rh->atmos->ne, N_NE_ITER_OF_STATE, &rh->solver->outer.neChange));
		rh->solver->outer.chemChange = chemLastChangeReset(rh);
	}
	stateGather(rh, x_out);
	rh->solver->outer.Gcount++;

	*valid = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- G_eval.c ---------------- */

/* ------- begin -------------------------- G_count.c --------------- */

long G_count(RHState *rh)
{
	return rh->solver->outer.Gcount;
}
/* ------- end ---------------------------- G_count.c --------------- */

/* ------- begin -------------------------- solveInfo.c ------------- */

void solveInfoSet(RHState *rh, enum SolveOutcome outcome, int niter, double lastChange)
{
	SolveInfo *info = &rh->solver->outer.info;

	info->outcome    = outcome;
	info->converged  = (outcome == SOLVE_CONVERGED);
	info->niter      = niter;
	info->lastChange = lastChange;
}

void solveInfoEnd(RHState *rh, rh_status status, int niter, double lastChange)
{
	/* --- At the cleanup of a solver, with the status it returns: an
		   error replaces the outcome (a stop is STOPPED), keeping the
		   count and change of the iterations that were complete if the
		   solver had written them, else the ones given -- ---------- */

	SolveInfo *info = &rh->solver->outer.info;

	if (status == RH_OK) return;
	if (info->outcome == SOLVE_NOT_RUN) {
		info->niter      = niter;
		info->lastChange = lastChange;
	}
	info->outcome   = (status == RH_E_STOPPED) ? SOLVE_STOPPED : SOLVE_FAILED;
	info->converged = FALSE;
}
/* ------- end ---------------------------- solveInfo.c ------------- */

/* ------- begin -------------------------- iterState.c ----------- */

/* --- The rate matrices of the active atoms and molecules, made for
	   the length of a solve (Iterate) and freed at its end, whatever
	   that is: a stopped solve that goes on allocates them again -- --- */

rh_status solverGammaAlloc(RHState *rh)
{
	register int n;

	for (n = 0; n < rh->model->Nactiveatom; n++) {
		Atom *atom = rh->model->activeatoms[n];

		RH_TRY(allocMatrixDouble(rh, SQ(atom->Nlevel), rh->atmos->Nspace, &atomState(rh, atom)->Gamma));
	}
	for (n = 0; n < rh->model->Nactivemol; n++) {
		Molecule *molecule = rh->model->activemols[n];

		RH_TRY(allocMatrixDouble(rh, SQ(molecule->Nv), rh->atmos->Nspace, &moleculeState(rh, molecule)->Gamma));
	}
	return RH_OK;
}

void solverGammaFree(RHState *rh)
{
	register int n;

	if (rh->solver->species.atoms == NULL) return;
	for (n = 0; n < rh->model->Nactiveatom; n++) freeMatrixClear(rh, (void ***) &atomState(rh, rh->model->activeatoms[n])->Gamma);
	for (n = 0; n < rh->model->Nactivemol; n++) freeMatrixClear(rh, (void ***) &moleculeState(rh, rh->model->activemols[n])->Gamma);
}

/* --- Frees the iteration state (solver.h SolverIter) and leaves it
	   empty: at the end of a solve that is not stopped, and when the
	   solver starts over (rhInit, rhSetAtmos) or is destroyed -- ---- */

void solverIterRelease(RHState *rh)
{
	register int n;

	SolverIter   *it = &rh->solver->outer.iter;
	AndersonIter *an = &it->anderson;
	NewtonIter   *nw = &it->newton;

	if (it->kind == SOLVER_FIXED_POINT && rh->solver->species.atoms != NULL && rh->model != NULL) {
		/* --- The Ng histories on the populations are part of its state -- */

		for (n = 0; n < rh->model->Nactiveatom; n++) NgFreeClear(rh, &atomState(rh, rh->model->activeatoms[n])->Ng_n);
		for (n = 0; n < rh->model->Nactivemol; n++) NgFreeClear(rh, &moleculeState(rh, rh->model->activemols[n])->Ng_nv);
	}
	free(it->x);
	free(it->snap.pending);
	free(it->snap.linear);
	free(it->snap.kappa);
	free(an->gx);
	free(an->gacc);
	free(an->u);
	free(an->gu);
	free(an->un);
	free(an->w);
	free(an->gamma);
	free(an->valid);
	free(an->validg);
	free(an->info);
	andersonFree(an->a);
	free(nw->gx);
	free(nw->u);
	free(nw->gu);
	free(nw->r);
	free(nw->d);
	free(nw->xt);
	free(nw->gt);
	free(nw->ut);
	free(nw->gut);
	free(nw->rt);
	free(nw->w);
	free(nw->valid);
	free(nw->validg);
	free(nw->validt);
	free(nw->validgt);
	gmresFree(nw->gm);
	memset(it, 0, sizeof(*it));
}

/* --- At an iteration boundary, with the state the solver is in right
	   after the last evaluation of G that came before it (the top of
	   the loop of ANDERSON and FIXED_POINT; NEWTON_KRYLOV: before and
	   after the error test of the base point, phase 0 and 1): what G
	   reads that is not in x and that an evaluation dropped by a stop now
	   leaves half updated -- the background-scattering memory, the G count
	   and the error test. On the solving thread between sweeps, so the
	   memory is not being written -- ------------------------------ */

static rh_status snapshotTake(RHState *rh, SolverIter *it, int phase)
{
	IterSnapshot         *s  = &it->snap;
	const BgScatterState *bg = &rh->solver->bgscatter;
	int                   N  = (bg->pending != NULL && bg->kappa != NULL) ? rh->model->spectrum.Nspect : 0;
	bool_t                hl = (N > 0 && bg->linear != NULL);

	if (N != s->Nspect || hl != s->hasLinear) {
		free(s->pending);
		free(s->linear);
		free(s->kappa);
		s->pending = s->linear = NULL;
		s->kappa               = NULL;
		s->Nspect              = 0;
		s->hasLinear           = FALSE;
		if (N > 0) {
			RH_TRY(RH_MALLOC(rh, s->pending, N));
			if (hl) RH_TRY(RH_MALLOC(rh, s->linear, N));
			RH_TRY(RH_MALLOC(rh, s->kappa, N));
			s->Nspect    = N;
			s->hasLinear = hl;
		}
	}
	if (N > 0) {
		memcpy(s->pending, bg->pending, (size_t) N);
		if (hl) memcpy(s->linear, bg->linear, (size_t) N);
		memcpy(s->kappa, bg->kappa, (size_t) N * sizeof(float));
	}
	s->Nlinear    = bg->Nlinear;
	s->Gcount     = rh->solver->outer.Gcount;
	s->et         = it->et;
	s->niter      = it->niter;
	s->measured   = it->measured;
	s->dpopsmax   = it->dpopsmax;
	s->lastChange = it->lastChange;
	s->ac         = it->anderson.c;
	s->ns         = it->newton.s;
	s->phase      = phase;
	s->taken      = TRUE;
	return RH_OK;
}

void solverIterSnapshot(RHState *rh)
{
	if (snapshotTake(rh, &rh->solver->outer.iter, 0) != RH_OK) rh->solver->outer.iter.snap.taken = FALSE;
}

/* --- A stop now has dropped an evaluation of G (or a sweep of one):
	   the solver goes back to the last iteration boundary, which is what
	   the state arrays x, gacc, the ring and the histories are at, and
	   so are what G reads and the loop counts, from the snapshot of it.
	   A continuation (or a save) is then that of the boundary, whichever
	   solver (the dropped Newton probes were wasted work: the budget is
	   that of the boundary) -- ------------------------------------ */

int solverNoRollback = 0;

static void snapshotRollback(RHState *rh, SolverIter *it)
{
	IterSnapshot   *s  = &it->snap;
	BgScatterState *bg = &rh->solver->bgscatter;

	if (!s->taken || solverNoRollback) return;
	if (s->Nspect > 0 && bg->pending != NULL && bg->kappa != NULL) {
		memcpy(bg->pending, s->pending, (size_t) s->Nspect);
		if (s->hasLinear && bg->linear != NULL) memcpy(bg->linear, s->linear, (size_t) s->Nspect);
		memcpy(bg->kappa, s->kappa, (size_t) s->Nspect * sizeof(float));
	}
	bg->Nlinear              = s->Nlinear;
	rh->solver->outer.Gcount = s->Gcount;
	it->et                   = s->et;
	it->niter                = s->niter;
	it->measured             = s->measured;
	it->dpopsmax             = s->dpopsmax;
	it->lastChange           = s->lastChange;
	it->anderson.c           = s->ac;
	it->newton.s             = s->ns;
}
/* ------- end ---------------------------- iterState.c ------------- */

/* ------- begin -------------------------- iterateFixedPoint.c ----- */

static rh_status fixedAlloc(RHState *rh)
{
	register int nact;

	SolverIter *it = &rh->solver->outer.iter;
	Atom       *atom;
	Molecule   *molecule;
	int         Ngorder;

	solverIterRelease(rh);
	it->kind = SOLVER_FIXED_POINT;
	RH_TRY(stateInit(rh, NULL));
	RH_TRY(RH_MALLOC(rh, it->x, rh->solver->outer.Nstate));
	resHistReset(rh);

	/* --- Ng histories on the populations, as in the default solver.
		   With NG_ORDER = 0 they only keep the previous iterate for
		   the change measure --                         -------------- */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		RH_TRY(NgInit(rh, atom->Nlevel * rh->atmos->Nspace, rh->options->input.Ngdelay, rh->options->input.Ngorder, rh->options->input.Ngperiod, atomState(rh, atom)->n[0], &atomState(rh, atom)->Ng_n));
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];
		Ngorder  = (rh->options->input.accelerate_mols) ? rh->options->input.Ngorder : 0;

		RH_TRY(NgInit(rh, molecule->Nv * rh->atmos->Nspace, rh->options->input.Ngdelay, Ngorder, rh->options->input.Ngperiod, moleculeState(rh, molecule)->nv[0], &moleculeState(rh, molecule)->Ng_nv));
	}
	stateGather(rh, it->x);
	return RH_OK;
}

/* --- F-33: after an iteration, the angle-averaged stage of angle-dependent
	   PRD may end: rho of every direction from the averaged one in the
	   arrays and in x, the Ng histories of the populations start again
	   (there is no other history), and so does the contraction estimate -- */

static rh_status fixedPrdSwitch(RHState *rh, SolverIter *it, double iterLimit, int NmaxIter)
{
	if (!prdStageCheck(rh, it->niter, NmaxIter - it->niter, iterLimit)) return RH_OK;
	RH_TRY(prdFillRho(rh, NULL));
	RH_TRY(ngHistoriesRestart(rh));
	resHistReset(rh);
	stateGather(rh, it->x);
	return RH_OK;
}

rh_status iterateFixedPoint(RHState *rh, int NmaxIter, double iterLimit)
{
	const char   routineName[] = "iterateFixedPoint";
	register int nact;

	char        label[MAX_MESSAGE_LENGTH], status[MAX_MESSAGE_LENGTH];
	bool_t      accel, quiet, converged = FALSE, stopped = FALSE, valid;
	double     *x = NULL, *saved = NULL, dpops;
	Atom       *atom;
	Molecule   *molecule;
	rh_status   result = RH_OK;
	SolverIter *it     = &rh->solver->outer.iter;
	bool_t      resume = it->active; /* the state of a solve that stopped: continue it */

	if (resume && it->kind != SOLVER_FIXED_POINT)
		return Fail(rh, RH_E_STATE, routineName, "The iteration state held is that of another solver");
	if (!resume) {
		RH_TRY_GOTO(result, cleanup, fixedAlloc(rh));
		Message(rh, "\n -- solver.method = \"fixed_point\": x <- G(x), %ld unknowns;"
					" PRD sub-iterations per G: %d;\n    Ng on G: order %d,"
					" delay %d, period %d%s\n",
				rh->solver->outer.Nstate, (rh->model->NPRDactive > 0) ? rh->options->input.PRD_NmaxIter : 0,
				rh->options->input.Ngorder, rh->options->input.Ngdelay, rh->options->input.Ngperiod,
				(rh->options->input.Ngorder > 0) ? "" : " (none: plain G)");

		it->niter = 1;
	}
	x = it->x;
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, saved, rhoNeSize(rh) + 1)); /* after stateInit: it sizes from the blocks */

	/* --- A stop now (Q-52) in an evaluation of G leaves x, the last
		   completed iterate (G writes x only when it completes) -- --- */

	it->active     = TRUE;
	rh->stop.armed = TRUE;
	while (it->niter <= NmaxIter) {
		RH_TRY_GOTO(result, cleanup, snapshotTake(rh, it, 0));
		if (StopAtBoundary(rh)) {
			stopped = TRUE;
			break;
		}
		RH_TRY_GOTO(result, cleanup, stageTimer(rh, 2, STAGE_START, NULL));

		rhoNeSave(rh, x, saved);
		RH_TRY_GOTO(result, cleanup, G_eval(rh, x, x, &valid));

		/* --- Change measure (and optional Ng) per atom, printed in
			   the format of the default solver --        -------------- */

		Message(rh, "\n -- Iteration %3d\n", it->niter);
		it->dpopsmax = 0.0;
		for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
			atom = rh->model->activeatoms[nact];
			RH_TRY_GOTO(result, cleanup, Accelerate(rh, atomState(rh, atom)->Ng_n, atomState(rh, atom)->n[0], &accel));
			snprintf(label, sizeof(label), " %s,", atom->ID);
			dpops = MaxChange(rh, atomState(rh, atom)->Ng_n, label, quiet = FALSE);
			Message(rh, "%s", NgStatus(atomState(rh, atom)->Ng_n, accel, status, sizeof(status)));
			it->dpopsmax = MAX(dpops, it->dpopsmax);
		}
		for (nact = 0; nact < rh->model->Nactivemol; nact++) {
			molecule = rh->model->activemols[nact];
			RH_TRY_GOTO(result, cleanup, Accelerate(rh, moleculeState(rh, molecule)->Ng_nv, moleculeState(rh, molecule)->nv[0], &accel));
			snprintf(label, sizeof(label), " %s ,", molecule->ID);
			dpops = MaxChange(rh, moleculeState(rh, molecule)->Ng_nv, label, quiet = FALSE);
			Message(rh, "%s", NgStatus(moleculeState(rh, molecule)->Ng_nv, accel, status, sizeof(status)));
			it->dpopsmax = MAX(dpops, it->dpopsmax);
		}
		if (rh->options->input.solve_ne == ITERATION) {
			Message(rh, " ne: last Newton step %.2E, chemical"
						" equilibrium: last Newton step %.2E\n",
					rh->solver->outer.neChange, rh->solver->outer.chemChange);
		}
		printRhoNe(rh, NULL, saved, x);
		it->measured   = it->niter;
		it->lastChange = it->dpopsmax;
		setLastChange(rh, it->dpopsmax);
		if (it->niter > 1) resHistAdd(rh, it->dpopsmax); /* not the jump from the start */
		/* --- Ng changes the populations in place: take them back
			   into x --                                     -------------- */

		stateGather(rh, x);

		RH_TRY_GOTO(result, cleanup, stageTimer(rh, 2, STAGE_POLL, "Total Iteration"));

		if (it->dpopsmax < iterLimit && prdMayStop(rh->solver->outer.prdStage, rh->solver->outer.prdFullFrom, rh->solver->outer.prdStageIters)) {
			converged = TRUE;
			break;
		}
		RH_TRY_GOTO(result, cleanup, fixedPrdSwitch(rh, it, iterLimit, NmaxIter));
		it->niter++;
	}
	rh->stop.armed = FALSE;

	solveInfoSet(rh, converged ? SOLVE_CONVERGED : stopped ? SOLVE_STOPPED
														   : SOLVE_LIMIT,
				 converged ? it->niter : it->niter - 1, it->dpopsmax);
	if (converged) {
		Message(rh, "\n -- Converged in %d iterations: max change"
					" %.4E < solver.iter_limit = %.4E\n",
				it->niter, it->dpopsmax, iterLimit);
	} else if (stopped && rh->stop.checkpoint) {
		Message(rh, "\n -- Checkpoint after %d iterations\n", it->niter - 1);
	} else if (stopped) {
		Warning(rh, routineName, "Stopped on request%s after %d iterations:"
								 " NOT CONVERGED.\n The output is not a converged solution",
				StopReasonText(rh), it->niter - 1);
		SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
	} else {
		Warning(rh, routineName, "NOT CONVERGED after %d iterations: max change"
								 " %.4E >= solver.iter_limit = %.4E.\n The output is not a converged"
								 " solution; increase solver.n_max_iter or see what limits convergence",
				it->niter - 1, it->dpopsmax, iterLimit);
		SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
	}
	/* --- With Ng the residuals are those of accelerated iterates:
		   no estimate, as for ANDERSON and NEWTON_KRYLOV --  ------- */

	if (rh->options->input.Ngorder == 0) printContraction(rh);
	Message(rh, " -- G evaluations: %ld\n", rh->solver->outer.Gcount);

	/* --- With ne in the state: the background of the final state, for
		   the final formal solution and the output --   -------------- */

	if (rh->options->input.solve_ne == ITERATION) RH_TRY_GOTO(result, cleanup, BackgroundOfState(rh, TRUE));

cleanup:
	rh->stop.armed = FALSE;
	if (it->active && result == RH_E_STOPPED) snapshotRollback(rh, it);
	solveInfoEnd(rh, result, it->measured, it->lastChange);
	if (result == RH_E_STOPPED) stateScatter(rh, x);
	result = refreshFinal(rh, result);

	/* --- A solve that stopped keeps x and the Ng histories, one that
		   ended or failed frees them -- ---------------------------- */

	if (!(it->active && ((result == RH_OK && stopped) || result == RH_E_STOPPED))) solverIterRelease(rh);
	free(saved);
	return result;
}
/* ------- end ---------------------------- iterateFixedPoint.c ----- */

/* ------- begin -------------------------- toVars.c ---------------- */

/* --- SOLVER = ANDERSON (S-3 in docs/SOLVER.md) and NEWTON_KRYLOV
	   (S-4) work on scaled variables u = s(x), one block of x at a
	   time:

		 LOG       u = log x (populations, rho, J, ne);
		 RELATIVE  u = x / scale, scale fixed at the start (the
				   element's total population at that depth, the
				   molecule's total in x_0, 1 for rho, J of x_0 for J,
				   n_H,tot for ne);

	   J20 (background polarization, signed) is J20 / J in both. An
	   entry that has no value in these variables (x <= 0 in LOG) is
	   invalid: it takes no part in the least squares (the Newton
	   step) and takes G's value.

	   The variables need not cover all of x. Anderson can extrapolate
	   only some blocks (ANDERSON_EXTRAPOLATE, S-11); the others are
	   carried: they take G's value, like an invalid entry. The packed
	   blocks are listed in packBlock[], in the order of x, and u holds
	   them one after the other (packStart[]). blockStart[] indexes the
	   full x. With every block packed (ALL, and Newton-Krylov) the two
	   tables are the same. --                         -------------- */

static void toVars(RHState *rh, const double *x, double *u, unsigned char *valid)
{
	register long i, j;
	register int  p, n;

	long   off;
	double J;

	/* --- x is the full state, u and valid the packed variables -- */

	for (p = 0; p < rh->solver->outer.Npack; p++) {
		n   = rh->solver->outer.packBlock[p];
		off = rh->solver->outer.blockStart[n];
		for (i = off, j = rh->solver->outer.packStart[p]; i < off + rh->solver->outer.blocks[n].N; i++, j++) {
			if (rh->solver->outer.blocks[n].kind == BLOCK_J20) {
				J        = x[rh->solver->outer.offJ + (i - off)];
				valid[j] = (J > 0.0 && isfinite(x[i]) && isfinite(J));
				u[j]     = (valid[j]) ? x[i] / J : 0.0;
			} else if (rh->solver->outer.varKind == VARIABLES_LOG) {
				valid[j] = (x[i] > 0.0 && isfinite(x[i]));
				u[j]     = (valid[j]) ? log(x[i]) : 0.0;
			} else {
				valid[j] = (rh->solver->outer.varScale[j] > 0.0 && isfinite(x[i]));
				u[j]     = (valid[j]) ? x[i] / rh->solver->outer.varScale[j] : 0.0;
			}
		}
	}
}
/* ------- end ---------------------------- toVars.c ---------------- */

/* ------- begin -------------------------- fromVars.c -------------- */

static void fromVars(RHState *rh, const double *u, const double *gx,
					 const unsigned char *mask, double *x)
{
	register long i, j;
	register int  p, n;

	long off;

	/* --- x = s^-1(u) where the entry took part, G's value (copied,
		   not transformed) where it did not and in the carried blocks.
		   u and mask are packed, gx and x full. J comes before J20,
		   and J20 is packed only when J is (ALL) -- ---------------- */

	for (p = 0; p < rh->solver->outer.Ncarry; p++) {
		n = rh->solver->outer.carryBlock[p];
		memcpy(x + rh->solver->outer.blockStart[n], gx + rh->solver->outer.blockStart[n], rh->solver->outer.blocks[n].N * sizeof(double));
	}
	for (p = 0; p < rh->solver->outer.Npack; p++) {
		n   = rh->solver->outer.packBlock[p];
		off = rh->solver->outer.blockStart[n];
		for (i = off, j = rh->solver->outer.packStart[p]; i < off + rh->solver->outer.blocks[n].N; i++, j++) {
			if (!mask[j])
				x[i] = gx[i];
			else if (rh->solver->outer.blocks[n].kind == BLOCK_J20)
				x[i] = u[j] * x[rh->solver->outer.offJ + (i - off)];
			else if (rh->solver->outer.varKind == VARIABLES_LOG)
				x[i] = exp(u[j]);
			else
				x[i] = u[j] * rh->solver->outer.varScale[j];
		}
	}
}
/* ------- end ---------------------------- fromVars.c -------------- */

/* ------- begin -------------------------- setVarScale.c ----------- */

static void setVarScale(RHState *rh, const double *x0)
{
	register long i;
	register int  p, n, l;

	long      off, poff, k, Nspace = rh->atmos->Nspace;
	double    total;
	Atom     *atom;
	Molecule *molecule;

	/* --- x0 is the full state, the scales are packed -- -------- */

	for (p = 0; p < rh->solver->outer.Npack; p++) {
		n    = rh->solver->outer.packBlock[p];
		off  = rh->solver->outer.blockStart[n];
		poff = rh->solver->outer.packStart[p];
		switch (rh->solver->outer.blocks[n].kind) {
		case BLOCK_ATOM:
			atom = (Atom *) rh->solver->outer.blocks[n].owner;
			for (i = 0; i < rh->solver->outer.blocks[n].N; i++)
				rh->solver->outer.varScale[poff + i] = atomState(rh, atom)->ntotal[i % Nspace];
			break;
		case BLOCK_MOLECULE:
			molecule = (Molecule *) rh->solver->outer.blocks[n].owner;
			for (k = 0; k < Nspace; k++) {
				total = 0.0;
				for (l = 0; l < molecule->Nv; l++) total += x0[off + l * Nspace + k];
				for (l = 0; l < molecule->Nv; l++) rh->solver->outer.varScale[poff + l * Nspace + k] = total;
			}
			break;
		case BLOCK_J:
			for (i = 0; i < rh->solver->outer.blocks[n].N; i++) rh->solver->outer.varScale[poff + i] = x0[off + i];
			break;
		case BLOCK_NE:
			for (i = 0; i < rh->solver->outer.blocks[n].N; i++) rh->solver->outer.varScale[poff + i] = rh->atmos->nHtot[i];
			break;
		default: /* rho, J20 (J20 / J is used instead) */
			for (i = 0; i < rh->solver->outer.blocks[n].N; i++) rh->solver->outer.varScale[poff + i] = 1.0;
			break;
		}
	}
}
/* ------- end ---------------------------- setVarScale.c ----------- */

/* ------- begin -------------------------- setupVariables.c -------- */

static bool_t extrapolated(enum BlockKind kind, enum anderson_extrapolate which)
{
	switch (which) {
	case EXTRAPOLATE_POPULATIONS:
		return (kind == BLOCK_ATOM || kind == BLOCK_MOLECULE || kind == BLOCK_NE);
	case EXTRAPOLATE_POPULATIONS_RHO:
		return (kind == BLOCK_ATOM || kind == BLOCK_MOLECULE || kind == BLOCK_NE ||
				kind == BLOCK_RHO);
	default:
		return TRUE;
	}
}

static rh_status setupVariables(RHState *rh, enum solver_variables kind,
								enum anderson_extrapolate which, double *x, double **wout)
{
	register int n;

	long    i;
	double *w = NULL;

	*wout = NULL;

	/* --- After stateInit(): the block offsets in x, the packed
		   blocks (which: those the variables cover), the weights of
		   the packed blocks (every block counts as its mean square:
		   1/sqrt(N)), x_0 in x, and the variables. Returns the
		   weights, packed --                          -------------- */

	rh->solver->outer.offJ = -1;
	for (n = 0; n < rh->solver->outer.Nblocks; n++)
		if (rh->solver->outer.blocks[n].kind == BLOCK_J) rh->solver->outer.offJ = rh->solver->outer.blockStart[n];
	RH_TRY(RH_REALLOC(rh, rh->solver->outer.packBlock, rh->solver->outer.Nblocks));
	RH_TRY(RH_REALLOC(rh, rh->solver->outer.carryBlock, rh->solver->outer.Nblocks));
	RH_TRY(RH_REALLOC(rh, rh->solver->outer.packStart, rh->solver->outer.Nblocks + 1));
	rh->solver->outer.Npack        = 0;
	rh->solver->outer.Ncarry       = 0;
	rh->solver->outer.packStart[0] = 0;
	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		if (!extrapolated(rh->solver->outer.blocks[n].kind, which)) {
			rh->solver->outer.carryBlock[rh->solver->outer.Ncarry++] = n;
			continue;
		}
		rh->solver->outer.packBlock[rh->solver->outer.Npack]     = n;
		rh->solver->outer.packStart[rh->solver->outer.Npack + 1] = rh->solver->outer.packStart[rh->solver->outer.Npack] + rh->solver->outer.blocks[n].N;
		rh->solver->outer.Npack++;
	}
	rh->solver->outer.Npacked = rh->solver->outer.packStart[rh->solver->outer.Npack];

	RH_TRY(RH_MALLOC(rh, w, MAX(rh->solver->outer.Npacked, 1)));
	for (n = 0; n < rh->solver->outer.Npack; n++)
		for (i = rh->solver->outer.packStart[n]; i < rh->solver->outer.packStart[n + 1]; i++)
			w[i] = 1.0 / sqrt((double) rh->solver->outer.blocks[rh->solver->outer.packBlock[n]].N);

	rh->solver->outer.varKind = kind;
	stateGather(rh, x);
	if (kind == VARIABLES_RELATIVE) {
		rh_status status = RH_REALLOC(rh, rh->solver->outer.varScale, MAX(rh->solver->outer.Npacked, 1));

		if (status != RH_OK) {
			free(w);
			return status;
		}
		setVarScale(rh, x);
	}
	*wout = w;
	return RH_OK;
}
/* ------- end ---------------------------- setupVariables.c -------- */

/* ------- begin -------------------------- guardTrial.c ------------ */

enum GuardResult { GUARD_OK,
				   GUARD_NONFINITE,
				   GUARD_NEGATIVE,
				   GUARD_NRESULT };

static const char *const guardName[GUARD_NRESULT] = {"ok", "not finite", "negative"};

static enum GuardResult guardTrial(RHState *rh, const double *xt, const double *gx,
								   const double *xb)
{
	long i;
	int  n;

	/* --- The extrapolated point must be finite and must not be
		   negative where G's point is not (and with RELATIVE not zero
		   where it is positive; in LOG a zero is an underflow of exp,
		   not a sign change). Negative values G itself makes (the LU
		   fallback of statEquil, N-31) are left alone.

		   Population inversions are not checked. Converged solutions
		   have inverted continua and lines (S-13), and a test on line
		   inversions did not keep the total opacity from going
		   negative, which is what breaks the formal solver (SOLVER.md
		   trap 5); that is detected where it happens, in the formal
		   solution (N-40, merged with this change). The continuum
		   test went in S-13, the line test in S-14.

		   With a base point xb (Newton: the trial is xb + lambda d), a
		   value only counts as new where neither G's point nor xb has
		   it, so that a small enough lambda always passes; Anderson
		   passes NULL. --                               -------------- */

	for (i = 0; i < rh->solver->outer.Nstate; i++)
		if (!isfinite(xt[i])) return GUARD_NONFINITE;

	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		long off = rh->solver->outer.blockStart[n];

		if (rh->solver->outer.blocks[n].kind != BLOCK_J20) {
			for (i = off; i < off + rh->solver->outer.blocks[n].N; i++)
				if ((xt[i] < 0.0 && !(gx[i] < 0.0) && !(xb && xb[i] < 0.0)) ||
					(rh->solver->outer.varKind == VARIABLES_RELATIVE && xt[i] == 0.0 &&
					 gx[i] > 0.0 && !(xb && !(xb[i] > 0.0))))
					return GUARD_NEGATIVE;
		}
	}
	return GUARD_OK;
}
/* ------- end ---------------------------- guardTrial.c ------------ */

/* ------- begin -------------------------- logSolve.c -------------- */

static void logSolve(RHState *rh, int Nsolve, bool_t per_block, const AndersonSolve *info,
					 double fnorm)
{
	int b;

	/* --- Columns used, condition number and columns left out, every
		   iteration that solved (also when all were left out) -- --- */

	for (b = 0; b < Nsolve; b++) {
		Message(rh, "  Anderson%s%s: %d column%s, cond %.2E, %d dropped;"
					" |f|_W %.3E\n",
				(per_block) ? " " : "", (per_block) ? rh->solver->outer.blocks[rh->solver->outer.packBlock[b]].name : "",
				info[b].Ncols, (info[b].Ncols == 1) ? "" : "s", info[b].cond,
				info[b].Ndrop, fnorm);
	}
}
/* ------- end ---------------------------- logSolve.c -------------- */

/* ------- begin -------------------------- printChange.c ----------- */

static double printChange(RHState *rh, int niter, const double *x,
						  const double *gx)
{
	register int n;

	double dpops, dpopsmax = 0.0;

	/* --- Change of an evaluation per atom and molecule, MaxChange's
		   definition on (x, G(x)), in the format of the other
		   solvers. Returns the largest --            -------------- */

	Message(rh, "\n -- Iteration %3d\n", niter);
	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		if (rh->solver->outer.blocks[n].kind != BLOCK_ATOM && rh->solver->outer.blocks[n].kind != BLOCK_MOLECULE)
			continue;
		dpops = relChange(x + rh->solver->outer.blockStart[n], gx + rh->solver->outer.blockStart[n], rh->solver->outer.blocks[n].N);
		Message(rh, (rh->solver->outer.blocks[n].kind == BLOCK_ATOM) ? " %s, delta = %6.4E\n" : " %s , delta = %6.4E\n",
				(rh->solver->outer.blocks[n].kind == BLOCK_ATOM) ? ((Atom *) rh->solver->outer.blocks[n].owner)->ID
																 : ((Molecule *) rh->solver->outer.blocks[n].owner)->ID,
				dpops);
		dpopsmax = MAX(dpops, dpopsmax);
	}
	if (rh->options->input.solve_ne == ITERATION) {
		Message(rh, " ne: last Newton step %.2E, chemical"
					" equilibrium: last Newton step %.2E\n",
				rh->solver->outer.neChange, rh->solver->outer.chemChange);
	}
	printRhoNe(rh, x, NULL, gx);
	if (rh->options->input.errorLimit > 0.0) {
		for (n = 0; n < rh->solver->outer.Nblocks; n++) {
			if (rh->solver->outer.blocks[n].kind != BLOCK_J) continue;
			Message(rh, " J: delta = %6.4E\n",
					relChange(x + rh->solver->outer.blockStart[n], gx + rh->solver->outer.blockStart[n], rh->solver->outer.blocks[n].N));
		}
	}
	return dpopsmax;
}
/* ------- end ---------------------------- printChange.c ----------- */

/* ------- begin -------------------------- errorTest.c ------------- */

/* --- ERROR_LIMIT (N-3): the residual r of G at x does not bound the
	   error of G(x) when G contracts slowly (error ~ r / (1 - lambda)),
	   and the residual history of ANDERSON and NEWTON_KRYLOV does not
	   give lambda. Once the residual is small enough, ERROR_STEPS plain
	   G steps from G(x) are taken, and minimal polynomial extrapolation
	   (mpe.c) of them, in the logarithms of the populations, rho, ne
	   and J, estimates the fixed point s; the estimated error is
	   max |s / G(x) - 1| over those entries. The run stops when it is
	   below ERROR_LIMIT (and the residual of the populations below
	   ITER_LIMIT). Otherwise the residual target of the next estimate
	   is lowered in proportion, 0.8 r ERROR_LIMIT / e, at most 0.8 r.

	   Measured against converged runs (docs/changes/N-3.md): the
	   estimate is 0.6 to 1.4 times the actual error with 6 steps, in
	   1-D, 2-D and 3-D, also where plain G is not a contraction at the
	   solution (1d_shock_h6crd_ne). The actual error is the largest
	   over the same entries; J usually dominates it, and the error of
	   the populations alone can be several times smaller. 1-D FAL-C,
	   cold, warm and chained starts (claude/RH/evidence/warm-accuracy):
	   the estimate was 0.9 to 2 times the actual error (CRD: 1.0 to
	   1.8; Ca II with PRD rho: 1.0 to 2.0; H with ne in the state: 0.9
	   to 1.2), so not a strict bound: below the error by up to 12 % in
	   22 of 80 PRD and ne runs. The actual error stayed below
	   ERROR_LIMIT in all 208 runs. G is a function of x alone (S-2),
	   so the steps change nothing the solver carries on with; before
	   a stop G(x) is evaluated again, so that what G sets besides the
	   state (Gamma, the radiative rates, the intensities) is that of
	   the output --                                -------------- */

#define ERROR_STEPS 6

static bool_t errorBlock(enum BlockKind kind)
{
	return (kind != BLOCK_J20);
}

static long errorSize(RHState *rh)
{
	register int n;

	long N = 0;

	for (n = 0; n < rh->solver->outer.Nblocks; n++)
		if (errorBlock(rh->solver->outer.blocks[n].kind)) N += rh->solver->outer.blocks[n].N;
	return N;
}

static void errorTestInit(RHState *rh, ErrorTest *t)
{
	t->limit     = rh->options->input.errorLimit;
	t->target    = rh->options->input.errorLimit;
	t->residual  = -1.0;
	t->estimate  = -1.0;
	t->Nestimate = 0;
	t->Geval     = 0;
	if (t->limit <= 0.0) return;

	Message(rh, " -- solver.error_limit = %.2E: the run stops when the estimated error"
				" of the\n    populations, rho, ne and J is below it%s; each"
				" estimate takes %d plain G\n    steps (memory %.1f MB)\n",
			t->limit,
			(rh->options->input.iterLimit_set) ? " and the residual of the populations below"
												 " solver.iter_limit"
											   : "",
			ERROR_STEPS,
			((double) ERROR_STEPS * errorSize(rh) + 2.0 * rh->solver->outer.Nstate) * sizeof(double) /
				1.0E6);
}

/* --- The residual of rho, ne and J (relChange) -- ----------------- */

static double errorResidual(RHState *rh, const double *x, const double *gx)
{
	register int n;

	double r = 0.0;

	for (n = 0; n < rh->solver->outer.Nblocks; n++)
		if (rh->solver->outer.blocks[n].kind == BLOCK_RHO || rh->solver->outer.blocks[n].kind == BLOCK_NE ||
			rh->solver->outer.blocks[n].kind == BLOCK_J)
			r = MAX(r, relChange(x + rh->solver->outer.blockStart[n], gx + rh->solver->outer.blockStart[n], rh->solver->outer.blocks[n].N));
	return r;
}

/* --- log y - log y0 for the entries in the estimate, 0 where either
	   is not positive. Both logarithms are of positive numbers in
	   every lane: a vectorizing compiler may evaluate both sides of
	   the select (FPE traps, as in N-37) --         -------------- */

static void errorLogDiff(RHState *rh, const double *y, const double *y0, double *out)
{
	register int  n;
	register long i;

	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		if (!errorBlock(rh->solver->outer.blocks[n].kind)) continue;
		for (i = rh->solver->outer.blockStart[n]; i < rh->solver->outer.blockStart[n + 1]; i++)
			*out++ = (y[i] > 0.0 && y0[i] > 0.0)
						 ? log(fmax(y[i], DBL_MIN)) - log(fmax(y0[i], DBL_MIN))
						 : 0.0;
	}
}

static rh_status errorEstimate(RHState *rh, ErrorTest *t, const double *gx, double *estimate)
{
	register int  j;
	register long i;

	bool_t    Gok = TRUE;
	long      N   = errorSize(rh);
	double   *y = NULL, *gy = NULL, *D[ERROR_STEPS], e = -1.0;
	rh_status status = RH_OK;

	/* --- ERROR_STEPS plain steps from G(x) as trial points (a step
		   that fails, N-40, N-8, N-4, gives no estimate instead of
		   stopping the run). The differences of the logarithms, in
		   terms of G(x): D_j = log(y_(j+1) / G(x)) - log(y_j / G(x)).
		   Gives the estimated error of G(x), or -1, in estimate -- -- */

	for (j = 0; j < ERROR_STEPS; j++) D[j] = NULL;
	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, y, rh->solver->outer.Nstate));
	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, gy, rh->solver->outer.Nstate));
	for (j = 0; j < ERROR_STEPS; j++) RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, D[j], N));

	memcpy(y, gx, rh->solver->outer.Nstate * sizeof(double));
	for (j = 0; j < ERROR_STEPS && Gok; j++) {
		negTauReset(rh);
		negTauTrial(rh, TRUE);
		status = G_eval(rh, y, gy, &Gok);
		negTauTrial(rh, FALSE);
		if (status != RH_OK) {
			negTauReset(rh);
			goto cleanup;
		}
		t->Geval++;
		if (!Gok) break;
		errorLogDiff(rh, gy, gx, D[j]);
		memcpy(y, gy, rh->solver->outer.Nstate * sizeof(double));
	}
	negTauReset(rh);
	if (Gok) {
		/* --- D[j] holds log(y_(j+1) / G(x)): differences in place -- */

		for (j = ERROR_STEPS - 1; j > 0; j--)
			for (i = 0; i < N; i++) D[j][i] -= D[j - 1][i];
		if (mpeExtrapolate(ERROR_STEPS, N, D)) {
			e = 0.0;
			for (i = 0; i < N; i++) e = MAX(e, fabs(expm1(D[ERROR_STEPS - 1][i])));
			if (!isfinite(e)) e = -1.0;
		}
	}
	t->Nestimate++;
	*estimate = e;

cleanup:
	for (j = 0; j < ERROR_STEPS; j++) free(D[j]);
	free(y);
	free(gy);
	return status;
}

/* --- Whether the run stops at x, with dpopsmax the residual of the
	   populations: below ITER_LIMIT, and with ERROR_LIMIT an estimated
	   error below it (in stop) -- -------------------------------- */

static rh_status errorTestStop(RHState *rh, ErrorTest *t, int niter,
							   const double *x, const double *gx, double dpopsmax,
							   double iterLimit, bool_t *stop)
{
	bool_t    valid;
	double    r, e, *gy;
	rh_status status;

	*stop = FALSE;
	if (!(dpopsmax < iterLimit)) return RH_OK;
	if (t->limit <= 0.0) {
		*stop = TRUE;
		return RH_OK;
	}
	r = MAX(dpopsmax, errorResidual(rh, x, gx));
	if (!(r < t->target)) return RH_OK;

	RH_TRY(errorEstimate(rh, t, gx, &e));
	t->residual = r;
	t->estimate = e;
	if (e >= 0.0 && e < t->limit) {
		Message(rh, " -- Iteration %d: residual %.2E, estimated error %.2E <"
					" solver.error_limit\n",
				niter, r, e);

		/* --- What G sets besides the state, that of G(x) -- -------- */

		gy = NULL;
		RH_TRY(RH_MALLOC(rh, gy, rh->solver->outer.Nstate));
		status = G_eval(rh, x, gy, &valid);
		t->Geval++;
		free(gy);
		if (status != RH_OK) return status;
		*stop = TRUE;
		return RH_OK;
	}
	t->target = (e > 0.0) ? MIN(0.8 * r * t->limit / e, 0.8 * r) : 0.5 * r;
	if (e >= 0.0)
		Message(rh, " -- Iteration %d: residual %.2E, estimated error %.2E >="
					" solver.error_limit;\n    next estimate at residual %.2E\n",
				niter, r, e, t->target);
	else
		Message(rh, " -- Iteration %d: residual %.2E, no error estimate (a plain"
					" step failed,\n    or no finite limit); next estimate at"
					" residual %.2E\n",
				niter, r, t->target);
	return RH_OK;
}

/* --- The estimated error of the output gx of a run that did not
	   converge (not after a stop on request) -- ------------------- */

static rh_status errorTestFinal(RHState *rh, ErrorTest *t, const double *gx)
{
	if (t->limit <= 0.0) return RH_OK;
	return errorEstimate(rh, t, gx, &t->estimate);
}

/* --- The limits part of the convergence messages -- -------------- */

static void errorTestLimits(RHState *rh, const ErrorTest *t, char *s, size_t n, double dpopsmax,
							double iterLimit, bool_t converged)
{
	char est[32];

	if (t->limit <= 0.0) {
		snprintf(s, n, "max change %.4E %s solver.iter_limit = %.4E", dpopsmax,
				 (converged) ? "<" : ">=", iterLimit);
		return;
	}
	if (t->estimate >= 0.0)
		snprintf(est, sizeof(est), "%.2E %s", t->estimate,
				 (t->estimate < t->limit) ? "<" : ">=");
	else
		snprintf(est, sizeof(est), "unknown,");
	if (rh->options->input.iterLimit_set)
		snprintf(s, n,
				 "max change %.4E %s solver.iter_limit = %.4E,\n    estimated error %s"
				 " solver.error_limit = %.2E",
				 dpopsmax, (dpopsmax < iterLimit) ? "<" : ">=", iterLimit, est,
				 t->limit);
	else
		snprintf(s, n, "max change %.4E, estimated error %s solver.error_limit = %.2E",
				 dpopsmax, est, t->limit);
}

static void errorTestSummary(RHState *rh, const ErrorTest *t)
{
	if (t->limit <= 0.0) return;
	Message(rh, " -- solver.error_limit: %d error estimate%s, %ld G evaluations\n",
			t->Nestimate, (t->Nestimate == 1) ? "" : "s", t->Geval);
}
/* ------- end ---------------------------- errorTest.c ------------- */

/* ------- begin -------------------------- iterateAnderson.c ------- */

static const char *const extrapolateName[] = {"all", "populations", "populations_rho"};

static bool_t carriedEqual(RHState *rh, const double *x, const double *y)
{
	register int n, p;

	/* --- The carried blocks agree bit for bit -- --------------- */

	for (p = 0; p < rh->solver->outer.Ncarry; p++) {
		n = rh->solver->outer.carryBlock[p];
		if (memcmp(x + rh->solver->outer.blockStart[n], y + rh->solver->outer.blockStart[n], rh->solver->outer.blocks[n].N * sizeof(double)))
			return FALSE;
	}
	return TRUE;
}

static rh_status andersonAlloc(RHState *rh)
{
	const char    routineName[] = "iterateAnderson";
	SolverIter   *it            = &rh->solver->outer.iter;
	AndersonIter *an            = &it->anderson;
	int           m             = rh->options->input.Anderson_depth, Nsolve;

	solverIterRelease(rh);
	it->kind = SOLVER_ANDERSON;
	RH_TRY(stateInit(rh, NULL));
	/* --- x, G(x) and G of the last accepted point are full states;
		   the variables and the history cover the extrapolated blocks
		   only (ANDERSON_EXTRAPOLATE, S-11) --         -------------- */

	RH_TRY(RH_MALLOC(rh, it->x, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, an->gx, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, an->gacc, rh->solver->outer.Nstate));
	RH_TRY(setupVariables(rh, rh->options->input.Anderson_variables, rh->options->input.Anderson_extrapolate, it->x, &an->w));
	RH_TRY(RH_MALLOC(rh, an->u, rh->solver->outer.Npacked));
	RH_TRY(RH_MALLOC(rh, an->gu, rh->solver->outer.Npacked));
	RH_TRY(RH_MALLOC(rh, an->un, rh->solver->outer.Npacked));
	RH_TRY(RH_MALLOC(rh, an->valid, rh->solver->outer.Npacked));
	RH_TRY(RH_MALLOC(rh, an->validg, rh->solver->outer.Npacked));
	Nsolve = (rh->options->input.Anderson_coefficients == ANDERSON_PER_BLOCK) ? rh->solver->outer.Npack : 1; /* after setupVariables */
	RH_TRY(RH_CALLOC(rh, an->gamma, (size_t) Nsolve * (m > 0 ? m : 1)));
	RH_TRY(RH_CALLOC(rh, an->info, Nsolve));
	if ((an->a = andersonInit(rh->solver->outer.Npacked, m)) == NULL) {
		return Fail(rh, RH_E_NOMEM, routineName, "Anderson history of %ld values, depth %d: about %zu bytes", rh->solver->outer.Npacked, m,
					(size_t) rh->solver->outer.Npacked * (17 * (size_t) (m + 1) + 8 * (size_t) m + 9));
	}
	return RH_OK;
}

/* --- F-33: the angle-averaged stage of angle-dependent PRD has ended.
	   The history is of another map (the angle-averaged G): dropped, with the
	   safeguard window, and the next point is the plain step G(x), with rho of
	   every direction from the averaged one, in x and in G at the last accepted
	   point (the same vector). The state arrays follow with the next G -- */

static rh_status andersonPrdSwitch(RHState *rh, SolverIter *it)
{
	AndersonIter *an = &it->anderson;
	const size_t  N  = (size_t) rh->solver->outer.Nstate * sizeof(double);

	andersonReset(an->a, 0);
	an->a->Naccepted = 0;
	an->a->trial     = 0;
	memcpy(an->gacc, an->gx, N);
	an->haveGacc = TRUE;
	memcpy(it->x, an->gx, N);
	RH_TRY(prdFillRho(rh, it->x));
	RH_TRY(prdFillRho(rh, an->gacc));
	Message(rh, "  Anderson: history reset at the switch; plain step\n");
	return RH_OK;
}

rh_status iterateAnderson(RHState *rh, int NmaxIter, double iterLimit)
{
	const char   routineName[] = "iterateAnderson";
	register int n;

	bool_t              converged = FALSE, stopped = FALSE, Gok, stop;
	char                what[256], limits[256];
	char                line[2 * MAX_MESSAGE_LENGTH], piece[MAX_MESSAGE_LENGTH + 4];
	int                 m = rh->options->input.Anderson_depth, Nsolve, delay, t;
	long                i;
	double             *x = NULL, *gx = NULL, *gacc = NULL, *u = NULL, *gu = NULL, *un = NULL, *w = NULL, *gamma = NULL, theta;
	unsigned char      *valid = NULL, *validg = NULL;
	enum AndersonAction action;
	enum GuardResult    guard;
	AndersonOptions     opt;
	AndersonSolve      *info   = NULL;
	Anderson           *a      = NULL;
	rh_status           status = RH_OK;
	SolverIter         *it     = &rh->solver->outer.iter;
	AndersonIter       *an     = &it->anderson;
	bool_t              resume = it->active; /* the state of a solve that stopped: continue it */

	if (resume && it->kind != SOLVER_ANDERSON)
		return Fail(rh, RH_E_STATE, routineName, "The iteration state held is that of another solver");
	if (!resume) RH_TRY_GOTO(status, cleanup, andersonAlloc(rh));
	Nsolve = (rh->options->input.Anderson_coefficients == ANDERSON_PER_BLOCK) ? rh->solver->outer.Npack : 1;
	x      = it->x;
	gx     = an->gx;
	gacc   = an->gacc;
	u      = an->u;
	gu     = an->gu;
	un     = an->un;
	w      = an->w;
	gamma  = an->gamma;
	valid  = an->valid;
	validg = an->validg;
	info   = an->info;
	a      = an->a;

	opt.Nblock    = rh->solver->outer.Npack;
	opt.start     = rh->solver->outer.packStart;
	opt.per_block = (rh->options->input.Anderson_coefficients == ANDERSON_PER_BLOCK);
	opt.cond_max  = rh->options->input.Anderson_cond_max;
	opt.safeguard = rh->options->input.Anderson_safeguard;
	opt.window    = rh->options->input.Anderson_safeguard_window;
	delay         = MAX(rh->options->input.Anderson_delay, 2);

	if (!resume) {
		Message(rh, "\n -- solver.method = \"anderson\": %ld unknowns in %d blocks; PRD"
					" sub-iterations per G: %d;\n    solver.anderson.depth = %d,"
					" solver.anderson.delay = %d, solver.anderson.cond_max = %.1E,\n"
					"    solver.anderson.safeguard = %g, solver.anderson.safeguard_window = %d,\n"
					"    solver.anderson.variables = \"%s\","
					" solver.anderson.coefficients = \"%s\",\n    solver.anderson.extrapolate = \"%s\"%s:"
					" %ld unknowns in %d blocks extrapolated;\n    memory: history"
					" and variables %.1f MB, x, G(x) and G at the last accepted"
					" point %.1f MB\n",
				rh->solver->outer.Nstate, rh->solver->outer.Nblocks, (rh->model->NPRDactive > 0) ? rh->options->input.PRD_NmaxIter : 0, m,
				rh->options->input.Anderson_delay, rh->options->input.Anderson_cond_max,
				rh->options->input.Anderson_safeguard, rh->options->input.Anderson_safeguard_window,
				(rh->solver->outer.varKind == VARIABLES_LOG) ? "log" : "relative",
				(opt.per_block) ? "per_block" : "global",
				extrapolateName[rh->options->input.Anderson_extrapolate],
				rh->options->input.Anderson_extrapolate_default ? " (the default)" : "", rh->solver->outer.Npacked, rh->solver->outer.Npack,
				((3.0 * m + 7 + (rh->solver->outer.varKind == VARIABLES_RELATIVE)) * sizeof(double) + m + 4) *
					rh->solver->outer.Npacked / 1.0E6,
				3.0 * sizeof(double) * rh->solver->outer.Nstate / 1.0E6);
		/* --- Without PRD lines there is no rho to extrapolate: say so
			   when the keyword file asked for POPULATIONS_RHO, the run goes
			   on as POPULATIONS (S-11). The default (POPULATIONS_RHO in
			   every geometry, S-16) says nothing: the banner lists the extrapolated blocks -- ----- */

		if (rh->options->input.Anderson_extrapolate == EXTRAPOLATE_POPULATIONS_RHO &&
			!rh->options->input.Anderson_extrapolate_default) {
			for (n = 0; n < rh->solver->outer.Nblocks && rh->solver->outer.blocks[n].kind != BLOCK_RHO; n++);
			if (n == rh->solver->outer.Nblocks) {
				Warning(rh, routineName, "solver.anderson.extrapolate = \"populations_rho\", but there are no PRD"
										 " lines:\n the same as \"populations\"");
			}
		}
		/* --- The carried blocks, several lines if needed -- -------- */

		for (t = 0; t < rh->solver->outer.Ncarry;) {
			snprintf(line, sizeof(line), "    %s", (t == 0) ? "carried from G:" : "               ");
			do {
				snprintf(piece, sizeof(piece), " %s%s",
						 rh->solver->outer.blocks[rh->solver->outer.carryBlock[t]].name,
						 (t < rh->solver->outer.Ncarry - 1) ? ";" : "");
				strcat(line, piece); /* fits: room for the first piece, and the
										test below adds others only below 80 */
				t++;
			} while (t < rh->solver->outer.Ncarry &&
					 strlen(line) + strlen(rh->solver->outer.blocks[rh->solver->outer.carryBlock[t]].name) + 4 < 80);
			strcat(line, "\n");
			Message(rh, "%s", line);
		}
		errorTestInit(rh, &it->et);
		it->niter = 1;
	}

	/* --- A stop now (Q-52) in an evaluation of G leaves what a stop
		   between iterations leaves: G at the last accepted point, or
		   the starting point before the first iteration completes -- */

	it->active     = TRUE;
	rh->stop.armed = TRUE;
	while (it->niter <= NmaxIter) {
		RH_TRY_GOTO(status, cleanup, snapshotTake(rh, it, 0));
		if (StopAtBoundary(rh)) {
			stopped = TRUE;
			break;
		}
		RH_TRY_GOTO(status, cleanup, stageTimer(rh, 2, STAGE_START, NULL));

		/* --- The carried blocks of every point are those of G at the
			   last accepted point (S-11), checked bit for bit -- ---- */

		if (rh->solver->outer.Ncarry > 0 && an->haveGacc) {
			an->c.Ncarried++;
			if (carriedEqual(rh, x, gacc)) an->c.Ncarried_ok++;
		}

		/* --- An extrapolated point whose total opacity is negative
			   enough to overflow the formal solution is rejected like
			   one that fails the safeguard (N-40) --      -------------- */

		negTauReset(rh);
		negTauTrial(rh, a->trial);
		status = G_eval(rh, x, gx, &Gok);
		negTauTrial(rh, FALSE);
		if (status != RH_OK) {
			negTauReset(rh);
			goto cleanup;
		}
		if (!Gok) {
			negTauMessage(rh, what, sizeof(what));
			Message(rh, "\n -- Iteration %3d\n  Anderson: %s at the extrapolated point:"
						" point rejected; plain step from the last accepted point\n",
					it->niter, what);
			an->c.Nbadtrial++;
			negTauReset(rh);
			andersonRejectTrial(a);
			memcpy(x, gacc, rh->solver->outer.Nstate * sizeof(double));
			RH_TRY_GOTO(status, cleanup, stageTimer(rh, 2, STAGE_POLL, "Total Iteration"));
			it->niter++;
			continue;
		}

		it->dpopsmax = printChange(rh, it->niter, x, gx);
		setLastChange(rh, it->dpopsmax);
		it->measured   = it->niter;
		it->lastChange = it->dpopsmax;
		stop           = FALSE; /* F-33: not while angle-averaged, nor just after the switch: ERROR_LIMIT's test stays where it was */
		if (prdMayStop(rh->solver->outer.prdStage, rh->solver->outer.prdFullFrom, rh->solver->outer.prdStageIters))
			RH_TRY_GOTO(status, cleanup, errorTestStop(rh, &it->et, it->niter, x, gx, it->dpopsmax, iterLimit, &stop));
		if (stop) converged = TRUE;
		RH_TRY_GOTO(status, cleanup, stageTimer(rh, 2, STAGE_POLL, "Total Iteration"));
		if (converged) break;
		if (prdStageCheck(rh, it->niter, NmaxIter - it->niter, iterLimit)) {
			RH_TRY_GOTO(status, cleanup, andersonPrdSwitch(rh, it));
			it->niter++;
			continue;
		}
		/* --- The next point --                          -------------- */

		toVars(rh, x, u, valid);
		toVars(rh, gx, gu, validg);
		for (i = 0; i < rh->solver->outer.Npacked; i++) valid[i] &= validg[i];

		action = andersonStep(a, &opt, u, gu, valid, w, (m > 0 && it->niter >= delay),
							  un, gamma, info);
		switch (action) {
		case ANDERSON_REJECTED:
			Message(rh, "  Anderson: point rejected, |f|_W %.3E > %g x %.3E;"
						" plain step from the last accepted point\n",
					andersonNorm(rh->solver->outer.Npacked, u, gu, valid, w), opt.safeguard,
					a->fnorm_ref);
			memcpy(x, gacc, rh->solver->outer.Nstate * sizeof(double));
			break;

		case ANDERSON_EXTRAPOLATED:
			logSolve(rh, Nsolve, opt.per_block, info, a->fnorm_acc);
			memcpy(gacc, gx, rh->solver->outer.Nstate * sizeof(double));
			an->haveGacc = TRUE;
			fromVars(rh, un, gx, andersonMask(a), x);
			guard = guardTrial(rh, x, gx, NULL);
			for (t = 1, theta = 0.5; guard != GUARD_OK && t <= 2; t++, theta *= 0.5) {
				Message(rh, "  Anderson: guard: %s; step damped to %g\n",
						guardName[guard], theta);
				an->c.Ndamped++;
				andersonDamp(a, &opt, gamma, info, theta, un);
				fromVars(rh, un, gx, andersonMask(a), x);
				guard = guardTrial(rh, x, gx, NULL);
			}
			if (guard != GUARD_OK) {
				Message(rh, "  Anderson: guard: %s; plain step,"
							" history restarted\n",
						guardName[guard]);
				an->c.Nguardplain++;
				andersonAbandon(a, un);
				memcpy(x, gx, rh->solver->outer.Nstate * sizeof(double));
				break;
			}
			break;

		default: /* plain step, copied --                 -------------- */
			if (m > 0 && it->niter >= delay && andersonNcols(a) > 0)
				logSolve(rh, Nsolve, opt.per_block, info, a->fnorm_acc);
			memcpy(gacc, gx, rh->solver->outer.Nstate * sizeof(double));
			an->haveGacc = TRUE;
			memcpy(x, gx, rh->solver->outer.Nstate * sizeof(double));
			break;
		}
		it->niter++;
	}
	rh->stop.armed = FALSE;

	solveInfoSet(rh, converged ? SOLVE_CONVERGED : stopped ? SOLVE_STOPPED
														   : SOLVE_LIMIT,
				 converged ? it->niter : it->niter - 1, it->dpopsmax);
	if (converged) {
		errorTestLimits(rh, &it->et, limits, sizeof(limits), it->dpopsmax, iterLimit, TRUE);
		Message(rh, "\n -- Converged in %d iterations: %s\n", it->niter, limits);
	} else {
		/* --- The output is G of the last accepted point: the state
			   arrays may hold the image of a rejected one -- ------- */

		if (!stopped && an->haveGacc) RH_TRY_GOTO(status, cleanup, errorTestFinal(rh, &it->et, gacc));
		if (an->haveGacc) stateScatter(rh, gacc);
		if (stopped && rh->stop.checkpoint) {
			Message(rh, "\n -- Checkpoint after %d iterations\n", it->niter - 1);
		} else if (stopped) {
			Warning(rh, routineName,
					"Stopped on request%s after %d iterations:"
					" NOT CONVERGED.\n The output is not a converged"
					" solution",
					StopReasonText(rh), it->niter - 1);
		} else {
			errorTestLimits(rh, &it->et, limits, sizeof(limits), it->dpopsmax, iterLimit, FALSE);
			Warning(rh, routineName,
					"NOT CONVERGED after %d iterations: %s.\n The output"
					" is not a converged solution; increase solver.n_max_iter or"
					" see what limits convergence",
					it->niter - 1, limits);
		}
		if (!(stopped && rh->stop.checkpoint)) SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
	}
	Message(rh, " -- G evaluations: %ld\n -- Anderson: extrapolated %ld, plain %ld,"
				" rejected %ld; guard: damped %ld, plain %ld; columns dropped %ld\n",
			rh->solver->outer.Gcount, a->Nextrapolated, a->Nplain, a->Nrejected, an->c.Ndamped, an->c.Nguardplain,
			a->Ndropped);
	errorTestSummary(rh, &it->et);
	if (an->c.Nbadtrial > 0) {
		Message(rh, " -- Anderson: %ld of the rejected points were invalid trial points"
					" (negative total opacity, negative populations or non-positive PRD rho;"
					" N-40, N-8, N-4)\n",
				an->c.Nbadtrial);
	}
	if (rh->solver->outer.Ncarry > 0) {
		Message(rh, " -- Anderson: carried blocks equal to G at the last accepted"
					" point in %ld of %ld evaluations\n",
				an->c.Ncarried_ok, an->c.Ncarried);
	}

	if (rh->options->input.solve_ne == ITERATION) RH_TRY_GOTO(status, cleanup, BackgroundOfState(rh, TRUE));

cleanup:
	rh->stop.armed = FALSE;
	if (it->active && status == RH_E_STOPPED) snapshotRollback(rh, it);
	solveInfoEnd(rh, status, it->measured, it->lastChange);
	if (status == RH_E_STOPPED) stateScatter(rh, an->haveGacc ? gacc : x);
	status = refreshFinal(rh, status);

	/* --- A solve that stopped keeps its state, one that ended or
		   failed frees it -- --------------------------------------- */

	if (!(it->active && ((status == RH_OK && stopped) || status == RH_E_STOPPED))) solverIterRelease(rh);
	return status;
}
/* ------- end ---------------------------- iterateAnderson.c ------- */

/* ------- begin -------------------------- fdProduct.c ------------- */

/* --- SOLVER = NEWTON_KRYLOV (S-4 in docs/SOLVER.md): inexact Newton
	   on R(u) = s(G(s^-1(u))) - u, with GMRES (newton.c) on
	   finite-difference products of the Jacobian, Eisenstat-Walker
	   forcing and a backtracking line search guarded as Anderson's
	   steps. --                                       -------------- */

typedef struct {
	RHState             *rh;
	const double        *u, *r, *x, *w; /* base point: u, R(u), x */
	const unsigned char *mask;          /* entries in the step */
	double              *up, *xp, *gp, *gup, h;
	unsigned char       *validp;
	long                 Nprobe, Ninvalid, Nbadtrial;
	rh_status            status; /* the first failure of G in a probe */
} FDContext;

static void fdProduct(void *vctx, const double *v, double *y)
{
	register long i;

	FDContext *c  = (FDContext *) vctx;
	RHState   *rh = c->rh;
	bool_t     Gok;
	double     vnorm, eps;
	rh_status  status;

	/* --- y = (R(u + eps v) - R(u)) / eps, eps = h / ||v||_W: one G
		   evaluation. Outside the mask the probe keeps the base x: with
		   G(x) there, as a trial has, the difference would carry an
		   O(1) / eps jump. So J does not see how those entries move in a
		   trial; the line search does. A component whose probe image
		   has no value in the variables (G <= 0 in LOG) is set to 0 and
		   counted. GMRES has no way to stop: after a failure of G
		   (recorded in c->status, which iterateNewton then returns)
		   every product is zero --                      -------------- */

	if (c->status != RH_OK) {
		for (i = 0; i < rh->solver->outer.Nstate; i++) y[i] = 0.0;
		return;
	}
	vnorm = weightedNorm(rh->solver->outer.Nstate, v, c->mask, c->w);
	eps   = c->h / ((vnorm > 0.0) ? vnorm : 1.0);
	for (i = 0; i < rh->solver->outer.Nstate; i++) c->up[i] = (c->mask[i]) ? c->u[i] + eps * v[i] : 0.0;
	fromVars(rh, c->up, c->x, c->mask, c->xp);

	/* --- A probe whose total opacity is negative enough to overflow
		   (N-40) has no image: its product is zero, as for invalid
		   entries, and GMRES works with the directions it has -- --- */

	negTauReset(rh);
	negTauTrial(rh, TRUE);
	status = G_eval(rh, c->xp, c->gp, &Gok);
	if (status != RH_OK) {
		negTauTrial(rh, FALSE);
		negTauReset(rh);
		c->status = status;
		for (i = 0; i < rh->solver->outer.Nstate; i++) y[i] = 0.0;
		return;
	}
	if (!Gok) {
		negTauTrial(rh, FALSE);
		negTauReset(rh);
		c->Nprobe++;
		c->Nbadtrial++;
		for (i = 0; i < rh->solver->outer.Nstate; i++) y[i] = 0.0;
		return;
	}
	negTauTrial(rh, FALSE);
	c->Nprobe++;
	toVars(rh, c->gp, c->gup, c->validp);
	for (i = 0; i < rh->solver->outer.Nstate; i++) {
		if (!c->mask[i]) {
			y[i] = 0.0;
		} else if (!c->validp[i]) {
			y[i] = 0.0;
			c->Ninvalid++;
		} else {
			y[i] = ((c->gup[i] - c->up[i]) - c->r[i]) / eps;
		}
	}
}
/* ------- end ---------------------------- fdProduct.c ------------- */

/* ------- begin -------------------------- residualOf.c ------------ */

static double residualOf(RHState *rh, const double *x, const double *gx, double *u,
						 double *gu, unsigned char *valid,
						 unsigned char *validg, double *r, const double *w)
{
	register long i;

	/* --- u = s(x), r = s(G(x)) - u on the entries valid in both
		   (valid on return), 0 elsewhere; returns ||r||_W -- ------ */

	toVars(rh, x, u, valid);
	toVars(rh, gx, gu, validg);
	for (i = 0; i < rh->solver->outer.Nstate; i++) {
		valid[i] &= validg[i];
		r[i] = (valid[i]) ? gu[i] - u[i] : 0.0;
	}
	return weightedNorm(rh->solver->outer.Nstate, r, valid, w);
}
/* ------- end ---------------------------- residualOf.c ------------ */

/* ------- begin -------------------------- iterateNewton.c --------- */

static rh_status newtonAlloc(RHState *rh)
{
	const char  routineName[] = "iterateNewton";
	SolverIter *it            = &rh->solver->outer.iter;
	NewtonIter *nw            = &it->newton;
	int         k             = rh->options->input.Newton_krylov_max;

	solverIterRelease(rh);
	it->kind = SOLVER_NEWTON_KRYLOV;
	RH_TRY(stateInit(rh, NULL));
	RH_TRY(RH_MALLOC(rh, it->x, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->gx, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->u, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->gu, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->r, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->d, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->xt, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->gt, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->ut, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->gut, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->rt, rh->solver->outer.Nstate));
	RH_TRY(setupVariables(rh, rh->options->input.Newton_variables, EXTRAPOLATE_ALL, it->x, &nw->w));
	RH_TRY(RH_MALLOC(rh, nw->valid, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->validg, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->validt, rh->solver->outer.Nstate));
	RH_TRY(RH_MALLOC(rh, nw->validgt, rh->solver->outer.Nstate));
	if ((nw->gm = gmresInit(rh->solver->outer.Nstate, k)) == NULL) {
		return Fail(rh, RH_E_NOMEM, routineName, "GMRES basis of %ld values, %d vectors: %zu bytes", rh->solver->outer.Nstate, k + 1,
					(size_t) rh->solver->outer.Nstate * (size_t) (k + 1) * sizeof(double));
	}
	return RH_OK;
}

/* --- F-33: at the base point (x, gx), after its error test: the
	   angle-averaged stage of angle-dependent PRD may end. rho of every
	   direction from the averaged one, in x and gx; the step that follows
	   is the plain one (G of the base point, no Krylov), after which the
	   forcing starts again (rnorm_prev = 0). The budget counts G evaluations, so a switch needs
	   one left. A stop during that evaluation resumes from the filled pair
	   (the one step after it is then not the Newton step of that G) -- */

static rh_status newtonPrdSwitch(RHState *rh, NewtonIter *nw, int NmaxIter, double iterLimit, bool_t *toFull)
{
	SolverIter *it = &rh->solver->outer.iter;

	*toFull = FALSE;
	if (nw->s.Neval >= NmaxIter || !prdStageCheck(rh, it->niter, NmaxIter - (int) nw->s.Neval, iterLimit)) return RH_OK;
	RH_TRY(prdFillRho(rh, it->x));
	RH_TRY(prdFillRho(rh, nw->gx));
	*toFull = TRUE;
	Message(rh, "  Newton: the PRD stage ended; plain step, the forcing starts again\n");
	return RH_OK;
}

rh_status iterateNewton(RHState *rh, int NmaxIter, double iterLimit)
{
	const char routineName[] = "iterateNewton";

	bool_t converged = FALSE, stopped = FALSE, accepted, Gok, stop, toFull = FALSE;
	char   limits[256];
	int    k = rh->options->input.Newton_krylov_max, kmax, nback, Nhalve, n, ninf,
		Nreason[GUARD_NRESULT], Nbadtrial = 0;
	long    i;
	double *x = NULL, *gx = NULL, *u = NULL, *gu = NULL, *r = NULL, *d = NULL, *xt = NULL, *gt = NULL, *ut = NULL, *gut = NULL, *rt = NULL, *w = NULL;
	double  rnorm, rtnorm, dinf,
		lambda, h = sqrt(rh->options->input.Newton_noise);
	unsigned char   *valid = NULL, *validg = NULL, *validt = NULL, *validgt = NULL;
	enum GuardResult guard;
	GmresResult      gres;
	FDContext        ctx;
	Gmres           *gm     = NULL;
	rh_status        status = RH_OK;
	SolverIter      *it     = &rh->solver->outer.iter;
	NewtonIter      *nw     = &it->newton;
	bool_t           resume = it->active; /* the state of a solve that stopped: continue it */

	if (resume && it->kind != SOLVER_NEWTON_KRYLOV)
		return Fail(rh, RH_E_STATE, routineName, "The iteration state held is that of another solver");
	if (!resume) RH_TRY_GOTO(status, cleanup, newtonAlloc(rh));
	x       = it->x;
	gx      = nw->gx;
	u       = nw->u;
	gu      = nw->gu;
	r       = nw->r;
	d       = nw->d;
	xt      = nw->xt;
	gt      = nw->gt;
	ut      = nw->ut;
	gut     = nw->gut;
	rt      = nw->rt;
	w       = nw->w;
	valid   = nw->valid;
	validg  = nw->validg;
	validt  = nw->validt;
	validgt = nw->validgt;
	gm      = nw->gm;

	/* --- The probes of fdProduct use the trial buffers: they are
		   never alive at the same time --              -------------- */

	ctx.rh        = rh;
	ctx.u         = u;
	ctx.r         = r;
	ctx.x         = x;
	ctx.w         = w;
	ctx.mask      = valid;
	ctx.up        = ut;
	ctx.xp        = xt;
	ctx.gp        = gt;
	ctx.gup       = gut;
	ctx.validp    = validgt;
	ctx.h         = h;
	ctx.Nprobe    = 0;
	ctx.Ninvalid  = nw->s.Ninvalid;
	ctx.Nbadtrial = nw->s.NbadProbe;
	ctx.status    = RH_OK;

	if (!resume) {
		Message(rh, "\n -- solver.method = \"newton_krylov\": %ld unknowns in %d blocks; PRD"
					" sub-iterations per G: %d;\n    solver.newton.variables = \"%s\","
					" solver.newton.noise = %.2E (finite-difference step h = %.2E),\n"
					"    solver.newton.krylov_max = %d (no restart), solver.newton.eta_max = %g;\n"
					"    forcing: Eisenstat-Walker choice 2, gamma = %g, alpha = %g,"
					" safeguard above %g,\n    floor 0.5 x solver.iter_limit / |R|_W;"
					" line search: lambda = 1 ... 1/%d, Armijo %.0E;\n"
					"    solver.n_max_iter caps G evaluations; memory %.1f MB\n",
				rh->solver->outer.Nstate, rh->solver->outer.Nblocks, (rh->model->NPRDactive > 0) ? rh->options->input.PRD_NmaxIter : 0,
				(rh->solver->outer.varKind == VARIABLES_LOG) ? "log" : "relative", rh->options->input.Newton_noise,
				h, k, rh->options->input.Newton_eta_max, NEWTON_EW_GAMMA, NEWTON_EW_ALPHA,
				NEWTON_EW_SAFE, 1 << NEWTON_N_BACKTRACK, NEWTON_ARMIJO,
				((k + 1.0 + 12 + (rh->solver->outer.varKind == VARIABLES_RELATIVE)) * sizeof(double) + 4) *
					rh->solver->outer.Nstate / 1.0E6);

		errorTestInit(rh, &it->et);
	}

	/* --- A stop now (Q-52) in an evaluation of G (a probe, a trial
		   of the line search, a base point) leaves what a stop between
		   steps leaves: G of the last base point, or the starting
		   point before the first one completes --       -------------- */

	it->active     = TRUE;
	rh->stop.armed = TRUE;

	/* --- The first base point (not one that stopped before it was
		   evaluated and goes on) --                   -------------- */

	if (nw->s.Nbase == 0) {
		RH_TRY_GOTO(status, cleanup, snapshotTake(rh, it, 0));
		RH_TRY_GOTO(status, cleanup, G_eval(rh, x, gx, &Gok));
		nw->s.Neval++;
		nw->s.Nbase++;
		it->niter = 1;
	}
	for (;;) {
		/* --- The head of the loop (the change and the error test of
			   the base point) is done once: a continuation after a
			   stop that came after it goes on from the stop -- ----- */

		if (!nw->s.headDone) {
			RH_TRY_GOTO(status, cleanup, snapshotTake(rh, it, 0));
			it->dpopsmax = printChange(rh, it->niter, x, gx);
			setLastChange(rh, it->dpopsmax);
			stop = FALSE; /* F-33: as in iterateAnderson */
			if (prdMayStop(rh->solver->outer.prdStage, rh->solver->outer.prdFullFrom, rh->solver->outer.prdStageIters))
				RH_TRY_GOTO(status, cleanup, errorTestStop(rh, &it->et, it->niter, x, gx, it->dpopsmax, iterLimit, &stop));
			if (stop) {
				converged = TRUE;
				break;
			}
			RH_TRY_GOTO(status, cleanup, newtonPrdSwitch(rh, nw, NmaxIter, iterLimit, &toFull));
			nw->s.headDone = TRUE;
		}
		RH_TRY_GOTO(status, cleanup, snapshotTake(rh, it, 1));
		if (StopAtBoundary(rh)) {
			stopped = TRUE;
			break;
		}
		if (nw->s.Neval >= NmaxIter) break;

		/* --- Newton step: J d = -R by GMRES, at most k products and
			   one evaluation left for the line search -- ---------- */

		RH_TRY_GOTO(status, cleanup, stageTimer(rh, 2, STAGE_START, NULL));
		rnorm     = residualOf(rh, x, gx, u, gu, valid, validg, r, w);
		nw->s.eta = newtonForcing(nw->s.Nsteps == 0, nw->s.eta, rnorm, nw->s.rnorm_prev,
								  rh->options->input.Newton_eta_max,
								  (it->et.limit > 0.0) ? MIN(iterLimit, it->et.target) : iterLimit);
		kmax      = (toFull) ? 0 : (int) MIN((long) k, NmaxIter - nw->s.Neval - 1); /* F-33: toFull takes the plain step below */
		for (i = 0; i < rh->solver->outer.Nstate; i++) rt[i] = -r[i];
		memset(&gres, 0, sizeof(gres));
		gres.rnorm0 = gres.rnorm = rnorm;
		memset(d, 0, rh->solver->outer.Nstate * sizeof(double));
		if (kmax >= 1) {
			ctx.Nprobe = 0;
			gres       = gmresSolve(gm, fdProduct, &ctx, rt, valid, w, kmax, nw->s.eta * rnorm, d);
			nw->s.Neval += ctx.Nprobe;
			nw->s.Nkrylov += ctx.Nprobe;
			if (ctx.status != RH_OK) {
				status = ctx.status;
				goto cleanup;
			}
		}
		nw->s.Nsteps++;

		/* --- Backtracking on ||R||_W, the guard before every trial,
			   the plain step if no lambda is accepted -- ---------- */

		accepted  = FALSE;
		Nhalve    = 0;
		Nbadtrial = 0;
		memset(Nreason, 0, sizeof(Nreason));
		dinf = 0.0;
		ninf = 0;
		for (n = 0; n < rh->solver->outer.Nblocks; n++)
			for (i = rh->solver->outer.blockStart[n]; i < rh->solver->outer.blockStart[n + 1]; i++)
				if (valid[i] && fabs(d[i]) > dinf) {
					dinf = fabs(d[i]);
					ninf = n;
				}
		lambda = 1.0;
		rtnorm = 0.0;
		if (kmax >= 1 && gres.Niter > 0) {
			for (nback = 0; nback <= NEWTON_N_BACKTRACK && nw->s.Neval < NmaxIter;
				 nback++, lambda *= 0.5) {
				guard = GUARD_OK;
				for (n = 0; n < rh->solver->outer.Nblocks; n++)
					for (i = rh->solver->outer.blockStart[n]; i < rh->solver->outer.blockStart[n + 1]; i++) {
						ut[i] = (valid[i]) ? u[i] + lambda * d[i] : 0.0;
						if (rh->solver->outer.varKind == VARIABLES_LOG && rh->solver->outer.blocks[n].kind != BLOCK_J20 &&
							ut[i] > LOG_DBL_MAX)
							guard = GUARD_NONFINITE; /* exp would overflow */
					}
				if (guard == GUARD_OK) {
					fromVars(rh, ut, gx, valid, xt);
					guard = guardTrial(rh, xt, gx, x);
				}
				if (guard != GUARD_OK) {
					Nhalve++;
					nw->s.Nguard++;
					Nreason[guard]++;
					continue;
				}
				negTauReset(rh);
				negTauTrial(rh, TRUE);
				status = G_eval(rh, xt, gt, &Gok);
				negTauTrial(rh, FALSE);
				if (status != RH_OK) {
					negTauReset(rh);
					goto cleanup;
				}
				nw->s.Neval++;
				if (!Gok) { /* negative opacity (N-40): halve */
					Nhalve++;
					nw->s.Nguard++;
					Nbadtrial++;
					negTauReset(rh);
					continue;
				}
				nw->s.Nline++;
				rtnorm = residualOf(rh, xt, gt, ut, gut, validt, validgt, rt, w);

				/* --- Both norms over the same entries: a trial that
					   loses one of the base's (G(trial) <= 0 in LOG)
					   is not accepted, or dropping it could pass --  */

				for (i = 0; i < rh->solver->outer.Nstate; i++)
					if (valid[i] && !validt[i]) break;
				if (i < rh->solver->outer.Nstate) {
					nw->s.Nlost++;
					continue;
				}
				if (rtnorm <= (1.0 - NEWTON_ARMIJO * lambda) * rnorm) {
					accepted = TRUE;
					break;
				}
			}
		}
		if (accepted) {
			Message(rh, "  Newton step %ld: |R|_W %.3E, eta %.2E; GMRES %d products,"
						" |R + J d|_W %.3E%s;\n  |d|_max %.2E (%s); lambda %g"
						" (guard halvings %d: %d not finite, %d negative, %d invalid trial),"
						" |R(trial)|_W %.3E; G evaluations %ld\n",
					nw->s.Nsteps, rnorm, nw->s.eta, gres.Niter, gres.rnorm,
					(gres.breakdown) ? " (invariant space)" : "", dinf,
					rh->solver->outer.blocks[ninf].name, lambda, Nhalve, Nreason[GUARD_NONFINITE],
					Nreason[GUARD_NEGATIVE], Nbadtrial, rtnorm, nw->s.Neval);
			memcpy(x, xt, rh->solver->outer.Nstate * sizeof(double));
			memcpy(gx, gt, rh->solver->outer.Nstate * sizeof(double));
		} else {
			Message(rh, "  Newton step %ld: |R|_W %.3E, eta %.2E; GMRES %d products,"
						" |R + J d|_W %.3E%s;\n  |d|_max %.2E (%s); no lambda accepted"
						" (guard halvings %d: %d not finite, %d negative, %d invalid trial):"
						" plain step; G evaluations %ld\n",
					nw->s.Nsteps, rnorm, nw->s.eta, gres.Niter, gres.rnorm,
					(gres.breakdown) ? " (invariant space)" : "", dinf,
					rh->solver->outer.blocks[ninf].name, Nhalve, Nreason[GUARD_NONFINITE],
					Nreason[GUARD_NEGATIVE], Nbadtrial, nw->s.Neval);
			nw->s.Nplain++;
			if (nw->s.Neval >= NmaxIter) {

				/* --- The last evaluation was a probe or a rejected
					   trial: one more at the base point (G is
					   deterministic, so gx does not change) makes what
					   G sets besides the state agree with the output,
					   one evaluation past the cap -- ------------- */

				RH_TRY_GOTO(status, cleanup, G_eval(rh, x, gx, &Gok));
				nw->s.Neval++;
				nw->s.Nrestore++;
				RH_TRY_GOTO(status, cleanup, stageTimer(rh, 2, STAGE_POLL, "Newton step"));
				break;
			}
			/* --- The new base point is G at the old one: G of it is evaluated
				   into the trial buffer first, so that a stop now leaves x
				   and gx the base point they were -- ------------------ */

			RH_TRY_GOTO(status, cleanup, G_eval(rh, gx, gt, &Gok));
			memcpy(x, gx, rh->solver->outer.Nstate * sizeof(double));
			memcpy(gx, gt, rh->solver->outer.Nstate * sizeof(double));
			nw->s.Neval++;
			nw->s.Nbase++;
		}
		nw->s.rnorm_prev = (toFull) ? 0.0 : rnorm; /* F-33: the forcing of the angle-dependent map starts again */
		toFull           = FALSE;
		RH_TRY_GOTO(status, cleanup, stageTimer(rh, 2, STAGE_POLL, "Newton step"));
		nw->s.headDone = FALSE;
		it->niter++;
	}
	rh->stop.armed = FALSE;

	/* --- The output is G of the last base point. After the error
		   estimate of a run that did not converge, G there again, for
		   what G sets besides the state -- -------------------------- */

	if (!converged && !stopped && it->et.limit > 0.0) {
		RH_TRY_GOTO(status, cleanup, errorTestFinal(rh, &it->et, gx));
		RH_TRY_GOTO(status, cleanup, G_eval(rh, x, gx, &Gok));
		it->et.Geval++;
	}
	stateScatter(rh, gx);
	solveInfoSet(rh, converged ? SOLVE_CONVERGED : stopped ? SOLVE_STOPPED
														   : SOLVE_LIMIT,
				 it->niter, it->dpopsmax);
	if (converged) {
		errorTestLimits(rh, &it->et, limits, sizeof(limits), it->dpopsmax, iterLimit, TRUE);
		Message(rh, "\n -- Converged at base point %d: %s\n", it->niter, limits);
	} else {
		if (stopped && rh->stop.checkpoint) {
			Message(rh, "\n -- Checkpoint after %ld G evaluations\n", nw->s.Neval);
		} else if (stopped) {
			Warning(rh, routineName,
					"Stopped on request%s after %ld G"
					" evaluations: NOT CONVERGED.\n The output is not a"
					" converged solution",
					StopReasonText(rh), nw->s.Neval);
		} else {
			errorTestLimits(rh, &it->et, limits, sizeof(limits), it->dpopsmax, iterLimit, FALSE);
			Warning(rh, routineName,
					"NOT CONVERGED after %ld G evaluations"
					" (solver.n_max_iter = %d): %s.\n The output is not a converged"
					" solution; increase solver.n_max_iter or see what limits"
					" convergence",
					nw->s.Neval, NmaxIter, limits);
		}
		if (!(stopped && rh->stop.checkpoint)) SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
	}
	Message(rh, " -- G evaluations: %ld\n -- Newton: steps %ld, G evaluations base %ld,"
				" Krylov %ld, line search %ld (lost an entry %ld); plain steps %ld;"
				" guard halvings %ld; invalid probe entries %ld; restoring %ld\n",
			nw->s.Neval, nw->s.Nsteps, nw->s.Nbase, nw->s.Nkrylov, nw->s.Nline, nw->s.Nlost, nw->s.Nplain, nw->s.Nguard,
			ctx.Ninvalid, nw->s.Nrestore);
	errorTestSummary(rh, &it->et);
	if (ctx.Nbadtrial > 0) {
		Message(rh, " -- Newton: %ld Jacobian probes were invalid trial points (negative"
					" total opacity, populations or PRD rho, N-40, N-8, N-4) and gave a zero product\n",
				ctx.Nbadtrial);
	}

	if (rh->options->input.solve_ne == ITERATION) RH_TRY_GOTO(status, cleanup, BackgroundOfState(rh, TRUE));

cleanup:
	rh->stop.armed = FALSE;
	if (it->active) {
		nw->s.Ninvalid  = ctx.Ninvalid;
		nw->s.NbadProbe = ctx.Nbadtrial;
		if (status == RH_E_STOPPED) snapshotRollback(rh, it);
	}
	solveInfoEnd(rh, status, it->niter, it->dpopsmax);
	if (status == RH_E_STOPPED) stateScatter(rh, (nw->s.Nbase > 0) ? gx : x);
	status = refreshFinal(rh, status);

	/* --- A solve that stopped keeps its state, one that ended or
		   failed frees it -- --------------------------------------- */

	if (!(it->active && ((status == RH_OK && stopped) || status == RH_E_STOPPED))) solverIterRelease(rh);
	return status;
}
/* ------- end ---------------------------- iterateNewton.c --------- */

/* ------- begin -------------------------- solverIterPrepare.c ----- */

/* --- The state of a fresh solve for the solver of the options (the
	   allocation of the prologues of the three solvers), not active: what
	   a restore (checkpoint.c) fills in before it makes the solve go on -- */

rh_status solverIterPrepare(RHState *rh)
{
	rh_status status;

	switch (rh->options->input.solver) {
	case SOLVER_FIXED_POINT:
		status = fixedAlloc(rh);
		break;
	case SOLVER_ANDERSON:
		status = andersonAlloc(rh);
		break;
	case SOLVER_NEWTON_KRYLOV:
		status = newtonAlloc(rh);
		break;
	default:
		return Fail(rh, RH_E_INPUT, "solverIterPrepare", "solver.method = \"ng\" has no iteration state to restore: a checkpoint is of \"anderson\", \"newton_krylov\" or \"fixed_point\"");
	}
	if (status != RH_OK) solverIterRelease(rh);
	return status;
}
/* ------- end ---------------------------- solverIterPrepare.c ----- */
