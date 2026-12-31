/* ------- file: -------------------------- prdstage.c -------------

	   Angle-dependent PRD (prd.angle_dependence = "full") that starts
	   angle-averaged and switches to the angle-dependent treatment near
	   convergence (F-33, prd.angle_switch X).

	   A build of the angle-dependent redistribution weights costs
	   seconds to minutes per line, the angle-averaged ones a few
	   hundredths of a second, and the first iterations of a solve move
	   the populations by large amounts, so the weights built then are
	   used for little. The solve starts with PRDScatter (rho per
	   wavelength, the averaged weights) and switches, after the first
	   completed iteration whose change measure r is below X times
	   ITER_LIMIT, to PRDAngleScatter (rho per wavelength and direction).
	   From then on the run is what it was before F-33. The stage lives
	   in rh->solver->outer (prdStage); outside a fresh Iterate it is
	   FULL, so everything that is not the iteration (the initial
	   scattering, ray mode, the final formal solution, the writers) sees
	   the configured treatment.

	   The switch drops the weights (the averaged and the angle weights
	   are different data in the same store), clears the Ng history of
	   rho, and fills rho of every direction from the averaged rho of its
	   wavelength; the solver then restarts its history (the callers).
	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "accelerate.h"
#include "error.h"
#include "inputs.h"
#include "state.h"

/* ------- begin -------------------------- prdStageWanted.c -------- */

/* --- Whether a fresh solve starts angle-averaged: angle-dependent PRD
	   (full), X > 0, and not prd.xrd (the subordinate lines of PRDScatter
	   would make the averaged stage another physics) nor a start from
	   OLD_J (the restored Imu, the angle rho and weights are there) -- */

bool_t prdStageWanted(bool_t full, double X, bool_t xrd, bool_t oldJ)
{
	return full && X > 0.0 && !xrd && !oldJ;
}
/* ------- end ---------------------------- prdStageWanted.c -------- */

/* ------- begin -------------------------- prdSwitchDecision.c ----- */

/* --- After a completed iteration of the averaged stage: whether to
	   switch, and why. r is the change measure of the iteration
	   (rValid: there is one), iterLimit is ITER_LIMIT, stageIters the
	   iterations measured in the stage including this one, itersLeft
	   the iterations (G evaluations for NEWTON_KRYLOV) that the limit
	   leaves after this one. The switch is forced when the stage has
	   lasted PRD_STAGE_MAX_ITERS iterations, or fewer than
	   PRD_STAGE_ROOM remain so that the angle-dependent stage has room -- */

int prdSwitchDecision(double r, bool_t rValid, double X, double iterLimit, int stageIters, int itersLeft)
{
	if (rValid && r < X * iterLimit) return PRD_SWITCH_RESIDUAL;
	if (stageIters >= PRD_STAGE_MAX_ITERS) return PRD_SWITCH_FORCED_ITERS;
	if (itersLeft < PRD_STAGE_ROOM) return PRD_SWITCH_FORCED_ROOM;
	return PRD_SWITCH_NONE;
}
/* ------- end ---------------------------- prdSwitchDecision.c ----- */

/* ------- begin -------------------------- prdMayStop.c ------------ */

/* --- Whether the change measure of the iteration that just completed
	   may declare the run converged. Not while angle-averaged, and, in a
	   run that switched, not before PRD_STAGE_MIN_FULL iterations of the
	   angle-dependent stage have been measured (this one included): the
	   populations hardly move in the first iterations after a switch,
	   while rho has not reacted yet, and the change measure is blind to
	   rho (three moving runs stopped there with I wrong by 5-7 %).
	   fullFrom <= 1: not staged (0 not angle-dependent, 1 from the start) -- */

bool_t prdMayStop(int stage, int fullFrom, int stageIters)
{
	return stage == PRD_STAGE_FULL && (fullFrom <= 1 || stageIters >= PRD_STAGE_MIN_FULL);
}
/* ------- end ---------------------------- prdMayStop.c ------------ */

/* ------- begin -------------------------- prdAngleNow.c ----------- */

/* --- Whether the PRD sub-iterations of this moment are the
	   angle-dependent ones (PRDAngleScatter) -- ------------------- */

bool_t prdAngleNow(RHState *rh)
{
	return rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP && rh->solver->outer.prdStage == PRD_STAGE_FULL;
}
/* ------- end ---------------------------- prdAngleNow.c ----------- */

/* ------- begin -------------------------- prdStageBegin.c --------- */

/* --- At the start of Iterate: the stage of a fresh solve. A solve that
	   continues a stopped one (resume) keeps the state it stopped in -- */

void prdStageBegin(RHState *rh, bool_t resume)
{
	const InputData *in = &rh->options->input;

	if (resume) return;
	rh->solver->outer.prdStage      = PRD_STAGE_FULL;
	rh->solver->outer.prdFullFrom   = 0;
	rh->solver->outer.prdStageIters = 0;
	if (rh->model->NPRDactive <= 0 || in->PRD_angle_dep != PRD_ANGLE_DEP) return;

	if (prdStageWanted(TRUE, in->PRD_angle_switch, in->XRD, in->startJ == OLD_J)) {
		rh->solver->outer.prdStage = PRD_STAGE_AVERAGED;
		Message(rh, " PRD: angle-dependent PRD starts angle-averaged, switching when the change < prd.angle_switch = %g x solver.iter_limit\n",
				in->PRD_angle_switch);
		return;
	}
	rh->solver->outer.prdFullFrom = 1;
	if (in->PRD_angle_switch > 0.0)
		Message(rh, " PRD: angle-dependent from the start (%s)\n", (in->XRD) ? "prd.xrd = true" : "restart.j = true");
}
/* ------- end ---------------------------- prdStageBegin.c --------- */

/* ------- begin -------------------------- prdStageMeasured.c ------ */

/* --- An iteration completed with the change measure r (the value
	   compared with ITER_LIMIT): for the next profile refresh (F-31),
	   and the count of the stage -- ----------------------------- */

void prdStageMeasured(RHState *rh, double r)
{
	rh->solver->outer.rLast  = r;
	rh->solver->outer.rValid = TRUE;
	rh->solver->outer.prdStageIters++;
}
/* ------- end ---------------------------- prdStageMeasured.c ------ */

/* ------- begin -------------------------- prdFillRho.c ------------ */

/* --- Rho of the lines of one PRD line: rows 0 ... Nlambda - 1 hold the
	   angle-averaged rho; every row of a direction (the rows of the
	   angle-dependent layout overlap them) gets the row of its
	   wavelength -- --------------------------------------------- */

static rh_status fillLine(RHState *rh, const AtomicLine *line, double *base)
{
	const long Ns = rh->atmos->Nspace, Nr = rh->model->rays.Nrays;
	double    *avg = NULL;
	long       la, mu, td;

	RH_TRY(RH_MALLOC(rh, avg, (size_t) line->Nlambda * (size_t) Ns));
	memcpy(avg, base, (size_t) line->Nlambda * (size_t) Ns * sizeof(double));
	for (la = 0; la < line->Nlambda; la++)
		for (mu = 0; mu < Nr; mu++)
			for (td = 0; td < 2; td++) memcpy(base + (size_t) (2 * (Nr * la + mu) + td) * (size_t) Ns, avg + (size_t) la * (size_t) Ns, (size_t) Ns * sizeof(double));
	free(avg);
	return RH_OK;
}

/* --- ... for every PRD line: in the arrays of the lines (x == NULL), or
	   in the rho blocks of the state vector x, which stateInit made
	   in the order of the active atoms and their PRD lines -- ------- */

rh_status prdFillRho(RHState *rh, double *x)
{
	int  nact, kr, n = 0;
	long Nb = rh->solver->outer.Nblocks;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		Atom *atom = rh->model->activeatoms[nact];

		for (kr = 0; kr < atom->Nline; kr++) {
			AtomicLine *line = atom->line + kr;
			double     *base;

			if (!line->PRD) continue;
			if (x == NULL)
				base = lineState(rh, line)->rho_prd[0];
			else {
				while (n < Nb && rh->solver->outer.blocks[n].kind != BLOCK_RHO) n++;
				if (n >= Nb) return Fail(rh, RH_E_STATE, "prdFillRho", "No rho block for line %d of atom %s", kr, atom->ID);
				base = x + rh->solver->outer.blockStart[n++];
			}
			RH_TRY(fillLine(rh, line, base));
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- prdFillRho.c ------------ */

/* ------- begin -------------------------- prdStageSwitch.c -------- */

/* --- The weights of the averaged stage are dropped (the angle
	   weights are built from the first angle-dependent sub-iteration
	   on) and the Ng history of rho, which is of another map -- ------ */

static void dropAveragedState(RHState *rh)
{
	int nact, kr;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		Atom *atom = rh->model->activeatoms[nact];

		for (kr = 0; kr < atom->Nline; kr++) {
			AtomicLine *line = atom->line + kr;

			if (!line->PRD) continue;
			PRDWeightsDrop(rh, line);
			NgFreeClear(rh, &lineState(rh, line)->Ng_prd);
		}
	}
}

/* --- After the completed iteration niter (itersLeft iterations
	   remain): whether the averaged stage ends. If it does, the stage is
	   FULL from the next iteration (the log says why), and the caller
	   fills rho (prdFillRho) and restarts the history of its solver -- */

bool_t prdStageCheck(RHState *rh, int niter, int itersLeft, double iterLimit)
{
	SolverState *o = &rh->solver->outer;
	const double X = rh->options->input.PRD_angle_switch;
	int          why;

	if (o->prdStage != PRD_STAGE_AVERAGED) return FALSE;
	why = prdSwitchDecision(o->rLast, o->rValid, X, iterLimit, o->prdStageIters, itersLeft);
	if (why == PRD_SWITCH_NONE) return FALSE;

	if (why == PRD_SWITCH_RESIDUAL)
		Message(rh, " PRD: angle-dependent from iteration %d (change r = %.4E < prd.angle_switch * solver.iter_limit = %.4E)\n", niter + 1, o->rLast, X * iterLimit);
	else if (why == PRD_SWITCH_FORCED_ITERS)
		Message(rh, " PRD: angle-dependent from iteration %d (forced: %d iterations angle-averaged; change r = %.4E, prd.angle_switch * solver.iter_limit = %.4E)\n", niter + 1,
				o->prdStageIters, o->rLast, X * iterLimit);
	else
		Message(rh, " PRD: angle-dependent from iteration %d (forced: %d iterations left; change r = %.4E, prd.angle_switch * solver.iter_limit = %.4E)\n", niter + 1, itersLeft, o->rLast,
				X * iterLimit);
	dropAveragedState(rh);
	o->prdStage      = PRD_STAGE_FULL;
	o->prdFullFrom   = niter + 1;
	o->prdStageIters = 0;
	return TRUE;
}
/* ------- end ---------------------------- prdStageSwitch.c -------- */

/* ------- begin -------------------------- prdStageEnd.c ----------- */

/* --- At the end of Iterate, whatever the outcome. A solve that stopped
	   and can go on keeps its stage. Any other leaves FULL: a solve that
	   ended while angle-averaged (the limit came too soon, a failure)
	   gets the angle rho from the averaged one, and its weights are
	   dropped, so that the final formal solution and the output are
	   those of the configured treatment. Returns status, or the failure
	   of the fill if status is RH_OK -- -------------------------- */

rh_status prdStageEnd(RHState *rh, rh_status status)
{
	SolverState *o      = &rh->solver->outer;
	rh_status    filled = RH_OK;

	if (o->iter.active) return status;
	if (o->prdStage == PRD_STAGE_AVERAGED) {
		Message(rh, " PRD: the solve ended while angle-averaged; angle-dependent rho from the averaged one\n");
		o->prdFullFrom = rh->solver->outer.info.niter + 1;
		dropAveragedState(rh);
		if (status == RH_OK) filled = prdFillRho(rh, NULL); /* after a failure the output is moot */
	}
	o->prdStage      = PRD_STAGE_FULL;
	o->prdStageIters = 0;
	return (status == RH_OK) ? filled : status;
}
/* ------- end ---------------------------- prdStageEnd.c ----------- */

/* ------- begin -------------------------- ngHistoriesRestart.c ---- */

/* --- The Ng histories of the populations start again from the
	   populations as they are: atoms and molecules, as at the start of
	   the solvers with Ng (and after a scaled iteration of
	   collisional relaxation) -- ---------------------------------- */

rh_status ngHistoriesRestart(RHState *rh)
{
	int nact, Ngorder;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		Atom *atom = rh->model->activeatoms[nact];

		NgFreeClear(rh, &atomState(rh, atom)->Ng_n);
		RH_TRY(NgInit(rh, atom->Nlevel * rh->atmos->Nspace, rh->options->input.Ngdelay, rh->options->input.Ngorder, rh->options->input.Ngperiod, atomState(rh, atom)->n[0], &atomState(rh, atom)->Ng_n));
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		Molecule *molecule = rh->model->activemols[nact];

		Ngorder = (rh->options->input.accelerate_mols) ? rh->options->input.Ngorder : 0;
		NgFreeClear(rh, &moleculeState(rh, molecule)->Ng_nv);
		RH_TRY(NgInit(rh, molecule->Nv * rh->atmos->Nspace, rh->options->input.Ngdelay, Ngorder, rh->options->input.Ngperiod, moleculeState(rh, molecule)->nv[0], &moleculeState(rh, molecule)->Ng_nv));
	}
	return RH_OK;
}
/* ------- end ---------------------------- ngHistoriesRestart.c ---- */
