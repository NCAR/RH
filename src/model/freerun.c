/* ------- file: -------------------------- freerun.c ---------------

	   The free path of a run (Q-68, phase 4 of the library track,
	   docs/LIBRARY.md 3.2 and 6.3): the three parts of a run and what
	   each one owns, freed in the order solver, atmosphere, model (a
	   model outlives its solvers), then the static tables.

		 solver      RHSolver: the arrays computed for an atmosphere or
					 iterated (J, I, Jgas and the PRD tables, the
					 per-atom solver records, the background records
					 and flags, the opacity pool and its buffers, the
					 background-scattering and solver work arrays)
		 atmosphere  RHAtmos: the fields of one column (T, n_e,
					 v_turb, n_H, B); its grid is freed by freeGrid
		 model       RHModel: atoms, molecules, elements, Kurucz lines
					 and tables, the wavelength grid, the active sets
					 and the rays
		 tables      RHTables: the physics tables the program read (Q-74)

	   The model, the tables and the options are shared and reference
	   counted (Q-85 a4): freeRun drops the state's references, and the
	   last holder of each frees it.

	   Here freeSolver and freeRun; freeAtmosphere, freeModel and
	   freeTables are in atmosmodel.c, so that a program without a
	   solver (a client that does not solve) links without it. The geometry belongs to
	   the program (its operations are compiled into each one) and is
	   freed by the geometry's freeGeometry, before freeRun: it counts
	   the stencils by the model's rays. The struct layout follows the
	   parts (RHState: model, atmos, solver): each function frees the
	   fields of its part. The solver's per-atom records are made by
	   solverSetup (Q-85 a4; the model build made them before,
	   docs/changes/Q-68-4.md) and freed by freeSolver, which comes
	   before freeModel: the records are walked with the model's atoms.
	   Each is NULL-safe and leaves NULL behind, so it may be called
	   once more.
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <pthread.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "../nlte/solver.h"
#include "accelerate.h"
#include "../physics/prdh.h"

/* ------- begin -------------------------- freeMatrixNull.c -------- */

static void freeMatrixNull(RHState *rh, double ***m)
{
	if (*m != NULL) freeMatrix(rh, (void **) *m);
	*m = NULL;
}

/* ------- end ---------------------------- freeMatrixNull.c -------- */

/* ------- begin -------------------------- releaseJ.c -------------- */

/* --- J and J20, and the matrices a restart attached for initSolution to
	   adopt (J_restart, J20_restart): freed, unless the state was lent them
	   (radiation.J_lent: the ray state of a run, Q-80 a). A lent matrix is
	   the lender's, with its row pointers: let go of, not freed. A state
	   owns either all of them or none -- ---------------------------- */

void releaseJ(RHState *rh)
{
	if (rh->solver->radiation.J_lent) {
		rh->solver->radiation.J   = NULL;
		rh->solver->radiation.J20 = NULL;
		return;
	}
	freeMatrixNull(rh, &rh->solver->radiation.J);
	freeMatrixNull(rh, &rh->solver->radiation.J20);
}

void releaseJRestart(RHState *rh)
{
	if (rh->solver->radiation.J_lent) {
		rh->solver->radiation.J_restart   = NULL;
		rh->solver->radiation.J20_restart = NULL;
		return;
	}
	freeMatrixNull(rh, &rh->solver->radiation.J_restart);
	freeMatrixNull(rh, &rh->solver->radiation.J20_restart);
}
/* ------- end ---------------------------- releaseJ.c -------------- */

/* ------- begin -------------------------- freeSolverLayout.c ------ */

static void freeSolverLayout(RHState *rh)
{
	/* --- The layout of x and u (stateInit, setupVariables), kept from
		   one solve to the next and freed with the solver (Q-68), and the
		   iteration state of a solve that stopped (Q-111) -- --------- */

	solverIterRelease(rh);
	free(rh->solver->outer.blocks);
	free(rh->solver->outer.blockStart);
	free(rh->solver->outer.packBlock);
	free(rh->solver->outer.carryBlock);
	free(rh->solver->outer.packStart);
	free(rh->solver->outer.varScale);
	rh->solver->outer.blocks     = NULL;
	rh->solver->outer.blockStart = NULL;
	rh->solver->outer.packBlock  = NULL;
	rh->solver->outer.carryBlock = NULL;
	rh->solver->outer.packStart  = NULL;
	rh->solver->outer.varScale   = NULL;
	rh->solver->outer.Nblocks = rh->solver->outer.Npack = rh->solver->outer.Ncarry = 0;
}
/* ------- end ---------------------------- freeSolverLayout.c ------ */

/* ------- begin -------------------------- freeSpeciesRecords.c ---- */

static void freeSpeciesRecords(RHState *rh)
{
	register int n, kr;

	/* --- The solver records of the atoms, molecules and elements
		   (Q-66) with everything they hold for an atmosphere --  ---- */

	for (n = 0; n < rh->solver->species.Natom; n++) { /* made before the model, by rhReadPopsRestart */
		freePopsRestart(rh->solver->species.atoms[n].pops_restart);
		rh->solver->species.atoms[n].pops_restart = NULL;
	}
	for (n = 0; n < rh->solver->species.Nmolecule; n++) {
		freePopsRestart(rh->solver->species.molecules[n].pops_restart);
		rh->solver->species.molecules[n].pops_restart = NULL;
	}
	if (rh->solver->species.atoms != NULL) {
		for (n = 0; n < rh->model->Natom; n++) {
			Atom      *atom = &rh->model->atoms[n];
			AtomState *ast  = atomState(rh, atom);

			freeAtomAtmosArrays(rh, atom);
			if (ast->rhth != NULL)
				freeThreadBuffers(rh, ast->rhth, ast->Nrhth, atom->Nlevel);
			free(ast->rhth);
			if (ast->Gamma != NULL) freeMatrix(rh, (void **) ast->Gamma);
			warmFreeAtom(rh, ast, atom->Nline);
			if (ast->Ng_n != NULL) NgFree(rh, ast->Ng_n);
			free(ast->line);
			free(ast->continuum);
			free(ast->radrate_restart);
			freeRateReports(ast);
			memset(ast, 0, sizeof(AtomState));
		}
		free(rh->solver->species.atoms);
		rh->solver->species.atoms = NULL;
	}
	if (rh->solver->species.molecules != NULL) {
		for (n = 0; n < rh->model->Nmolecule; n++) {
			Molecule      *molecule = &rh->model->molecules[n];
			MoleculeState *mst      = moleculeState(rh, molecule);

			freeMoleculeDepthArrays(rh, molecule);
			if (mst->rhth != NULL) freeThreadBuffers(rh, mst->rhth, mst->Nrhth, 0);
			free(mst->rhth);
			free(mst->C_ul);
			if (mst->Gamma != NULL) freeMatrix(rh, (void **) mst->Gamma);
			if (mst->b_warm != NULL) freeMatrix(rh, (void **) mst->b_warm);
			if (mst->Ng_nv != NULL) NgFree(rh, mst->Ng_nv);
			if (mst->line != NULL) {
				for (kr = 0; kr < molecule->Nrt; kr++) {
					if (mst->line[kr].phi != NULL) freeMatrix(rh, (void **) mst->line[kr].phi);
					free(mst->line[kr].wphi);
				}
			}
			free(mst->line);
			memset(mst, 0, sizeof(MoleculeState));
		}
		free(rh->solver->species.molecules);
		rh->solver->species.molecules = NULL;
	}
	if (rh->solver->species.elements != NULL) {
		for (n = 0; n < rh->model->Nelem; n++)
			freeMatrixNull(rh, &elementState(rh, &rh->model->elements[n])->n);
		free(rh->solver->species.elements);
		rh->solver->species.elements = NULL;
	}
	rh->solver->species.Natom = rh->solver->species.Nmolecule = rh->solver->species.Nelem = 0;
}
/* ------- end ---------------------------- freeSpeciesRecords.c ---- */

/* ------- begin -------------------------- freeSolver.c ------------ */

void freeSolver(RHState *rh)
{
	if (rh->solver->analysis.snapshot != NULL && rh->solver->analysis.snapshot_free != NULL) rh->solver->analysis.snapshot_free(rh->solver->analysis.snapshot);
	rh->solver->analysis.snapshot = NULL;
	if (rh->solver->analysis.provenance != NULL && rh->solver->analysis.provenance_free != NULL) rh->solver->analysis.provenance_free(rh->solver->analysis.provenance);
	rh->solver->analysis.provenance = NULL;
	freeNonIce(&rh->solver->nonIce);
	free(rh->solver->warm.cmass); /* the grid of the kept solution (Q-173) */
	rh->solver->warm.cmass = NULL;
	rlk_cleanup(rh); /* the per-point tables of the Kurucz lines, if a failed Background() left them */

	/* --- Radiation field and its files --          -------------- */

	releaseJ(rh);
	freeMatrixNull(rh, &rh->solver->radiation.Jgas);
	freeMatrixNull(rh, &rh->solver->radiation.Jgas_fixed);
	freeMatrixNull(rh, &rh->solver->radiation.Jgas_restart);
	releaseJRestart(rh);
	freeMatrixNull(rh, &rh->solver->radiation.I);
	freeMatrixNull(rh, &rh->solver->radiation.Ilast);
	if (rh->solver->radiation.prd_in.owned) { /* rhRestartPrdRays (N-78) */
		free(rh->solver->radiation.prd_in.mux);
		free(rh->solver->radiation.prd_in.muy);
		free(rh->solver->radiation.prd_in.muz);
		free(rh->solver->radiation.prd_in.wmu);
	}
	memset(&rh->solver->radiation.prd_in, 0, sizeof rh->solver->radiation.prd_in);
	free(rh->solver->radiation.PRDindex); /* initSolution, initJgasRows */
	free(rh->solver->radiation.PRDrow);
	rh->solver->radiation.PRDindex = NULL;
	rh->solver->radiation.PRDrow   = NULL;
	freeMatrixNull(rh, &rh->solver->radiation.Stokes_Q);
	freeMatrixNull(rh, &rh->solver->radiation.Stokes_U);
	freeMatrixNull(rh, &rh->solver->radiation.Stokes_V);
	freeMatrixNull(rh, &rh->solver->radiation.v_los);
	freePRDhTables(rh); /* before the records it reaches through */
	freeJgasLocks(rh);
	freeJgasWork(rh);
	if (rh->solver->radiation.imu_lent) /* the main state's (Q-152) */
		rh->solver->radiation.imu_store = NULL;
	imuStoreDestroy(&rh->solver->radiation.imu_store);
	rh->solver->radiation.imu_lent = FALSE;

	/* --- The background of this atmosphere --      -------------- */

	free(rh->solver->background.backgrflags);
	free(rh->solver->background.backgrrecno);
	rh->solver->background.backgrflags = NULL;
	rh->solver->background.backgrrecno = NULL;
	storeDestroy(&rh->solver->background.store);
	free(rh->solver->nHmin);
	rh->solver->nHmin = NULL;
	freeMatrixNull(rh, &rh->solver->cos_gamma);
	freeMatrixNull(rh, &rh->solver->cos_2chi);
	freeMatrixNull(rh, &rh->solver->sin_2chi);
	hydrogenCleanup(rh);

	/* --- The per-atom records, the work arrays, the error -- ----- */

	freeSpeciesRecords(rh);
	freeOpacityPool(rh);
	free(rh->solver->bgscatter.pending);
	free(rh->solver->bgscatter.linear);
	free(rh->solver->bgscatter.kappa);
	rh->solver->bgscatter.pending = NULL;
	rh->solver->bgscatter.linear  = NULL;
	rh->solver->bgscatter.kappa   = NULL;
	rh->solver->bgscatter.Nlinear = 0;
	freeSolverLayout(rh);
}
/* ------- end ---------------------------- freeSolver.c ------------ */

/* ------- begin -------------------------- freeRun.c --------------- */

void freeRun(RHState *rh)
{
	/* --- Everything of a run but the geometry, in the
		   order the ownership requires: solver, atmosphere, model -- */

	if (rh->model != NULL) { /* a second call finds the state without its references */
		freeSolver(rh);
		freeAtmosphere(rh);
		modelRelease(rh); /* the last holder frees the model (Q-85 a4) */
	}
	tablesRelease(rh, rh->tables); /* the physics tables (Q-74): shared, the last holder frees them */
	rh->tables = NULL;
	optionsRelease(rh->options); /* the lists of the options (Q-72): shared, the last holder frees them */
	rh->options = NULL;
	ClearError(rh); /* the error is the program's, not a part's */

	/* --- The stage times (stagetimer.c) -- --------------------------- */

	free(rh->stats.stage);
	memset(&rh->stats, 0, sizeof(rh->stats));
}
/* ------- end ---------------------------- freeRun.c --------------- */
