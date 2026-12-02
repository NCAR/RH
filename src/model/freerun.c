/* ------- file: -------------------------- freerun.c ---------------

	   The free path of a run (Q-68, phase 4 of the library track,
	   docs/LIBRARY.md 3.2 and 6.3): the three parts of a run and what
	   each one owns, freed in the order solver, atmosphere, model (a
	   model outlives its solvers), then the static tables.

		 solver      the arrays computed for an atmosphere or iterated
					 (J, I, Jgas, the per-atom solver records, the
					 background records and flags, the opacity pool,
					 the background-scattering and solver work arrays)
		 atmosphere  the input grid and fields (T, n_e, v_turb, n_H, B)
		 model       atoms, molecules, elements, Kurucz lines, the
					 wavelength grid and the active sets
		 tables      the static tables read or computed once per process

	   Here freeSolver and freeRun; freeAtmosphere, freeModel and
	   freeTables are in atmosmodel.c, so that a program without a
	   solver (backgrcontr) links without it. The geometry belongs to
	   the program (its operations are compiled into each one) and is
	   freed by the geometry's freeGeometry, before freeRun: it counts
	   the stencils by the model's rays. The struct layout still mixes
	   the parts (Atmosphere, Spectrum); these functions are where the
	   ownership is written down until the layout follows it (Q-68's
	   parts 3 and 4). Each is NULL-safe and leaves NULL behind, so it
	   may be called once more.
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
#include "../nlte/solver.h"
#include "accelerate.h"
#include "../physics/prdh.h"

/* ------- begin -------------------------- freeMatrixNull.c -------- */

static void freeMatrixNull(RHState *rh, double ***m)
{
	if (*m != NULL) freeMatrix(rh, (void **) *m);
	*m = NULL;
}

static void closeFd(int *fd)
{
	if (*fd > 0) close(*fd);
	*fd = -1;
}
/* ------- end ---------------------------- freeMatrixNull.c -------- */

/* ------- begin -------------------------- freeSolverLayout.c ------ */

static void freeSolverLayout(RHState *rh)
{
	/* --- The layout of x and u (stateInit, setupVariables), kept from
		   one solve to the next and freed with the solver (Q-68) -- */

	free(rh->solver.blocks);
	free(rh->solver.blockStart);
	free(rh->solver.packBlock);
	free(rh->solver.carryBlock);
	free(rh->solver.packStart);
	free(rh->solver.varScale);
	rh->solver.blocks     = NULL;
	rh->solver.blockStart = NULL;
	rh->solver.packBlock  = NULL;
	rh->solver.carryBlock = NULL;
	rh->solver.packStart  = NULL;
	rh->solver.varScale   = NULL;
	rh->solver.Nblocks = rh->solver.Npack = rh->solver.Ncarry = 0;
}
/* ------- end ---------------------------- freeSolverLayout.c ------ */

/* ------- begin -------------------------- freeSpeciesRecords.c ---- */

static void freeSpeciesRecords(RHState *rh)
{
	register int n, kr;

	/* --- The solver records of the atoms, molecules and elements
		   (Q-66) with everything they hold for an atmosphere --  ---- */

	if (rh->species.atoms != NULL) {
		for (n = 0; n < rh->model.Natom; n++) {
			Atom      *atom = &rh->model.atoms[n];
			AtomState *ast  = atomState(rh, atom);

			freeAtomAtmosArrays(rh, atom);
			if (ast->rhth != NULL)
				freeThreadBuffers(rh, ast->rhth, ast->Nrhth, atom->Nlevel);
			free(ast->rhth);
			if (ast->Gamma != NULL) freeMatrix(rh, (void **) ast->Gamma);
			if (ast->Ng_n != NULL) NgFree(rh, ast->Ng_n);
			free(ast->line);
			free(ast->continuum);
			memset(ast, 0, sizeof(AtomState));
		}
		free(rh->species.atoms);
		rh->species.atoms = NULL;
	}
	if (rh->species.molecules != NULL) {
		for (n = 0; n < rh->model.Nmolecule; n++) {
			Molecule      *molecule = &rh->model.molecules[n];
			MoleculeState *mst      = moleculeState(rh, molecule);

			freeMoleculeDepthArrays(rh, molecule);
			if (mst->rhth != NULL) freeThreadBuffers(rh, mst->rhth, mst->Nrhth, 0);
			free(mst->rhth);
			free(mst->C_ul);
			if (mst->Gamma != NULL) freeMatrix(rh, (void **) mst->Gamma);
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
		free(rh->species.molecules);
		rh->species.molecules = NULL;
	}
	if (rh->species.elements != NULL) {
		for (n = 0; n < rh->model.Nelem; n++)
			freeMatrixNull(rh, &elementState(rh, &rh->model.elements[n])->n);
		free(rh->species.elements);
		rh->species.elements = NULL;
	}
	rh->species.Natom = rh->species.Nmolecule = rh->species.Nelem = 0;
}
/* ------- end ---------------------------- freeSpeciesRecords.c ---- */

/* ------- begin -------------------------- freeSolver.c ------------ */

void freeSolver(RHState *rh)
{
	/* --- Radiation field and its files --          -------------- */

	freeMatrixNull(rh, &rh->radiation.J);
	freeMatrixNull(rh, &rh->radiation.J20);
	freeMatrixNull(rh, &rh->radiation.Jgas);
	freeMatrixNull(rh, &rh->radiation.Jgas_fixed);
	freeMatrixNull(rh, &rh->radiation.I);
	freeMatrixNull(rh, &rh->radiation.Ilast);
	freeMatrixNull(rh, &rh->radiation.Stokes_Q);
	freeMatrixNull(rh, &rh->radiation.Stokes_U);
	freeMatrixNull(rh, &rh->radiation.Stokes_V);
	freeMatrixNull(rh, &rh->radiation.v_los);
	freePRDhTables(rh); /* before the records it reaches through */
	freeJgasLocks(rh);
	closeFd(&rh->radiation.fd_J);
	closeFd(&rh->radiation.fd_J20);
	closeFd(&rh->radiation.fd_Imu);

	/* --- The background of this atmosphere --      -------------- */

	free(rh->atmos.backgrflags);
	free(rh->atmos.backgrrecno);
	rh->atmos.backgrflags = NULL;
	rh->atmos.backgrrecno = NULL;
	closeFd(&rh->atmos.fd_background);
	free(rh->atmos.nHmin);
	rh->atmos.nHmin = NULL;
	freeMatrixNull(rh, &rh->atmos.nH);
	freeMatrixNull(rh, &rh->atmos.cos_gamma);
	freeMatrixNull(rh, &rh->atmos.cos_2chi);
	freeMatrixNull(rh, &rh->atmos.sin_2chi);
	hydrogenCleanup(rh);
	rlk_cleanup(rh);

	/* --- The per-atom records, the work arrays, the error -- ----- */

	freeSpeciesRecords(rh);
	freeOpacityPool(rh);
	free(rh->bgscatter.pending);
	free(rh->bgscatter.linear);
	free(rh->bgscatter.kappa);
	rh->bgscatter.pending = NULL;
	rh->bgscatter.linear  = NULL;
	rh->bgscatter.kappa   = NULL;
	rh->bgscatter.Nlinear = 0;
	freeSolverLayout(rh);
	ClearError(rh);
}
/* ------- end ---------------------------- freeSolver.c ------------ */

/* ------- begin -------------------------- freeRun.c --------------- */

void freeRun(RHState *rh)
{
	/* --- Everything of a run but the geometry and the tables, in the
		   order the ownership requires: solver, atmosphere, model -- */

	freeSolver(rh);
	freeAtmosphere(rh);
	freeModel(rh);

	/* --- The timing file, opened by getCPU at the start of the run - */

	if (rh->stats.fp_CPU != NULL) fclose(rh->stats.fp_CPU);
	rh->stats.fp_CPU = NULL;
}
/* ------- end ---------------------------- freeRun.c --------------- */
