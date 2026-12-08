/* ------- file: -------------------------- atmosmodel.c ------------

	   The model and the atmosphere (Q-65, LIBRARY.md 3.2): the grid
	   flags of the model, and the arrays of the model's species for an
	   atmosphere read after the model was built.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "spectrum.h"
#include "background.h"

/* ------- begin -------------------------- atmosGridFlags.c -------- */

rh_status atmosGridFlags(RHState *rh)
{
	const char routineName[] = "atmosGridFlags";

	/* --- Called by the atmosphere readers when an atmosphere has been
		   read (they count it in atmos->generation when they start, so
		   that the arrays of an earlier atmosphere are never taken for
		   this one, also when the reading fails). The first atmosphere
		   of an instance sets the model's grid flags, unless the model
		   was built before it (readAtomicModels fixes them then):
		   whether the wavelength grid allows for velocities (moving)
		   and for a magnetic field (polarized). The programs read the
		   atmosphere before the model, so the model is built with the
		   flags of the atmosphere, as LIBRARY.md 3.2 has it.

		   A later atmosphere is checked against them. One with
		   velocities for a model built for a static atmosphere is
		   refused: the grid has no room for the Doppler shifts. A
		   static atmosphere for a moving model is accepted; its results
		   are those of the moving model's grid (asymmetric line
		   grids), not those of a run built for the static atmosphere.
		   The field must match both ways: the line opacities follow
		   the lines' polarizable flags, which the model set from
		   grid_polarized, so an atmosphere without a field for a
		   polarized model has no field to work with. The atmosphere is
		   inconsistent with the model, which is a fault of the data
		   (RH_E_DATA, as for any data file inconsistent with other
		   data) --                                      -------------- */

	if (!rh->model.input.grid_set) {
		rh->model.input.grid_moving    = rh->atmos.moving;
		rh->model.input.grid_polarized = rh->atmos.Stokes;
		rh->model.input.grid_set       = TRUE;
	} else {
		if (rh->atmos.moving && !rh->model.input.grid_moving)
			return Fail(rh, RH_E_DATA, routineName,
						"Atmosphere %s has velocities, but the model was built for a"
						" static atmosphere:\n its wavelength grid has no room for"
						" Doppler shifts",
						rh->atmos.ID);
		if (rh->atmos.Stokes && !rh->model.input.grid_polarized)
			return Fail(rh, RH_E_DATA, routineName,
						"Atmosphere %s has a magnetic field, but the model was built"
						" without one:\n it has no polarizable lines and no Zeeman"
						" points in its wavelength grid",
						rh->atmos.ID);
		if (!rh->atmos.Stokes && rh->model.input.grid_polarized)
			return Fail(rh, RH_E_DATA, routineName,
						"Atmosphere %s has no magnetic field, but the model was built"
						" with one:\n its polarizable lines need the field",
						rh->atmos.ID);
	}
	return RH_OK;
}
/* ------- end ---------------------------- atmosGridFlags.c -------- */

/* ------- begin -------------------------- atmosArraysCurrent.c ---- */

rh_status atmosArraysCurrent(RHState *rh)
{
	const char   routineName[] = "Background";
	register int n;

	/* --- Whether the arrays of the species that Background() does not
		   make itself were made for the current atmosphere: hydrogen,
		   the active atoms and molecules, H2 and the H^- densities
		   (Background() makes those of the passive species it frees,
		   Q-64). They are made by readAtomicModels and
		   readMolecularModels for the atmosphere read before the model,
		   and by atmosArrays for a later one -- ------------------- */

	const char *what = NULL;

	if (rh->atmos.generation == 0)
		what = "the atmosphere (none has been read)";
	else if (rh->model.Natom > 0 && atomState(rh, &rh->model.atoms[0])->atmos_generation != rh->atmos.generation)
		what = "hydrogen";
	else if (rh->model.Nmolecule > 0 &&
			 moleculeState(rh, &rh->model.molecules[0])->atmos_generation != rh->atmos.generation)
		what = "the first molecule (H2)";
	else if (rh->model.Nmolecule > 0 && rh->solver.nHmin_generation != rh->atmos.generation)
		what = "the H- densities";
	for (n = 0; what == NULL && n < rh->model.Natom; n++)
		if (rh->model.atoms[n].active &&
			atomState(rh, &rh->model.atoms[n])->atmos_generation != rh->atmos.generation)
			what = "an active atom";
	for (n = 0; what == NULL && n < rh->model.Nmolecule; n++)
		if (rh->model.molecules[n].active &&
			moleculeState(rh, &rh->model.molecules[n])->atmos_generation != rh->atmos.generation)
			what = "an active molecule";
	if (what != NULL)
		return Fail(rh, RH_E_STATE, routineName,
					"The arrays of %s were not made for the current atmosphere:"
					" call atmosArrays after reading an atmosphere",
					what);
	return RH_OK;
}
/* ------- end ---------------------------- atmosArraysCurrent.c ---- */

/* ------- begin -------------------------- atmosArrays.c ----------- */

rh_status atmosArrays(RHState *rh)
{
	register int n;

	/* --- The arrays of the model's atoms and molecules for an
		   atmosphere read after the model was built: what
		   readAtomicModels and readMolecularModels make for the first
		   atmosphere, in the same order, with the same messages. The
		   switch to full Stokes of a final solution on the previous
		   atmosphere goes with its profiles (Q-67) -- ---------- */

	rh->solver.radiation.stokesFull = FALSE;
	for (n = 0; n < rh->model.Natom; n++)
		RH_TRY(atomAtmosArrays(rh, &rh->model.atoms[n], TRUE));
	distribute_nH(rh);

	for (n = 0; n < rh->model.Nmolecule; n++)
		moleculeAtmosArrays(rh, &rh->model.molecules[n], TRUE);
	molecularAtmosArrays(rh);

	return RH_OK;
}
/* ------- end ---------------------------- atmosArrays.c ----------- */

/* --- The free path of the atmosphere, the model and the tables (Q-68;
	   the solver and freeRun are in freerun.c). In this file because the
	   programs that read an atmosphere and models without solving
	   (a client without the solver) link it without it --   -------------- */

/* ------- begin -------------------------- freeAtmosphere.c -------- */

void freeAtmosphere(RHState *rh)
{
	/* --- The input of one column (the geometry's own input, heights
		   or column mass and boundary radiation, is freed with the
		   geometry) --                                 -------------- */

	free(rh->atmos.T);
	free(rh->atmos.ne);
	free(rh->atmos.vturb);
	free(rh->atmos.nHtot);
	free(rh->atmos.B);
	free(rh->atmos.gamma_B);
	free(rh->atmos.chi_B);
	free(rh->atmos.N);
	if (rh->atmos.nH != NULL) freeMatrix(rh, (void **) rh->atmos.nH); /* distribute_nH */
	rh->atmos.nH = NULL;
	rh->atmos.T = rh->atmos.ne = rh->atmos.vturb = rh->atmos.nHtot = NULL;
	rh->atmos.B = rh->atmos.gamma_B = rh->atmos.chi_B = NULL;
	rh->atmos.N                                       = NULL;
	if (rh->atmos.fp_atmos != NULL) fclose(rh->atmos.fp_atmos);
	rh->atmos.fp_atmos = NULL;
}
/* ------- end ---------------------------- freeAtmosphere.c -------- */

/* ------- begin -------------------------- freeModel.c ------------- */

void freeModel(RHState *rh)
{
	register int n, nspect, nact;

	/* --- The rays (initRays) --                        -------------- */

	free(rh->model.rays.mux);
	free(rh->model.rays.muy);
	free(rh->model.rays.muz);
	free(rh->model.rays.wmu);
	rh->model.rays.mux   = NULL;
	rh->model.rays.muy   = NULL;
	rh->model.rays.muz   = NULL;
	rh->model.rays.wmu   = NULL;
	rh->model.rays.Nrays = 0;

	/* --- The wavelength grid and the active sets -- -------------- */

	if (rh->model.spectrum.as != NULL) {
		for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
			ActiveSet *as = &rh->model.spectrum.as[nspect];

			for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
				if (as->art != NULL) free(as->art[nact]);
				if (as->lower_levels != NULL) free(as->lower_levels[nact]);
				if (as->upper_levels != NULL) free(as->upper_levels[nact]);
			}
			for (nact = 0; nact < rh->model.Nactivemol; nact++)
				if (as->mrt != NULL) free(as->mrt[nact]);
			free(as->art);
			free(as->mrt);
			free(as->lower_levels);
			free(as->upper_levels);
			free(as->Nactiveatomrt);
			free(as->Nactivemolrt);
			free(as->Nlower);
			free(as->Nupper);
		}
		free(rh->model.spectrum.as);
		rh->model.spectrum.as = NULL;
	}

	/* --- Atoms, molecules, elements, Kurucz lines -- ------------- */

	if (rh->model.atoms != NULL) {
		for (n = 0; n < rh->model.Natom; n++) freeAtom(rh, &rh->model.atoms[n]);
		free(rh->model.atoms);
	}
	free(rh->model.activeatoms);
	rh->model.atoms       = NULL;
	rh->model.activeatoms = NULL;
	rh->model.H           = NULL;
	rh->model.Natom = rh->model.Nactiveatom = rh->model.NPRDactive = 0;

	if (rh->model.molecules != NULL) {
		for (n = 0; n < rh->model.Nmolecule; n++) freeMolecule(rh, &rh->model.molecules[n]);
		free(rh->model.molecules);
	}
	free(rh->model.activemols);
	rh->model.molecules  = NULL;
	rh->model.activemols = NULL;
	rh->model.H2 = rh->model.OH = rh->model.CH = NULL;
	rh->model.Nmolecule = rh->model.Nactivemol = 0;

	/* --- The wavelength grid, after the transitions that point into
		   it (SortLambda) --                           -------------- */

	free(rh->model.spectrum.lambda);
	rh->model.spectrum.lambda = NULL;
	rh->model.spectrum.Nspect = 0;

	if (rh->model.rlk_lines != NULL) {
		for (n = 0; n < rh->model.Nrlk; n++) freeZeeman(rh->model.rlk_lines[n].zm);
		free(rh->model.rlk_lines);
	}
	rh->model.rlk_lines       = NULL;
	rh->model.Nrlk            = 0;
	rh->model.kurucz.rlk_read = FALSE;
	rlk_cleanup(rh); /* the per-point tables of the Kurucz lines */

	if (rh->model.elements != NULL) {
		for (n = 0; n < rh->model.Nelem; n++) {
			free(rh->model.elements[n].ionpot);
			if (rh->model.elements[n].pf != NULL) freeMatrix(rh, (void **) rh->model.elements[n].pf);
			free(rh->model.elements[n].mol_index); /* model points into atoms */
		}
		free(rh->model.elements);
		rh->model.elements = NULL;
	}
	free(rh->model.Tpf);
	rh->model.Tpf   = NULL;
	rh->model.Nelem = 0;
}
/* ------- end ---------------------------- freeModel.c ------------- */

/* ------- begin -------------------------- freeTables.c ------------ */

void freeTables(void)
{
	/* --- The tables read or computed once per process: the free-free
		   Gaunt factors and the H-minus bound-free cross sections
		   (hydrogenPrepare); the factorials of the Wigner symbols are a
		   static array (fact, wigner.c). The
		   background file map and the per-thread Jgas buffers of
		   readj.c stay until phase 5, which takes the scratch files
		   out of the core (the calling thread's Jgas buffer is freed
		   here) --                                      -------------- */

	Gaunt_ff_freeTable();
	Hminus_bf_freeTable();
	freeJgasBuffer();
}
/* ------- end ---------------------------- freeTables.c ------------ */
