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

rh_status atmosGridFlags(RHState *rh, Atmosphere *atmos)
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

	if (!rh->input.grid_set) {
		rh->input.grid_moving    = atmos->moving;
		rh->input.grid_polarized = atmos->Stokes;
		rh->input.grid_set       = TRUE;
	} else {
		if (atmos->moving && !rh->input.grid_moving)
			return Fail(rh, RH_E_DATA, routineName,
						"Atmosphere %s has velocities, but the model was built for a"
						" static atmosphere:\n its wavelength grid has no room for"
						" Doppler shifts",
						atmos->ID);
		if (atmos->Stokes && !rh->input.grid_polarized)
			return Fail(rh, RH_E_DATA, routineName,
						"Atmosphere %s has a magnetic field, but the model was built"
						" without one:\n it has no polarizable lines and no Zeeman"
						" points in its wavelength grid",
						atmos->ID);
		if (!atmos->Stokes && rh->input.grid_polarized)
			return Fail(rh, RH_E_DATA, routineName,
						"Atmosphere %s has no magnetic field, but the model was built"
						" with one:\n its polarizable lines need the field",
						atmos->ID);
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
	else if (rh->atmos.Natom > 0 && atomState(rh, &rh->atmos.atoms[0])->atmos_generation != rh->atmos.generation)
		what = "hydrogen";
	else if (rh->atmos.Nmolecule > 0 &&
			 moleculeState(rh, &rh->atmos.molecules[0])->atmos_generation != rh->atmos.generation)
		what = "the first molecule (H2)";
	else if (rh->atmos.Nmolecule > 0 && rh->atmos.nHmin_generation != rh->atmos.generation)
		what = "the H- densities";
	for (n = 0; what == NULL && n < rh->atmos.Natom; n++)
		if (rh->atmos.atoms[n].active &&
			atomState(rh, &rh->atmos.atoms[n])->atmos_generation != rh->atmos.generation)
			what = "an active atom";
	for (n = 0; what == NULL && n < rh->atmos.Nmolecule; n++)
		if (rh->atmos.molecules[n].active &&
			moleculeState(rh, &rh->atmos.molecules[n])->atmos_generation != rh->atmos.generation)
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

	rh->spectrum.stokesFull = FALSE;
	for (n = 0; n < rh->atmos.Natom; n++)
		RH_TRY(atomAtmosArrays(rh, &rh->atmos.atoms[n], TRUE));
	distribute_nH(rh);

	for (n = 0; n < rh->atmos.Nmolecule; n++)
		moleculeAtmosArrays(rh, &rh->atmos.molecules[n], TRUE);
	molecularAtmosArrays(rh);

	return RH_OK;
}
/* ------- end ---------------------------- atmosArrays.c ----------- */

/* --- The free path of the atmosphere, the model and the tables (Q-68;
	   the solver and freeRun are in freerun.c). In this file because the
	   programs that read an atmosphere and models without solving
	   (backgrcontr) link it without the solver --   -------------- */

/* ------- begin -------------------------- freeAtmosphere.c -------- */

void freeAtmosphere(RHState *rh)
{
	Atmosphere *atmos = &rh->atmos;

	/* --- The input of one column (the geometry's own input, heights
		   or column mass and boundary radiation, is freed with the
		   geometry) --                                 -------------- */

	free(atmos->T);
	free(atmos->ne);
	free(atmos->vturb);
	free(atmos->nHtot);
	free(atmos->B);
	free(atmos->gamma_B);
	free(atmos->chi_B);
	free(atmos->N);
	atmos->T = atmos->ne = atmos->vturb = atmos->nHtot = NULL;
	atmos->B = atmos->gamma_B = atmos->chi_B = NULL;
	atmos->N                                 = NULL;
	if (atmos->fp_atmos != NULL) fclose(atmos->fp_atmos);
	atmos->fp_atmos = NULL;
}
/* ------- end ---------------------------- freeAtmosphere.c -------- */

/* ------- begin -------------------------- freeModel.c ------------- */

void freeModel(RHState *rh)
{
	register int n, nspect, nact;

	Atmosphere *atmos    = &rh->atmos;
	Spectrum   *spectrum = &rh->spectrum;

	/* --- The wavelength grid and the active sets -- -------------- */

	if (spectrum->as != NULL) {
		for (nspect = 0; nspect < spectrum->Nspect; nspect++) {
			ActiveSet *as = &spectrum->as[nspect];

			for (nact = 0; nact < atmos->Nactiveatom; nact++) {
				if (as->art != NULL) free(as->art[nact]);
				if (as->lower_levels != NULL) free(as->lower_levels[nact]);
				if (as->upper_levels != NULL) free(as->upper_levels[nact]);
			}
			for (nact = 0; nact < atmos->Nactivemol; nact++)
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
		free(spectrum->as);
		spectrum->as = NULL;
	}

	/* --- Atoms, molecules, elements, Kurucz lines -- ------------- */

	if (atmos->atoms != NULL) {
		for (n = 0; n < atmos->Natom; n++) freeAtom(rh, &atmos->atoms[n]);
		free(atmos->atoms);
	}
	free(atmos->activeatoms);
	atmos->atoms       = NULL;
	atmos->activeatoms = NULL;
	atmos->H           = NULL;
	atmos->Natom = atmos->Nactiveatom = atmos->NPRDactive = 0;

	if (atmos->molecules != NULL) {
		for (n = 0; n < atmos->Nmolecule; n++) freeMolecule(rh, &atmos->molecules[n]);
		free(atmos->molecules);
	}
	free(atmos->activemols);
	atmos->molecules  = NULL;
	atmos->activemols = NULL;
	atmos->H2 = atmos->OH = atmos->CH = NULL;
	atmos->Nmolecule = atmos->Nactivemol = 0;

	/* --- The wavelength grid, after the transitions that point into
		   it (SortLambda) --                           -------------- */

	free(spectrum->lambda);
	free(spectrum->PRDindex);
	free(spectrum->PRDrow);
	spectrum->lambda   = NULL;
	spectrum->PRDindex = NULL;
	spectrum->PRDrow   = NULL;
	spectrum->Nspect   = 0;

	if (atmos->rlk_lines != NULL) {
		for (n = 0; n < atmos->Nrlk; n++) freeZeeman(atmos->rlk_lines[n].zm);
		free(atmos->rlk_lines);
	}
	atmos->rlk_lines        = NULL;
	atmos->Nrlk             = 0;
	rh->background.rlk_read = FALSE;

	if (atmos->elements != NULL) {
		for (n = 0; n < atmos->Nelem; n++) {
			free(atmos->elements[n].ionpot);
			if (atmos->elements[n].pf != NULL) freeMatrix(rh, (void **) atmos->elements[n].pf);
			free(atmos->elements[n].mol_index); /* model points into atoms */
		}
		free(atmos->elements);
		atmos->elements = NULL;
	}
	free(atmos->Tpf);
	atmos->Tpf   = NULL;
	atmos->Nelem = 0;
	atmos->wmu   = NULL; /* points to the geometry's ray weights (freeGeometry) */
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
