/* ------- file: -------------------------- atmosmodel.c ------------

	   The model and the atmosphere (Q-65, LIBRARY.md 3.2): the grid
	   flags of the model, and the arrays of the model's species for an
	   atmosphere read after the model was built.

	   --------------------------                      ----------RH-- */

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "state.h"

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
