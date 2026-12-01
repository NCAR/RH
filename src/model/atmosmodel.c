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
		   read. The first atmosphere of an instance sets the model's
		   grid flags: whether the wavelength grid allows for velocities
		   (moving) and for a magnetic field (polarized). The programs
		   read the atmosphere before the model, so the model is built
		   with the flags of the atmosphere, as LIBRARY.md 3.2 has it.
		   A later atmosphere is checked against them: one with
		   velocities for a model built for a static atmosphere, or with
		   a magnetic field for a model built without one, is refused,
		   since the model's wavelength grid has no room for it. Each
		   atmosphere counts in atmos->generation, which the
		   per-atmosphere arrays of the species are keyed on -- ----- */

	if (!rh->input.grid_set) {
		rh->input.grid_moving    = atmos->moving;
		rh->input.grid_polarized = atmos->Stokes;
		rh->input.grid_set       = TRUE;
	} else {
		if (atmos->moving && !rh->input.grid_moving)
			return Fail(rh, RH_E_INPUT, routineName,
						"Atmosphere %s has velocities, but the model was built for a"
						" static atmosphere:\n its wavelength grid has no room for"
						" Doppler shifts",
						atmos->ID);
		if (atmos->Stokes && !rh->input.grid_polarized)
			return Fail(rh, RH_E_INPUT, routineName,
						"Atmosphere %s has a magnetic field, but the model was built"
						" without one:\n it has no polarizable lines and no Zeeman"
						" points in its wavelength grid",
						atmos->ID);
	}
	atmos->generation++;
	return RH_OK;
}
/* ------- end ---------------------------- atmosGridFlags.c -------- */

/* ------- begin -------------------------- atmosArrays.c ----------- */

rh_status atmosArrays(RHState *rh)
{
	register int n;

	/* --- The arrays of the model's atoms and molecules for an
		   atmosphere read after the model was built: what
		   readAtomicModels and readMolecularModels make for the first
		   atmosphere, in the same order, with the same messages -- -- */

	for (n = 0; n < rh->atmos.Natom; n++)
		RH_TRY(atomAtmosArrays(rh, &rh->atmos.atoms[n], TRUE));
	distribute_nH(rh);

	for (n = 0; n < rh->atmos.Nmolecule; n++)
		moleculeAtmosArrays(rh, &rh->atmos.molecules[n], TRUE);
	molecularAtmosArrays(rh);

	return RH_OK;
}
/* ------- end ---------------------------- atmosArrays.c ----------- */
