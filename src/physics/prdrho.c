/* ------- file: -------------------------- prdrho.c ----------------

	   Check of rho of the PRD lines after a sub-iteration (N-4).
	   --                                              -------------- */

#include <math.h>
#include <stdio.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "negtau.h"
#include "state.h"

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- PRDRhoSize.c ----------- */

long PRDRhoSize(RHState *rh, const AtomicLine *line)
{
	/* --- The number of values of rho_prd[0][.] of a PRD line: a row
		   per wavelength, or per wavelength, ray and direction with
		   PRD_ANGLE_DEP, times the locations -- ---------------------- */

	long Nlamu = (rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
					 ? 2L * rh->model->rays.Nrays * line->Nlambda
					 : (long) line->Nlambda;

	return Nlamu * rh->atmos->Nspace;
}
/* ------- end ---------------------------- PRDRhoSize.c ----------- */

/* ------- begin -------------------------- PRDRhoCheck.c ----------- */

rh_status PRDRhoCheck(RHState *rh, const Atom *atom, int kr, bool_t *valid)
{
	const char        routineName[] = "PRDRhoCheck";
	const AtomicLine *line          = atom->line + kr;
	const long        Ns            = rh->atmos->Nspace;
	long              n, N, Nbad = 0, nbad = -1;
	int               la, mu, to_obs;
	char              where[96], what[440];

	/* --- After a PRD sub-iteration (N-4): rho, the ratio of the PRD to
		   the CRD profile, must be positive and finite in every value:
		   the line emissivity is proportional to it. *valid is TRUE if
		   it is. Otherwise a trial evaluation of G is invalidated
		   (negTauInvalid, as for a negative total opacity) and *valid is
		   FALSE; outside a trial PRDRhoCheck fails (RH_E_NUMERIC).
		   Nothing is clipped --                         -------------- */

	N = PRDRhoSize(rh, line);
	for (n = 0; n < N; n++) {
		double rho = lineState(rh, line)->rho_prd[0][n];

		if (!(rho > 0.0) || !isfinite(rho)) {
			if (Nbad++ == 0) nbad = n;
		}
	}
	*valid = (Nbad == 0);
	if (*valid) return RH_OK;

	la = (int) (nbad / Ns);
	if (rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP) {
		to_obs = la % 2;
		mu     = (la / 2) % rh->model->rays.Nrays;
		la     = la / (2 * rh->model->rays.Nrays);
		snprintf(where, sizeof(where), "wavelength index %d (%.6f nm), ray %d%s", la,
				 line->lambda[la], mu, (to_obs) ? " upward" : " downward");
	} else
		snprintf(where, sizeof(where), "wavelength index %d (%.6f nm)", la,
				 line->lambda[la]);
	snprintf(what, sizeof(what),
			 "PRD line %d of atom %s (%d -> %d): rho = %.4E at %s, location %ld"
			 " (%ld of %ld values of rho are not positive and finite); a"
			 " non-positive rho gives a negative line emissivity",
			 kr, atom->ID, line->j, line->i, lineState(rh, line)->rho_prd[0][nbad], where, nbad % Ns,
			 Nbad, N);

	if (negTauInTrial(rh)) {
		negTauInvalid(rh, what);
		return RH_OK;
	}
	return Fail(rh, RH_E_NUMERIC, routineName, "\n  %s", what);
}
/* ------- end ---------------------------- PRDRhoCheck.c ----------- */
