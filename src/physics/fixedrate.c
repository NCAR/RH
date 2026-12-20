/* ------- file: -------------------------- fixedrate.c -------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Jan 25 11:51:32 2000 --

	   --------------------------                      ----------RH-- */

/* --- Evaluate fixed radiative rates assuming that the radiation field
	   is given by the Planck function at the radiation temperature,
	   that the radiation filed is constant over the line profile of a
	   bound-bound transition, and that the ionization cross section of
	   bound-free transitions falls off with a \nu^-3 dependence.

	   There are three options for the run of the radiation temperature,
	   which is set separately for each fixed transition ft:

	   TRAD_ATMOSPHERIC    -- Radiation temperature Trad will follow
							  the kinetic temperature Te throughout the
							  atmosphere.

	   TRAD_PHOTOSPHERIC   -- Radiation temperature Trad is equal to kinetic
							  temperature Te in deep photosphere till Te
							  reaches the specified ft->Trad for that
							  transition. It is constant at ft->Trad
							  further outward.

	   TRAD_CHROMOSPHERIC  -- Radiation temperature follows the kinetic
							  temperature from deep photosphere through
							  temperature minimum, and then is constant at
							  ft->Trad when Te > ft->Trad in the chromosphere.


	  Convention: \Gamma_ij = Gamma[i][j] represents the
				   transition j --> i
	   --                                              -------------- */

#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "constant.h"
#include "statistics.h"
#include "state.h"

#define N_MAX_INTEGRAL 999
#define DELTA_MIN      1.0E-05

/* --- Function prototypes --                          -------------- */

RH_NODISCARD rh_status sumE1(RHState *rh, double xrad, double *result);
RH_NODISCARD rh_status sumE1_xe(RHState *rh, double xe, double xrad, double *result);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- FixedRate.c ------------- */

rh_status FixedRate(RHState *rh, Atom *atom)
{
	register int kf, k;

	int    Nrepeat, Ndepth, i, j, ij, ji;
	double Te, Trad, deltaT, gij = 0.0, e_mc, xe, xrad, C0 = 0.0, hc_kla,
							 exp_hckTla, sum;
	FixedTransition *ft = atom->ft;

	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	e_mc = (Q_ELECTRON / EPSILON_0) * (Q_ELECTRON / (CLIGHT * M_ELECTRON));
	if (rh->model->topology == TWO_D_PLANE) {
		Nrepeat = rh->atmos->N[0];
		Ndepth  = rh->atmos->N[1];
	} else if (rh->model->topology == THREE_D_PLANE) {
		Nrepeat = rh->atmos->N[0] * rh->atmos->N[1];
		Ndepth  = rh->atmos->N[2];
	} else {
		Nrepeat = 1;
		Ndepth  = rh->atmos->Nspace;
	}
	/* --- Go through the fixed transitions --           -------------- */

	for (kf = 0; kf < atom->Nfixed; kf++) {
		ft = atom->ft + kf;

		hc_kla = (HPLANCK * CLIGHT) / (KBOLTZMANN * NM_TO_M * ft->lambda0);
		i      = ft->i;
		j      = ft->j;
		ij     = i * atom->Nlevel + j;
		ji     = j * atom->Nlevel + i;

		switch (ft->type) {
		case FIXED_LINE:
			C0  = 2.0 * PI * e_mc * ft->strength / SQ(NM_TO_M * ft->lambda0);
			gij = atom->g[i] / atom->g[j];
			break;
		case FIXED_CONTINUUM:
			gij = 0.0;
			C0  = 8.0 * PI * ft->strength * CLIGHT / CUBE(NM_TO_M * ft->lambda0);
		}

		for (k = 0; k < rh->atmos->Nspace; k++) {
			Te = rh->atmos->T[k];
			if (k >= Nrepeat * (Ndepth - 1))
				deltaT = -1.0;
			else
				deltaT = Te - rh->atmos->T[k + Nrepeat];

			/* --- Determine radiation temperature --      -------------- */

			Trad = Te;
			switch (ft->option) {
			case TRAD_ATMOSPHERIC:
				break;
			case TRAD_PHOTOSPHERIC:
				if (deltaT >= 0.0 || (deltaT < 0.0 && ft->Trad > Te))
					Trad = ft->Trad;
				break;
			case TRAD_CHROMOSPHERIC:
				if (deltaT >= 0.0 && ft->Trad < Te)
					Trad = ft->Trad;
				break;
			}
			/* --- Evaluate the rates and store in collisional matrix -- -- */

			xrad = hc_kla / Trad;
			switch (ft->type) {
			case FIXED_LINE:
				exp_hckTla = exp(-xrad);
				atomState(rh, atom)->C[ji][k] += C0 * exp_hckTla / (1.0 - exp_hckTla);
				atomState(rh, atom)->C[ij][k] += gij * C0 / (1.0 - exp_hckTla);
				break;
			case FIXED_CONTINUUM:
				xe = hc_kla / Te;
				RH_TRY(sumE1(rh, xrad, &sum));
				atomState(rh, atom)->C[ji][k] += C0 * sum;
				RH_TRY(sumE1_xe(rh, xe, xrad, &sum));
				atomState(rh, atom)->C[ij][k] += atomState(rh, atom)->nstar[i][k] / atomState(rh, atom)->nstar[j][k] * C0 * sum;
				break;
			}
		}
	}
	RH_TRY(stageTimer(rh, 3, STAGE_POLL, "Fixed Rates"));
	return RH_OK;
}
/* ------- end ---------------------------- FixedRate.c ------------- */

/* ------- begin -------------------------- sumE1.c ----------------- */

rh_status sumE1(RHState *rh, double xrad, double *result)
{
	register int n;

	double sum, dsum;

	/*                     oo
	 *  Evaluate the sum  Sum E1(n*xrad)
	 *                    n=1
	 */

	RH_TRY(E1(rh, xrad, &sum));
	if (sum != 0.0) {
		for (n = 2; n < N_MAX_INTEGRAL; n++) {
			RH_TRY(E1(rh, n * xrad, &dsum));
			sum += dsum;
			if (dsum / sum <= DELTA_MIN) break;
		}
	}
	*result = sum;
	return RH_OK;
}
/* ------- end ---------------------------- sumE1.c ----------------- */

/* ------- begin -------------------------- sumE1_xe.c -------------- */

rh_status sumE1_xe(RHState *rh, double xe, double xrad, double *result)
{
	register int n;

	double sum, dsum;

	/*                     oo
	 *  Evaluate the sum  Sum E1(xe + n*xrad)
	 *                    n=0
	 */

	RH_TRY(E1(rh, xe, &sum));
	RH_TRY(E1(rh, xe + xrad, &dsum));
	if ((sum += dsum) != 0.0) {
		for (n = 2; n < N_MAX_INTEGRAL; n++) {
			RH_TRY(E1(rh, xe + n * xrad, &dsum));
			sum += dsum;
			if (dsum / sum <= DELTA_MIN) break;
		}
	}
	*result = sum;
	return RH_OK;
}
/* ------- end ---------------------------- sumE1_xe.c -------------- */
