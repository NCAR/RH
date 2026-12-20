/* ------- file: -------------------------- cocollisions.c ----------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Sat Sep 19 15:27:09 2009 --

	   --------------------------                      ----------RH-- */

/* --- Calculate collisional excitation rates for the vibrational
	   transitions in the CO ground electronic state X^1\Sigma^+.
	   Calculated are the collisional coefficients Omega_ul [m^3 s^-1],
	   where C_ul = Omega_ul * n_pert, and n_pert is the number density
	   of perturbers [m^-3].

  See: Ayres, T.R., Wiedemann, G., 1989, ApJ 338, 1033 (AW89), checked
	   against the paper (B-69): the Landau-Teller form is their eq. (18)
	   and (19), the constants A, B their Table 2 (H and H2: Glass &
	   Kironde 1982; He: Millikan 1964), the electron rate the formula of
	   their Appendix IV (after Thompson 1973; valid at low temperatures),
	   and OMEGA0 the harmonic constant of their eq. (3), which with the
	   rigid rotor reproduces the term values for v < 4 (CO's 1-0 band is
	   at 2143 cm^-1).
	   --                                              -------------- */

#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "constant.h"
#include "state.h"

/* --- Collisional constants in Landau - Teller format -- ----------- */

#define A_H 3.0
#define B_H 18.1

#define A_HE 87.0
#define B_HE 19.1

#define A_H2 64.0
#define B_H2 19.1

/* --- Harmonic oscillator constant for CO --          -------------- */

#define OMEGA0 2.103E+05

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- COcollisions.c ---------- */

rh_status COcollisions(RHState *rh, struct Molecule *molecule)
{
	const char   routineName[] = "COcollisions";
	register int k;

	double    hcomega_k, *beta = NULL, *C_ul = NULL, C_0;
	rh_status status;

	RH_ASSERT(rh, strcmp(molecule->ID, "CO") == 0, routineName, "Molecule is not CO: %s\n",
			  molecule->ID);

	C_0 = KBOLTZMANN / ATM_TO_PA;

	hcomega_k = HPLANCK * CLIGHT * OMEGA0 / KBOLTZMANN;
	RH_TRY(RH_MALLOC(rh, beta, rh->atmos->Nspace));
	for (k = 0; k < rh->atmos->Nspace; k++)
		beta[k] = hcomega_k / rh->atmos->T[k];

	/* --- For now only calculate a v-independent collisional
		   de-excitation rate C_ul. The upward rate is then given by:

			 C_lu = nv^*_u / nv^*_l * C_ul

	   --                                            -------------- */

	/* --- Made again at every initialization (the atmosphere may have
		   changed): the earlier one goes first (B-154) -- ----------- */

	free(moleculeState(rh, molecule)->C_ul);
	moleculeState(rh, molecule)->C_ul = NULL;
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, C_ul, rh->atmos->Nspace));
	moleculeState(rh, molecule)->C_ul = C_ul;

	for (k = 0; k < rh->atmos->Nspace; k++) {
		if (moleculeState(rh, molecule)->n[k]) {

			/* --- Neutral hydrogen contribution --          -------------- */

			moleculeState(rh, molecule)->C_ul[k] = C_0 * rh->atmos->T[k] *
												   exp(B_H - A_H * pow(rh->atmos->T[k], -0.33333333)) /
												   (1.0 - exp(-beta[k])) * atomState(rh, rh->model->H)->n[0][k];

			/* --- Neutral helium contribution
			   (assuming all helium is neutral) --       -------------- */

			moleculeState(rh, molecule)->C_ul[k] += C_0 * rh->atmos->T[k] *
													exp(B_HE - A_HE * pow(rh->atmos->T[k], -0.33333333)) /
													(1.0 - exp(-beta[k])) * rh->model->elements[1].abund * rh->atmos->nHtot[k];

			/* --- H2 contribution --                        -------------- */

			moleculeState(rh, molecule)->C_ul[k] += C_0 * rh->atmos->T[k] *
													exp(B_H2 - A_H2 * pow(rh->atmos->T[k], -0.33333333)) /
													(1.0 - exp(-beta[k])) * moleculeState(rh, rh->model->H2)->n[k];

			/* --- Electronic contribution --                -------------- */

			moleculeState(rh, molecule)->C_ul[k] += (1.4E-09 * CUBE(CM_TO_M)) / sqrt(beta[k]) *
													((1.0 + beta[k]) + 19.0 * exp(-3.22 * beta[k]) *
																		   (1.0 + 4.22 * beta[k])) *
													rh->atmos->ne[k];
		}
	}
	free(beta);
	return RH_OK;

failed:
	free(beta);
	return status;
}
/* ------- end ---------------------------- COcollisions.c ---------- */
