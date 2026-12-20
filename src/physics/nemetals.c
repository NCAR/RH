/* ------- file: -------------------------- nemetals.c --------------

	   Version:       rh1.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Oct 13 10:49:53 2009 --

	   --------------------------                      ----------RH-- */

#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "background.h"
#include "state.h"

#define NEFRACTION 0.01

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- neMetals.c -------------- */

rh_status FMetals(RHState *rh, double *F)
{
	/* --- Calculates the effective ionization fraction F_met for all
		   background metals (i.e. excluding hydrogen) under the
		   assumption of fixed temperature and total electron density.
		   i.e. F_met = F_met(T, ne)

		   ne_metal = nHtot * Sum_n (A_n Sum_l (l * f_nl)) = nHtot * F_met

	 Note: Populations of background metals may be either LTE or NonLTE!
		   --                                            -------------- */

	register int k, i, n;

	double *f_n;
	Atom   *metal;

	f_n = NULL;
	RH_TRY(RH_MALLOC(rh, f_n, rh->atmos->Nspace));
	for (k = 0; k < rh->atmos->Nspace; k++) F[k] = 0.0;

	for (n = 1; n < rh->model->Natom; n++) {
		metal = &rh->model->atoms[n];
		for (k = 0; k < rh->atmos->Nspace; k++) f_n[k] = 0.0;

		for (i = 0; i < metal->Nlevel; i++) {
			if (metal->stage[i] > 0) {
				for (k = 0; k < rh->atmos->Nspace; k++)
					f_n[k] += metal->stage[i] * atomState(rh, metal)->n[i][k];
			}
		}

		for (k = 0; k < rh->atmos->Nspace; k++)
			F[k] += metal->abundance * f_n[k] / atomState(rh, metal)->ntotal[k];
	}

	free(f_n);
	return RH_OK;
}
/* ------- end ---------------------------- neMetals.c -------------- */

/* ------- begin -------------------------- dFMetals.c -------------- */

rh_status dFMetals(RHState *rh, double *dFdne)
{
	register int n, k;

	bool_t    Debeye;
	double   *neold, *Fmin, *Fplus;
	rh_status result = RH_OK;

	/* --- Numerically evaluate the derivative dF/dne -- -------------- */

	neold = NULL;
	Fmin  = NULL;
	Fplus = NULL;
	RH_TRY_GOTO(result, nomem, RH_MALLOC(rh, neold, rh->atmos->Nspace));
	RH_TRY_GOTO(result, nomem, RH_MALLOC(rh, Fmin, rh->atmos->Nspace));
	RH_TRY_GOTO(result, nomem, RH_MALLOC(rh, Fplus, rh->atmos->Nspace));

	/* --- Store electron densities, evaluate LTE populations for reduced
		   electron density --                           -------------- */

	for (k = 0; k < rh->atmos->Nspace; k++) {
		neold[k]         = rh->atmos->ne[k];
		rh->atmos->ne[k] = (1.0 - NEFRACTION) * neold[k];
	}
	for (n = 1; n < rh->model->Natom; n++)
		RH_TRY_GOTO(result, failed, LTEpops(rh, &rh->model->atoms[n], Debeye = TRUE));

	/* --- Get reduced ionization fraction F --          -------------- */

	RH_TRY_GOTO(result, failed, FMetals(rh, Fmin));

	/* --- evaluate LTE populations for enhanced electron density -- -- */

	for (k = 0; k < rh->atmos->Nspace; k++)
		rh->atmos->ne[k] = (1.0 + NEFRACTION) * neold[k];
	for (n = 1; n < rh->model->Natom; n++)
		RH_TRY_GOTO(result, failed, LTEpops(rh, &rh->model->atoms[n], Debeye = TRUE));

	/* --- Get enhanced ionization fraction F --         -------------- */

	RH_TRY_GOTO(result, failed, FMetals(rh, Fplus));

	/* --- get the numerical derivative, restore electron densities - - */

	for (k = 0; k < rh->atmos->Nspace; k++) {
		dFdne[k]         = (Fplus[k] - Fmin[k]) / (2.0 * NEFRACTION * neold[k]);
		rh->atmos->ne[k] = neold[k];
	}
	/* --- Restore the LTE populations --                 ------------- */

	for (n = 1; n < rh->model->Natom; n++)
		RH_TRY_GOTO(result, failed, LTEpops(rh, &rh->model->atoms[n], Debeye = TRUE));

	free(neold);
	free(Fmin);
	free(Fplus);
	return RH_OK;

	/* --- After a failure: the electron density restored -- -------- */

failed:
	for (k = 0; k < rh->atmos->Nspace; k++) rh->atmos->ne[k] = neold[k];
nomem: /* before ne was touched: nothing to restore */
	free(neold);
	free(Fmin);
	free(Fplus);
	return result;
}
/* ------- end ---------------------------- dFMetals.c -------------- */
