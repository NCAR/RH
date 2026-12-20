/* ------- file: -------------------------- solvene.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Feb  3 11:23:58 2021 --

	   --------------------------                      ----------RH-- */

/* --- Various routines to solve for the electron density, given:

	   T     -- The kinetic electron temperature
	   nHtot -- The total hydrogen density

	   Assuming Saha - Boltzmann for the equilibrium between the
	   ionization stages, and using the NON-LTE values for atoms that
	   MLTEpops = TRUE.

  See: D. Mihalas (1978), in "Stellar Atmospheres", pp. 114-119


	   When keyword fromscratch is set the electron density is
	   calculated from scratch, using pure Hydrogen ionization
	   as initial guess. Otherwise, the values passed in ne are used.

	   Correction from Chris Osborne, Glasgow University (CMO) in
		 getfjk().
	   --                                              -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "constant.h"
#include "error.h"
#include "statistics.h"
#include "state.h"

#define MAX_ELECTRON_ERROR        1.0E-2
#define N_MAX_ELECTRON_ITERATIONS 100
#define N_MAX_ELEMENT             26

/* --- Function prototypes --                          -------------- */

double getKuruczpf(RHState *rh, Element *element, int stage, int k);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- Solve_ne.c -------------- */

static rh_status solveNe(RHState *rh, double *ne, bool_t fromscratch, int Nfixed,
						 double *neChange);

rh_status Solve_ne(RHState *rh, double *ne, bool_t fromscratch)
{
	double neChange;

	return solveNe(rh, ne, fromscratch, 0, &neChange);
}

/* --- For the map G with ne in the state (S-2b, docs/SOLVER.md): the
	   Newton iteration starts from the given ne and always does Niter
	   steps (no early exit, so that the result is a smooth function of
	   the state). Returns the largest relative change of the last
	   step --                                         -------------- */

rh_status Solve_ne_OfState(RHState *rh, double *ne, int Niter, double *neChange)
{
	return solveNe(rh, ne, FALSE, Niter, neChange);
}

static rh_status solveNe(RHState *rh, double *ne, bool_t fromscratch, int Nfixed,
						 double *neChange)
{
	const char   routineName[] = "Solvene";
	register int k, n, j;

	int     Nmaxstage, niter;
	double *fjk, *dfjk, error, ne_old, akj, sum, PhiH, C1, Uk,
		dne = 0.0, *np, PhiHmin, dnemax = 0.0;

	*neChange = 0.0;
	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	C1 = (HPLANCK / (2.0 * PI * M_ELECTRON)) * (HPLANCK / KBOLTZMANN);

	/* --- Figure out the largest array size needed so that we do not
		   have to allocate and free memory all the time -- ----------- */

	Nmaxstage = 0;
	for (n = 0; n < rh->model->Nelem; n++)
		Nmaxstage = MAX(Nmaxstage, rh->model->elements[n].Nstage);
	fjk  = (double *) mallocOrAbort(Nmaxstage * sizeof(double));
	dfjk = (double *) mallocOrAbort(Nmaxstage * sizeof(double));

	np = atomState(rh, rh->model->H)->n[rh->model->H->Nlevel - 1];
	for (k = 0; k < rh->atmos->Nspace; k++) {
		if (fromscratch) {

			/* --- Get the initial solution from ionization of H only -- -- */

			if (rh->atmos->H_LTE) {
				Uk   = getKuruczpf(rh, &rh->model->elements[0], 0, k);
				PhiH = 0.5 * pow(C1 / rh->atmos->T[k], 1.5) *
					   exp(Uk + rh->model->elements[0].ionpot[0] / (KBOLTZMANN * rh->atmos->T[k]));
				ne_old = (sqrt(1.0 + 4.0 * rh->atmos->nHtot[k] * PhiH) - 1.0) / (2.0 * PhiH);
			} else
				ne_old = np[k];

			/* --- Copy into ne as well to calculate first fij and dfij - - */

			ne[k] = ne_old;
		} else {
			/* --- Use original electron density as starting guess -- ----- */

			ne_old = ne[k];
		}

		niter = 0;
		while (niter < ((Nfixed > 0) ? Nfixed : N_MAX_ELECTRON_ITERATIONS)) {
			error = ne_old / rh->atmos->nHtot[k];
			sum   = 0.0;

			for (n = 0; n < rh->model->Nelem; n++) {
				getfjk(rh, &rh->model->elements[n], ne_old, k, fjk, dfjk);

				/* --- Contribution from Hminus --             -------------- */

				if (n == 0) {
					PhiHmin = 0.25 * pow(C1 / rh->atmos->T[k], 1.5) *
							  exp(E_ION_HMIN / (KBOLTZMANN * rh->atmos->T[k]));
					error += ne_old * fjk[0] * PhiHmin;
					sum -= (fjk[0] + ne_old * dfjk[0]) * PhiHmin;
				}

				for (j = 1; j < rh->model->elements[n].Nstage; j++) {
					akj = rh->model->elements[n].abund * j;
					error -= akj * fjk[j];
					sum += akj * dfjk[j];
				}
			}

			ne[k] = ne_old -
					rh->atmos->nHtot[k] * error / (1.0 - rh->atmos->nHtot[k] * sum);
			dne    = fabs((ne[k] - ne_old) / ne_old);
			ne_old = ne[k];

			if (dne <= MAX_ELECTRON_ERROR && Nfixed == 0) break;
			niter++;
		}
		dnemax = MAX(dnemax, dne);

		if (dne > MAX_ELECTRON_ERROR && Nfixed == 0) {
			Warning(rh, routineName, "Electron density iteration not converged:\n"
									 " spatial location: %d, temperature: %6.1f [K], \n"
									 " density: %9.3E [m^-3],\n dnemax: %9.3E\n",
					k, rh->atmos->T[k], rh->atmos->nHtot[k], dne);
		}
	}

	free(fjk);
	free(dfjk);

	RH_TRY(stageTimer(rh, 3, STAGE_POLL, "Electron density"));

	*neChange = dnemax;
	return RH_OK;
}
/* ------- end ---------------------------- Solve_ne.c -------------- */

/* ------- begin -------------------------- getfjk.c ---------------- */

void getfjk(RHState *rh, Element *element, double ne, int k, double *fjk, double *dfjk)
{
	register int i, j;

	double C1, sum1, sum2, CT_ne, Uk, Ukp1;
	Atom  *atom;

	/* --- Get the fractional population f_j(ne, T) = N_j/N for element
		   element and its partial derivative with ne.

		   CMO correction in evaluation of fjk --         ------------- */

	if (element->model && atomState(rh, element->model)->NLTEpops) {

		/* --- If element has NLTE populations then use these -- -------- */

		atom = element->model;

		for (j = 0; j < element->Nstage; j++) {
			fjk[j]  = 0.0;
			dfjk[j] = 0.0;
		}
		for (i = 0; i < atom->Nlevel; i++)

			/* --- Correction (CMO): no multiplication with stage[i] -- --- */

			fjk[atom->stage[i]] += atomState(rh, atom)->n[i][k];

		for (j = 0; j < element->Nstage; j++) fjk[j] /= atomState(rh, atom)->ntotal[k];
	} else {

		/* --- Else use estimate from LTE from Kurucz partition
			   functions --                                -------------- */

		C1 = (HPLANCK / (2.0 * PI * M_ELECTRON)) * (HPLANCK / KBOLTZMANN);

		CT_ne   = 2.0 * pow(C1 / rh->atmos->T[k], -1.5) / ne;
		sum1    = 1.0;
		sum2    = 0.0;
		fjk[0]  = 1.0;
		dfjk[0] = 0.0;

		Uk = getKuruczpf(rh, element, 0, k);
		for (j = 1; j < element->Nstage; j++) {
			Ukp1 = getKuruczpf(rh, element, j, k);

			fjk[j] = fjk[j - 1] * CT_ne *
					 exp(Ukp1 - Uk - element->ionpot[j - 1] / (KBOLTZMANN * rh->atmos->T[k]));
			dfjk[j] = -j * fjk[j] / ne;
			sum1 += fjk[j];
			sum2 += dfjk[j];
			Uk = Ukp1;
		}

		for (j = 0; j < element->Nstage; j++) {
			fjk[j] /= sum1;
			dfjk[j] = (dfjk[j] - fjk[j] * sum2) / sum1;
		}
	}
}
/* ------- end ---------------------------- getfjk.c ---------------- */

/* ------- begin -------------------------- getKuruczpf.c ----------- */

double getKuruczpf(RHState *rh, Element *element, int stage, int k)
{
	bool_t hunt = TRUE;
	double Uk;

	Linear(rh->model->Npf, rh->model->Tpf, element->pf[stage],
		   1, &rh->atmos->T[k], &Uk, hunt);

	return Uk;
}
/* ------- end ---------------------------- getKuruczpf.c ----------- */
