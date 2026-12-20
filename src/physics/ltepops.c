/* ------- file: -------------------------- ltepops.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu May  6 15:43:59 2021 --

	   --------------------------                      ----------RH-- */

/* --- Various routines to calculate LTE populations -- ------------- */

#include <math.h>
#include <stdlib.h>
#include <float.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "constant.h"
#include "error.h"
#include "statistics.h"
#include "state.h"
#include "negtau.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- lognormalize.c --------- */

static void lognormalize(double **x, int N, int k, double total, bool_t clip)
{
	/* --- Turns the logarithms x[i][k], i = 0..N-1, of a set of
		   populations known up to a common factor into the populations
		   that sum to total: exp(x - max x) is at most 1, so that the
		   largest is exact and the others underflow only on their
		   own, whatever the spread of the logs. With clip set, no
		   population is smaller than DBL_MIN: the last guard against
		   exact zeros in ratios of populations (but not where total is
		   zero, then all are zero).
		   --                                            -------------- */

	register int i;

	double xmax = x[0][k], sum = 0.0;

	for (i = 1; i < N; i++) xmax = MAX(xmax, x[i][k]);
	for (i = 0; i < N; i++) {
		x[i][k] = exp(x[i][k] - xmax);
		sum += x[i][k];
	}
	for (i = 0; i < N; i++) {
		x[i][k] = (total > 0.0) ? x[i][k] * (total / sum) : 0.0;
		if (clip && total > 0.0) x[i][k] = MAX(x[i][k], DBL_MIN);
	}
}
/* ------- end ---------------------------- lognormalize.c --------- */

/* ------- begin -------------------------- LTEpops.c --------------- */

rh_status LTEpops(RHState *rh, Atom *atom, bool_t Debeye)
{
	register int k, i, m;

	char      labelStr[MAX_LINE_SIZE];
	int       Z, *dZ, *nDebeye, Nspace = rh->atmos->Nspace;
	double    lcNe_T, dE_kT, dEion = 0.0, c1, c2 = 0.0, *lgi0, *dE;
	rh_status status = RH_OK;

	/* --- Computes LTE populations of a given atom.
		   Takes account of Debeye shielding and lowering of the ionization
		   potential when Debeye is set to TRUE.

		   The populations are computed in logarithms, relative to the
		   largest term (lognormalize), so that they do not underflow or
		   overflow in a many-stage atom when the stages differ by many
		   orders of magnitude: the dominant level is then exact and a
		   minor one underflows only on its own account.

			 dE_ion = -Z * (e^2/4PI*EPSILON_0) / D           [J]
				  D = sqrt(EPSILON_0/(2e^2)) * sqrt(kT/ne)   [m]

	  See: Mihalas (78), pp. 293-295

		 --                                              -------------- */

	for (k = 0; k < Nspace; k++) {
		if (rh->atmos->ne[k] <= 0.0) {
			return Fail(rh, negTauInTrial(rh) ? RH_E_TRIAL : RH_E_DATA, "LTEpops",
						"Electron density must be positive for LTE populations "
						"(atom %s, ne[%d] = %g)\n",
						atom->ID, k, rh->atmos->ne[k]);
		}
	}
	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	/* --- Depth-independent constants --               --------------- */

	c1 = (HPLANCK / (2.0 * PI * M_ELECTRON)) * (HPLANCK / KBOLTZMANN);

	/* --- Determine the total lowering of ionization potential due
		   to Debeye shielding (zero without), and the quantities that
		   only depend on the level --                  --------------- */

	if (Debeye)
		c2 = sqrt(8.0 * PI / KBOLTZMANN) *
			 pow(SQ(Q_ELECTRON) / (4.0 * PI * EPSILON_0), 1.5);

	nDebeye = NULL;
	dZ      = NULL;
	lgi0    = NULL;
	dE      = NULL;
	RH_TRY_GOTO(status, cleanup, RH_CALLOC(rh, nDebeye, atom->Nlevel));
	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, dZ, atom->Nlevel));
	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, lgi0, atom->Nlevel));
	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, dE, atom->Nlevel));
	for (i = 0; i < atom->Nlevel; i++) {
		dZ[i]   = atom->stage[i] - atom->stage[0];
		dE[i]   = atom->E[i] - atom->E[0];
		lgi0[i] = log(atom->g[i] / atom->g[0]);
		if (Debeye && i > 0) {
			Z = atom->stage[i];
			for (m = 1; m <= dZ[i]; m++, Z++) nDebeye[i] += Z;
		}
	}
	/* --- Solve Saha-Boltzmann equilibrium equations --  ------------- */

	for (k = 0; k < Nspace; k++) {
		if (Debeye) dEion = c2 * sqrt(rh->atmos->ne[k] / rh->atmos->T[k]);
		lcNe_T = log(0.5 * rh->atmos->ne[k]) + 1.5 * log(c1 / rh->atmos->T[k]);

		/* --- The logarithm of nstar[i] / nstar[0] --  -------------- */

		atomState(rh, atom)->nstar[0][k] = 0.0;
		for (i = 1; i < atom->Nlevel; i++) {
			dE_kT = (dE[i] - nDebeye[i] * dEion) / (KBOLTZMANN * rh->atmos->T[k]);

			atomState(rh, atom)->nstar[i][k] = lgi0[i] - dE_kT;
			if (dZ[i] != 0) atomState(rh, atom)->nstar[i][k] -= dZ[i] * lcNe_T;
		}
		lognormalize(atomState(rh, atom)->nstar, atom->Nlevel, k, atomState(rh, atom)->ntotal[k], TRUE);
	}

	sprintf(labelStr, "LTEpops %2s", atom->ID);
	RH_TRY_GOTO(status, cleanup, stageTimer(rh, 3, STAGE_POLL, labelStr));

cleanup:
	free(nDebeye);
	free(dZ);
	free(lgi0);
	free(dE);
	return status;
}
/* ------- end ---------------------------- LTEpops.c --------------- */

/* ------- begin -------------------------- LTEpops_elem.c ---------- */

rh_status LTEpops_elem(RHState *rh, Element *element)
{
	register int k, i;

	bool_t    hunt;
	double   *Uk, *Ukp1, C1, *lCT_ne, ln2 = log(2.0);
	rh_status status = RH_OK;

	for (k = 0; k < rh->atmos->Nspace; k++) {
		if (rh->atmos->ne[k] <= 0.0) {
			return Fail(rh, negTauInTrial(rh) ? RH_E_TRIAL : RH_E_DATA, "LTEpops_elem",
						"Electron density must be positive for LTE populations "
						"(element %s, ne[%d] = %g)\n",
						element->ID, k, rh->atmos->ne[k]);
		}
	}
	RH_TRY(stageTimer(rh, 4, STAGE_START, NULL));

	C1 = (HPLANCK / (2.0 * PI * M_ELECTRON)) * (HPLANCK / KBOLTZMANN);

	lCT_ne = NULL;
	Uk     = NULL;
	Ukp1   = NULL;
	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, lCT_ne, rh->atmos->Nspace));
	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, Uk, rh->atmos->Nspace));
	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, Ukp1, rh->atmos->Nspace));

	for (k = 0; k < rh->atmos->Nspace; k++) {
		/* --- ln(CT_ne) of the Saha equation; n[i] holds ln(n_i/n_0) -- */

		lCT_ne[k]                          = ln2 - 1.5 * log(C1 / rh->atmos->T[k]) - log(rh->atmos->ne[k]);
		elementState(rh, element)->n[0][k] = 0.0;
	}

	Linear(rh->model->Npf, rh->model->Tpf, element->pf[0],
		   rh->atmos->Nspace, rh->atmos->T, Uk, hunt = TRUE);

	for (i = 1; i < element->Nstage; i++) {
		Linear(rh->model->Npf, rh->model->Tpf, element->pf[i],
			   rh->atmos->Nspace, rh->atmos->T, Ukp1, hunt = TRUE);

		for (k = 0; k < rh->atmos->Nspace; k++) {
			elementState(rh, element)->n[i][k] = elementState(rh, element)->n[i - 1][k] + lCT_ne[k] + Ukp1[k] - Uk[k] -
												 element->ionpot[i - 1] / (KBOLTZMANN * rh->atmos->T[k]);
		}
		SWAPPOINTER(Uk, Ukp1);
	}

	/* --- Normalize relative to the most populated stage, so that
		   neither the products of many Saha factors nor their sum can
		   underflow or overflow: the dominant stages are exact, the
		   minor ones underflow only on their own -- -------------- */

	for (k = 0; k < rh->atmos->Nspace; k++)
		lognormalize(elementState(rh, element)->n, element->Nstage, k,
					 element->abund * rh->atmos->nHtot[k], FALSE);

cleanup:
	free(lCT_ne);
	free(Uk);
	free(Ukp1);
	return status;
}
/* ------- end ---------------------------- LTEpops_elem.c ---------- */

/* ------- begin -------------------------- LTEmolecule.c ----------- */

rh_status LTEmolecule(RHState *rh, Molecule *molecule)
{
	/* --- Calculate partition functions for each molecular vibrational
		   state v of the molecule. LTE populations are then given by:

		   nv^*[k] = n[k] * pfv[v][k] / pf[k],

		   with n, pfv and pf from the molecule's record.

	 Note: The actual LTE populations are calculated (in initSolution)
		   only after chemical equilibrium has been established.
		   --                                            -------------- */

	register int k, v, J, kr;

	char           labelStr[MAX_LINE_SIZE];
	double         gJ, **E;
	MolecularLine *mrt;

	/* --- Its only caller, readMolecule, tests this -- ------------- */

	RH_ASSERT(rh, molecule->active, "LTEmolecule", "Molecule must be active: %s\n", molecule->ID);
	RH_TRY(stageTimer(rh, 4, STAGE_START, NULL)); /* its own start: the poll below was the element's (Q-79) */

	/* --- Fill energy matrix --                         -------------- */

	RH_TRY(allocMatrixDouble(rh, molecule->Nv, molecule->NJ, &E));
	for (kr = 0; kr < molecule->Nrt; kr++) {
		mrt = molecule->mrt + kr;

		E[mrt->vi][(int) (mrt->gi - 1) / 2] = mrt->Ei;
		E[mrt->vj][(int) (mrt->gj - 1) / 2] = mrt->Ej;
	}

	for (k = 0; k < rh->atmos->Nspace; k++)
		moleculeState(rh, molecule)->pf[k] = 0.0;

	for (v = 0; v < molecule->Nv; v++) {
		for (J = 0; J < molecule->NJ; J++) {
			gJ = 2 * J + 1;
			for (k = 0; k < rh->atmos->Nspace; k++)
				moleculeState(rh, molecule)->pfv[v][k] +=
					gJ * exp(-E[v][J] / (KBOLTZMANN * rh->atmos->T[k]));
		}
		/*  --- Also store the total partition function here -- --------- */

		for (k = 0; k < rh->atmos->Nspace; k++)
			moleculeState(rh, molecule)->pf[k] += moleculeState(rh, molecule)->pfv[v][k];
	}

	freeMatrix(rh, (void **) E);

	sprintf(labelStr, "LTEpops %3s", molecule->ID);
	return stageTimer(rh, 4, STAGE_POLL, labelStr);
}
/* ------- end ---------------------------- LTEmolecule.c ----------- */

/* ------- begin -------------------------- SetLTEQuantities.c ------ */

rh_status SetLTEQuantities(RHState *rh)
{
	register int n;

	bool_t Debeye = TRUE;
	Atom  *atom;

	for (n = 0; n < rh->model->Natom; n++) {
		atom = &rh->model->atoms[n];

		/* --- Get LTE populations for each atom --        -------------- */

		RH_TRY(LTEpops(rh, atom, Debeye));

		if (atom->active) {

			/* --- The collision rates, from the records read with the
				   atom (Q-63); again whenever the electron density changes
				   (SOLVE_NE = ITERATION) --                 -------------- */

			RH_TRY(CollisionRate(rh, atom));

			/* --- Compute the fixed rates and store in Cij -- ------------ */

			if (atom->Nfixed > 0) RH_TRY(FixedRate(rh, atom));
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- SetLTEQuantities.c ------ */
