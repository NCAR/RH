/* ------- file: -------------------------- broad.c -----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu May 20 14:26:44 2021 --

	   --------------------------                      ----------RH-- */

/* --- Routines for line broadening, including van der Waals and
	   Stark broadening by electronic collisions. --   -------------- */

#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "constant.h"
#include "error.h"
#include "inputs.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- overlyingContinuum.c --- */

int overlyingContinuum(const Atom *atom, int level)
{
	register int ic;

	/* --- The first level after level that is in a higher ionization
		   stage (the overlying continuum of the van der Waals and
		   Stark broadening); -1 if there is none. The loop is bound
		   by the number of levels: the stages of a model atom need
		   not increase (the file of CI-VI is not monotone), buildAtom
		   refuses a line that needs an overlying continuum that is
		   not there -- ------------------------------------------- */

	for (ic = level + 1; ic < atom->Nlevel; ic++)
		if (atom->stage[ic] >= atom->stage[level] + 1) return ic;
	return -1;
}
/* ------- end ---------------------------- overlyingContinuum.c --- */

/* ------- begin -------------------------- VanderWaals.c ----------- */

void VanderWaals(RHState *rh, AtomicLine *line, double *GvdW)
{
	/* --- Compute van der Waals broadening in Lindholm theory with
		   Unsold's approximation for the interaction coefficient C_6.

	  See: Traving 1960, "Uber die Theorie der Druckverbreiterung
			 von Spektrallinien", p 91-97
		-- Mihalas 1978, p. 282ff, and Table 9-1.

		   Gamma = 8.08 * vrel^3/5 * C_6^2/5 * atmos.H.ntotal_neutral


		   Or with parametrization using Smirnov-Roueff potential.

	  See: DeRidder & van Rensbergen 1976, A&A Suppl. 23, 147-165

		   Gamma = alpha * T^{beta} * atmos.H.ntotal_neutral


		   Or with the Anstee, Barklem & O'Mara formalism.

	  See: Anstee & O'Mara 1995, MNRAS 276, 859-866
		   Barklem & O'Mara 1998, MNRAS 300, 863-871

		   Gamma =
			(4/pi)^(alpha/2) Gam((4-alpha)/2) v_0 sigma(v_0)(vmean/v_0)^(1-alpha)

															 -- ------- */

	const char   routineName[] = "VanderWaals";
	register int k;

	int    i, j, ic, Z;
	double vrel35_H, vrel35_He       = 0.0, fourPIeps0, deltaR, cross, gammaCorrH,
					 gammaCorrHe, *T = rh->atmos->T, C625 = 0.0;
	Atom    *atom = line->atom;
	Element *He   = &rh->model->elements[1];

	j = line->j;
	i = line->i;

	if (line->vdWaals == UNSOLD || line->vdWaals == BARKLEM) {
		fourPIeps0 = 4.0 * PI * EPSILON_0;

		vrel35_He = pow(8.0 * KBOLTZMANN / (PI * AMU * atom->weight) *
							(1.0 + atom->weight / He->weight),
						0.3);

		Z  = atom->stage[j] + 1;
		ic = overlyingContinuum(atom, j);
		RH_ASSERT(rh, ic >= 0, routineName, "Atom %s: line %d -> %d has no overlying continuum above its upper level (buildAtom checks)",
				  atom->ID, j, i);

		deltaR = SQ(E_RYDBERG / (atom->E[ic] - atom->E[j])) -
				 SQ(E_RYDBERG / (atom->E[ic] - atom->E[i]));
		C625 = pow(2.5 * (SQ(Q_ELECTRON) / fourPIeps0) * (ABARH / fourPIeps0) *
					   2 * PI * SQ(Z * RBOHR) / HPLANCK * deltaR,
				   0.4);
	}

	switch (line->vdWaals) {
	case UNSOLD:

		/* --- Relative velocity of radiator and perturber with Maxwellian
			   velocity distributions --                   -------------- */

		vrel35_H = pow(8.0 * KBOLTZMANN / (PI * AMU * atom->weight) *
						   (1.0 + atom->weight / rh->model->H->weight),
					   0.3);

		cross = 8.08 * (line->cvdWaals[0] * vrel35_H + line->cvdWaals[2] * He->abund * vrel35_He) * C625;

		for (k = 0; k < rh->atmos->Nspace; k++)
			GvdW[k] = cross * pow(T[k], 0.3);

		break;

	case RIDDER_RENSBERGEN:

		/* --- alpha = 1.0E-8 * cvdW[0]  (Hydrogen broadening)
					 = 1.0E-9 * cvdW[1]  (Helium broadening) -- --------- */

		gammaCorrH = 1.0E-8 * CUBE(CM_TO_M) *
					 pow(1.0 + rh->model->H->weight / atom->weight, line->cvdWaals[1]);
		gammaCorrHe = 1.0E-9 * CUBE(CM_TO_M) *
					  pow(1.0 + He->weight / atom->weight, line->cvdWaals[3]);

		for (k = 0; k < rh->atmos->Nspace; k++)
			GvdW[k] = gammaCorrH * line->cvdWaals[0] *
						  pow(T[k], line->cvdWaals[1]) +
					  gammaCorrHe * line->cvdWaals[2] *
						  pow(T[k], line->cvdWaals[3]) * He->abund;

		break;

	case BARKLEM:

		/* --- Use UNSOLD for the Helium contribution --   -------------- */

		cross = 8.08 * line->cvdWaals[2] * He->abund * vrel35_He * C625;

		for (k = 0; k < rh->atmos->Nspace; k++)
			GvdW[k] = line->cvdWaals[0] *
						  pow(rh->atmos->T[k], (1.0 - line->cvdWaals[1]) / 2.0) +
					  cross * pow(T[k], 0.3);

		break;

	default:
		/* --- readAtom sets only UNSOLD, RIDDER_RENSBERGEN or BARKLEM */
		RH_ASSERT(rh, FALSE, routineName,
				  "Unknown method for van der Waals broadening %d, line %d -> %d",
				  line->vdWaals, line->j, line->i);
	}
	/* --- Multiply with the Hydrogen ground level population -- ------ */

	for (k = 0; k < rh->atmos->Nspace; k++) GvdW[k] *= atomState(rh, rh->model->H)->n[0][k];
}
/* ------- end ---------------------------- VanderWaals.c ----------- */

/* ------- begin -------------------------- Stark.c ----------------- */

#define AVERAGE_ATOMIC_WEIGHT 28.0

void Stark(RHState *rh, AtomicLine *line, double *GStark)
{
	/* --- Quadratic Stark broadening by electrons and singly charged
		   ions.

		   Gamma = 11.37 * vrel^1/3 * C_4^2/3 * (ne + nion)

	   Use estimate for C_4 from Traving.

	  See: Traving 1960, "Uber die Theorie der Druckverbreiterung
				   von Spektrallinien", p 93

		-- Mihalas 1978, p. 282ff, and Table 9-1.

		-- David F. Gray, Observation and Analysis of Stellar
		   Photospheres (1992), 2nd ed., p. 216, eq. 11.33


		   if line->cStark < 0 then Gamma = abs(line->cStark) * ne
		   --                                            -------------- */

	const char   routineName[] = "Stark";
	register int k, ic;

	int    Z;
	double C4, C, Cm, m_electron = M_ELECTRON / AMU, cStark23, cStark,
					  neff_u, neff_l, m_atom_avg = AVERAGE_ATOMIC_WEIGHT, vrel,
					  E_Rydberg;
	Atom *atom = line->atom;

	if (line->cStark < 0.0) {
		cStark = fabs(line->cStark);
		for (k = 0; k < rh->atmos->Nspace; k++)
			GStark[k] = cStark * rh->atmos->ne[k];
	} else {
		/* --- Constants for relative velocity. We assume that nion = ne
			   (see Gray), and that the average atomic weight of ionic
			   perturbers is given by AVERAGE_ATOMIC_WEIGHT. -- --------- */

		C  = 8.0 * KBOLTZMANN / (PI * AMU * atom->weight);
		Cm = pow(1.0 + atom->weight / m_electron, 0.16666667) +
			 pow(1.0 + atom->weight / m_atom_avg, 0.16666667);

		/* --- Find core charge Z and effective quantum numbers neff_u
			   and neff_l for upper and lower level --     -------------- */

		Z  = atom->stage[line->i] + 1;
		ic = overlyingContinuum(atom, line->i);
		RH_ASSERT(rh, ic >= 0, routineName, "Atom %s: line %d -> %d has no overlying continuum above its lower level (buildAtom checks)",
				  atom->ID, line->j, line->i);

		if ((atom->E[ic] - atom->E[line->i]) <= 0.0 ||
			(atom->E[ic] - atom->E[line->j]) <= 0.0) {
			cStark23 = 0.0;
		} else {
			E_Rydberg = E_RYDBERG / (1.0 + M_ELECTRON / (atom->weight * AMU));
			neff_l    = Z * sqrt(E_Rydberg / (atom->E[ic] - atom->E[line->i]));
			neff_u    = Z * sqrt(E_Rydberg / (atom->E[ic] - atom->E[line->j]));

			C4 = (SQ(Q_ELECTRON) / (4.0 * PI * EPSILON_0)) * RBOHR *
				 (2.0 * PI * SQ(RBOHR) / HPLANCK) / (18.0 * SQ(Z) * SQ(Z)) *
				 (SQ(neff_u * (5.0 * SQ(neff_u) + 1.0)) -
				  SQ(neff_l * (5.0 * SQ(neff_l) + 1.0)));
			cStark23 = 11.37 * pow(line->cStark * C4, 0.66666667);
		}
		for (k = 0; k < rh->atmos->Nspace; k++) {
			vrel      = pow(C * rh->atmos->T[k], 0.16666667) * Cm;
			GStark[k] = cStark23 * vrel * rh->atmos->ne[k];
		}
	}
}
/* ------- end ---------------------------- Stark.c ----------------- */

/* ------- begin -------------------------- StarkLinear.c ----------- */

void StarkLinear(RHState *rh, AtomicLine *line, double *GStark)
{
	/* --- Linear Stark broadening by electrons for hydrogen lines.

	  See: K. Sutton (1978), JQSRT 20, 333-343

		   GStark = a_1 * [0.60 * (n_u^2 - n_l^2) * (N_e)^(2/3) * CM_TO_M^2]
		   --                                            -------------- */

	const char   routineName[] = "StarkLinear";
	register int k;

	char   config[ATOM_LABEL_SIZE + 1], *ptr; /* a label is at most ATOM_LABEL_WIDTH characters (B-95: four) */
	int    n_upper, n_lower;
	double a1, C;
	Atom  *atom = line->atom;

	/* --- Damping calls this only for hydrogen --       -------------- */

	RH_ASSERT(rh, strstr(atom->ID, "H ") != NULL, routineName,
			  "Model is not a hydrogen atom: %s", atom->ID);
	/* --- Find principal quantum number of lower and upper level -- -- */

	config[0] = '\0';
	sscanf(atom->label[line->i], "H I " SCAN_TOKEN(ATOM_LABEL_SIZE), config);
	ptr = config;
	while (isdigit(*ptr)) ptr++;
	*ptr = ' ';
	sscanf(config, "%d", &n_lower);

	config[0] = '\0';
	sscanf(atom->label[line->j], "H I " SCAN_TOKEN(ATOM_LABEL_SIZE), config);
	ptr = config;
	while (isdigit(*ptr)) ptr++;
	*ptr = ' ';
	sscanf(config, "%d", &n_upper);

	if (n_upper - n_lower == 1)
		a1 = 0.642;
	else
		a1 = 1.0;

	C = a1 * 0.6 * (SQ(n_upper) - SQ(n_lower)) * SQ(CM_TO_M);
	for (k = 0; k < rh->atmos->Nspace; k++)
		GStark[k] = C * pow(rh->atmos->ne[k], 0.66666667);
}
/* ------- end ---------------------------- StarkLinear.c ----------- */

/* ------- begin -------------------------- Damping.c --------------- */

void Damping(RHState *rh, AtomicLine *line, double *adamp)
{
	register int k;

	double cDop, *Qelast;
	Atom  *atom;

	cDop = (NM_TO_M * line->lambda0) / (4.0 * PI);

	atom   = line->atom;
	Qelast = (double *) callocOrAbort(rh->atmos->Nspace, sizeof(double));

	/* --- Add van der Waals broadening --             -------------- */

	if ((line->cvdWaals[0] > 0.0) || (line->cvdWaals[2] > 0.0)) {
		VanderWaals(rh, line, adamp);
		for (k = 0; k < rh->atmos->Nspace; k++) Qelast[k] += adamp[k];
	}
	/* --- Add Quadratic Stark broadening --           -------------- */

	if (line->cStark != 0.0) {
		Stark(rh, line, adamp);
		for (k = 0; k < rh->atmos->Nspace; k++) Qelast[k] += adamp[k];
	}
	/* --- Add Linear Stark broadening for hydrogen only -- --------- */

	if (strstr(atom->ID, "H ")) {
		StarkLinear(rh, line, adamp);
		for (k = 0; k < rh->atmos->Nspace; k++) Qelast[k] += adamp[k];
	}
	/* --- Store the total rate of elastic collisions in case of PRD  */

	if (line->PRD && lineState(rh, line)->Qelast != NULL) {
		for (k = 0; k < rh->atmos->Nspace; k++)
			lineState(rh, line)->Qelast[k] = Qelast[k];
	}
	for (k = 0; k < rh->atmos->Nspace; k++)
		adamp[k] = (line->Grad + Qelast[k]) * cDop / atomState(rh, atom)->vbroad[k];

	free(Qelast);
}
/* ------- end ---------------------------- Damping.c --------------- */

/* ------- begin -------------------------- MolecularDamping.c ------ */

void MolecularDamping(RHState *rh, MolecularLine *mrt, double *adamp)
{
	register int k;

	double    cDop;
	Molecule *molecule;

	cDop     = (NM_TO_M * mrt->lambda0) / (4.0 * PI);
	molecule = mrt->molecule;

	/* --- For now only natural broadening due to the line itself. -- - */

	for (k = 0; k < rh->atmos->Nspace; k++)
		adamp[k] = mrt->Aji * cDop / moleculeState(rh, molecule)->vbroad[k];
}
/* ------- end ---------------------------- MolecularDamping.c ------ */
