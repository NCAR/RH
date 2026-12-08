/* ------- file: -------------------------- barklem.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Mar 24 16:58:54 2022 --

	   --------------------------                      ----------RH-- */

/* --- Routines to deal with Collisional broadening as formulated by
	   Barklem et al.

  See: - Anstee & O'Mara 1995, MNRAS 276, 859-866 (s-p, p-s)
	   - Barklem & O'Mara 1997, MNRAS 290, 102 (p-d, d-p)
	   - Barklem, O'Mara & Ross 1998, MNRAS 296, 1057-1060 (d-f, f-d)
	   - Barklem, O'Mara 1998, MNRAS 300, 863-871
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "constant.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "tables.h"

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- determinate_abo.c ------- */

bool_t determinate_abo(RHState *rh, char *label, int *l)
{
	const char routineName[] = "determinate";

	char multiplet[ATOM_LABEL_WIDTH + 1], *ptr, **words, orbit[ATOM_LABEL_SIZE + 1];
	int  count, multiplicity;

	/* --- Get the principal, spin, orbital, and angular quantum numbers
		   from the atomic label --                      -------------- */

	strcpy(multiplet, label);
	ptr = multiplet + (strlen(multiplet) - 1);
	while ((*ptr != 'E') && (*ptr != 'O') && (ptr > multiplet)) ptr--;
	if (ptr > multiplet)
		*(ptr + 1) = '\0';
	else {
		Warning(rh, routineName, "Cannot determine parity of atomic level %s", label);
		return FALSE;
	}

	words = getWords(multiplet, " ", &count);
	if (count < 2) {
		free(words);
		Warning(rh, routineName, "Cannot determine the configuration of atomic level %s", label);
		return FALSE;
	}

	// ---JdlCR: get the level l from the level configuration, not from the spectral term! --- //
	/* --- A word is at most as long as the label, which orbit holds
		   (B-95: orbit was three characters) --          -------------- */

	orbit[0] = '\0';
	sscanf(words[count - 2], "%d" SCAN_TOKEN(ATOM_LABEL_SIZE), &multiplicity, orbit);
	free(words);

	/* --- Orbital quantum number --                     -------------- */

	*l = getOrbital(rh, toupper(orbit[0]));
	if (*l == -1) return FALSE;

	return TRUE;
}

/* ------- end ---------------------------- determinate_abo.c ------- */

/* ------- begin -------------------------- getBarklemTable.c ------- */

rh_status getBarklemTable(RHState *rh, enum Barklemtype type, const char *routineName,
						  const Barklemstruct **bs)
{
	/* --- The table of this type, read by the program (rhReadData);
		   absent, the failure is the one of the reader of old, here
		   where the table is first needed (rule R of Q-74) -- ----- */

	static const char *const what[3] = {"Barklem s-p table", "Barklem p-d table", "Barklem d-f table"};
	static const char *const key[3]  = {"data.barklem_sp", "data.barklem_pd", "data.barklem_df"};
	const BarklemTable      *t       = &rh->tables.barklem[type];

	if (!t->file.present)
		return tableAbsent(rh, routineName, &t->file, what[type], key[type], "Unable to open input file", "");
	*bs = &t->bs;
	return RH_OK;
}
/* ------- end ---------------------------- getBarklemTable.c ------- */

/* ------- begin -------------------------- getBarklemcross.c ------- */

bool_t getBarklemcross(RHState *rh, const Barklemstruct *bs, RLK_Line *rlk)
{
	int    index;
	double Z, neff1, neff2, findex1, findex2, reducedmass, meanvelocity,
		crossmean, E_Rydberg, deltaEi, deltaEj;
	Element *element;

	element = &rh->model.elements[rlk->pt_index - 1];

	/* --- Note: ABO tabulations are valid only for neutral atoms -- -- */

	if (rlk->cross < 20.0) {
		if (rlk->stage > 0)
			return FALSE;

		if ((deltaEi = element->ionpot[rlk->stage] - rlk->level_i.E) <= 0.0)
			return FALSE;
		if ((deltaEj = element->ionpot[rlk->stage] - rlk->level_j.E) <= 0.0)
			return FALSE;

		Z         = (double) (rlk->stage + 1);
		E_Rydberg = E_RYDBERG / (1.0 + M_ELECTRON / (element->weight * AMU));
		neff1     = Z * sqrt(E_Rydberg / deltaEi);
		neff2     = Z * sqrt(E_Rydberg / deltaEj);

		if (rlk->level_i.l > rlk->level_j.l) SWAPDOUBLE(neff1, neff2);

		if (neff1 < bs->neff1[0] || neff1 > bs->neff1[bs->N1 - 1])
			return FALSE;
		Locate(bs->N1, bs->neff1, neff1, &index);
		findex1 =
			(double) index + (neff1 - bs->neff1[index]) / BARKLEM_DELTA_NEFF;

		if (neff2 < bs->neff2[0] || neff2 > bs->neff2[bs->N2 - 1])
			return FALSE;
		Locate(bs->N2, bs->neff2, neff2, &index);
		findex2 =
			(double) index + (neff2 - bs->neff2[index]) / BARKLEM_DELTA_NEFF;

		/* --- Find interpolation in table --                -------------- */

		rlk->cross = cubeconvol(bs->N2, bs->N1,
								bs->cross[0], findex2, findex1);
		rlk->alpha = cubeconvol(bs->N2, bs->N1,
								bs->alpha[0], findex2, findex1);
	}

	reducedmass  = AMU / (1.0 / rh->model.H->weight + 1.0 / element->weight);
	meanvelocity = sqrt(8.0 * KBOLTZMANN / (PI * reducedmass));
	crossmean    = SQ(RBOHR) * pow(meanvelocity / 1.0E4, -rlk->alpha);

	rlk->cross *= 2.0 * pow(4.0 / PI, rlk->alpha / 2.0) *
				  exp(gammln((4.0 - rlk->alpha) / 2.0)) * meanvelocity * crossmean;

	rlk->vdwaals = BARKLEM;
	return TRUE;
}
/* ------- end ---------------------------- getBarklemcross.c ------- */

/* ------- begin -------------------------- getBarklemactivecross.c - */

rh_status getBarklemactivecross(RHState *rh, AtomicLine *line, bool_t *found)
{
	const char routineName[] = "getBarklemactivecross";
	bool_t     determined = TRUE, useBarklem = FALSE;
	int        index, Ll, Lu, i, j, ic;
	double     Z, neff1, neff2, findex1, findex2, reducedmass, meanvelocity,
		crossmean, E_Rydberg, deltaEi, deltaEj;
	Atom                *atom;
	const Barklemstruct *bs = NULL;

	*found = FALSE;
	atom   = line->atom;
	j      = line->j;
	i      = line->i;

	/* --- ABO tabulations are only valid for neutral atoms -- -------- */

	if (atom->stage[i] > 0)
		return RH_OK;

	/* --- Get the quantum numbers for orbital angular momentum -- ---- */

	determined &= determinate_abo(rh, atom->label[i], &Ll); // JdlCR: need to extract l, not L
	determined &= determinate_abo(rh, atom->label[j], &Lu); // JdlCR: need to extract L, not L

	/* --- See if one of the Barklem cases applies --    -------------- */

	if (determined) {
		if ((Ll == S_ORBIT && Lu == P_ORBIT) ||
			(Ll == P_ORBIT && Lu == S_ORBIT)) {
			RH_TRY(getBarklemTable(rh, SP, routineName, &bs));
			useBarklem = TRUE;
		} else if ((Ll == P_ORBIT && Lu == D_ORBIT) ||
				   (Ll == D_ORBIT && Lu == P_ORBIT)) {
			RH_TRY(getBarklemTable(rh, PD, routineName, &bs));
			useBarklem = TRUE;
		} else if ((Ll == D_ORBIT && Lu == F_ORBIT) ||
				   (Ll == F_ORBIT && Lu == D_ORBIT)) {
			RH_TRY(getBarklemTable(rh, DF, routineName, &bs));
			useBarklem = TRUE;
		}
	}
	if (!determined || !useBarklem) return RH_OK;

	/* --- Determine the index of the appropriate continuum level -- -- */

	Z = atom->stage[j] + 1;
	for (ic = j + 1; atom->stage[ic] < atom->stage[j] + 1; ic++);

	deltaEi   = atom->E[ic] - atom->E[i];
	deltaEj   = atom->E[ic] - atom->E[j];
	E_Rydberg = E_RYDBERG / (1.0 + M_ELECTRON / (atom->weight * AMU));

	neff1 = Z * sqrt(E_Rydberg / deltaEi);
	neff2 = Z * sqrt(E_Rydberg / deltaEj);

	if (Ll > Lu) SWAPDOUBLE(neff1, neff2);

	/* --- Interpolate according to effective principal quantum number  */

	if (neff1 < bs->neff1[0] || neff1 > bs->neff1[bs->N1 - 1])
		return RH_OK;
	Locate(bs->N1, bs->neff1, neff1, &index);
	findex1 =
		(double) index + (neff1 - bs->neff1[index]) / BARKLEM_DELTA_NEFF;

	if (neff2 < bs->neff2[0] || neff2 > bs->neff2[bs->N2 - 1])
		return RH_OK;
	Locate(bs->N2, bs->neff2, neff2, &index);
	findex2 =
		(double) index + (neff2 - bs->neff2[index]) / BARKLEM_DELTA_NEFF;

	/* --- Find interpolation in table --                -------------- */

	line->cvdWaals[0] = cubeconvol(bs->N2, bs->N1,
								   bs->cross[0], findex2, findex1);
	line->cvdWaals[1] = cubeconvol(bs->N2, bs->N1,
								   bs->alpha[0], findex2, findex1);

	reducedmass  = AMU / (1.0 / rh->model.atoms[0].weight + 1.0 / atom->weight);
	meanvelocity = sqrt(8.0 * KBOLTZMANN / (PI * reducedmass));
	crossmean    = SQ(RBOHR) * pow(meanvelocity / 1.0E4, -line->cvdWaals[1]);

	line->cvdWaals[0] *= 2.0 * pow(4.0 / PI, line->cvdWaals[1] / 2.0) *
						 exp(gammln((4.0 - line->cvdWaals[1]) / 2.0)) * meanvelocity * crossmean;

	/* --- Use UNSOLD for the contribution of Helium atoms -- ---------- */

	line->cvdWaals[2] = 1.0;
	line->cvdWaals[3] = 0.0;

	*found = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- getBarklemactivecross.c -- */

/* ------- begin -------------------------- getBarklemExplicit.c -- -- */

bool_t getBarklemExplicit(RHState *rh, AtomicLine *line)
{
	double reducedmass, meanvelocity, crossmean;
	Atom  *atom;

	atom = line->atom;

	reducedmass  = AMU / (1.0 / rh->model.atoms[0].weight + 1.0 / atom->weight);
	meanvelocity = sqrt(8.0 * KBOLTZMANN / (PI * reducedmass));
	crossmean    = SQ(RBOHR) * pow(meanvelocity / 1.0E4, -line->cvdWaals[1]);

	line->cvdWaals[0] *= 2.0 * pow(4.0 / PI, line->cvdWaals[1] / 2.0) *
						 exp(gammln((4.0 - line->cvdWaals[1]) / 2.0)) * meanvelocity * crossmean;

	/* --- Use UNSOLD for the contribution of Helium atoms -- ---------- */

	line->cvdWaals[2] = 1.0;
	line->cvdWaals[3] = 0.0;

	return TRUE;
}
/* ------- end - -------------------------- getBarklemExplicit.c -- -- */
