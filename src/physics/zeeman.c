/* ------- file: -------------------------- zeeman.c ----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon May 17 17:29:45 2021 --

	   --------------------------                      ----------RH-- */

/* --- Routines to calculate Zeeman splitting patterns and relative
	   strengths of Zeeman components from the labels of atomic levels.
	   --                                              -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "statistics.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- determinate.c ----------- */

bool_t determinate(RHState *rh, char *label, double g, int *n, double *S, int *L,
				   double *J)
{
	const char routineName[] = "determinate";

	char multiplet[ATOM_LABEL_WIDTH + 1], *ptr, **words, orbit[ATOM_LABEL_SIZE + 1];
	int  count, multiplicity, length;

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

	/* --- The last word is read from its last three characters: a label
		   without two words, or a last word shorter than that, has no
		   term to read (B-95: the read started before the word) -- --- */

	if (count < 2 || strlen(words[count - 1]) < 3) {
		free(words);
		Warning(rh, routineName, "Cannot determine the term of atomic level %s", label);
		return FALSE;
	}
	sscanf(words[count - 2], "%d", n);
	length   = strlen(words[count - 1]);
	orbit[0] = '\0';
	sscanf(words[count - 1] + length - 3, "%d" SCAN_TOKEN(ATOM_LABEL_SIZE), &multiplicity, orbit);
	free(words);

	/* --- Spin quantum number --                        -------------- */

	*S = (multiplicity - 1) / 2.0;

	/* --- Orbital quantum number --                     -------------- */

	*L = getOrbital(rh, orbit[0]);

	/* --- Total angular momentum --                     -------------- */

	*J = (g - 1.0) / 2.0;

	/* --- Composite level: cannot determine quantum numbers -- ------- */

	if (*J > *L + *S) return FALSE;

	return TRUE;
}
/* ------- end ---------------------------- determinate.c ----------- */

/* ------- begin -------------------------- getWords.c -------------- */

char **getWords(char *label, char *separator, int *count)
{
	char **theWords, *saveptr;
	int    length = strlen(label);

	/* --- Get the separate words that constitute the label -- -------- */

	/* --- At most (length + 1) / 2 words, and the NULL that ends the
		   scan: length / 2 + 2 entries (length / 2 + 1 overflowed for
		   an empty label and for single-letter words, B-72) -- ----- */

	*count      = 1;
	theWords    = (char **) mallocOrAbort((length / 2 + 2) * sizeof(char *));
	theWords[0] = strtok_r(label, separator, &saveptr);
	if (theWords[0] == NULL) return theWords;
	while ((theWords[*count] = strtok_r(NULL, separator, &saveptr)))
		*count += 1;

	return (char **) reallocOrAbort(theWords, *count * sizeof(char *));
}
/* ------- end ---------------------------- getWords.c -------------- */

/* ------- begin -------------------------- effectiveLande.c -------- */

double effectiveLande(RHState *rh, AtomicLine *line)
{
	bool_t result = TRUE;
	int    L_l, L_u, n;
	double S_l, S_u, J_l, J_u, g_l, g_u;
	Atom  *atom = line->atom;

	/* --- Determine effective Landee factor.

	  See: J. Stenflo 1994, in "Solar Magnetic Fields", p. 110
		   --                                            -------------- */

	if (line->g_Lande_eff != 0.0) return line->g_Lande_eff;

	result &= determinate(rh, atom->label[line->i], atom->g[line->i],
						  &n, &S_l, &L_l, &J_l);
	result &= determinate(rh, atom->label[line->j], atom->g[line->j],
						  &n, &S_u, &L_u, &J_u);

	if (result) {
		g_l = Lande(S_l, L_l, J_l);
		g_u = Lande(S_u, L_u, J_u);

		return 0.5 * (g_u + g_l) + 0.25 * (g_u - g_l) *
									   (J_u * (J_u + 1.0) - J_l * (J_l + 1.0));
	} else
		return 0.0;
}
/* ------- end ---------------------------- effectiveLande.c -------- */

/* ------- begin -------------------------- zeemanJAllowed.c -------- */

/* --- Does a line with these total angular momenta have Zeeman
	   components with a non-zero strength? Not for |Ju - Jl| > 1, nor
	   for J = 0 -> 0 (B-27, B-108). Used for the atomic lines and for
	   the Kurucz lines (readKuruczLines) --           -------------- */

bool_t zeemanJAllowed(double Jl, double Ju)
{
	return fabs(Ju - Jl) <= 1.0 && !(Ju == 0.0 && Jl == 0.0);
}
/* ------- end ---------------------------- zeemanJAllowed.c -------- */

/* ------- begin -------------------------- zeemanPolarizable.c ----- */

/* --- Can line i -> j be treated with Zeeman splitting? With an
	   explicit effective Lande factor always; otherwise both labels
	   must give quantum numbers, with |Ju - Jl| <= 1 and not
	   J = 0 -> 0, which has no Zeeman components with a non-zero
	   strength (B-27) --                              -------------- */

bool_t zeemanPolarizable(RHState *rh, Atom *atom, int i, int j, double g_Lande_eff)
{
	int    n, L;
	double S, Jl, Ju;

	if (g_Lande_eff != 0.0) return TRUE;

	return determinate(rh, atom->label[i], atom->g[i], &n, &S, &L, &Jl) &&
		   determinate(rh, atom->label[j], atom->g[j], &n, &S, &L, &Ju) &&
		   zeemanJAllowed(Jl, Ju);
}
/* ------- end ---------------------------- zeemanPolarizable.c ----- */

/* ------- begin -------------------------- Lande.c ----------------- */

double Lande(double S, int L, double J)
{
	return 1.0 + zm_gamma(J, S, L);
}
/* ------- end ---------------------------- Lande.c ----------------- */

/* ------- begin -------------------------- ZeemanStrength.c -------- */

double ZeemanStrength(RHState *rh, double Ju, double Mu, double Jl, double Ml)
{
	const char routineName[] = "ZeemanStrength";

	int    q, dJ;
	double s = 0.0;

	/* --- Return the strength of Zeeman component (Ju, Mu) -> (Jl, Ml),
		   where J and M are the total angular momentum and magnetic
		   quantum numbers of the upper and lower level of a Zeeman split
		   transition. These strengths are not normalised and need to be
		   explicitly normalised to one using the rule:

			 \Sum_{Mu, Ml} S(Ju, Mu, Jl, Ml) = 1

	  See: J. Stenflo 1994, in "Solar Magnetic Fields", p. 108
		   --                                            -------------- */

	q  = (int) (Ml - Mu);
	dJ = (int) (Ju - Jl);

	/* --- Zeeman and RLKZeeman check dJ for each line (Q-54) -- ----- */

	RH_ASSERT(rh, dJ >= -1 && dJ <= 1, routineName, "Invalid dJ: %d", dJ);
	switch (dJ) {
	case 0:
		switch (q) {
		case 0: s = 2.0 * SQ(Mu); break;
		case -1: s = (Ju + Mu) * (Ju - Mu + 1.0); break;
		case 1: s = (Ju - Mu) * (Ju + Mu + 1.0); break;
		}
		break;

	case 1:
		switch (q) {
		case 0: s = 2.0 * (SQ(Ju) - SQ(Mu)); break;
		case -1: s = (Ju + Mu) * (Ju + Mu - 1.0); break;
		case 1: s = (Ju - Mu) * (Ju - Mu - 1.0); break;
		}
		break;

	case -1:
		switch (q) {
		case 0: s = 2.0 * (SQ(Ju + 1.0) - SQ(Mu)); break;
		case -1: s = (Ju - Mu + 1.0) * (Ju - Mu + 2.0); break;
		case 1: s = (Ju + Mu + 1.0) * (Ju + Mu + 2.0); break;
		}
		break;
	}
	return s;
}
/* ------- end ---------------------------- ZeemanStrength.c -------- */

/* ------- begin -------------------------- Zeeman.c ---------------- */

rh_status Zeeman(RHState *rh, AtomicLine *line)
{
	register int n;

	bool_t           result = TRUE;
	int              Ll, Lu, nq;
	double           Sl, Su, Jl, Ju, Mu, Ml, norm[3], gLu, gLl;
	Atom            *atom = line->atom;
	ZeemanMultiplet *zm;

	/* --- Return a pointer to a ZeemanMultiplet structure with all the
		   components of a Zeeman split line. The strengths in the line
		   are normalized to unity for each of the three possible values
		   of q = [-1, 0, 1].

		   Convention:

			-- q = +1 corresponds to a redshifted \sigma profile
		   (zm->shift > 0). This redshifted profile has
			   right-handed circular polarization when the
			   magnetic field parallel to the line of sight and
			   points towards the observer.

			-- q = 0 corresponds to an unpolarized \pi profile

	   --                                            -------------- */

	freeZeeman(line->zm); /* made again, e.g. by adjustStokesMode (Q-68) */
	line->zm = (ZeemanMultiplet *) mallocOrAbort(sizeof(ZeemanMultiplet));
	initZeeman(line->zm);
	zm = line->zm;

	if (line->g_Lande_eff != 0.0) {

		/* --- In case an effective Landee factor has been specified, or
			   the the inputs.use_effective_Lande parameter has been set
			   in the input --                             -------------- */

		zm->Ncomponent = 3;
		zm->q          = (int *) mallocOrAbort(3 * sizeof(int));
		zm->strength   = (double *) mallocOrAbort(3 * sizeof(double));
		zm->shift      = (double *) mallocOrAbort(3 * sizeof(double));

		/* --- Normal Zeeman triplet --                    -------------- */

		for (n = 0; n < 3; n++) {
			zm->q[n]        = -1 + n;
			zm->strength[n] = 1.0;
			zm->shift[n]    = zm->q[n] * line->g_Lande_eff;
		}
	} else {

		/* --- Anomalous Zeeman splitting. First get the quantum numbers
			   from the labels of lower and upper level -- -------------- */

		result &= determinate(rh, atom->label[line->i], atom->g[line->i],
							  &nq, &Sl, &Ll, &Jl);
		result &= determinate(rh, atom->label[line->j], atom->g[line->j],
							  &nq, &Su, &Lu, &Ju);
		/* --- readAtom only marks a line polarizable when both labels
			   can be parsed --                            -------------- */

		RH_ASSERT(rh, result, "Zeeman", "Atom %s: no quantum numbers for line %d -> %d",
				  atom->ID, line->j, line->i);
		if ((int) (Ju - Jl) < -1 || (int) (Ju - Jl) > 1) {
			free(line->zm);
			line->zm = NULL;
			return Fail(rh, RH_E_DATA, "Zeeman",
						"Atom %s, line %d -> %d: J changes from %g to %g, by more than 1",
						atom->ID, line->j, line->i, Ju, Jl);
		}

		/* --- Count the number of components --           -------------- */

		zm->Ncomponent = 0;
		for (Ml = -Jl; Ml <= Jl; Ml++) {
			for (Mu = -Ju; Mu <= Ju; Mu++)
				if (fabs(Mu - Ml) <= 1.0) zm->Ncomponent++;
		}
		zm->q        = (int *) mallocOrAbort(zm->Ncomponent * sizeof(int));
		zm->strength = (double *) mallocOrAbort(zm->Ncomponent * sizeof(double));
		zm->shift    = (double *) mallocOrAbort(zm->Ncomponent * sizeof(double));

		for (n = 0; n < 3; n++) norm[n] = 0.0;

		/* --- Fill the structure and normalize the strengths -- -------- */

		gLl = Lande(Sl, Ll, Jl);
		gLu = Lande(Su, Lu, Ju);

		n = 0;
		for (Ml = -Jl; Ml <= Jl; Ml++) {
			for (Mu = -Ju; Mu <= Ju; Mu++) {
				if (fabs(Mu - Ml) <= 1.0) {
					zm->q[n]        = (int) (Ml - Mu);
					zm->shift[n]    = gLl * Ml - gLu * Mu;
					zm->strength[n] = ZeemanStrength(rh, Ju, Mu, Jl, Ml);

					norm[zm->q[n] + 1] += zm->strength[n];
					n++;
				}
			}
		}
		for (n = 0; n < zm->Ncomponent; n++)
			if (norm[zm->q[n] + 1] > 0.0) zm->strength[n] /= norm[zm->q[n] + 1];
	}
	zm->g_eff = effectiveLande(rh, line);
	return RH_OK;
}
/* ------- end ---------------------------- Zeeman.c ---------------- */

/* ------- begin -------------------------- zm_gamma.c -------------- */

double zm_gamma(double J, double S, double L)
{
	if (J == 0.0)
		return 0.0;
	else
		return (J * (J + 1.0) + S * (S + 1.0) - L * (L + 1.0)) /
			   (2.0 * J * (J + 1.0));
}

/* ------- end ---------------------------- zm_gamma.c -------------- */

/* ------- begin -------------------------- atomZeeman.c ------------ */

rh_status atomZeeman(RHState *rh, Atom *atom)
{
	register int kr;

	/* --- The Zeeman multiplets of the polarizable lines of an ACTIVE
		   atom, made once with the model (Q-85 a3; they depend on the
		   labels and J of the levels only): for every line that Profile
		   would make one for in this run, that is in any Stokes mode
		   but NO_STOKES: in FIELD_FREE adjustStokesMode switches to
		   FULL_STOKES (the line is polarizable, so the atmosphere has a
		   field) and recomputes the profile. Profile and adjustStokesMode
		   only read them -- --------------------------------------- */

	if (!atom->active || stokesMode(rh) == NO_STOKES) return RH_OK;
	for (kr = 0; kr < atom->Nline; kr++)
		if (atom->line[kr].polarizable && atom->line[kr].zm == NULL) RH_TRY(Zeeman(rh, &atom->line[kr]));
	return RH_OK;
}
/* ------- end ---------------------------- atomZeeman.c ------------ */

/* ------- begin -------------------------- adjustStokesMode.c ------ */

rh_status adjustStokesMode(RHState *rh)
{
	register int kr, nact;

	enum StokesMode oldMode = stokesMode(rh);
	Atom           *atom;
	AtomicLine     *line;

	/* --- Reset Stokes mode so that the full Stokes equations are
		   solved in case of input.StokesMode == FIELD_FREE --
														-------------- */

	if ((rh->model->Nactiveatom == 0 || rh->atmos->Stokes == FALSE ||
		 stokesMode(rh) == NO_STOKES ||
		 stokesMode(rh) == FULL_STOKES) &&
		!rh->options->input.backgr_pol)
		return RH_OK;
	else
		rh->solver->radiation.stokesFull = TRUE;

	if (oldMode == FIELD_FREE) {
		RH_TRY(stageTimer(rh, 2, STAGE_START, NULL));

		for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
			atom = rh->model->activeatoms[nact];

			/* --- Recalculate the profiles of polarized lines in this case */

			for (kr = 0; kr < atom->Nline; kr++) {
				line = &atom->line[kr];
				if (line->polarizable) {

					/* --- First free up the space used in field-free
							   calculation --                        -------------- */

					freeMatrix(rh, (void **) lineState(rh, line)->phi);
					lineState(rh, line)->phi = NULL;
					free(lineState(rh, line)->wphi);
					lineState(rh, line)->wphi = NULL;

					RH_TRY(Profile(rh, line));
				}
			}
		}
		RH_TRY(stageTimer(rh, 2, STAGE_POLL, "adjustStokesMode"));
	}
	return RH_OK;
}
/* ------- end ---------------------------- adjustStokesMode.c ------ */

/* ------- begin -------------------------- restoreStokesMode.c ----- */

static void freeProfile(RHState *rh, float ***phi)
{
	if (*phi != NULL) freeMatrix(rh, (void **) *phi);
	*phi = NULL;
}

rh_status restoreStokesMode(RHState *rh)
{
	register int kr, nact;

	Atom            *atom;
	AtomicLine      *line;
	TransitionState *ls;
	rh_status        status;

	/* --- Undo adjustStokesMode at the start of the next solve (Q-67):
		   the configured Stokes mode again, and the profiles of the
		   polarizable lines it recomputed in full Stokes computed
		   again in it --                                -------------- */

	if (!rh->solver->radiation.stokesFull) return RH_OK;
	rh->solver->radiation.stokesFull = FALSE; /* Profile() in the configured mode */
	if (rh->solver->StokesMode != FIELD_FREE) return RH_OK;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		for (kr = 0; kr < atom->Nline; kr++) {
			line = &atom->line[kr];
			if (!line->polarizable) continue;
			ls = lineState(rh, line);
			freeProfile(rh, &ls->phi);
			freeProfile(rh, &ls->phi_Q);
			freeProfile(rh, &ls->phi_U);
			freeProfile(rh, &ls->phi_V);
			freeProfile(rh, &ls->psi_Q);
			freeProfile(rh, &ls->psi_U);
			freeProfile(rh, &ls->psi_V);
			free(ls->wphi);
			ls->wphi = NULL;
			if ((status = Profile(rh, line)) != RH_OK) {
				rh->solver->radiation.stokesFull = TRUE; /* a retry recomputes them */
				return status;
			}
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- restoreStokesMode.c ----- */

/* ------- begin -------------------------- initZeeman.c ------------ */

void initZeeman(ZeemanMultiplet *zm)
{
	zm->Ncomponent = 0;
	zm->q          = NULL;

	zm->shift    = NULL;
	zm->strength = NULL;
	zm->g_eff    = 0.0;
}
/* ------- end ---------------------------- initZeeman.c ------------ */

/* ------- begin -------------------------- freeZeeman.c ------------ */

void freeZeeman(ZeemanMultiplet *zm)
{
	if (zm == NULL) return;
	if (zm->Ncomponent > 0) {
		free(zm->q);
		free(zm->shift);
		free(zm->strength);
	}
	free(zm); /* the multiplet itself (Q-68); callers drop the pointer */
}
/* ------- end ---------------------------- freeZeeman.c ------------ */

/* ------- begin -------------------------- getOrbital.c ------------ */

int getOrbital(RHState *rh, char orbit)
{
	const char routineName[] = "getOrbital";

	int L = 0;

	switch (orbit) {
	case 'S': L = 0; break;
	case 'P': L = 1; break;
	case 'D': L = 2; break;
	case 'F': L = 3; break;
	case 'G': L = 4; break;
	case 'H': L = 5; break;
	case 'I': L = 6; break;
	case 'J': L = 7; break;
	case 'K': L = 8; break;
	case 'L': L = 9; break;
	case 'M': L = 10; break;
	case 'N': L = 11; break;
	case 'O': L = 12; break;
	case 'Q': L = 13; break;
	case 'R': L = 14; break;
	case 'T': L = 15; break;
	case 'U': L = 16; break;
	case 'V': L = 17; break;
	case 'W': L = 18; break;
	case 'X': L = 19; break;
	default:
		Warning(rh, routineName, "Invalid orbital: %c", orbit);
	}
	return L;
}
/* ------- end ---------------------------- getOrbital.c ------------ */
