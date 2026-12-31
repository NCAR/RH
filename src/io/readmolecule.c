/* ------- file: -------------------------- readmolecule.c ----------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Jun 26 14:12:33 2023 --

	   --------------------------                      ----------RH-- */

/* --- Reads molecular data file.

	   In case of an active molecule the populations of the vibrational
	   levels are determined in Non-LTE, while the rotational levels
	   within each vibrational level are assumed to be given by their
	   respective Boltzmann factors --                 -------------- */

#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "constant.h"
#include "error.h"
#include "inputs.h"
#include "statistics.h"
#include "state.h"
#include "species.h"

#define COMMENT_CHAR "#"
#define N_MAX_CONFIG 10

/* --- Function prototypes --                          -------------- */

int countTokens(char *line, char *separator);
int mrt_ascend(const void *v1, const void *v2);
int stringcompare(const void *s1, const void *s2);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- buildMolecule.c --------- */

rh_status buildMolecule(RHState *rh, Molecule *molecule, ParsedMolecule *pm, bool_t active)
{
	const char   routineName[] = "buildMolecule";
	register int m, n, kr, la, i;

	char            popsFile[MAX_LINE_SIZE], labelStr[MAX_LINE_SIZE];
	bool_t          match;
	int             J_max, v_max, Ji, Jj, nconfig;
	double          dlambda, dlambda_wing, lambda;
	MolecularLine  *mrt;
	ParsedMolLines *list;
	rh_status       result   = RH_OK;
	const char     *fileName = pm->file.path;

	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	Message(rh, " -- reading input file: %s %s",
			fileName, (active) ? "(active)\n\n" : "(passive)\n");
	initMolecule(molecule);

	/* --- What the program parsed: the molecule ID as written, the
		   charge and the constituents (the arrays are adopted) -- ---- */

	memcpy(molecule->ID, pm->mol.ID, sizeof(molecule->ID));
	molecule->charge   = pm->mol.charge;
	molecule->Nelement = pm->mol.Nelement;
	molecule->Nnuclei  = pm->mol.Nnuclei;
	molecule->pt_count = pm->mol.pt_count;
	pm->mol.pt_count   = NULL;
	RH_TRY_GOTO(result, failed, RH_MALLOC(rh, molecule->pt_index, molecule->Nelement));

	/* --- The constituent atoms in the table of elements -- ---------- */

	for (n = 0; n < molecule->Nelement; n++) {
		const char *elementID = pm->element[n];

		match = FALSE;
		for (m = 0; m < rh->model->Nelem; m++) {
			if (strstr(elementID, rh->model->elements[m].ID)) {
				if (rh->model->elements[m].abundance_set) {
					molecule->pt_index[n] = m;
					match                 = TRUE;
				}
				break;
			}
		}
		if (!match) {
			result = Fail(rh, RH_E_DATA, routineName, "Could not find element %s of molecule %s"
													  " in periodic table, or element abundance not specified\n",
						  elementID, molecule->ID);
			goto failed;
		}
	}

	/* --- Dissociation energy (in Joule), the fit, the formation
		   temperatures and the fit parameters --          -------------- */

	molecule->Ediss    = pm->mol.Ediss;
	molecule->fit      = pm->mol.fit;
	molecule->Tmin     = pm->mol.Tmin;
	molecule->Tmax     = pm->mol.Tmax;
	molecule->Npf      = pm->mol.Npf;
	molecule->Neqc     = pm->mol.Neqc;
	molecule->pf_coef  = pm->mol.pf_coef;
	molecule->eqc_coef = pm->mol.eqc_coef;
	pm->mol.pf_coef = pm->mol.eqc_coef = NULL;

	/* --- Get molecular weight from composing atoms and calculate
		   broadening velocity --                        -------------- */

	molecule->weight = 0.0;
	for (n = 0; n < molecule->Nelement; n++)
		molecule->weight += molecule->pt_count[n] *
							rh->model->elements[molecule->pt_index[n]].weight;

	/* --- The population numbers, broadening velocities and partition
		   function are made per atmosphere (moleculeAtmosArrays) -- -- */

	/* --- Collect the line transitions from the line lists the program
		   parsed: the lines are the molecule's, which they point to;
		   they are polarizable if the record has Zeeman data and the
		   atmosphere has magnetic fields -- ------------------------- */

	for (n = 0; n < pm->Nlist; n++) {
		list = &pm->list[n];
		if (!list->file.present) {
			result = Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", list->file.path);
			goto failed;
		}
		Message(rh, " -- reading input file: %s\n", list->file.path);
		if (molecule->mrt == NULL) {
			molecule->mrt = list->mrt;
		} else {
			RH_TRY_GOTO(result, failed, RH_REALLOC(rh, molecule->mrt, (size_t) molecule->Nrt + list->N));
			memcpy(molecule->mrt + molecule->Nrt, list->mrt, list->N * sizeof(MolecularLine));
			free(list->mrt);
		}
		list->mrt = NULL;
		for (kr = molecule->Nrt; kr < molecule->Nrt + list->N; kr++) {
			mrt           = molecule->mrt + kr;
			mrt->molecule = molecule;
			if (!rh->model->grid_polarized) mrt->polarizable = FALSE;
		}
		molecule->Nrt += list->N;
		Message(rh, " --- read %d %s lines for molecule %2s\n\n",
				list->N, list->type, molecule->ID);
	}
	/* --- Sort transitions within each molecule in wavelength -- ----- */

	if (molecule->Nrt > 0) {
		qsort(molecule->mrt, molecule->Nrt, sizeof(MolecularLine), mrt_ascend);
	}

	if (active) {
		/* --- Collisional rates exist only for CO (cocollisions.c);
			   IDs compared exactly (B-69) --              -------------- */

		if (strcmp(molecule->ID, "CO") != 0) {
			result = Fail(rh, RH_E_INPUT, routineName, " Molecule %s cannot be active: collisional rates exist only for CO\n"
													   " (Ayres & Wiedemann 1989). Make it PASSIVE in molecules.input\n",
						  molecule->ID);
			goto failed;
		}
		if (molecule->Nrt == 0) {
			result = Fail(rh, RH_E_DATA, routineName, " No lines specified for active molecule %s\n",
						  molecule->ID);
			goto failed;
		}
		molecule->active = TRUE;

		/* --- This particular implementation is for the case where the
			   rotational levels in each vibrational level are assumed to
			   have LTE ratio's. --                        -------------- */

		v_max   = 0;
		J_max   = 0;
		nconfig = 0;

		molecule->configs      = (char *) mallocOrAbort(N_MAX_CONFIG * sizeof(char));
		molecule->configs[0]   = molecule->mrt[0].configi[0];
		molecule->mrt[0].ecnoi = nconfig++;

		for (kr = 0; kr < molecule->Nrt; kr++) {
			mrt = molecule->mrt + kr;

			v_max = MAX(v_max, MAX(mrt->vi, mrt->vj));

			Ji    = (int) ((mrt->gi - 1) / 2);
			Jj    = (int) ((mrt->gj - 1) / 2);
			J_max = MAX(J_max, MAX(Ji, Jj));

			/* --- Collect the unique electronic configurations --      -- */

			match = FALSE;
			for (i = 0; i < nconfig; i++) {
				if (mrt->configi[0] == molecule->configs[i]) {
					match = TRUE;
					break;
				}
			}
			if (!match) {
				if (nconfig == N_MAX_CONFIG) {
					result = Fail(rh, RH_E_DATA, routineName, "nconfig = %d > N_MAX_CONFIG", nconfig + 1);
					goto failed;
				}
				molecule->configs[nconfig] = mrt->configi[0];
				mrt->ecnoi                 = nconfig++;
			}
			match = FALSE;
			for (i = 0; i < nconfig; i++) {
				if (mrt->configj[0] == molecule->configs[i]) {
					match = TRUE;
					break;
				}
			}
			if (!match) {
				if (nconfig == N_MAX_CONFIG) {
					result = Fail(rh, RH_E_DATA, routineName, "nconfig = %d > N_MAX_CONFIG", nconfig + 1);
					goto failed;
				}
				molecule->configs[nconfig] = mrt->configj[0];
				mrt->ecnoj                 = nconfig++;
			}
		}
		molecule->NJ      = J_max + 1;
		molecule->Nv      = v_max + 1;
		molecule->Nconfig = nconfig;

		molecule->configs                    = (char *) reallocOrAbort(molecule->configs,
																	   (molecule->Nconfig + 1) * sizeof(char));
		molecule->configs[molecule->Nconfig] = '\0';
		Message(rh, " --- Found %d electronic configurations for molecule %s: %s\n\n",
				molecule->Nconfig, molecule->ID, molecule->configs);

		/* --- The populations of each vibrational state in each
			   electronic configuration are made per atmosphere
			   (moleculeAtmosArrays) --                     -------------- */

		sprintf(popsFile, "pops_mol.%s.out", molecule->ID);
		molecule->popsFile =
			(char *) mallocOrAbort((strlen(popsFile) + 1) * sizeof(char));
		strcpy(molecule->popsFile, popsFile);
	}
	/* --- Get wavelength grid for each line if active -- ------------- */

	if (molecule->active) {
		for (kr = 0; kr < molecule->Nrt; kr++) {
			mrt          = &molecule->mrt[kr];
			dlambda_wing = mrt->qwing * rh->model->vmicro_char / CLIGHT;
			dlambda      = 2.0 * dlambda_wing * mrt->lambda0 / (mrt->Nlambda - 1);

			RH_TRY_GOTO(result, failed, RH_MALLOC(rh, mrt->lambda, mrt->Nlambda));

			lambda = mrt->lambda0 * (1.0 - dlambda_wing);
			for (la = 0; la < mrt->Nlambda; la++) {
				mrt->lambda[la] = lambda;
				lambda += dlambda;
			}
		}
	}

	sprintf(labelStr, "Read %s %3s",
			(molecule->active) ? "Active" : "Molecule", molecule->ID);
	RH_TRY_GOTO(result, failed, stageTimer(rh, 3, STAGE_POLL, labelStr));
	return RH_OK;

failed:
	/* --- What was built stays with the molecule, which belongs to the
		   run (phase 4); what was not adopted stays with the parsed
		   molecule, freed with the model -- ------------------------- */

	return result;
}
/* ------- end ---------------------------- buildMolecule.c --------- */

/* ------- begin -------------------------- initMolecule.c ---------- */

void initMolecule(Molecule *molecule)
{
	molecule->popsFile   = NULL;
	molecule->popsinFile = NULL;
	molecule->active     = FALSE;
	molecule->fit        = KURUCZ_70;
	molecule->pt_index = molecule->pt_count = 0;
	molecule->Nelement = molecule->Nnuclei = 0;
	molecule->Npf = molecule->Neqc = molecule->Nrt = 0;
	molecule->charge                               = 0;
	molecule->Nv = molecule->NJ = 0;
	molecule->Nconfig           = 0;
	molecule->Ediss = molecule->Tmin = molecule->Tmax = molecule->weight = 0.0;
	molecule->pf_coef = molecule->eqc_coef = NULL;
	molecule->initial_solution             = UNKNOWN;
	molecule->mrt                          = NULL;
}
/* ------- end ---------------------------- initMolecule.c ---------- */

/* ------- begin -------------------------- moleculeDepthArrays.c --- */

rh_status moleculeDepthArrays(RHState *rh, Molecule *molecule)
{
	register int k;

	double vtherm;

	/* --- Total population numbers and broadening velocities for the
		   current atmosphere (readMolecule; Background() again for a
		   passive molecule, Q-64) --                     -------------- */

	RH_TRY(RH_MALLOC(rh, moleculeState(rh, molecule)->n, rh->atmos->Nspace));
	RH_TRY(RH_MALLOC(rh, moleculeState(rh, molecule)->vbroad, rh->atmos->Nspace));

	vtherm = 2.0 * KBOLTZMANN / (AMU * molecule->weight);
	for (k = 0; k < rh->atmos->Nspace; k++)
		moleculeState(rh, molecule)->vbroad[k] = sqrt(vtherm * rh->atmos->T[k] + SQ(rh->atmos->vturb[k]));
	return RH_OK;
}
/* ------- end ---------------------------- moleculeDepthArrays.c --- */

/* ------- begin -------------------------- passiveMoleculePf.c ----- */

void passiveMoleculePf(RHState *rh, Molecule *molecule)
{
	register int k;

	if (molecule->Npf > 0) {

		/* --- Otherwise, the total partition function is interpolated
		   from a polynomial in T --                 -------------- */

		for (k = 0; k < rh->atmos->Nspace; k++)
			moleculeState(rh, molecule)->pf[k] = partfunction(rh, molecule, rh->atmos->T[k]);
	}
}
/* ------- end ---------------------------- passiveMoleculePf.c ----- */

/* ------- begin -------------------------- moleculeAtmosArrays.c --- */

rh_status moleculeAtmosArrays(RHState *rh, Molecule *molecule, bool_t announce)
{
	const char   routineName[] = "readMolecule";
	register int k;

	rh_status status;

	/* --- Every array of a molecule that depends on the atmosphere
		   (Q-65): its partition function, population numbers and
		   broadening velocities, and for an active molecule the
		   populations and partition functions of its vibrational
		   states (LTEmolecule). Kept when made for the current
		   atmosphere, made again otherwise (as atomAtmosArrays).
		   announce reports the depth points outside the range of the
		   molecule's fits (N-53), with readMolecule's routine name as
		   before --                                     -------------- */

	if (moleculeState(rh, molecule)->atmos_generation == rh->atmos->generation) return RH_OK;

	freeMoleculeDepthArrays(rh, molecule);
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, moleculeState(rh, molecule)->pf, rh->atmos->Nspace));
	RH_TRY_GOTO(status, failed, moleculeDepthArrays(rh, molecule));

	if (molecule->active) {
		RH_TRY_GOTO(status, failed, allocMatrixDouble(rh, molecule->Nv * molecule->Nconfig, rh->atmos->Nspace, &moleculeState(rh, molecule)->nv));
		RH_TRY_GOTO(status, failed, allocMatrixDouble(rh, molecule->Nv * molecule->Nconfig, rh->atmos->Nspace, &moleculeState(rh, molecule)->nvstar));
		RH_TRY_GOTO(status, failed, allocMatrixDouble(rh, molecule->Nv * molecule->Nconfig, rh->atmos->Nspace, &moleculeState(rh, molecule)->pfv));

		/* --- Vibrational partition functions of the molecule and each
			   of its vibrational states --               -------------- */

		RH_TRY_GOTO(status, failed, LTEmolecule(rh, molecule));
	} else
		passiveMoleculePf(rh, molecule);

	/* --- Report once per molecule when the atmosphere leaves the range
		   of the partition function and equilibrium constant fits (N-53):
		   the partition function is held at its edge value and
		   ln K is extrapolated linearly in 5040/T --  -------------- */

	if (announce) {
		int    Nout = 0;
		double Tlo = rh->atmos->T[0], Thi = rh->atmos->T[0];

		for (k = 0; k < rh->atmos->Nspace; k++) {
			if (rh->atmos->T[k] < molecule->Tmin || rh->atmos->T[k] > molecule->Tmax)
				Nout++;
			Tlo = MIN(Tlo, rh->atmos->T[k]);
			Thi = MAX(Thi, rh->atmos->T[k]);
		}
		if (Nout > 0) {
			Warning(rh, routineName, "Molecule %s: %d of %d depth points have T outside the fit "
									 "range [%.0f, %.0f] K (atmosphere T = %.0f - %.0f K).\n"
									 " Partition function held at the edge value, equilibrium "
									 "constant extrapolated linearly in 5040/T.",
					molecule->ID, Nout, rh->atmos->Nspace, molecule->Tmin,
					molecule->Tmax, Tlo, Thi);
		}
	}
	moleculeState(rh, molecule)->atmos_generation = rh->atmos->generation;
	return RH_OK;

failed:
	freeMoleculeDepthArrays(rh, molecule); /* so that a retry makes them again */
	return status;
}
/* ------- end ---------------------------- moleculeAtmosArrays.c --- */

/* ------- begin -------------------------- freeMoleculeDepthArrays.c */

#define freeMatrixNULL(m) (free((m)[0]), free(m), (m) = NULL)

void freeMoleculeDepthArrays(RHState *rh, Molecule *molecule)
{
	/* --- The arrays of a molecule that depend on the atmosphere
		   (Q-64; for an active one also those of its vibrational
		   states, Q-65); NULL-safe --                    -------------- */

	free(moleculeState(rh, molecule)->pf);
	free(moleculeState(rh, molecule)->n);
	free(moleculeState(rh, molecule)->vbroad);
	moleculeState(rh, molecule)->pf     = NULL;
	moleculeState(rh, molecule)->n      = NULL;
	moleculeState(rh, molecule)->vbroad = NULL;
	if (moleculeState(rh, molecule)->nv != NULL) freeMatrixNULL(moleculeState(rh, molecule)->nv);
	if (moleculeState(rh, molecule)->nvstar != NULL) freeMatrixNULL(moleculeState(rh, molecule)->nvstar);
	if (moleculeState(rh, molecule)->pfv != NULL) freeMatrixNULL(moleculeState(rh, molecule)->pfv);
	if (molecule->active && moleculeState(rh, molecule)->rhth != NULL)
		freeThreadBuffers(rh, moleculeState(rh, molecule)->rhth, moleculeState(rh, molecule)->Nrhth, 0);

	/* --- The profiles of an active molecule's lines are of the
		   atmosphere too (getProfiles makes them for the next one), as
		   freeLineAtmosState frees an atom's: kept, a retry after a
		   failed rhSetAtmos or the next atmosphere wrote over them (B-154) -- */

	if (molecule->active && moleculeState(rh, molecule)->line != NULL) {
		for (int kr = 0; kr < molecule->Nrt; kr++) {
			MolLineState *ls = &moleculeState(rh, molecule)->line[kr];

			if (ls->phi != NULL) freeMatrix(rh, (void **) ls->phi);
			free(ls->wphi);
			ls->phi  = NULL;
			ls->wphi = NULL;
		}
	}
	moleculeState(rh, molecule)->atmos_generation = 0;
}
/* ------- end ---------------------------- freeMoleculeDepthArrays.c */

/* ------- begin -------------------------- molecularAtmosArrays.c -- */

rh_status molecularAtmosArrays(RHState *rh)
{
	/* --- What the molecules need per atmosphere besides their own
		   arrays (Q-65): the report when the atmosphere leaves the
		   temperature range of the OH and CH bound-free tables (N-53),
		   and the H^- number densities --                -------------- */

	if (rh->solver->nHmin_generation == rh->atmos->generation) return RH_OK;

	OHCH_bf_check(rh);

	free(rh->solver->nHmin);
	rh->solver->nHmin = NULL;
	RH_TRY(RH_MALLOC(rh, rh->solver->nHmin, rh->atmos->Nspace));
	rh->solver->nHmin_generation = rh->atmos->generation;
	return RH_OK;
}
/* ------- end ---------------------------- molecularAtmosArrays.c -- */

/* ------- begin -------------------------- freeMolecule.c ---------- */

void freeMolecule(RHState *rh, Molecule *molecule)
{
	register int kr;

	free(molecule->pt_index);
	free(molecule->pt_count);

	bool_t records = (rh->solver->species.molecules != NULL);

	if (molecule->Npf > 0) free(molecule->pf_coef);
	if (molecule->Neqc > 0) free(molecule->eqc_coef);
	molecule->pt_index = molecule->pt_count = NULL;
	molecule->pf_coef = molecule->eqc_coef = NULL;

	/* --- What the solver record holds (Q-66) only while the records
		   exist: after freeSolver (Q-68) it has been freed there -- */

	if (records) {
		free(moleculeState(rh, molecule)->pf);
		free(moleculeState(rh, molecule)->n);
		free(moleculeState(rh, molecule)->vbroad);
		moleculeState(rh, molecule)->pf = moleculeState(rh, molecule)->n = NULL;
		moleculeState(rh, molecule)->vbroad                              = NULL;
	}
	free(molecule->popsinFile); /* set for any molecule with OLD_POPULATIONS */
	molecule->popsinFile = NULL;
	if (molecule->active) {
		free(molecule->configs);
		free(molecule->popsFile);
		molecule->configs = molecule->popsFile = NULL;
		if (records) {
			if (moleculeState(rh, molecule)->nv != NULL) freeMatrixNULL(moleculeState(rh, molecule)->nv); /* made per atmosphere */
			if (moleculeState(rh, molecule)->nvstar != NULL) freeMatrixNULL(moleculeState(rh, molecule)->nvstar);
			if (moleculeState(rh, molecule)->pfv != NULL) freeMatrixNULL(moleculeState(rh, molecule)->pfv);

			/* --- Per-thread work arrays, allocated lazily in alloc_as() */

			if (moleculeState(rh, molecule)->rhth != NULL)
				freeThreadBuffers(rh, moleculeState(rh, molecule)->rhth, moleculeState(rh, molecule)->Nrhth, 0);
			free(moleculeState(rh, molecule)->rhth);
			moleculeState(rh, molecule)->rhth = NULL;
		}
	}

	if (molecule->mrt != NULL) {
		for (kr = 0; kr < molecule->Nrt; kr++)
			freeMolLine(rh, &molecule->mrt[kr]);
	}
	free(molecule->mrt);
	molecule->mrt = NULL;
	if (records) {
		free(moleculeState(rh, molecule)->line);
		moleculeState(rh, molecule)->line = NULL;
	}
}
/* ------- end ---------------------------- freeMolecule.c ---------- */

/* ------- begin -------------------------- initMolLine.c ----------- */

void initMolLine(MolecularLine *mrt, enum type line_type)
{
	/* --- Initialize transition data structure. Set pointers to NULL - */

	mrt->type       = line_type;
	mrt->configi[0] = mrt->configj[0] = '\0';
	mrt->symmetric                    = TRUE;
	mrt->Voigt                        = TRUE;
	mrt->vi = mrt->vj = 0;
	mrt->Nlambda = mrt->Nblue = 0;
	mrt->lambda0 = mrt->isotope_frac = 0.0;
	mrt->lambda                      = NULL;
	mrt->wquad                       = NULL;
	mrt->Ei = mrt->Ej = mrt->gi = mrt->gj = 0.0;
	mrt->Grad = mrt->qwing = mrt->qcore = 0.0;
	mrt->Aji = mrt->Bji = mrt->Bij = 0.0;

	mrt->polarizable = FALSE;
	mrt->molecule    = NULL;
	mrt->zm          = NULL;
	mrt->g_Lande_eff = 0.0;
}
/* ------- end ---------------------------- initMolLine.c ----------- */

/* ------- begin -------------------------- freeMolLine.c ----------- */

static bool_t molOwnLambda(RHState *rh, const double *lambda)
{
	/* --- As ownLambda (readatom.c): not a pointer into the spectrum -- */

	uintptr_t p = (uintptr_t) lambda, s = (uintptr_t) rh->model->spectrum.lambda;

	if (lambda == NULL) return FALSE;
	return (rh->model->spectrum.lambda == NULL || p < s ||
			p >= s + (uintptr_t) rh->model->spectrum.Nspect * sizeof(double));
}

void freeMolLine(RHState *rh, MolecularLine *mrt)
{
	/* --- Free allocated memory for active transition structure line - */

	Molecule *molecule = mrt->molecule;

	if (molecule->active) {
		/* --- B-71: phi was freed twice (freeMatrix, then free) and
			   wphi never; both belong to the line's solver record and
			   are freed there while it exists (Q-68) -- -------------- */

		if (rh->solver->species.molecules != NULL && moleculeState(rh, molecule)->line != NULL) {
			MolLineState *ls = molLineState(rh, mrt);

			if (ls->phi != NULL) freeMatrix(rh, (void **) ls->phi);
			free(ls->wphi);
			ls->phi  = NULL;
			ls->wphi = NULL;
		}
		free(mrt->wquad);
		mrt->wquad = NULL;

		/* --- The wavelengths are the line's own until SortLambda points
			   them into the spectrum: a model build that failed before
			   that (RH_E_NOMEM) leaves them to be freed here, as
			   freeAtomicLine does for the atoms -- ----------------- */

		if (molOwnLambda(rh, mrt->lambda)) free(mrt->lambda);
		mrt->lambda = NULL;
	}

	freeZeeman(mrt->zm); /* whatever the atmosphere's field (Q-65) */
	mrt->zm = NULL;
}
/* ------- end ---------------------------- freeMolLine.c ----------- */

/* ------- begin -------------------------- mrt_ascend.c ------------ */

int mrt_ascend(const void *v1, const void *v2)
{
	double f1, f2;

	/* --- Used for sorting molecular transitions by wavelength -- ---- */

	f1 = ((MolecularLine *) v1)->lambda0;
	f2 = ((MolecularLine *) v2)->lambda0;
	if (f1 < f2)
		return -1;
	else if (f1 > f2)
		return 1;
	else
		return 0;
}
/* ------- end ---------------------------- mrt_ascend.c ------------ */

/* ------- begin -------------------------- stringcompare.c --------- */

int stringcompare(const void *s1, const void *s2)
{
	/* --- Wrapper around strcmp to get the proper prototype for the
		   comparing function (ie., with void rather than char
		   parameters). --                               -------------- */

	return strcmp((const char *) s1, (const char *) s2);
}
/* ------- end ---------------------------- stringcompare.c --------- */

/* ------- begin -------------------------- readMolecularModels.c --- */

rh_status readMolecularModels(RHState *rh)
{
	const char   routineName[] = "readMolecularModels";
	register int n, m, i;

	char                moleculeID[MOLECULE_ID_WIDTH + 1];
	const SpeciesEntry *entry;
	ParsedSpecies      *ps = &rh->model->files.species;
	ParsedMolecule     *pm;
	Molecule           *molecule;
	Element            *element;
	rh_status           result = RH_OK;

	RH_TRY(stageTimer(rh, 2, STAGE_START, NULL));

	/* --- The molecular models to be read: the list of the options,
		   which the front end filled (readSpeciesLists, Q-72) -- ----- */

	rh->model->Nmolecule = rh->options->molecules.count;

	/* --- H2 is required: the background opacities (H2- free-free,
		   Rayleigh scattering by H2), H2 collisions and hydrostatic
		   equilibrium use atmos.H2 (B-62) --          -------------- */

	if (rh->model->Nmolecule < 1) {
		result = Fail(rh, RH_E_INPUT, routineName, "Number of molecules in %.200s is %d: the list must contain"
												   " at least H2, as the first molecule",
					  rh->options->input.molecules_input, rh->model->Nmolecule);
		goto failed;
	}

	/* --- The files of the lists were parsed by the program (rhReadData,
		   Q-74 b): without them the call is in the wrong state -- ---- */

	if (ps->Nmolecule != rh->model->Nmolecule) {
		result = Fail(rh, RH_E_STATE, routineName, "The molecule files of the list were not read: call"
												   " rhReadData after the options are final, before the model"
												   " is built (%d molecules in the list, %d read)",
					  rh->model->Nmolecule, ps->Nmolecule);
		goto failed;
	}
	if ((result = RH_CALLOC(rh, rh->model->molecules, rh->model->Nmolecule)) != RH_OK) {
		rh->model->Nmolecule = 0; /* no count for a missing array: the teardown loops over it */
		goto failed;
	}

	/* --- The solver's records of the molecules (Q-66) are made by
		   solverSetup, not here (Q-85 a4) -- ------------------------ */

	rh->model->H2 = NULL;
	rh->model->OH = NULL;
	rh->model->CH = NULL;

	/* --- Read molecular data for the various molecules -- ----------- */

	for (n = 0; n < rh->model->Nmolecule; n++) {

		entry = &rh->options->molecules.entry[n];
		pm    = &ps->molecule[n];

		if (pm->file.path == NULL) {
			result = Fail(rh, RH_E_STATE, routineName, "The molecule file %s was built already: call"
													   " rhReadData again before a second model is built",
						  entry->file);
			goto failed;
		}
		/* --- A file that could not be opened (rule R) -- ------------- */

		if (!pm->file.present) {
			result = Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", entry->file);
			goto failed;
		}
		/* --- The ID of the molecule, upper case, for the checks (the
			   molecule keeps it as written) -- ----------------------- */

		snprintf(moleculeID, sizeof(moleculeID), "%s", pm->mol.ID);
		UpperCase(moleculeID);

		/* --- The first molecule must be H2, exactly (B-62: a substring
			   test let H2+ or H2O through). Checked on the ID line before
			   the model is parsed; the check after the loop makes sure
			   that atmos.H2 is molecules[0] --          -------------- */

		if (n == 0 && strcmp(moleculeID, "H2") != 0) {
			result = Fail(rh, RH_E_INPUT, routineName, "The first molecule in %.200s must be H2, not %s (%.200s)",
						  rh->options->input.molecules_input, moleculeID, entry->file);
			goto failed;
		}
		/* --- Check for duplicate molecule IDs --         -------------- */

		for (m = 0; m < n; m++) {
			if (strcmp(moleculeID, rh->model->molecules[m].ID) == 0) {
				result = Fail(rh, RH_E_INPUT, routineName, "Duplicate model for molecule %s\n",
							  moleculeID);
				goto failed;
			}
		}

		molecule        = &rh->model->molecules[n];
		molecule->index = n;
		RH_TRY_GOTO(result, failed,
					buildMolecule(rh, molecule, pm, entry->active));
		freeParsedMolecule(pm); /* built: what it parsed is the molecule's now */

		/* --- Create an alias to the hydrogen molecule  structure -- ----- */

		if (strcmp(molecule->ID, "H2") == 0) rh->model->H2 = molecule;

		/* --- Store pointers to OH and CH molecules, if appropriate,
			   for use in bf opacity calculation (see ohchbf.c) -- ------ */

		if (strcmp(molecule->ID, "OH") == 0) rh->model->OH = molecule;
		if (strcmp(molecule->ID, "CH") == 0) rh->model->CH = molecule;

		/* --- Set flag for initial soltion --             -------------- */

		if (entry->initial == OLD_POPULATIONS) {
			molecule->initial_solution = OLD_POPULATIONS;
			if (entry->populations_file == NULL) {
				result = Fail(rh, RH_E_INPUT, routineName, "No file with initial = \"old_populations\" specified for molecule: %s\n",
							  moleculeID);
				goto failed;
			}
			/* the file to restart from; popsFile stays the name of the output (buildMolecule), B-131 */
			free(molecule->popsinFile);
			RH_TRY_GOTO(result, failed, RH_MALLOC(rh, molecule->popsinFile, strlen(entry->populations_file) + 1));
			strcpy(molecule->popsinFile, entry->populations_file);
		} else if (entry->initial == LTE_POPULATIONS) {
			molecule->initial_solution = LTE_POPULATIONS;
		}

		/* --- If popsKey is not recognized --             -------------- */

		if (molecule->initial_solution == UNKNOWN) {
			result = Fail(rh, RH_E_INPUT, routineName, "Unknown initial solution specified for molecule: %s\n"
													   "Has to be initial = \"lte\" for molecules\n",
						  moleculeID);
			goto failed;
		}
	}
	/* --- atmos.H2 is the one model with ID H2, molecules[0]: the ID
		   inside the file is compared case-sensitively here, while the
		   check above and the duplicate check use the upper
		   case (B-62) --                              -------------- */

	if (rh->model->H2 != &rh->model->molecules[0]) {
		result = Fail(rh, RH_E_INPUT, routineName, "%.200s: the first molecule must be the only model with ID"
												   " H2 (found %s)",
					  rh->options->input.molecules_input,
					  (rh->model->H2 == NULL) ? "none" : "another one later in the list");
		goto failed;
	}

	/* --- Figure out for each element in which molecule it may be
		   bound and store the indices of those molecules -- ---------- */

	for (n = 0; n < rh->model->Nelem; n++) {
		element            = &rh->model->elements[n];
		element->Nmolecule = 0;
		RH_TRY_GOTO(result, failed, RH_MALLOC(rh, element->mol_index, rh->model->Nmolecule));

		for (m = 0; m < rh->model->Nmolecule; m++) {
			molecule = &rh->model->molecules[m];
			for (i = 0; i < molecule->Nelement; i++) {
				if (molecule->pt_index[i] == n) {
					element->mol_index[element->Nmolecule++] = m;
					break;
				}
			}
		}
		if (element->Nmolecule == 0) {
			free(element->mol_index);
			element->mol_index = NULL;
		} else
			RH_TRY_GOTO(result, failed, RH_REALLOC(rh, element->mol_index, element->Nmolecule));
	}
	RH_TRY_GOTO(result, failed, stageTimer(rh, 2, STAGE_POLL, "Read molecular input"));
	return RH_OK;

failed:
	/* --- The molecules read so far belong to the run (phase 4) -- --- */

	return result;
}
/* ------- end ---------------------------- readMolecularModels.c --- */

/* ------- begin -------------------------- countTokens.c ----------- */

int countTokens(char *line, char *separator)
{
	char *string, *token, *saveptr;
	int   count = 0;

	/* --- Count the number of tokens separated by separator in line -- */

	string = (char *) mallocOrAbort((strlen(line) + 1) * sizeof(char));
	strcpy(string, line);

	token = strtok_r(string, separator, &saveptr);
	while (token) {
		count++;
		token = strtok_r(NULL, separator, &saveptr);
	}

	free(string);
	return count;
}
/* ------- end ---------------------------- countTokens.c ----------- */

/* ------- begin -------------------------- applyNonIce.c ----------- */

rh_status applyNonIce(RHState *rh)
{
	/* --- NON_ICE (B-105): the molecular data of the file of a previous
		   run (the program parsed it for this atmosphere, parseNonIce,
		   into the solver) give the populations of the molecules and
		   nHmin, and the chemical equilibrium is bypassed. The file is
		   for this atmosphere and this set of molecules, which is
		   checked (it was not before). The model is not written
		   (Q-85 a3): per molecule Nv, NJ, Ediss, Tmin and Tmax of the
		   file (what writeMolecules wrote from the model's molecules)
		   must equal the model's, exactly, and a file that differs is
		   refused, with the molecule and the field. It used to
		   overwrite them -- ---------------------------------------- */

	const char           routineName[] = "applyNonIce";
	const ParsedSpecies *ps            = &rh->model->files.species;
	const NonIce        *ni            = &rh->solver->nonIce;
	register int         n;

	Molecule *molecule;

	/* --- Rule R: the file the program could not open is reported
		   here, where the background needs it -- ------------------- */

	if (ps->nonIceFile.file.path == NULL || ps->nonIceFile.file.path[0] == '\0')
		return Fail(rh, RH_E_STATE, routineName, "chemistry.non_ice = true needs the file of molecular concentrations of a"
												 " previous run: none is named (chemistry.non_ice_file), or"
												 " rhReadData was not called");
	if (!ps->nonIceFile.file.present)
		return Fail(rh, RH_E_DATA, routineName, "Unable to open intput file %s", ps->nonIceFile.file.path);
	if (!ni->parsed)
		return Fail(rh, RH_E_STATE, routineName, "The file %s was not decoded for the atmosphere: call parseNonIce"
												 " after the atmosphere is read",
					ps->nonIceFile.file.path);
	if (ni->Nspace != rh->atmos->Nspace)
		return Fail(rh, RH_E_DATA, routineName, "The file %s was decoded for an atmosphere of %d points, the"
												" atmosphere has %d: call parseNonIce after each atmosphere is read",
					ps->nonIceFile.file.path, ni->Nspace, rh->atmos->Nspace);
	if (ni->Nmolecule != rh->model->Nmolecule)
		return Fail(rh, RH_E_DATA, routineName, "The file %s holds %d molecules, the model has %d: it is the"
												" file of a run with another list of molecules",
					ps->nonIceFile.file.path, ni->Nmolecule, rh->model->Nmolecule);

	for (n = 0; n < rh->model->Nmolecule; n++) {
		molecule = &rh->model->molecules[n];

		if (ni->mol[n].Nv != molecule->Nv || ni->mol[n].NJ != molecule->NJ)
			return Fail(rh, RH_E_DATA, routineName,
						"The file %s is not the molecular data of this model: molecule %s has %s = %d in the file,"
						" %d in the model",
						ps->nonIceFile.file.path, molecule->ID, (ni->mol[n].Nv != molecule->Nv) ? "Nv" : "NJ",
						(ni->mol[n].Nv != molecule->Nv) ? ni->mol[n].Nv : ni->mol[n].NJ,
						(ni->mol[n].Nv != molecule->Nv) ? molecule->Nv : molecule->NJ);
		if (ni->mol[n].Ediss != molecule->Ediss || ni->mol[n].Tmin != molecule->Tmin ||
			ni->mol[n].Tmax != molecule->Tmax) {
			const char *field = (ni->mol[n].Ediss != molecule->Ediss) ? "Ediss"
								: (ni->mol[n].Tmin != molecule->Tmin) ? "Tmin"
																	  : "Tmax";
			double      from  = (ni->mol[n].Ediss != molecule->Ediss) ? ni->mol[n].Ediss
								: (ni->mol[n].Tmin != molecule->Tmin) ? ni->mol[n].Tmin
																	  : ni->mol[n].Tmax;
			double      to    = (ni->mol[n].Ediss != molecule->Ediss) ? molecule->Ediss
								: (ni->mol[n].Tmin != molecule->Tmin) ? molecule->Tmin
																	  : molecule->Tmax;

			return Fail(rh, RH_E_DATA, routineName,
						"The file %s is not the molecular data of this model: molecule %s has %s = %.17g in the"
						" file, %.17g in the model",
						ps->nonIceFile.file.path, molecule->ID, field, from, to);
		}
	}
	for (n = 0; n < rh->model->Nmolecule; n++) {
		molecule = &rh->model->molecules[n];

		memcpy(moleculeState(rh, molecule)->n, ni->mol[n].n, rh->atmos->Nspace * sizeof(double));
	}
	memcpy(rh->solver->nHmin, ni->nHmin, rh->atmos->Nspace * sizeof(double));
	return RH_OK;
}
/* ------- end ---------------------------- applyNonIce.c ----------- */
