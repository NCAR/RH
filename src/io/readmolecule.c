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

#define COMMENT_CHAR "#"
#define N_MAX_CONFIG 10

/* --- Special case: C^13 fraction for CO --           -------------- */

#define C_13 0.011

/* --- Special case: TI fractions for TiO --           -------------- */

#define TI_46 0.08
#define TI_47 0.0743
#define TI_48 0.738
#define TI_49 0.055
#define TI_50 0.054

/* --- Function prototypes --                          -------------- */

int                    countTokens(char *line, char *separator);
int                    mrt_ascend(const void *v1, const void *v2);
int                    stringcompare(const void *s1, const void *s2);
RH_NODISCARD rh_status getMoleculeID(RHState *rh, char *molecule_file,
									 char moleculeID[MOLECULE_ID_WIDTH + 1]);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- readMolecule.c ---------- */

rh_status readMolecule(RHState *rh, Molecule *molecule, char *fileName, bool_t active)
{
	const char   routineName[] = "readMolecule";
	register int m, n, kr, la, i;

	char inputLine[MAX_LINE_SIZE], fitStr[20], line_data[MAX_LINE_SIZE],
		elementID[ATOM_ID_WIDTH + 1], *token,
		popsFile[MAX_LINE_SIZE], labelStr[MAX_LINE_SIZE];
	bool_t         match;
	int            Nread, Nrequired, checkPoint, J_max, v_max, Ji, Jj, nconfig;
	double         dlambda, dlambda_wing, lambda;
	FILE          *fp_molecule;
	MolecularLine *mrt;
	rh_status      result = RH_OK;

	getCPU(rh, 3, TIME_START, NULL);

	/* --- Open the data file for current molecule --    -------------- */

	if ((fp_molecule = fopen(fileName, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", fileName);
	} else {
		Message(rh, " -- reading input file: %s %s",
				fileName, (active) ? "(active)\n\n" : "(passive)\n");
		initMolecule(molecule);
	}
	/* --- Read molecule ID --                           -------------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecule, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%s", molecule->ID);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 1));

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecule, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d", &molecule->charge);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 2));

	/* --- We only allow molecules with 0 or +1 charge -- ------------- */

	if (molecule->charge < 0 || molecule->charge > 1) {
		result = Fail(rh, RH_E_DATA, routineName, "Only neutral or singly charged positive molecules allowed"
												  " Molecule: %s",
					  molecule->ID);
		goto failed;
	}

	/* --- Read list of constituent atoms --            -------------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecule, COMMENT_CHAR, inputLine));
	molecule->Nelement = countTokens(inputLine, " ,");
	if (molecule->Nelement == 0) {
		result = Fail(rh, RH_E_DATA, routineName, "Could not identify constituents for molecule %s\n",
					  molecule->ID);
		goto failed;
	}
	molecule->pt_index =
		(int *) mallocOrAbort(molecule->Nelement * sizeof(int));
	molecule->pt_count =
		(int *) mallocOrAbort(molecule->Nelement * sizeof(int));
	molecule->Nnuclei = 0;

	token = strtok(inputLine, " ,");
	for (n = 0; n < molecule->Nelement; n++) {
		Nread = sscanf(token, "%d%s", molecule->pt_count + n, elementID);
		if (Nread == 0) {
			molecule->pt_count[n] = 1;
			Nread                 = sscanf(token, "%s", elementID);
		}
		UpperCase(elementID);
		if (strlen(elementID) == 1) strcat(elementID, " ");

		match = FALSE;
		for (m = 0; m < rh->model.Nelem; m++) {
			if (strstr(elementID, rh->model.elements[m].ID)) {
				if (rh->model.elements[m].abundance_set) {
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
		molecule->Nnuclei += molecule->pt_count[n];
		token = strtok(NULL, " ,");
	}

	/* --- Read dissociation energy in eV, convert to Joule -- ------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecule, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%lf", &molecule->Ediss);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 3));
	molecule->Ediss *= EV;

	/* --- Read identification string for type of temperature fit for
		   partition function and molecular equilibrium constant -- -- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecule, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%s", fitStr);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 4));
	if (strstr(fitStr, "KURUCZ_70"))
		molecule->fit = KURUCZ_70;
	else if (strstr(fitStr, "KURUCZ_85"))
		molecule->fit = KURUCZ_85;
	else if (strstr(fitStr, "SAUVAL_TATUM_84"))
		molecule->fit = SAUVAL_TATUM_84;
	else if (strstr(fitStr, "IRWIN_81"))
		molecule->fit = IRWIN_81;
	else if (strstr(fitStr, "TSUJI_73"))
		molecule->fit = TSUJI_73;
	else {
		result = Fail(rh, RH_E_DATA, routineName, "Unable to regognize keyword %s in file %s",
					  fitStr, fileName);
		goto failed;
	}
	/* --- Charged molecules can only be in KURUCZ_{70,85} format -- -- */

	if (molecule->charge > 0) {
		if (molecule->fit != KURUCZ_70 && molecule->fit != KURUCZ_85) {
			result = Fail(rh, RH_E_DATA, routineName, "Positively charged molecules MUST be in format:\n"
													  " KURUCZ_70 or\n KURUCZ_85. Molecule: %s",
						  molecule->ID);
			goto failed;
		}
	}
	/* --- Read minimum and maximum formation temperature -- ---------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecule, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%lf %lf", &molecule->Tmin, &molecule->Tmax);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 2, routineName, checkPoint = 5));

	/* --- Get fit parameters for partition function --  -------------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecule, COMMENT_CHAR, inputLine));
	Nread = sscanf(strtok(inputLine, " "), "%d", &molecule->Npf);
	if (molecule->Npf > 0) {
		molecule->pf_coef = (double *) mallocOrAbort(molecule->Npf * sizeof(double));
		for (n = molecule->Npf - 1; n >= 0; n--)
			Nread += sscanf(strtok(NULL, " "), "%lf", molecule->pf_coef + n);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, molecule->Npf + 1, routineName, checkPoint = 6));
	}

	/* --- Get fit parameters for equilibrium constant -- ------------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecule, COMMENT_CHAR, inputLine));
	Nread = sscanf(strtok(inputLine, " "), "%d", &molecule->Neqc);
	if (molecule->Neqc > 0) {
		molecule->eqc_coef = (double *) mallocOrAbort(molecule->Neqc * sizeof(double));
		for (n = molecule->Neqc - 1; n >= 0; n--)
			Nread += sscanf(strtok(NULL, " "), "%lf", molecule->eqc_coef + n);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, molecule->Neqc + 1, routineName, checkPoint = 7));
	}

	/* --- Get molecular weight from composing atoms and calculate
		   broadening velocity --                        -------------- */

	molecule->weight = 0.0;
	for (n = 0; n < molecule->Nelement; n++)
		molecule->weight += molecule->pt_count[n] *
							rh->model.elements[molecule->pt_index[n]].weight;

	/* --- The population numbers, broadening velocities and partition
		   function are made per atmosphere (moleculeAtmosArrays) -- -- */

	/* --- Collect the line transitions from separate data files -- --- */

	while (getLineOrEOF(fp_molecule, COMMENT_CHAR, inputLine) != EOF) {
		Nread = sscanf(inputLine, "%s", line_data);
		RH_TRY_GOTO(result, failed, readMolecularLines(rh, molecule, line_data));
	}
	/* --- Sort transitions within each molecule in wavelength -- ----- */

	if (molecule->Nrt > 0) {
		qsort(molecule->mrt, molecule->Nrt, sizeof(MolecularLine), mrt_ascend);

		/* --- The records of its lines, in the sorted order (Q-66) - */

		moleculeState(rh, molecule)->line =
			(MolLineState *) callocOrAbort(molecule->Nrt, sizeof(MolLineState));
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
			dlambda_wing = mrt->qwing * rh->model.vmicro_char / CLIGHT;
			dlambda      = 2.0 * dlambda_wing * mrt->lambda0 / (mrt->Nlambda - 1);

			mrt->lambda = (double *) mallocOrAbort(mrt->Nlambda * sizeof(double));

			lambda = mrt->lambda0 * (1.0 - dlambda_wing);
			for (la = 0; la < mrt->Nlambda; la++) {
				mrt->lambda[la] = lambda;
				lambda += dlambda;
			}
		}
		/* --- Allocate space for thread dependent quantities -- -------- */

		moleculeState(rh, molecule)->rhth =
			(rhthread *) callocOrAbort(rh->model.input.Nthreads, sizeof(rhthread));
		moleculeState(rh, molecule)->Nrhth = rh->model.input.Nthreads;
	}

	fclose(fp_molecule);
	sprintf(labelStr, "Read %s %3s",
			(molecule->active) ? "Active" : "Molecule", molecule->ID);
	getCPU(rh, 3, TIME_POLL, labelStr);
	return RH_OK;

failed:
	/* --- The molecule file is closed; what was read stays with the
		   molecule, which belongs to the run (phase 4) -- ------------ */

	fclose(fp_molecule);
	return result;
}
/* ------- end ---------------------------- readMolecule.c ---------- */

/* ------- begin -------------------------- initMolecule.c ---------- */

void initMolecule(Molecule *molecule)
{
	molecule->popsFile = NULL;
	molecule->active   = FALSE;
	molecule->fit      = KURUCZ_70;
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

void moleculeDepthArrays(RHState *rh, Molecule *molecule)
{
	register int k;

	double vtherm;

	/* --- Total population numbers and broadening velocities for the
		   current atmosphere (readMolecule; Background() again for a
		   passive molecule, Q-64) --                     -------------- */

	moleculeState(rh, molecule)->n      = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
	moleculeState(rh, molecule)->vbroad = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));

	vtherm = 2.0 * KBOLTZMANN / (AMU * molecule->weight);
	for (k = 0; k < rh->atmos.Nspace; k++)
		moleculeState(rh, molecule)->vbroad[k] = sqrt(vtherm * rh->atmos.T[k] + SQ(rh->atmos.vturb[k]));
}
/* ------- end ---------------------------- moleculeDepthArrays.c --- */

/* ------- begin -------------------------- passiveMoleculePf.c ----- */

void passiveMoleculePf(RHState *rh, Molecule *molecule)
{
	register int k;

	if (molecule->Npf > 0) {

		/* --- Otherwise, the total partition function is interpolated
		   from a polynomial in T --                 -------------- */

		for (k = 0; k < rh->atmos.Nspace; k++)
			moleculeState(rh, molecule)->pf[k] = partfunction(rh, molecule, rh->atmos.T[k]);
	}
}
/* ------- end ---------------------------- passiveMoleculePf.c ----- */

/* ------- begin -------------------------- moleculeAtmosArrays.c --- */

void moleculeAtmosArrays(RHState *rh, Molecule *molecule, bool_t announce)
{
	const char   routineName[] = "readMolecule";
	register int k;

	/* --- Every array of a molecule that depends on the atmosphere
		   (Q-65): its partition function, population numbers and
		   broadening velocities, and for an active molecule the
		   populations and partition functions of its vibrational
		   states (LTEmolecule). Kept when made for the current
		   atmosphere, made again otherwise (as atomAtmosArrays).
		   announce reports the depth points outside the range of the
		   molecule's fits (N-53), with readMolecule's routine name as
		   before --                                     -------------- */

	if (moleculeState(rh, molecule)->atmos_generation == rh->atmos.generation) return;

	freeMoleculeDepthArrays(rh, molecule);
	moleculeState(rh, molecule)->pf = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
	moleculeDepthArrays(rh, molecule);

	if (molecule->active) {
		moleculeState(rh, molecule)->nv     = matrix_double(rh, molecule->Nv * molecule->Nconfig,
															rh->atmos.Nspace);
		moleculeState(rh, molecule)->nvstar = matrix_double(rh, molecule->Nv * molecule->Nconfig,
															rh->atmos.Nspace);
		moleculeState(rh, molecule)->pfv    = matrix_double(rh, molecule->Nv * molecule->Nconfig,
															rh->atmos.Nspace);

		/* --- Vibrational partition functions of the molecule and each
			   of its vibrational states --               -------------- */

		LTEmolecule(rh, molecule);
	} else
		passiveMoleculePf(rh, molecule);

	/* --- Report once per molecule when the atmosphere leaves the range
		   of the partition function and equilibrium constant fits (N-53):
		   the partition function is held at its edge value and
		   ln K is extrapolated linearly in 5040/T --  -------------- */

	if (announce) {
		int    Nout = 0;
		double Tlo = rh->atmos.T[0], Thi = rh->atmos.T[0];

		for (k = 0; k < rh->atmos.Nspace; k++) {
			if (rh->atmos.T[k] < molecule->Tmin || rh->atmos.T[k] > molecule->Tmax)
				Nout++;
			Tlo = MIN(Tlo, rh->atmos.T[k]);
			Thi = MAX(Thi, rh->atmos.T[k]);
		}
		if (Nout > 0) {
			Warning(rh, routineName, "Molecule %s: %d of %d depth points have T outside the fit "
									 "range [%.0f, %.0f] K (atmosphere T = %.0f - %.0f K).\n"
									 " Partition function held at the edge value, equilibrium "
									 "constant extrapolated linearly in 5040/T.",
					molecule->ID, Nout, rh->atmos.Nspace, molecule->Tmin,
					molecule->Tmax, Tlo, Thi);
		}
	}
	moleculeState(rh, molecule)->atmos_generation = rh->atmos.generation;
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
	moleculeState(rh, molecule)->atmos_generation = 0;
}
/* ------- end ---------------------------- freeMoleculeDepthArrays.c */

/* ------- begin -------------------------- molecularAtmosArrays.c -- */

void molecularAtmosArrays(RHState *rh)
{
	/* --- What the molecules need per atmosphere besides their own
		   arrays (Q-65): the report when the atmosphere leaves the
		   temperature range of the OH and CH bound-free tables (N-53),
		   and the H^- number densities --                -------------- */

	if (rh->solver.nHmin_generation == rh->atmos.generation) return;

	OHCH_bf_check(rh);

	free(rh->solver.nHmin);
	rh->solver.nHmin            = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
	rh->solver.nHmin_generation = rh->atmos.generation;
}
/* ------- end ---------------------------- molecularAtmosArrays.c -- */

/* ------- begin -------------------------- freeMolecule.c ---------- */

void freeMolecule(RHState *rh, Molecule *molecule)
{
	register int kr;

	free(molecule->pt_index);
	free(molecule->pt_count);

	bool_t records = (rh->solver.species.molecules != NULL);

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

void freeMolLine(RHState *rh, MolecularLine *mrt)
{
	/* --- Free allocated memory for active transition structure line - */

	Molecule *molecule = mrt->molecule;

	if (molecule->active) {
		/* --- B-71: phi was freed twice (freeMatrix, then free) and
			   wphi never; both belong to the line's solver record and
			   are freed there while it exists (Q-68) -- -------------- */

		if (rh->solver.species.molecules != NULL && moleculeState(rh, molecule)->line != NULL) {
			MolLineState *ls = molLineState(rh, mrt);

			if (ls->phi != NULL) freeMatrix(rh, (void **) ls->phi);
			free(ls->wphi);
			ls->phi  = NULL;
			ls->wphi = NULL;
		}
		free(mrt->wquad);
		mrt->wquad = NULL;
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

/* ------- begin -------------------------- readMolecularLines.c ---- */

/* --- Reads molecular line data and computes molecular opacities.

	   Recognized formats:

		 -- GOORVITCH94:

		  CO line data in the format of D. Goorvitch 1994, ApJS 95, 535
		  (vibration-rotation transitions of the X configuration).


		 -- KURUCZ_CD18:

		  Molecular line data from Bob Kurucz's CD 18

  203.6264 -7.917  2.5    83.924  2.5 -49177.701 108X00F1   A07E1   16
|    |    |    |    |    |    |    |    |    |    |    |    |    |    |    |
0    5   10        20        30        40        50        60        70

   The numbers mean:

	 203.6264  --  Wavelength [nm]
	  -7.917   --  log(gf) value
	   2.5     --  J first level (usually lower level)
	  83.924   --  Energy first level (- indicates predicted, + observed)
				   in units of [cm^-1]
	   2.5     --  J second level (usually upper level)
  -49177.701   --  Energy second level [cm^-1]
	108X00F1   --  Molecule ID (OH in this case) plus ID first level:
				   X configuration, vibration level 0, F parity
	   A07E1   --  ID second level: A configuration, vibration level 7,
				   parity E
		16     --  Isotope ID (16 refers to O16 in this case)


		 -- KURUCZ_TIO

		  Molecular line list for TiO molecules

  708.9002 -1.213 68.0  9920.304 67.0 24022.776822a04p1   b08m1   46
|    |    |    |    |    |    |    |    |    |    |    |    |    |    |    |
0    5   10        20        30        40        50        60        70

   Meaning of the numbers as above.

   Parity translation p --> E, and m --> F, for the orbital angular
   momentum pointing parallel or anti-parallel to the internuclear axis.


		 -- KURUCZ_CO:

		  Molecular line data from Bob Kurucz's CO XX transitions

  203.6264 -7.917  2.5    83.924  2.5 -49177.701 108X00     A07     16
|    |    |    |    |    |    |    |    |    |    |    |    |    |    |    |
0    5   10        20        30        40        50        60        70

  NOTE: the trailing 200 in the file coxx.asc neeeds to be removed, as
		it confuses the Zeeman determination.
	   --                                              -------------- */

rh_status readMolecularLines(RHState *rh, struct Molecule *molecule, char *line_data)
{
	const char   routineName[] = "readMolecularLines";
	register int kr;

	char inputLine[MAX_LINE_SIZE], branchStr[2], type_string[25],
		format_string[15], Lambdai[2], Lambdaj[2], Hundi[2], Hundj[2];
	enum type      line_type;
	int            Nrt, Nread, Nrequired, checkPoint, isotope, Nlambda, Ji, Jj;
	double         dipole, C, strength, gf, qwing, lambda_air, log_gf, lambda0;
	FILE          *fp_lines;
	MolecularLine *mrt;
	rh_status      result = RH_OK;

	C = 2.0 * PI * (Q_ELECTRON / EPSILON_0) * (Q_ELECTRON / M_ELECTRON) / CLIGHT;

	/* --- Open the data file --                         -------------- */

	if ((fp_lines = fopen(line_data, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", line_data);
	} else {
		Message(rh, " -- reading input file: %s\n", line_data);
	}
	/* --- Get count, type, and format of the lines in this file -- -- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_lines, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d %s %s", &Nrt,
				   type_string, format_string);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 3, routineName, checkPoint = 1));

	if (strstr(type_string, "VIBRATION_ROTATION"))
		line_type = VIBRATION_ROTATION;
	else if (strstr(type_string, "MOLECULAR_ELECTRONIC"))
		line_type = MOLECULAR_ELECTRONIC;
	else {
		result = Fail(rh, RH_E_DATA, routineName, "Unknown molecular line type: %s", type_string);
		goto failed;
	}
	molecule->mrt = (MolecularLine *)
		reallocOrAbort(molecule->mrt, (molecule->Nrt + Nrt) * sizeof(MolecularLine));

	RH_TRY_GOTO(result, failed, getLine(rh, fp_lines, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d %lf", &Nlambda, &qwing);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 2, routineName, checkPoint = 2));

	/* --- Read line data line by line --                -------------- */

	if (strstr(format_string, "GOORVITCH94")) {
		for (kr = molecule->Nrt; kr < molecule->Nrt + Nrt; kr++) {
			mrt = molecule->mrt + kr;
			initMolLine(mrt, VIBRATION_ROTATION);

			mrt->molecule = molecule;

			strcpy(mrt->configi, "X");
			strcpy(mrt->configj, "X");

			mrt->Nlambda = Nlambda;
			mrt->qwing   = qwing;

			RH_TRY_GOTO(result, failed, getLine(rh, fp_lines, COMMENT_CHAR, inputLine));
			Nread = sscanf(inputLine, "%lf %lf %lf %lf %lf %lf %d %d %s %d %d",
						   &mrt->lambda0, &dipole, &mrt->Aji, &mrt->Ei, &gf,
						   &strength, &mrt->vj, &mrt->vi, branchStr, &Ji,
						   &isotope);
			RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 11, routineName, checkPoint = 3));

			mrt->lambda0 = (CM_TO_M / NM_TO_M) / mrt->lambda0;
			mrt->Ei *= (HPLANCK * CLIGHT) / CM_TO_M;
			mrt->Ej = mrt->Ei + HPLANCK * CLIGHT / (mrt->lambda0 * NM_TO_M);

			mrt->gi = 2 * Ji + 1;
			switch (branchStr[0]) {
			case 'P':
				Jj = Ji - 1;
				break;
			case 'Q':
				Jj = Ji;
				break;
			case 'R':
				Jj = Ji + 1;
				break;
			default:
				result = Fail(rh, RH_E_DATA, routineName, "Invalid value of branch string in file %s: %s\n"
														  " Line: %f [nm]\n  Valid options are P, R and Q",
							  line_data, branchStr, mrt->lambda0);
				goto failed;
			}
			mrt->gj = 2 * Jj + 1;

			mrt->Bji = CUBE(mrt->lambda0 * NM_TO_M) /
					   (2.0 * HPLANCK * CLIGHT) * mrt->Aji;
			mrt->Bij = (mrt->gj / mrt->gi) * mrt->Bji;

			/* --- Temporary measure to accommodate $^13$CO --   ---------- */

			switch (isotope) {
			case 12:
			case 26: mrt->isotope_frac = 1.0 - C_13; break;
			case 13:
			case 36: mrt->isotope_frac = C_13; break;
			default: mrt->isotope_frac = 1.0;
			}

			mrt->polarizable = FALSE;
		}
	} else if (strstr(format_string, "KURUCZ_CD18") ||
			   strstr(format_string, "KURUCZ_NEW") ||
			   strstr(format_string, "KURUCZ_TIO") ||
			   strstr(format_string, "KURUCZ_CO")) {

		C = 2 * PI * (Q_ELECTRON / EPSILON_0) * (Q_ELECTRON / M_ELECTRON) / CLIGHT;

		for (kr = molecule->Nrt; kr < molecule->Nrt + Nrt; kr++) {
			mrt = &molecule->mrt[kr];
			initMolLine(mrt, line_type);

			mrt->molecule     = molecule;
			mrt->Nlambda      = Nlambda;
			mrt->qwing        = qwing;
			mrt->isotope_frac = 1.0;

			RH_TRY_GOTO(result, failed, getLine(rh, fp_lines, COMMENT_CHAR, inputLine));

			if (strstr(format_string, "KURUCZ_TIO")) {
				Nread = sscanf(inputLine,
							   "%10lf %7lf %5lf %10lf %5lf %10lf",
							   &lambda_air, &log_gf,
							   &mrt->gi, &mrt->Ei, &mrt->gj, &mrt->Ej);
			} else {
				Nread = sscanf(inputLine,
							   "%10lf %7lf %5lf %10lf %5lf %11lf",
							   &lambda_air, &log_gf,
							   &mrt->gi, &mrt->Ei, &mrt->gj, &mrt->Ej);
			}
			RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 6, routineName, checkPoint = 3));

			mrt->Ei = (HPLANCK * CLIGHT) / CM_TO_M * fabs(mrt->Ei);
			mrt->Ej = (HPLANCK * CLIGHT) / CM_TO_M * fabs(mrt->Ej);
			mrt->gi = 2 * mrt->gi + 1;
			mrt->gj = 2 * mrt->gj + 1;

			lambda0      = (HPLANCK * CLIGHT) / (mrt->Ej - mrt->Ei);
			mrt->Aji     = C / SQ(lambda0) * POW10(log_gf) / mrt->gj;
			mrt->Bji     = CUBE(lambda0) / (2.0 * HPLANCK * CLIGHT) * mrt->Aji;
			mrt->Bij     = (mrt->gj / mrt->gi) * mrt->Bji;
			mrt->lambda0 = lambda0 / NM_TO_M;

			if (strstr(format_string, "KURUCZ_CD18")) {

				/* --- Electronic configuration --             -------------- */

				mrt->configi[0] = inputLine[52];
				mrt->configj[0] = inputLine[60];
				mrt->configi[1] = '\0';
				mrt->configj[1] = '\0';

				/* --- Parity designation --                   -------------- */

				mrt->parityi[0] = inputLine[55];
				mrt->parityj[0] = inputLine[63];
				mrt->parityi[1] = '\0';
				mrt->parityj[1] = '\0';

				/* --- Vibrational quantum numbers --            ------------ */

				Nread = sscanf(inputLine + 53, "%2d", &mrt->vi);
				Nread = sscanf(inputLine + 61, "%2d", &mrt->vj);

				/* --- Subbranch (F1, F2, ...., E1, E2, ...etc) -- ---------- */

				Nread = sscanf(inputLine + 56, "%1d", &mrt->subi);
				Nread = sscanf(inputLine + 64, "%1d", &mrt->subj);

			} else if (strstr(format_string, "KURUCZ_CO")) {
				/* --- Electronic configuration --             -------------- */

				mrt->configi[0] = inputLine[52];
				mrt->configj[0] = inputLine[60];
				mrt->configi[1] = '\0';
				mrt->configj[1] = '\0';

				/* --- Vibrational quantum numbers --            ------------ */

				Nread = sscanf(inputLine + 53, "%2d", &mrt->vi);
				Nread = sscanf(inputLine + 61, "%2d", &mrt->vj);

			} else if (strstr(format_string, "KURUCZ_NEW")) {

				/* --- Electronic configuration --             -------------- */

				snprintf(mrt->configi, 3, "%.2s", inputLine + 52);
				snprintf(mrt->configj, 3, "%.2s", inputLine + 60);
				mrt->configi[2] = '\0';
				mrt->configj[2] = '\0';

				/* --- Parity designation --                   -------------- */

				mrt->parityi[0] = inputLine[56];
				mrt->parityj[0] = inputLine[64];
				mrt->parityi[1] = '\0';
				mrt->parityj[1] = '\0';

				/* --- Vibrational quantum numbers --            ------------ */

				Nread = sscanf(inputLine + 54, "%2d", &mrt->vi);
				Nread = sscanf(inputLine + 62, "%2d", &mrt->vj);

				/* --- Subbranch (F1, F2, ...., E1, E2, ...etc) -- ---------- */

				Nread = sscanf(inputLine + 57, "%1d", &mrt->subi);
				Nread = sscanf(inputLine + 65, "%1d", &mrt->subj);

			} else if (strstr(format_string, "KURUCZ_TIO")) {

				/* --- Electronic configuration --             -------------- */

				snprintf(mrt->configi, 3, "%.2s", inputLine + 50);
				snprintf(mrt->configj, 3, "%.2s", inputLine + 59);
				mrt->configi[2] = '\0';
				mrt->configj[2] = '\0';

				/* --- Parity designation --                   -------------- */

				mrt->parityi[0] = ((inputLine[53] == 'p') ? 'E' : 'F');
				mrt->parityj[0] = ((inputLine[61] == 'p') ? 'E' : 'F');
				mrt->parityi[1] = '\0';
				mrt->parityj[1] = '\0';

				/* --- Vibrational quantum numbers --            ------------ */

				Nread = sscanf(inputLine + 51, "%2d", &mrt->vi);
				Nread = sscanf(inputLine + 59, "%2d", &mrt->vj);

				/* --- Subbranch (F1, F2, ...., E1, E2, ...etc) -- ---------- */

				Nread = sscanf(inputLine + 54, "%1d", &mrt->subi);
				Nread = sscanf(inputLine + 62, "%1d", &mrt->subj);

				/* --- Isotope fraction for Ti --                ------------ */

				Nread = sscanf(inputLine + 66, "%2d", &isotope);
				switch (isotope) {
				case 46: mrt->isotope_frac = TI_46; break;
				case 47: mrt->isotope_frac = TI_47; break;
				case 48: mrt->isotope_frac = TI_48; break;
				case 49: mrt->isotope_frac = TI_49; break;
				case 50: mrt->isotope_frac = TI_50; break;
				default: mrt->isotope_frac = 1.0;
				}
			}
			/* --- read additional data for Zeeman polarization -- -------- */

			if (strlen(inputLine) > 71) {

				Nread = sscanf(inputLine + 71, "%1s %1s %lf %1s %1s %lf",
							   Hundi, Lambdai, &mrt->Si,
							   Hundj, Lambdaj, &mrt->Sj);

				/* --- Determine the coupling case according to Hund -- ----- */

				switch (Hundi[0]) {
				case 'A': mrt->Hundi = CASE_A; break;
				case 'B': mrt->Hundi = CASE_B; break;
				default:
					result = Fail(rh, RH_E_DATA, routineName, "Unsupported Hund's case: %s\n", Hundi);
					goto failed;
				}
				switch (Hundj[0]) {
				case 'A': mrt->Hundj = CASE_A; break;
				case 'B': mrt->Hundj = CASE_B; break;
				default:
					result = Fail(rh, RH_E_DATA, routineName, "Unsupported Hund's case: %s\n", Hundj);
					goto failed;
				}
				/* --- Orbital angular momemtum Lambda along nuclear axis

						   S --> Sigma
						   P --> Pi
						   D --> Delta
						   F --> Phi
					   --                                          -------------- */

				switch (Lambdai[0]) {
				case 'S': mrt->Lambdai = 0; break;
				case 'P': mrt->Lambdai = 1; break;
				case 'D': mrt->Lambdai = 2; break;
				case 'F': mrt->Lambdai = 3; break;
				default:
					result = Fail(rh, RH_E_DATA, routineName, "Unsupported orbital projection Lambda: %s\n", Lambdai);
					goto failed;
				}
				switch (Lambdaj[0]) {
				case 'S': mrt->Lambdaj = 0; break;
				case 'P': mrt->Lambdaj = 1; break;
				case 'D': mrt->Lambdaj = 2; break;
				case 'F': mrt->Lambdaj = 3; break;
				default:
					result = Fail(rh, RH_E_DATA, routineName, "Unsupported orbital projection Lambda: %s\n", Lambdaj);
					goto failed;
				}
				/* --- Set the polarized flag only if the atmosphere has magnetic
					   fields --                               -------------- */

				if (rh->model.input.grid_polarized) mrt->polarizable = TRUE;
			} else
				mrt->polarizable = FALSE;
		}
	} else {
		result = Fail(rh, RH_E_DATA, routineName, "Unknown molecular line format: %s", format_string);
		goto failed;
	}
	molecule->Nrt += Nrt;

	fclose(fp_lines);
	Message(rh, " --- read %d %s lines for molecule %2s\n\n",
			Nrt, type_string, molecule->ID);
	return RH_OK;

failed:
	/* --- The line list is closed; molecule->Nrt still counts only the
		   lines of the lists read before (phase 4) --      ------------ */

	fclose(fp_lines);
	return result;
}
/* ------- end ---------------------------- readMolecularLines.c ---- */

/* ------- begin -------------------------- readMolecularModels.c --- */

rh_status readMolecularModels(RHState *rh)
{
	const char   routineName[] = "readMolecularModels";
	register int n, m, i;

	char filename[MAX_LINE_SIZE], inputLine[MAX_LINE_SIZE],
		actionKey[MAX_KEYWORD_SIZE], popsKey[MAX_KEYWORD_SIZE],
		popsFile[MAX_LINE_SIZE], moleculeID[MOLECULE_ID_WIDTH + 1];
	bool_t    active;
	int       Nread, Nrequired, checkPoint;
	FILE     *fp_molecules;
	Molecule *molecule;
	Element  *element;
	rh_status result = RH_OK;

	getCPU(rh, 2, TIME_START, NULL);

	/* --- Open input file for molecular models --       -------------- */

	if ((fp_molecules = fopen(rh->model.input.molecules_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s",
					rh->model.input.molecules_input);
	}
	/* --- Get the number of molecular models to be read -- ----------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_molecules, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d", &rh->model.Nmolecule);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 1));

	/* --- H2 is required: the background opacities (H2- free-free,
		   Rayleigh scattering by H2), H2 collisions and hydrostatic
		   equilibrium use atmos.H2 (B-62) --          -------------- */

	if (rh->model.Nmolecule < 1) {
		result = Fail(rh, RH_E_INPUT, routineName, "Number of molecules in %.200s is %d: the list must contain"
												   " at least H2, as the first molecule",
					  rh->model.input.molecules_input, rh->model.Nmolecule);
		goto failed;
	}
	rh->model.molecules =
		(Molecule *) mallocOrAbort(rh->model.Nmolecule * sizeof(Molecule));

	/* --- Their solver records (Q-66), zeroed --        -------------- */

	free(rh->solver.species.molecules);
	rh->solver.species.molecules = (MoleculeState *) callocOrAbort(rh->model.Nmolecule, sizeof(MoleculeState));
	rh->solver.species.Nmolecule = rh->model.Nmolecule;

	rh->model.H2 = NULL;
	rh->model.OH = NULL;
	rh->model.CH = NULL;

	/* --- Read molecular data for the various molecules -- ----------- */

	for (n = 0; n < rh->model.Nmolecule; n++) {

		RH_TRY_GOTO(result, failed, getLine(rh, fp_molecules, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine, "%s %s %s %s",
					   filename, actionKey, popsKey, popsFile);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 3, routineName, checkPoint = 2));

		RH_TRY_GOTO(result, failed, getMoleculeID(rh, filename, moleculeID));

		/* --- The first molecule must be H2, exactly (B-62: a substring
			   test let H2+ or H2O through). Checked on the ID line before
			   the model is parsed; the check after the loop makes sure
			   that atmos.H2 is molecules[0] --          -------------- */

		if (n == 0 && strcmp(moleculeID, "H2") != 0) {
			result = Fail(rh, RH_E_INPUT, routineName, "The first molecule in %.200s must be H2, not %s (%.200s)",
						  rh->model.input.molecules_input, moleculeID, filename);
			goto failed;
		}
		/* --- Check for duplicate molecule IDs --         -------------- */

		for (m = 0; m < n; m++) {
			if (strcmp(moleculeID, rh->model.molecules[m].ID) == 0) {
				result = Fail(rh, RH_E_INPUT, routineName, "Duplicate model for molecule %s\n",
							  moleculeID);
				goto failed;
			}
		}

		molecule        = &rh->model.molecules[n];
		molecule->index = n;
		RH_TRY_GOTO(result, failed,
					readMolecule(rh, molecule, filename,
								 active = (strstr(actionKey, "ACTIVE") ? TRUE : FALSE)));

		/* --- Its arrays for the atmosphere, when one has been read -- */

		if (rh->atmos.generation > 0) moleculeAtmosArrays(rh, molecule, TRUE);

		/* --- Create an alias to the hydrogen molecule  structure -- ----- */

		if (strcmp(molecule->ID, "H2") == 0) rh->model.H2 = molecule;

		/* --- Store pointers to OH and CH molecules, if appropriate,
			   for use in bf opacity calculation (see ohchbf.c) -- ------ */

		if (strcmp(molecule->ID, "OH") == 0) rh->model.OH = molecule;
		if (strcmp(molecule->ID, "CH") == 0) rh->model.CH = molecule;

		/* --- Set flag for initial soltion --             -------------- */

		if (strstr(popsKey, "OLD_POPULATIONS")) {
			molecule->initial_solution = OLD_POPULATIONS;
			if (Nread < 4) {
				result = Fail(rh, RH_E_INPUT, routineName, "No file with OLD_POPULATIONS specified for molecule: %s\n",
							  moleculeID);
				goto failed;
			}
			molecule->popsFile =
				(char *) mallocOrAbort((strlen(popsFile) + 1) * sizeof(char));
			strcpy(molecule->popsFile, popsFile);
		} else if (strstr(popsKey, "LTE_POPULATIONS")) {
			molecule->initial_solution = LTE_POPULATIONS;
		}

		/* --- If popsKey is not recognized --             -------------- */

		if (molecule->initial_solution == UNKNOWN) {
			result = Fail(rh, RH_E_INPUT, routineName, "Unknown initial solution specified for molecule: %s\n"
													   "Has to be LTE_POPULATIONS for molecules\n",
						  moleculeID);
			goto failed;
		}
	}
	/* --- atmos.H2 is the one model with ID H2, molecules[0]: the ID
		   inside the file is compared case-sensitively here, while the
		   check above and the duplicate check use getMoleculeID's upper
		   case (B-62) --                              -------------- */

	if (rh->model.H2 != &rh->model.molecules[0]) {
		result = Fail(rh, RH_E_INPUT, routineName, "%.200s: the first molecule must be the only model with ID"
												   " H2 (found %s)",
					  rh->model.input.molecules_input,
					  (rh->model.H2 == NULL) ? "none" : "another one later in the list");
		goto failed;
	}
	fclose(fp_molecules);

	/* --- Figure out for each element in which molecule it may be
		   bound and store the indices of those molecules -- ---------- */

	for (n = 0; n < rh->model.Nelem; n++) {
		element            = &rh->model.elements[n];
		element->Nmolecule = 0;
		element->mol_index = (int *) mallocOrAbort(rh->model.Nmolecule * sizeof(int));

		for (m = 0; m < rh->model.Nmolecule; m++) {
			molecule = &rh->model.molecules[m];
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
			element->mol_index = (int *)
				reallocOrAbort(element->mol_index, element->Nmolecule * sizeof(int));
	}
	if (rh->atmos.generation > 0) molecularAtmosArrays(rh);

	getCPU(rh, 2, TIME_POLL, "Read molecular input");
	return RH_OK;

failed:
	/* --- The list is closed; the molecules read so far belong to the
		   run (phase 4) --                                -------------- */

	fclose(fp_molecules);
	return result;
}
/* ------- end ---------------------------- readMolecularModels.c --- */

/* ------- begin -------------------------- getMoleculeID.c --------- */

rh_status getMoleculeID(RHState *rh, char *molecule_file, char moleculeID[MOLECULE_ID_WIDTH + 1])
{
	/* --- The ID of the molecule in molecule_file, upper case, into
		   the caller's moleculeID --                  -------------- */

	const char   routineName[] = "getMoleculeID";
	register int n;

	char      inputLine[MAX_LINE_SIZE];
	FILE     *fp_molecule;
	rh_status result;

	if ((fp_molecule = fopen(molecule_file, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", molecule_file);
	}

	/* --- Read molecule ID --                           -------------- */

	if ((result = getLine(rh, fp_molecule, COMMENT_CHAR, inputLine)) != RH_OK) {
		fclose(fp_molecule);
		return result;
	}
	sscanf(inputLine, "%s", moleculeID);
	for (n = 0; n < (int) strlen(moleculeID); n++)
		moleculeID[n] = toupper(moleculeID[n]);

	fclose(fp_molecule);
	return RH_OK;
}
/* ------- end ---------------------------- getMoleculeID.c --------- */

/* ------- begin -------------------------- countTokens.c ----------- */

int countTokens(char *line, char *separator)
{
	char *string, *token;
	int   count = 0;

	/* --- Count the number of tokens separated by separator in line -- */

	string = (char *) mallocOrAbort((strlen(line) + 1) * sizeof(char));
	strcpy(string, line);

	token = strtok(string, separator);
	while (token) {
		count++;
		token = strtok(NULL, separator);
	}

	free(string);
	return count;
}
/* ------- end ---------------------------- countTokens.c ----------- */
