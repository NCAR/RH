/* ------- file: -------------------------- readatom.c --------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 27 15:35:44 2024 --

	   --------------------------                      ----------RH-- */

/* --- Reads atomic model into Atom structure pointed to by atom.

	   Set keyword active == FALSE if the atomic model is to be used for
	   background opacity calculations. In this case no attempt will be
	   made to read collisional data.

	   Even for passive atoms NLTE populations can be read.

 Note: Element abundance is taken from the abundance input file rather
	   than the atomic data file.

 Note: - For LTE metals metal.n is just an alias for metal.nstar.
	   - For hydrogen memory for H.n gets allocated in distribute_nH
	   (hydrogen.c) when atmos.H_LTE is false and atmos.H is not active.

	   --                                              -------------- */

#include <ctype.h>
#include <stdlib.h>
#include <math.h>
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
#include "accelerate.h"

#define COMMENT_CHAR    "#"
#define MAX_ABUND_ERROR 0.001

/* --- Function prototypes --                          -------------- */

RH_NODISCARD rh_status getAtomID(RHState *rh, char *atom_file, char atomID[ATOM_ID_WIDTH + 1]);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- readAtom.c -------------- */

/* --- Precondition (Q-66): an ACTIVE atom must have its solver record,
	   atom->index valid in rh->solver.species (readAtomicModels sets it), since
	   readAtom allocates the per-thread accumulators there -- ----- */

rh_status readAtom(RHState *rh, Atom *atom, char *atom_file)
{
	const char   routineName[] = "readAtom";
	register int kr, krp, kf, la, n;

	char inputLine[MAX_LINE_SIZE], shapeStr[20], vdWstr[20], nuDepStr[20],
		symmStr[20], optionStr[20], labelStr[MAX_LINE_SIZE];
	bool_t match;
	int    i, j, Nlevel, Nline, Ncont, Nfixed,
		Nread, Nrequired, checkPoint, Ndup;
	double f, C, lambda0, lambdamin,
		c_sum, waveratio, lambda_air;
	rh_status result = RH_OK;

	AtomicLine      *line;
	AtomicContinuum *continuum;
	FixedTransition *fixed;
	FILE            *fp_atom;

	getCPU(rh, 3, TIME_START, NULL);

	C = 2 * PI * (Q_ELECTRON / EPSILON_0) * (Q_ELECTRON / M_ELECTRON) / CLIGHT;

	/* --- Open the data file for current model atom --  -------------- */

	if ((fp_atom = fopen(atom_file, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", atom_file);
	} else {
		Message(rh, " -- reading input file: %s %s",
				atom_file, (atom->active) ? "(active)\n\n" : "(passive)\n");
	}

	/* --- Read atom ID and convert to uppercase --     -------------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%2s", atom->ID);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 1));
	for (n = 0; n < (int) strlen(atom->ID); n++)
		atom->ID[n] = toupper(atom->ID[n]);
	if (strlen(atom->ID) == 1) strcat(atom->ID, " ");

	/* --- NOTE: atomic weight and abundance are read from the
		   abundance input file (abundance.input by default).

		   When atom is part of the background the abundance and atomic
		   weight are taken from the list of elements in atmos.
		   See: abundance.c --                          -------------- */

	match = FALSE;
	for (n = 0; n < rh->model.Nelem; n++) {
		if (strstr(rh->model.elements[n].ID, atom->ID)) {
			if (rh->model.elements[n].abundance_set) {
				atom->periodic_table = n;
				atom->abundance      = rh->model.elements[n].abund;
				atom->weight         = rh->model.elements[n].weight;
				match                = TRUE;
			}
			break;
		}
	}
	if (!match) {
		result = Fail(rh, RH_E_DATA, routineName, " No matching element in periodic table for "
												  " element %s in file %s, or abundance not specified",
					  atom->ID, atom_file);
		goto failed;
	}

	/* --- Get Number of levels, lines fixed transitions, and continua  */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d %d %d %d",
				   &atom->Nlevel, &atom->Nline, &atom->Ncont, &atom->Nfixed);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 4, routineName, checkPoint = 2));
	Nlevel = atom->Nlevel;
	Nline  = atom->Nline;
	Ncont  = atom->Ncont;
	Nfixed = atom->Nfixed;

	atom->E     = (double *) mallocOrAbort(Nlevel * sizeof(double));
	atom->g     = (double *) mallocOrAbort(Nlevel * sizeof(double));
	atom->stage = (int *) mallocOrAbort(Nlevel * sizeof(int));
	atom->label = (char **) mallocOrAbort(Nlevel * sizeof(char *));

	/* --- Read in the level energies, statistical weights, labels,
		   and ionization stage --                       -------------- */

	for (i = 0; i < Nlevel; i++) {
		atom->label[i] = (char *) callocOrAbort((ATOM_LABEL_WIDTH + 1), sizeof(char));
		RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine, "%lf %lf '%20c' %d",
					   &atom->E[i], &atom->g[i], atom->label[i], &atom->stage[i]);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 4, routineName, checkPoint = 3));

		atom->E[i] *= (HPLANCK * CLIGHT) / CM_TO_M;
	}
	if (atom->stage[Nlevel - 1] != (atom->stage[Nlevel - 2] + 1)) {
		result = Fail(rh, RH_E_DATA, routineName, "Atomic model %s in file %s does not have overlying continuum",
					  atom->ID, atom_file);
		goto failed;
	}

	/* --- Check validity of input.isum for active atom -- ------------ */

	if (atom->active && (rh->model.input.isum < -1 || rh->model.input.isum >= Nlevel)) {
		result = Fail(rh, RH_E_INPUT, routineName, "Invalid value for ISUM = %d, Nlevel = %d",
					  rh->model.input.isum, Nlevel);
		goto failed;
	}

	/* --- Go through the bound-bound transitions --     -------------- */

	atom->Nprd = 0;
	atom->line = (AtomicLine *) mallocOrAbort(Nline * sizeof(AtomicLine));
	free(atomState(rh, atom)->line); /* the records of its lines (Q-66) */
	atomState(rh, atom)->line = (TransitionState *) callocOrAbort(Nline > 0 ? Nline : 1, sizeof(TransitionState));

	for (kr = 0; kr < Nline; kr++) {
		line = atom->line + kr;
		initAtomicLine(line);
		line->atom         = atom;
		line->isotope_frac = 1.0;

		RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine,
					   "%d %d %lf %s %d %s %lf %lf %s %lf %lf %lf %lf %lf %lf %lf",
					   &j, &i, &f, shapeStr, &line->Nlambda, symmStr,
					   &line->qcore, &line->qwing, vdWstr,
					   &line->cvdWaals[0], &line->cvdWaals[1],
					   &line->cvdWaals[2], &line->cvdWaals[3],
					   &line->Grad, &line->cStark, &line->g_Lande_eff);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 15, routineName, checkPoint = 4));
		if (Nread == 15) line->g_Lande_eff = 0.0;

		line->j = MAX(i, j);
		line->i = MIN(i, j);
		i       = line->i;
		j       = line->j;

		lambda0       = (HPLANCK * CLIGHT) / (atom->E[j] - atom->E[i]);
		line->Aji     = C / SQ(lambda0) * (atom->g[i] / atom->g[j]) * f;
		line->Bji     = CUBE(lambda0) / (2.0 * HPLANCK * CLIGHT) * line->Aji;
		line->Bij     = (atom->g[j] / atom->g[i]) * line->Bji;
		line->lambda0 = lambda0 / NM_TO_M;

		/* --- Parse the shape string --                   -------------- */

		if (!strstr(shapeStr, "PRD") &&
			!strstr(shapeStr, "VOIGT") &&
			!strstr(shapeStr, "GAUSS") &&
			!strstr(shapeStr, "COMPOSIT")) {
			result = Fail(rh, RH_E_DATA, routineName, "Invalid value for line-shape string: %s",
						  shapeStr);
			goto failed;
		}
		if (strstr(shapeStr, "PRD") && rh->model.input.PRD_NmaxIter > 0) {
			atom->Nprd++;
			line->PRD = TRUE;

			if (rh->model.input.limit_memory && atom->active) {
				result = Fail(rh, RH_E_INPUT, routineName, "Cannot limit memory with PRD lines present in active atom");
				goto failed;
			}
		}

		if (strstr(shapeStr, "GAUSS")) line->Voigt = FALSE;

		if (strstr(shapeStr, "COMPOSIT")) {
			RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
			Nread         = sscanf(inputLine, "%d", &line->Ncomponent);
			line->c_shift = (double *) mallocOrAbort(line->Ncomponent * sizeof(double));
			line->c_fraction =
				(double *) mallocOrAbort(line->Ncomponent * sizeof(double));

			c_sum = 0.0;
			for (n = 0; n < line->Ncomponent; n++) {
				RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
				Nread = sscanf(inputLine, "%lf %lf",
							   &line->c_shift[n], &line->c_fraction[n]);
				c_sum += line->c_fraction[n];
			}
			if (c_sum > (1.0 + MAX_ABUND_ERROR) ||
				c_sum < (1.0 - MAX_ABUND_ERROR)) {
				vacuum_to_air(1, &line->lambda0, &lambda_air);
				result = Fail(rh, RH_E_DATA, routineName, "Line %d -> %d (%9.3f [nm]): \n"
														  " Component fractions do not add up to unity: %f",
							  line->j, line->i, lambda_air, c_sum);
				goto failed;
			} else {
				vacuum_to_air(1, &line->lambda0, &lambda_air);
				Message(rh, " Line %d -> %d (%9.3f [nm]) has %d components\n",
						line->j, line->i, lambda_air, line->Ncomponent);
			}
		} else {
			line->Ncomponent = 1;

			line->c_shift       = (double *) mallocOrAbort(sizeof(double));
			line->c_shift[0]    = 0.0;
			line->c_fraction    = (double *) mallocOrAbort(sizeof(double));
			line->c_fraction[0] = 1.0;
		}

		if (strstr(vdWstr, "PARAMTR"))
			line->vdWaals = RIDDER_RENSBERGEN;
		else if (strstr(vdWstr, "UNSOLD")) {
			line->vdWaals     = UNSOLD;
			line->cvdWaals[3] = line->cvdWaals[1] = 0.0;
		} else if (strstr(vdWstr, "BARKLEM")) {
			line->vdWaals = BARKLEM;
			bool_t found;

			RH_TRY_GOTO(result, failed, getBarklemactivecross(rh, line, &found));
			if (!found) {
				Warning(rh, routineName, "Line %3d -> %3d: cannot treat line "
										 "with Barklem type broadening. Using UNSOLD.",
						j, i);
				line->vdWaals     = UNSOLD;
				line->cvdWaals[3] = line->cvdWaals[1] = 0.0;
			}
		} else if (strstr(vdWstr, "ABO_EXPL")) {
			line->vdWaals = BARKLEM;
			if (getBarklemExplicit(rh, line)) {
				Warning(rh, routineName, "Line %3d -> %3d: Using explicit ABO coefficients",
						j, i);
			}
		} else {
			result = Fail(rh, RH_E_DATA, routineName, "Invalid value for vd Waals string: %s", vdWstr);
			goto failed;
		}

		line->symmetric   = (strstr(symmStr, "ASYMM")) ? FALSE : TRUE;
		line->polarizable = FALSE;

		if (atom->active) {

			/* --- The radiative rates are made per atmosphere
				   (atomAtmosArrays, Q-65) --       -------------- */

			if (rh->model.input.grid_polarized) {
				if (zeemanPolarizable(rh, atom, i, j, line->g_Lande_eff)) {

					line->polarizable = TRUE;
				} else {
					Message(rh, " -- Treating line %3d -> %3d without polarization%s\n",
							j, i, (kr == Nline - 1) ? "\n" : "");
					line->polarizable = FALSE;
				}
			}
		}
	}
	/* --- Go through the bound-free transitions --      -------------- */

	atom->continuum =
		(AtomicContinuum *) mallocOrAbort(Ncont * sizeof(AtomicContinuum));
	free(atomState(rh, atom)->continuum); /* the records of its continua (Q-66) */
	atomState(rh, atom)->continuum =
		(TransitionState *) callocOrAbort(Ncont > 0 ? Ncont : 1, sizeof(TransitionState));
	for (kr = 0; kr < Ncont; kr++) {
		continuum = atom->continuum + kr;
		initAtomicContinuum(continuum);
		continuum->atom         = atom;
		continuum->isotope_frac = 1.0;

		RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine, "%d %d %lf %d %s %lf",
					   &j, &i, &continuum->alpha0, &continuum->Nlambda,
					   nuDepStr, &lambdamin);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 6, routineName, checkPoint = 5));

		continuum->j = MAX(i, j);
		continuum->i = MIN(i, j);
		j            = continuum->j;
		i            = continuum->i;

		lambda0            = (HPLANCK * CLIGHT) / (atom->E[j] - atom->E[i]);
		continuum->lambda0 = lambda0 / NM_TO_M;
		continuum->lambda =
			(double *) mallocOrAbort(continuum->Nlambda * sizeof(double));
		continuum->alpha =
			(double *) mallocOrAbort(continuum->Nlambda * sizeof(double));

		if (strstr(nuDepStr, "EXPLICIT")) {
			continuum->hydrogenic = FALSE;
			for (la = continuum->Nlambda - 1; la >= 0; la--) {
				RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
				Nread = sscanf(inputLine, "%lf %lf",
							   &continuum->lambda[la], &continuum->alpha[la]);
				RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 2, routineName, checkPoint = 6));
			}
			/* --- The table is interpolated in SortLambda and metalPrepare
				   (pchip.c), which need strictly increasing wavelengths. Drop repeated entries (a duplicated
				   row is a common slip in atom files) and reject anything
				   else that is out of order --              -------------- */

			Ndup = 0;
			for (la = 1; la < continuum->Nlambda; la++) {
				n = la - Ndup;
				if (continuum->lambda[la] == continuum->lambda[n - 1]) {
					if (continuum->alpha[la] != continuum->alpha[n - 1]) {
						result = Fail(rh, RH_E_DATA, routineName, "Continuum %d - %d lists wavelength %f nm"
																  " twice with different cross sections",
									  j, i,
									  continuum->lambda[la]);
						goto failed;
					}
					Ndup++;
					continue;
				}
				if (continuum->lambda[la] < continuum->lambda[n - 1]) {
					result = Fail(rh, RH_E_DATA, routineName, "Wavelengths for continuum %d - %d"
															  " are not monotonic",
								  j, i);
					goto failed;
				}
				continuum->lambda[n] = continuum->lambda[la];
				continuum->alpha[n]  = continuum->alpha[la];
			}
			if (Ndup > 0) {
				continuum->Nlambda -= Ndup;
				Warning(rh, routineName, "Continuum %d - %d: ignoring %d repeated"
										 " wavelength(s) in the cross-section table",
						j, i, Ndup);
			}
		} else if (strstr(nuDepStr, "HYDROGENIC")) {
			continuum->hydrogenic = TRUE;
			if (lambdamin >= continuum->lambda0) {
				result = Fail(rh, RH_E_DATA, routineName, "Minimum wavelength for continuum %d -> %d"
														  " is larger than continuum edge at: %f [nm]",
							  j, i, lambdamin);
				goto failed;
			}
			getLambdaCont(continuum, lambdamin);
		} else {
			result = Fail(rh, RH_E_DATA, routineName, "Invalid value for wavelength dependence string: %s",
						  nuDepStr);
			goto failed;
		}
	}

	/* --- Go through fixed transitions --               -------------- */

	if (atom->Nfixed > 0) {
		atom->ft = (FixedTransition *) mallocOrAbort(Nfixed * sizeof(FixedTransition));

		for (kf = 0; kf < Nfixed; kf++) {
			fixed       = atom->ft + kf;
			fixed->atom = atom;

			RH_TRY_GOTO(result, failed, getLine(rh, fp_atom, COMMENT_CHAR, inputLine));
			Nread = sscanf(inputLine, "%d %d %lf %lf %s",
						   &j, &i, &fixed->strength,
						   &fixed->Trad, optionStr);
			RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 5, routineName, checkPoint = 6));

			fixed->j = MAX(i, j);
			fixed->i = MIN(i, j);
			j        = fixed->j;
			i        = fixed->i;

			for (kr = 0; kr < Nline; kr++) {
				line = atom->line + kr;
				if (line->i == i && line->j == j) {
					result = Fail(rh, RH_E_DATA, routineName, "Fixed transition j = %d, i = %d duplicates active line",
								  j, i);
					goto failed;
				}
			}
			for (kr = 0; kr < Ncont; kr++) {
				continuum = atom->continuum + kr;
				if (continuum->i == i && continuum->j == j) {
					result = Fail(rh, RH_E_DATA, routineName, "Fixed transition j = %d,  i = %d"
															  " duplicates active continuum",
								  j, i);
					goto failed;
				}
			}
			lambda0        = (HPLANCK * CLIGHT) / (atom->E[j] - atom->E[i]);
			fixed->lambda0 = lambda0 / NM_TO_M;

			if (atom->stage[j] == atom->stage[i])
				fixed->type = FIXED_LINE;
			else
				fixed->type = FIXED_CONTINUUM;

			if (strstr(optionStr, "TRAD_ATMOSPHERIC"))
				fixed->option = TRAD_ATMOSPHERIC;
			else if (strstr(optionStr, "TRAD_PHOTOSPHERIC"))
				fixed->option = TRAD_PHOTOSPHERIC;
			else if (strstr(optionStr, "TRAD_CHROMOSPHERIC"))
				fixed->option = TRAD_CHROMOSPHERIC;
			else {
				result = Fail(rh, RH_E_DATA, routineName, "Invalid value for radiation temperature"
														  " option string: %s",
							  optionStr);
				goto failed;
			}
		}
	}

	if (atom->active) {

		atom->popsoutFile = (char *) mallocOrAbort(12 * sizeof(char));
		sprintf(atom->popsoutFile, (atom->ID[1] == ' ') ? "pops.%.1s.out" : "pops.%.2s.out", atom->ID);

		if (atom->Nprd > 0) {
			if (rh->model.input.grid_moving && rh->model.input.PRD_angle_dep == PRD_ANGLE_AVER) {
				Warning(rh, routineName, "Using angle-averaged PRD in moving atmosphere for "
										 "atom %2s\n",
						atom->ID);
			}
			if (!rh->model.input.grid_moving &&
				(rh->model.input.PRD_angle_dep == PRD_ANGLE_DEP ||
				 rh->model.input.PRD_angle_dep == PRD_ANGLE_APPROX)) {
				Warning(rh, routineName, "Using angle-dependent PRD in static atmosphere for "
										 "atom %2s\n",
						atom->ID);
			}

			/* --- Create the array to store cross redistribution lines - - */

			if (rh->model.input.XRD) {
				for (kr = 0; kr < Nline; kr++) {
					line      = &atom->line[kr];
					line->xrd = (AtomicLine **) mallocOrAbort(Nline * sizeof(AtomicLine *));
					if (line->PRD) {
						for (krp = 0; krp < Nline; krp++) {
							if (atom->line[krp].PRD &&
								line->j == atom->line[krp].j &&
								line->i != atom->line[krp].i) {
								line->xrd[line->Nxrd] = &atom->line[krp];
								line->Nxrd++;

								/* --- Make sure wavelength quadratures match in
							   case of cross-redistribution -- -------------- */

								if (krp > kr) {
									waveratio             = atom->line[krp].lambda0 / line->lambda0;
									atom->line[krp].qwing = waveratio * line->qwing;
								}
							}
						}
						line->xrd =
							reallocOrAbort(line->xrd, line->Nxrd * sizeof(AtomicLine *));

						Message(rh, "Found %d subordinate PRD lines for line %d-%d of "
									"atom %2s\n",
								line->Nxrd, line->j, line->i, atom->ID);
					}
				}
			}
		}
		/* --- Get wavelength quadratures (the populations are made per
			   atmosphere, atomAtmosArrays) --              -------------- */

		for (kr = 0; kr < Nline; kr++) RH_TRY_GOTO(result, failed, getLambda(rh, atom->line + kr));

		/* --- Allocate space for thread dependent quantities -- -------- */

		atomState(rh, atom)->rhth  = (rhthread *) callocOrAbort(rh->model.input.Nthreads, sizeof(rhthread));
		atomState(rh, atom)->Nrhth = rh->model.input.Nthreads;

		/* --- The collisional data (MULTI's GENCOL format) are read
			   here, once, into records (Q-63); the rates are computed
			   from them in SetLTEQuantities, after the LTE populations
			   (and the electron density, if it is solved for) -- ----- */

		RH_TRY_GOTO(result, failed, readCollisionData(rh, atom, fp_atom));
	}
	fclose(fp_atom);

	sprintf(labelStr, "Read %s %2s",
			(atom->active) ? "Active" : "Atom", atom->ID);
	getCPU(rh, 3, TIME_POLL, labelStr);
	return RH_OK;

failed:
	/* --- The model file is closed; what was read stays with the atom,
		   which belongs to the run (phase 4) --           -------------- */

	fclose(fp_atom);
	return result;
}
/* ------- end ---------------------------- readAtom.c -------------- */

/* ------- begin -------------------------- atomDepthArrays.c ------- */

void atomDepthArrays(RHState *rh, Atom *atom)
{
	register int k;

	int    Nspace = rh->atmos.Nspace;
	double vtherm;

	/* --- The arrays of an atom that depend on the atmosphere: its LTE
		   populations, its total number density and, if it has lines,
		   its Doppler velocities. Made by readAtom, and again by
		   Background() for a passive atom whose arrays the previous
		   Background() freed (Q-64; Q-65 makes them per atmosphere for
		   every atom) --                                -------------- */

	atomState(rh, atom)->nstar  = matrix_double(rh, atom->Nlevel, Nspace);
	atomState(rh, atom)->ntotal = (double *) mallocOrAbort(Nspace * sizeof(double));

	for (k = 0; k < Nspace; k++)
		atomState(rh, atom)->ntotal[k] = atom->abundance * rh->atmos.nHtot[k];

	/* --- Ratio of thermal velocity and speed of light for use in
		   Doppler width for this particular atomic weight --  -------- */

	if (atom->Nline > 0) {
		atomState(rh, atom)->vbroad = (double *) mallocOrAbort(Nspace * sizeof(double));
		vtherm                      = 2.0 * KBOLTZMANN / (AMU * atom->weight);
		for (k = 0; k < Nspace; k++)
			atomState(rh, atom)->vbroad[k] = sqrt(vtherm * rh->atmos.T[k] + SQ(rh->atmos.vturb[k]));
	}
}
/* ------- end ---------------------------- atomDepthArrays.c ------- */

/* ------- begin -------------------------- atomAtmosArrays.c ------- */

rh_status atomAtmosArrays(RHState *rh, Atom *atom, bool_t announce)
{
	register int kr;

	int              Nspace = rh->atmos.Nspace;
	rh_status        status;
	AtomicLine      *line;
	AtomicContinuum *continuum;

	/* --- Every array of an atom that depends on the atmosphere
		   (Q-65): its LTE populations, total number density and
		   Doppler velocities (atomDepthArrays); for an active atom its
		   populations, collision rates and radiative rates; for a
		   passive one its NLTE populations, read from its populations
		   file with OLD_POPULATIONS, or else n aliased to nstar. Kept
		   when they were made for the current atmosphere
		   (rh->atmos.generation), made again otherwise, so that a
		   later atmosphere of another size gets arrays of its own.
		   Called by readAtomicModels after each atom when an
		   atmosphere has been read, by atmosArrays for a later
		   atmosphere, and by Background() for a passive atom whose
		   arrays the previous Background() freed (Q-64); announce
		   prints the message about the NLTE populations -- -------- */

	if (atomState(rh, atom)->atmos_generation == rh->atmos.generation) return RH_OK;

	freeAtomAtmosArrays(rh, atom);
	atomDepthArrays(rh, atom);

	if (atom->active) {
		atomState(rh, atom)->n = matrix_double(rh, atom->Nlevel, Nspace);
		atomState(rh, atom)->C = matrix_double(rh, SQ(atom->Nlevel), Nspace);

		/* --- Up- and downward radiative rates, with per-thread
			   accumulators for the shared addtoRates() (no lock), in the
			   records of the lines and continua (Q-66) -- -- */

		if (atomState(rh, atom)->line == NULL && atom->Nline > 0)
			atomState(rh, atom)->line =
				(TransitionState *) callocOrAbort(atom->Nline, sizeof(TransitionState));
		if (atomState(rh, atom)->continuum == NULL && atom->Ncont > 0)
			atomState(rh, atom)->continuum =
				(TransitionState *) callocOrAbort(atom->Ncont, sizeof(TransitionState));
		for (kr = 0; kr < atom->Nline; kr++) {
			line                     = atom->line + kr;
			lineState(rh, line)->Rij = (double *) mallocOrAbort(Nspace * sizeof(double));
			lineState(rh, line)->Rji = (double *) mallocOrAbort(Nspace * sizeof(double));
			if (rh->model.input.Nthreads > 1) {
				lineState(rh, line)->Rij_thread = matrix_double(rh, rh->model.input.Nthreads, Nspace);
				lineState(rh, line)->Rji_thread = matrix_double(rh, rh->model.input.Nthreads, Nspace);
			}
		}
		for (kr = 0; kr < atom->Ncont; kr++) {
			continuum                          = atom->continuum + kr;
			continuumState(rh, continuum)->Rij = (double *) mallocOrAbort(Nspace * sizeof(double));
			continuumState(rh, continuum)->Rji = (double *) mallocOrAbort(Nspace * sizeof(double));
			if (rh->model.input.Nthreads > 1) {
				continuumState(rh, continuum)->Rij_thread = matrix_double(rh, rh->model.input.Nthreads, Nspace);
				continuumState(rh, continuum)->Rji_thread = matrix_double(rh, rh->model.input.Nthreads, Nspace);
			}
		}
	} else if (atom->popsinFile && atom->initial_solution == OLD_POPULATIONS) {
		atom->NLTEpops = TRUE;

		/* --- Allocate memory for Non-LTE populations -- ------------- */

		atomState(rh, atom)->n = matrix_double(rh, atom->Nlevel, Nspace);
		if ((status = readPopulations(rh, atom)) != RH_OK) {
			freeAtomAtmosArrays(rh, atom); /* so that a retry makes them again */
			return status;
		}
		if (announce)
			Message(rh, " --- Read input file: %s with NLTE populations for atom %s\n",
					atom->popsinFile, atom->ID);
	} else {
		atom->NLTEpops = FALSE;

		/* --- Save some memory by aliasing n to nstar if passive -- -- */

		atomState(rh, atom)->n = atomState(rh, atom)->nstar;
	}
	atomState(rh, atom)->atmos_generation = rh->atmos.generation;
	return RH_OK;
}
/* ------- end ---------------------------- atomAtmosArrays.c ------- */

/* ------- begin -------------------------- freeThreadBuffers.c ----- */

void freeThreadBuffers(RHState *rh, rhthread *rhth, int Nslot, int Nlevel)
{
	register int nt, i;

	/* --- The per-thread buffers of an atom or molecule (made by
		   alloc_as, sized by the atmosphere); the slots stay, empty
		   (Q-67). Nlevel: the atom's levels (Uji_down), 0 for a
		   molecule --                                   -------------- */

	for (nt = 0; nt < Nslot; nt++) {
		rhthread *th = &rhth[nt];

		free(th->eta);
		if (th->Nrt_alloc > 0) {
			freeMatrix(rh, (void **) th->Vij);
			freeMatrix(rh, (void **) th->gij);
			freeMatrix(rh, (void **) th->wla);
		}
		if (th->Gamma != NULL) freeMatrix(rh, (void **) th->Gamma);
		if (th->Uji_down != NULL) {
			for (i = 0; i < Nlevel; i++) free(th->Uji_down[i]);
			free(th->Uji_down);
		}
		memset(th, 0, sizeof(rhthread));
	}
}
/* ------- end ---------------------------- freeThreadBuffers.c ----- */

/* ------- begin -------------------------- freeLineAtmosState.c ---- */

static void freeProfileMatrix(RHState *rh, float ***phi)
{
	if (*phi != NULL) freeMatrix(rh, (void **) *phi);
	*phi = NULL;
}

static void freeLineAtmosState(RHState *rh, TransitionState *ls)
{
	/* --- What a line of an active atom holds for one atmosphere
		   (Q-67): its profiles (made by getProfiles for the next one)
		   and its PRD state, rho, its Ng structure and the file of the
		   folded weights with its block sizes (made by the next
		   PRDScatter). NULL-safe. The profile file of LIMIT_MEMORY is
		   left alone: its descriptor is never closed (B-100, #713) -- */

	freeProfileMatrix(rh, &ls->phi);
	freeProfileMatrix(rh, &ls->phi_Q);
	freeProfileMatrix(rh, &ls->phi_U);
	freeProfileMatrix(rh, &ls->phi_V);
	freeProfileMatrix(rh, &ls->psi_Q);
	freeProfileMatrix(rh, &ls->psi_U);
	freeProfileMatrix(rh, &ls->psi_V);
	free(ls->wphi);
	ls->wphi = NULL;
	free(ls->Qelast);
	ls->Qelast = NULL;
	if (ls->rho_prd != NULL) freeMatrix(rh, (void **) ls->rho_prd);
	ls->rho_prd = NULL;
	if (ls->Ng_prd != NULL) NgFree(rh, ls->Ng_prd);
	ls->Ng_prd = NULL;
	if (ls->fp_GII != NULL) fclose(ls->fp_GII);
	ls->fp_GII = NULL;
	free(ls->prd_block);
	ls->prd_block = NULL;
}
/* ------- end ---------------------------- freeLineAtmosState.c ---- */

/* ------- begin -------------------------- freeAtomAtmosArrays.c --- */

void freeAtomAtmosArrays(RHState *rh, Atom *atom)
{
	register int kr;

	AtomicLine      *line;
	AtomicContinuum *continuum;

	/* --- The arrays atomAtmosArrays makes; NULL-safe -- ------------ */

	freeAtomDepthArrays(rh, atom);
	atomState(rh, atom)->popsInit = FALSE; /* until initSolution (Q-67) */
	if (atom->active && atomState(rh, atom)->rhth != NULL)
		freeThreadBuffers(rh, atomState(rh, atom)->rhth, atomState(rh, atom)->Nrhth, atom->Nlevel);
	if (atomState(rh, atom)->C != NULL) freeMatrix(rh, (void **) atomState(rh, atom)->C);
	atomState(rh, atom)->C = NULL;
	if (atom->active && atomState(rh, atom)->line != NULL) {
		for (kr = 0; kr < atom->Nline; kr++) {
			line = atom->line + kr;
			free(lineState(rh, line)->Rij);
			free(lineState(rh, line)->Rji);
			if (lineState(rh, line)->Rij_thread != NULL) {
				freeMatrix(rh, (void **) lineState(rh, line)->Rij_thread);
				freeMatrix(rh, (void **) lineState(rh, line)->Rji_thread);
			}
			lineState(rh, line)->Rij = lineState(rh, line)->Rji = NULL;
			lineState(rh, line)->Rij_thread = lineState(rh, line)->Rji_thread = NULL;
			freeLineAtmosState(rh, lineState(rh, line));
		}
	}
	if (atom->active && atomState(rh, atom)->continuum != NULL) {
		for (kr = 0; kr < atom->Ncont; kr++) {
			continuum = atom->continuum + kr;
			free(continuumState(rh, continuum)->Rij);
			free(continuumState(rh, continuum)->Rji);
			if (continuumState(rh, continuum)->Rij_thread != NULL) {
				freeMatrix(rh, (void **) continuumState(rh, continuum)->Rij_thread);
				freeMatrix(rh, (void **) continuumState(rh, continuum)->Rji_thread);
			}
			continuumState(rh, continuum)->Rij = continuumState(rh, continuum)->Rji = NULL;
			continuumState(rh, continuum)->Rij_thread = continuumState(rh, continuum)->Rji_thread = NULL;
		}
	}
}
/* ------- end ---------------------------- freeAtomAtmosArrays.c --- */

/* ------- begin -------------------------- freeAtomDepthArrays.c --- */

void freeAtomDepthArrays(RHState *rh, Atom *atom)
{
	/* --- Be careful here because atom->n points to atom->nstar in
		   the case of LTE populations (see readAtom.c) -- ------------ */

	free(atomState(rh, atom)->ntotal);
	if (atomState(rh, atom)->n != NULL && atomState(rh, atom)->n != atomState(rh, atom)->nstar) freeMatrix(rh, (void **) atomState(rh, atom)->n);
	if (atomState(rh, atom)->nstar != NULL) freeMatrix(rh, (void **) atomState(rh, atom)->nstar);
	free(atomState(rh, atom)->vbroad);
	atomState(rh, atom)->ntotal           = NULL;
	atomState(rh, atom)->n                = NULL;
	atomState(rh, atom)->nstar            = NULL;
	atomState(rh, atom)->vbroad           = NULL;
	atomState(rh, atom)->atmos_generation = 0;
}
/* ------- end ---------------------------- freeAtomDepthArrays.c --- */

/* ------- begin -------------------------- initAtom.c -------------- */

void initAtom(Atom *atom)
{
	/* --- Initialize atomic data structure. Set pointers to NULL -- -- */

	atom->label            = NULL;
	atom->popsinFile       = NULL;
	atom->popsoutFile      = NULL;
	atom->initial_solution = UNKNOWN;
	atom->active           = FALSE;
	atom->NLTEpops         = FALSE;
	atom->Nfixed = atom->Ncont = atom->Nline = atom->Nlevel = 0;
	atom->Nprd                                              = 0;
	atom->stage                                             = NULL;
	atom->periodic_table                                    = 0;
	atom->abundance = atom->weight = 0.0;
	atom->g = atom->E = NULL;
	atom->line        = NULL;
	atom->continuum   = NULL;
	atom->ft          = NULL;
	atom->Ncoll       = 0;
	atom->coll        = NULL;
	atom->index       = -1; /* set by readAtomicModels (Q-66) */
	atom->rateReports = NULL;
}
/* ------- end ---------------------------- initAtom.c -------------- */

/* ------- begin -------------------------- initAtomicLine.c -------- */

void initAtomicLine(AtomicLine *line)
{
	register int n;

	/* --- Initialize transition data structure. Set pointers to NULL - */

	line->symmetric   = TRUE;
	line->polarizable = FALSE;
	line->zm          = NULL;
	line->Voigt       = TRUE;
	line->PRD         = FALSE;
	line->vdWaals     = UNSOLD;
	line->i = line->j = line->Nlambda = line->Nblue = 0;
	line->Ncomponent                                = 1;
	line->Nxrd                                      = 0;
	line->lambda0 = line->isotope_frac = line->g_Lande_eff = 0.0;
	line->lambda                                           = NULL;
	line->wquad                                            = NULL;
	line->Aji = line->Bji = line->Bij = 0.0;
	line->Grad = line->cStark = 0.0;
	for (n = 0; n < 4; n++) line->cvdWaals[n] = 0.0;
	line->qwing = line->qcore = 0.0;
	line->c_shift = line->c_fraction = NULL;
	line->atom                       = NULL;
	line->xrd                        = NULL;
}
/* ------- end ---------------------------- initAtomicLine.c -------- */

/* ------- begin -------------------------- initAtomicContinuum.c --- */

void initAtomicContinuum(AtomicContinuum *continuum)
{
	/* --- Initialize transition data structure. Set pointers to NULL - */

	continuum->hydrogenic = TRUE;
	continuum->i = continuum->j = 0;
	continuum->Nlambda = continuum->Nblue = 0;
	continuum->lambda0 = continuum->isotope_frac = 0.0;
	continuum->lambda                            = NULL;
	continuum->wquad                             = NULL;
	continuum->alpha0                            = 0.0;
	continuum->alpha                             = NULL;
	continuum->atom                              = NULL;
	continuum->bftable.x                         = NULL;
}
/* ------- end ---------------------------- initAtomicContinuum.c --- */

/* ------- begin -------------------------- ownLambda.c ------------- */

static bool_t ownLambda(RHState *rh, const double *lambda)
{
	/* --- Whether a transition's wavelengths are its own array: SortLambda
		   frees those of an active atom and points them into the
		   spectrum, which a program without a solver (backgrcontr) never
		   makes (Q-68) --                              -------------- */

	uintptr_t p = (uintptr_t) lambda, s = (uintptr_t) rh->model.spectrum.lambda;

	if (lambda == NULL) return FALSE;
	return (rh->model.spectrum.lambda == NULL || p < s ||
			p >= s + (uintptr_t) rh->model.spectrum.Nspect * sizeof(double));
}
/* ------- end ---------------------------- ownLambda.c ------------- */

/* ------- begin -------------------------- freeAtom.c -------------- */

void freeAtom(RHState *rh, Atom *atom)
{
	register int kr, i;

	/* --- Free allocated memory for atomic data structure -- --------- */

	free(atom->g);
	free(atom->E);
	free(atom->stage);
	free(atom->popsinFile);
	free(atom->popsoutFile);
	atom->g = atom->E = NULL;
	atom->stage       = NULL;
	atom->popsinFile = atom->popsoutFile = NULL;

	if (atom->label != NULL)
		for (i = 0; i < atom->Nlevel; i++) free(atom->label[i]);
	free(atom->label);
	atom->label = NULL;

	/* --- What the solver record holds (Q-66) is freed here only while
		   the records exist: after freeSolver (Q-68) they are gone and
		   it has been freed there --                     -------------- */

	if (rh->solver.species.atoms == NULL) {
		freeCollisionData(rh, atom);
	} else if (atom->active) {
		if (atomState(rh, atom)->C != NULL) freeMatrix(rh, (void **) atomState(rh, atom)->C); /* made per atmosphere */
		atomState(rh, atom)->C = NULL;
		freeCollisionData(rh, atom);

		/* --- The per-thread work arrays are allocated lazily, in
			   alloc_as(), and are kept for the whole run --  ---------- */

		if (atomState(rh, atom)->rhth != NULL)
			freeThreadBuffers(rh, atomState(rh, atom)->rhth, atomState(rh, atom)->Nrhth, atom->Nlevel);
		free(atomState(rh, atom)->rhth);
		atomState(rh, atom)->rhth = NULL;
	}
	/* --- Be careful here because atom->n points to atom->nstar in
		   the case of LTE populations (see readAtom.c) -- ------------ */

	if (rh->solver.species.atoms != NULL) freeAtomDepthArrays(rh, atom);

	if (atom->line != NULL) {
		for (kr = 0; kr < atom->Nline; kr++)
			freeAtomicLine(rh, &atom->line[kr]);
	}
	free(atom->line); /* also when Nline = 0: readAtom allocates it (Q-68) */
	atom->line = NULL;

	if (atom->continuum != NULL) {
		for (kr = 0; kr < atom->Ncont; kr++)
			freeAtomicContinuum(rh, &atom->continuum[kr]);
	}
	free(atom->continuum);
	atom->continuum = NULL;

	if (rh->solver.species.atoms != NULL) {
		free(atomState(rh, atom)->line);
		free(atomState(rh, atom)->continuum);
		atomState(rh, atom)->line = atomState(rh, atom)->continuum = NULL;
	}

	free(atom->ft);
	atom->ft = NULL;
	freeRateReports(atom);
}
/* ------- end ---------------------------- freeAtom.c -------------- */

/* ------- begin -------------------------- freeAtomicLine.c -------- */

void freeAtomicLine(RHState *rh, AtomicLine *line)
{
	/* --- Free allocated memory for active transition structure line - */

	Atom *atom = line->atom;

	bool_t records = (rh->solver.species.atoms != NULL && atomState(rh, atom)->line != NULL);

	if (atom->active) {
		if (records) {
			free(lineState(rh, line)->Rij);
			free(lineState(rh, line)->Rji);
			if (lineState(rh, line)->Rij_thread != NULL) {
				freeMatrix(rh, (void **) lineState(rh, line)->Rij_thread);
				freeMatrix(rh, (void **) lineState(rh, line)->Rji_thread);
			}
		}

		/* --- Profiles and PRD state, NULL-safe: a program that
			   never made them (backgrcontr) frees the atom too (B-94,
			   Q-67) --                                   -------------- */

		if (records) freeLineAtmosState(rh, lineState(rh, line));
		free(line->wquad);
		if (line->PRD && rh->model.input.XRD) free(line->xrd);
		line->wquad = NULL;
		line->xrd   = NULL;
	}
	freeZeeman(line->zm); /* whatever the atmosphere's field (Q-65) */
	line->zm = NULL;
	/* --- readAtom allocates the components of every line, active or
		   passive (B-72) --                           -------------- */

	free(line->c_shift);
	free(line->c_fraction);
	line->c_shift = line->c_fraction = NULL;
	if (ownLambda(rh, line->lambda)) free(line->lambda); /* else in the spectrum (SortLambda) */
	line->lambda = NULL;
}
/* ------- end ---------------------------- freeAtomicLine.c -------- */

/* ------- begin -------------------------- freeAtomicContinuum.c --- */

void freeAtomicContinuum(RHState *rh, AtomicContinuum *continuum)
{
	/* --- Free allocated memory for AtomicContinuum structure -- ----- */

	Atom *atom = continuum->atom;

	if (atom->active) {
		free(continuum->wquad);
		continuum->wquad = NULL;
		if (rh->solver.species.atoms != NULL && atomState(rh, atom)->continuum != NULL) {
			free(continuumState(rh, continuum)->Rij);
			free(continuumState(rh, continuum)->Rji);
			if (continuumState(rh, continuum)->Rij_thread != NULL) {
				freeMatrix(rh, (void **) continuumState(rh, continuum)->Rij_thread);
				freeMatrix(rh, (void **) continuumState(rh, continuum)->Rji_thread);
			}
		}
	}
	/* --- alpha is the continuum's own array, hydrogenic or not;
		   lambda too, except in an active atom, where SortLambda points
		   it into the spectrum (B-72) --              -------------- */

	free(continuum->alpha);
	if (!atom->active || ownLambda(rh, continuum->lambda)) free(continuum->lambda);
	continuum->lambda = NULL;
	if (continuum->bftable.x) pchipTableFree(&continuum->bftable);
}
/* ------- end ---------------------------- freeAtomicContinuum.c --- */

/* ------- begin -------------------------- readAtomicModels.c ------ */

rh_status readAtomicModels(RHState *rh)
{
	const char   routineName[] = "readAtomicModels";
	register int n, m;

	char filename[MAX_LINE_SIZE],
		actionKey[MAX_KEYWORD_SIZE], popsKey[MAX_KEYWORD_SIZE],
		popsFile[MAX_LINE_SIZE], inputLine[MAX_LINE_SIZE], atomID[ATOM_ID_WIDTH + 1];
	int       Nread, Nrequired, checkPoint;
	FILE     *fp_atoms;
	Atom     *atom;
	rh_status result = RH_OK;

	getCPU(rh, 2, TIME_START, NULL);

	/* --- Open input file for atomic models --          -------------- */

	if ((fp_atoms = fopen(rh->model.input.atoms_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s",
					rh->model.input.atoms_input);
	}
	/* --- Get the number of atomic models to be read -- -------------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_atoms, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d", &rh->model.Natom);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 1));

	rh->model.atoms = (Atom *) mallocOrAbort(rh->model.Natom * sizeof(Atom));

	/* --- Their solver records (Q-66), zeroed: no depth arrays yet - */

	free(rh->solver.species.atoms);
	rh->solver.species.atoms = (AtomState *) callocOrAbort(rh->model.Natom, sizeof(AtomState));
	rh->solver.species.Natom = rh->model.Natom;

	/* --- Read atomic data for the various model atoms -- ------------ */

	for (n = 0; n < rh->model.Natom; n++) {

		RH_TRY_GOTO(result, failed, getLine(rh, fp_atoms, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine, "%s %s %s %s ",
					   filename, actionKey, popsKey, popsFile);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 3, routineName, checkPoint = 2));

		RH_TRY_GOTO(result, failed, getAtomID(rh, filename, atomID));
		if (n == 0 && !strstr(atomID, "H ")) {
			result = Fail(rh, RH_E_INPUT, routineName, "First atomic model is not hydrogen: %s",
						  atomID);
			goto failed;
		}
		/* --- Check for duplicate atomic ID --            -------------- */

		for (m = 0; m < n; m++) {
			if (strstr(atomID, rh->model.atoms[m].ID)) {
				result = Fail(rh, RH_E_INPUT, routineName, "Aready read atomic model for element %s\n", atomID);
				goto failed;
			}
		}
		/* --- Set active flag. Active set to TRUE means atom will be
			   treated in Non-LTE --                       -------------- */

		atom = &rh->model.atoms[n];
		initAtom(atom);
		atom->index = n;

		atom->active = (strstr(actionKey, "ACTIVE") ? TRUE : FALSE);

		/* --- Set flag for initial soltion --             -------------- */

		if (strstr(popsKey, "OLD_POPULATIONS")) {
			atom->initial_solution = OLD_POPULATIONS;
		} else if (strstr(popsKey, "LTE_POPULATIONS")) {
			atom->initial_solution = LTE_POPULATIONS;
		} else if (strstr(popsKey, "ZERO_RADIATION")) {
			atom->initial_solution = ZERO_RADIATION;
		}
		/* --- If popsKey is not recognized --             -------------- */

		if (atom->initial_solution == UNKNOWN) {
			result = Fail(rh, RH_E_INPUT, routineName, "Unknown initial solution specified for atom: %s\n",
						  atomID);
			goto failed;
		}
		/* --- A PASSIVE atom keeps the populations it starts with: LTE,
			   or (OLD_POPULATIONS) read from a file. ZERO_RADIATION
			   applies to ACTIVE atoms only, and a populations file is read
			   only with OLD_POPULATIONS. Passive hydrogen takes its
			   populations from the atmosphere (LTE with HYDROGEN_LTE), see
			   distribute_nH, so it cannot read them. An initial solution
			   that would be ignored stops the run; a populations file that
			   is not read gives a warning (B-59) --        -------------- */

		if (!atom->active) {
			if (atom->initial_solution == ZERO_RADIATION) {
				result = Fail(rh, RH_E_INPUT, routineName, "ZERO_RADIATION is for ACTIVE atoms only (PASSIVE atom %s).\n"
														   " A PASSIVE atom keeps its populations: LTE_POPULATIONS,\n"
														   " or OLD_POPULATIONS with a file of populations to read",
							  atomID);
				goto failed;
			}
			if (n == 0 && atom->initial_solution == OLD_POPULATIONS) {
				result = Fail(rh, RH_E_INPUT, routineName, "PASSIVE hydrogen cannot read OLD_POPULATIONS: its\n"
														   " populations come from the atmosphere, or are LTE with\n"
														   " HYDROGEN_LTE = TRUE. Use LTE_POPULATIONS, or make\n"
														   " hydrogen ACTIVE");
				goto failed;
			}
			if (atom->initial_solution == LTE_POPULATIONS && Nread == 4) {
				Warning(rh, routineName, "Populations file %s of PASSIVE atom %s is not read\n"
										 " with LTE_POPULATIONS (OLD_POPULATIONS reads it)",
						popsFile, atomID);
			}
		}
		/* --- If input.startJ == OLD_J then enforce OLD_POPULATIONAS - - */

		if (atom->active && rh->model.input.startJ == OLD_J)
			atom->initial_solution = OLD_POPULATIONS;

		/* --- Copy filename for old population numbers -- -------------- */

		if (atom->initial_solution == OLD_POPULATIONS) {
			if (Nread < 4) {
				result = Fail(rh, RH_E_INPUT, routineName, "No file with OLD_POPULATIONS specified for atom: %s\n",
							  atomID);
				goto failed;
			}
			atom->popsinFile =
				(char *) mallocOrAbort((strlen(popsFile) + 1) * sizeof(char));
			strcpy(atom->popsinFile, popsFile);
		}
		RH_TRY_GOTO(result, failed, readAtom(rh, atom, filename));

		/* --- Its arrays for the atmosphere, when one has been read
			   (the programs read it first, for the grid flags) -- --- */

		if (rh->atmos.generation > 0)
			RH_TRY_GOTO(result, failed, atomAtmosArrays(rh, atom, TRUE));
	}
	fclose(fp_atoms);

	/* --- The model is built: its grid flags are fixed. Without an
		   atmosphere read before it, they stay as the client set them,
		   and the first atmosphere is checked against them (Q-65) -- */

	rh->model.input.grid_set = TRUE;

	/* --- Create an alias to the hydrogen atom structure -- ---------- */

	rh->model.H = &rh->model.atoms[0];

	/* --- Store pointers to models in element structures -- ---------- */

	for (n = 0; n < rh->model.Natom; n++)
		rh->model.elements[rh->model.atoms[n].periodic_table].model = &rh->model.atoms[n];

	/* --- Redistribute the hydrogen populations read in with the
		   atmosphere over the atmospheric Hydrogen model -- ---------- */

	if (rh->atmos.generation > 0) distribute_nH(rh);
	getCPU(rh, 2, TIME_POLL, "Read atomic input");
	return RH_OK;

failed:
	/* --- The list is closed; the models read so far belong to the run
		   (phase 4) --                                     -------------- */

	fclose(fp_atoms);
	return result;
}

/* ------- end ---------------------------- readAtomicModels.c ------ */

/* ------- begin -------------------------- getAtomID.c ------------- */

rh_status getAtomID(RHState *rh, char *atom_file, char atomID[ATOM_ID_WIDTH + 1])
{
	/* --- The ID of the model atom in atom_file, upper case and two
		   characters wide, into the caller's atomID -- -------------- */

	const char   routineName[] = "getAtomID";
	register int n;

	char      inputLine[MAX_LINE_SIZE];
	FILE     *fp_atom;
	rh_status result;

	if ((fp_atom = fopen(atom_file, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", atom_file);
	}
	/* --- Read atom ID and convert to uppercase --     -------------- */

	if ((result = getLine(rh, fp_atom, COMMENT_CHAR, inputLine)) != RH_OK) {
		fclose(fp_atom);
		return result;
	}
	sscanf(inputLine, "%2s", atomID);

	for (n = 0; n < (int) strlen(atomID); n++)
		atomID[n] = toupper(atomID[n]);
	if (strlen(atomID) == 1) strcat(atomID, " ");

	fclose(fp_atom);
	return RH_OK;
}
/* ------- end ---------------------------- getAtomID.c ------------- */
