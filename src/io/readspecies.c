/* ------- file: -------------------------- readspecies.c ----------

	   The atoms, molecules and the NON_ICE file of a run (Q-74 b,
	   library rh_io): the model atom files with their collision
	   sections, the molecule files with their line lists, and the
	   molecular concentrations of a previous run, parsed before the
	   model is built into rh->model->files.species (species.h). The
	   formats and the parsing code are those of the readers that were
	   in the core (readatom.c, readmolecule.c, collision.c,
	   writemolec_xdr.c); the builders of the core make the model from
	   the parsed records where the model was built before.

	   A file that cannot be opened is recorded as absent (rule R of
	   Q-74): the core fails where it first needs it, with the message
	   the reader always gave. A file that opens and does not parse is
	   an error here, also for a run that would have stopped earlier
	   for another reason.

	   --------------------------                      ----------RH-- */

#include <ctype.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "constant.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "species.h"
#include "options.h"
#include "xdr.h"
#include "sha256.h"

#define COMMENT_CHAR "#"
#define MSHELL       5

/* --- Exported by the core (getline.c, readmolecule.c, readatom.c) -- */

int countTokens(char *line, char *separator);

static void setFile(SpeciesFile *file, const char *path)
{
	file->path    = strdupOrAbort(path);
	file->present = FALSE;
	file->err     = 0;
}

/* ------- begin -------------------------- parseCollisionData.c ---- */

/* --- The collision section of an active atom's file (MULTI's GENCOL
	   format) into records in the order of the file. The structure of
	   the records is checked here; the values (finite, signs) and the
	   interpolants of the tables are the builder's
	   (buildCollisionData); the level indices are range-checked there
	   (B-80). -- ------------------------------------------------ */

rh_status parseCollisionData(RHState *rh, const char *atomID, const char *file, RHBuf *fp_atom, ParsedCollision *pc)
{
	const char   routineName[] = "readCollisionData";
	register int n, m;

	char inputLine[MAX_LINE_SIZE], keyword[MAX_LINE_SIZE], *pointer, *saveptr;
	int  nitem = 0, i1 = 0, i2 = 0, Nitem = 0, Ntemp = 0, status,
		Ncoll = 0, Nalloc = 0, Ncoef = 0, Nrow = 0;
	double           *T = NULL, *coeff = NULL, sumscl, **cdi = NULL, **badi = NULL;
	ParsedCollRecord *coll   = NULL, *cr;
	rh_status         result = RH_OK;

	/* --- The next field of the record, or an error: a record that ends
		   early used to pass a NULL to atoi (B-95) -- ------------- */

#define NEXT_FIELD(var)                                                                        \
	do {                                                                                       \
		if (((var) = strtok_r(NULL, " ", &saveptr)) == NULL) {                                 \
			result = Fail(rh, RH_E_DATA, routineName,                                          \
						  "Atom %s: the %s collision record is cut short: a field is missing", \
						  atomID, keyword);                                                    \
			goto failed;                                                                       \
		}                                                                                      \
	} while (0)

	RH_ASSERT(rh, pc->rec == NULL && pc->N == 0, routineName,
			  "the collision records of atom %s are already parsed", atomID);

	/* --- For safety, initialize to 1, since we don't check whether it
		   gets set later on --                          -------------- */

	sumscl = 1.0;

	for (;;) {
		RH_TRY_GOTO(result, failed, bufGetLineOrEOF(rh, fp_atom, file, COMMENT_CHAR, inputLine, &status));
		if (status == EOF) break;
		strcpy(keyword, strtok_r(inputLine, " ", &saveptr));

		if (!strcmp(keyword, "TEMP")) {

			/* --- Read temperature grid --                  -------------- */

			NEXT_FIELD(pointer);
			Nitem = Ntemp = atoi(pointer);
			if (Nitem < 1 || Nitem > MAX_LINE_SIZE / 2) {
				result = Fail(rh, RH_E_DATA, routineName,
							  "Atom %s: the TEMP line gives %d temperatures; between 1 and %d (what a line holds) are needed",
							  atomID, Nitem, MAX_LINE_SIZE / 2);
				goto failed;
			}
			T = (double *) reallocOrAbort(T, Nitem * sizeof(double));
			for (n = 0, nitem = 0; n < Nitem; n++) {
				if ((pointer = strtok_r(NULL, " ", &saveptr)) == NULL) break;
				nitem += sscanf(pointer, "%lf", T + n);
			}
		} else if (!strcmp(keyword, "OMEGA") || !strcmp(keyword, "CE") ||
				   !strcmp(keyword, "CI") || !strcmp(keyword, "CP") ||
				   !strcmp(keyword, "CH0") || !strcmp(keyword, "CH+") ||
				   !strcmp(keyword, "CH")) {

			/* --- Read level indices and collision coefficients, one per
				   temperature of the last TEMP grid. (Nitem may have been
				   set by a keyword with a fixed number of items since.) -- */

			NEXT_FIELD(pointer);
			i1 = atoi(pointer);
			NEXT_FIELD(pointer);
			i2 = atoi(pointer);
			if (Ntemp <= 0) {
				result = Fail(rh, RH_E_DATA, routineName, "Atom %s: %s collision data for levels %d %d"
														  " before any TEMP line",
							  atomID, keyword, i1, i2);
				goto failed;
			}
			Nitem = Ntemp;
			coeff = (double *) reallocOrAbort(coeff, Nitem * sizeof(double));

			for (n = 0, nitem = 0; n < Nitem; n++) {
				if ((pointer = strtok_r(NULL, " ", &saveptr)) == NULL) break;
				nitem += sscanf(pointer, "%lf", coeff + n);
			}

		} else if (!strcmp(keyword, "AR85-CHP") || !strcmp(keyword, "AR85-CHH")) {

			NEXT_FIELD(pointer);
			i1 = atoi(pointer);
			NEXT_FIELD(pointer);
			i2 = atoi(pointer);

			Nitem = 6;
			coeff = (double *) reallocOrAbort(coeff, Nitem * sizeof(double));

			for (n = 0, nitem = 0; n < Nitem; n++) {
				if ((pointer = strtok_r(NULL, " ", &saveptr)) == NULL) break;
				nitem += sscanf(pointer, "%lf", coeff + n);
			}

		} else if (!strcmp(keyword, "AR85-CEA") ||
				   !strcmp(keyword, "BURGESS")) {

			NEXT_FIELD(pointer);
			i1 = atoi(pointer);
			NEXT_FIELD(pointer);
			i2 = atoi(pointer);

			Nitem = 1;
			coeff = (double *) reallocOrAbort(coeff, Nitem * sizeof(double));
			NEXT_FIELD(pointer);
			coeff[0] = atof(pointer);
			nitem    = 1;

		} else if (!strcmp(keyword, "SHULL82")) {

			NEXT_FIELD(pointer);
			i1 = atoi(pointer);
			NEXT_FIELD(pointer);
			i2 = atoi(pointer);

			Nitem = 8;
			coeff = (double *) reallocOrAbort(coeff, Nitem * sizeof(double));

			for (n = 0, nitem = 0; n < Nitem; n++) {
				if ((pointer = strtok_r(NULL, " ", &saveptr)) == NULL) break;
				nitem += sscanf(pointer, "%lf", coeff + n);
			}

		} else if (!strcmp(keyword, "BADNELL")) {

			/* --- BADNELL recipe for dielectronic recombination:
				   Bhavna Rathore: 20 Jan 2014
				   --                                        -------------- */

			NEXT_FIELD(pointer);
			i1 = atoi(pointer);
			NEXT_FIELD(pointer);
			i2 = atoi(pointer);
			NEXT_FIELD(pointer);
			Ncoef = atoi(pointer);

			if (Ncoef < 1 || Ncoef > MAX_LINE_SIZE / 2) {
				result = Fail(rh, RH_E_DATA, routineName, "Atom %s: collision record BADNELL %d %d: the"
														  " number of coefficients must be between 1 and %d (what a line holds), read %d",
							  atomID, i1, i2, MAX_LINE_SIZE / 2, Ncoef);
				goto failed;
			}
			Nrow  = 2;
			Nitem = Nrow * Ncoef;
			badi  = matrix_double(rh, Nrow, Ncoef);

			for (m = 0, nitem = 0; m < Nrow; m++) {
				RH_TRY_GOTO(result, failed, bufGetLineOrEOF(rh, fp_atom, file, COMMENT_CHAR, inputLine, &status));
				if (status == EOF || (pointer = strtok_r(inputLine, " ", &saveptr)) == NULL) {
					result = Fail(rh, RH_E_DATA, routineName,
								  "Atom %s: the %s collision record %d %d is cut short: row %d of %d is missing",
								  atomID, keyword, i1, i2, m + 1, Nrow);
					goto failed;
				}
				badi[m][0] = atof(pointer);
				nitem++;
				for (n = 1; n < Ncoef; n++) {
					if ((pointer = strtok_r(NULL, " ", &saveptr)) == NULL) break;
					nitem += sscanf(pointer, "%lf", badi[m] + n);
				}
			}

		} else if (!strcmp(keyword, "SUMMERS")) {

			/* --- Switch for density dependent DR coefficent

				   Give default multiplication factor of summers density
				   dependence of dielectronic recombination:

			   sumscl = 0.0 means there is no density dependence
			   sumscl = 1.0 means full summers density dependence
				   --                                        -------------- */
			Nitem = 1;
			NEXT_FIELD(pointer);
			sumscl = atof(pointer);
			nitem  = 1;

			/* --- The factor 0 <= f <= 1 of the density dependence keeps
				   sumscl * summers + 1 - sumscl between 0 and 1 (N-34) -- */

			if (!(sumscl >= 0.0 && sumscl <= 1.0)) {
				result = Fail(rh, RH_E_DATA, routineName, "Atom %s: the scale factor of the density dependence"
														  " of the dielectronic recombination (SUMMERS) must be"
														  " between 0 and 1 (%g)",
							  atomID, sumscl);
				goto failed;
			}

		} else if (!strcmp(keyword, "AR85-CDI")) {

			NEXT_FIELD(pointer);
			i1 = atoi(pointer);
			NEXT_FIELD(pointer);
			i2 = atoi(pointer);
			NEXT_FIELD(pointer);
			Nrow = atoi(pointer);

			if (Nrow < 1) {
				result = Fail(rh, RH_E_DATA, routineName, "Atom %s: collision record AR85-CDI %d %d: the"
														  " number of shells must be positive (%d)",
							  atomID, i1, i2, Nrow);
				goto failed;
			}
			if (Nrow > MSHELL) {
				result = Fail(rh, RH_E_DATA, routineName, "Nrow: %i greater than mshell %i",
							  Nrow, MSHELL);
				goto failed;
			}

			Nitem = Nrow * MSHELL;
			cdi   = matrix_double(rh, Nrow, MSHELL);

			for (m = 0, nitem = 0; m < Nrow; m++) {
				RH_TRY_GOTO(result, failed, bufGetLineOrEOF(rh, fp_atom, file, COMMENT_CHAR, inputLine, &status));
				if (status == EOF || (pointer = strtok_r(inputLine, " ", &saveptr)) == NULL) {
					result = Fail(rh, RH_E_DATA, routineName,
								  "Atom %s: the %s collision record %d %d is cut short: row %d of %d is missing",
								  atomID, keyword, i1, i2, m + 1, Nrow);
					goto failed;
				}
				cdi[m][0] = atof(pointer);
				nitem++;
				for (n = 1; n < MSHELL; n++) {
					if ((pointer = strtok_r(NULL, " ", &saveptr)) == NULL) break;
					nitem += sscanf(pointer, "%lf", cdi[m] + n);
				}
			}

		} else if (strstr(keyword, "END")) {
			break;
		} else {
			result = Fail(rh, RH_E_DATA, routineName, "Unknown keyword: !%s!", keyword);
			goto failed;
		}

		if (nitem != Nitem) {
			result = Fail(rh, RH_E_DATA, routineName, "\n Read %d, not %d items (keyword = %s)\n",
						  nitem, Nitem, keyword);
			goto failed;
		}

		/* --- TEMP and SUMMERS set what the records after them use --- */

		if (!strcmp(keyword, "TEMP") || !strcmp(keyword, "SUMMERS")) continue;

		if (Ncoll == Nalloc) {
			Nalloc = (Nalloc == 0) ? 32 : 2 * Nalloc;
			coll   = (ParsedCollRecord *) reallocOrAbort(coll, Nalloc * sizeof(ParsedCollRecord));
		}
		cr = &coll[Ncoll++];
		memset(cr, 0, sizeof(*cr));
		snprintf(cr->keyword, sizeof(cr->keyword), "%.15s", keyword);
		cr->i1     = i1;
		cr->i2     = i2;
		cr->sumscl = sumscl;

		if (!strcmp(keyword, "BADNELL")) {
			cr->rows  = badi;
			cr->Nrow  = Nrow;
			cr->Ncoef = Ncoef;
			badi      = NULL;
		} else if (!strcmp(keyword, "AR85-CDI")) {
			cr->rows = cdi;
			cr->Nrow = Nrow;
			cdi      = NULL;
		} else {
			cr->Nitem = Nitem;
			cr->coeff = (double *) mallocOrAbort(Nitem * sizeof(double));
			memcpy(cr->coeff, coeff, Nitem * sizeof(double));

			if (!strcmp(keyword, "OMEGA") || !strcmp(keyword, "CE") || !strcmp(keyword, "CI") ||
				!strcmp(keyword, "CP") || !strcmp(keyword, "CH0") || !strcmp(keyword, "CH+") ||
				!strcmp(keyword, "CH")) {
				cr->table = TRUE;
				cr->T     = (double *) mallocOrAbort(Nitem * sizeof(double));
				memcpy(cr->T, T, Nitem * sizeof(double));
			}
		}
	}

	if (status == EOF) {
		result = Fail(rh, RH_E_DATA, routineName, "Reached end of datafile before all data was read");
		goto failed;
	}
	free(T);
	free(coeff);
	pc->rec = coll;
	pc->N   = Ncoll;
	return RH_OK;

	/* --- What was parsed is freed; the atom gets no records -- ------ */

failed:
	pc->rec = coll;
	pc->N   = Ncoll;
	freeParsedCollision(rh, pc);
	if (badi != NULL) freeMatrix(rh, (void **) badi);
	if (cdi != NULL) freeMatrix(rh, (void **) cdi);
	free(T);
	free(coeff);
	return result;
}
#undef NEXT_FIELD
/* ------- end ---------------------------- parseCollisionData.c ---- */

/* ------- begin -------------------------- parseAtomFile.c --------- */

/* --- The length of a line of input without its trailing white space,
	   for messages (%.*s) --                           -------------- */

static int trimmedLength(const char *line)
{
	int n = (int) strlen(line);

	while (n > 0 && isspace((unsigned char) line[n - 1])) n--;
	return n;
}

rh_status parseAtomFile(RHState *rh, const char *atom_file, bool_t active, ParsedAtom *pa)
{
	const char   routineName[] = "readAtom";
	register int kr, kf, la, n;

	char inputLine[MAX_LINE_SIZE], IDTok[FIELD_SCRATCH_SIZE];
	char shapeTok[FIELD_SCRATCH_SIZE], symmTok[FIELD_SCRATCH_SIZE],
		vdWTok[FIELD_SCRATCH_SIZE], nuDepTok[FIELD_SCRATCH_SIZE], optionTok[FIELD_SCRATCH_SIZE];
	int              i, j, Nlevel, Nline, Ncont, Nfixed, Nread, Nrequired, checkPoint, Ndup;
	ParsedLine      *line;
	ParsedContinuum *continuum;
	ParsedFixed     *fixed;
	RHBuf            fp_atom;
	int              openErr;
	rh_status        result = RH_OK;

	memset(pa, 0, sizeof(*pa));
	setFile(&pa->file, atom_file);
	pa->active = active;

	/* --- Open the data file for current model atom: one that cannot be
		   opened is recorded as absent --               -------------- */

	if ((openErr = bufOpen(&rh->loader, atom_file, &fp_atom)) != 0) {
		pa->file.err = openErr;
		return RH_OK;
	}

	/* --- Read atom ID and convert to uppercase --     -------------- */

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, SCAN_FIELD, IDTok);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 1));
	RH_TRY_GOTO(result, failed, copyToken(rh, routineName, atom_file, "atom ID", pa->ID, sizeof(pa->ID), IDTok));
	for (n = 0; n < (int) strlen(pa->ID); n++)
		pa->ID[n] = toupper(pa->ID[n]);
	if (strlen(pa->ID) == 1) strcat(pa->ID, " ");

	/* --- Get Number of levels, lines fixed transitions, and continua  */

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d %d %d %d",
				   &pa->Nlevel, &pa->Nline, &pa->Ncont, &pa->Nfixed);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 4, routineName, checkPoint = 2));
	Nlevel = pa->Nlevel;
	Nline  = pa->Nline;
	Ncont  = pa->Ncont;
	Nfixed = pa->Nfixed;

	/* --- The counts size the arrays and the loops below, and the
		   overlying-continuum test reads the two last levels: a model
		   atom needs a level and its continuum (B-79) -- ------------ */

	if (Nlevel < 2) {
		result = Fail(rh, RH_E_DATA, routineName,
					  "Atomic model %s in file %s has %d level%s: at least two are needed "
					  "(a bound level and the overlying continuum)",
					  pa->ID, atom_file, Nlevel, (Nlevel == 1) ? "" : "s");
		goto failed;
	}
	if (Nline < 0 || Ncont < 0 || Nfixed < 0) {
		result = Fail(rh, RH_E_DATA, routineName,
					  "Atomic model %s in file %s: the numbers of lines, continua and fixed transitions "
					  "must not be negative (read %d, %d, %d)",
					  pa->ID, atom_file, Nline, Ncont, Nfixed);
		goto failed;
	}

	pa->E     = (double *) mallocOrAbort(Nlevel * sizeof(double));
	pa->g     = (double *) mallocOrAbort(Nlevel * sizeof(double));
	pa->stage = (int *) mallocOrAbort(Nlevel * sizeof(int));
	pa->label = (char **) callocOrAbort(Nlevel > 0 ? Nlevel : 1, sizeof(char *));

	/* --- Read in the level energies, statistical weights, labels,
		   and ionization stage --                       -------------- */

	for (i = 0; i < Nlevel; i++) {
		pa->label[i] = (char *) callocOrAbort((ATOM_LABEL_WIDTH + 1), sizeof(char));
		RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine, "%lf %lf '%20c' %d",
					   &pa->E[i], &pa->g[i], pa->label[i], &pa->stage[i]);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 4, routineName, checkPoint = 3));
	}
	if (pa->stage[Nlevel - 1] != (pa->stage[Nlevel - 2] + 1)) {
		result = Fail(rh, RH_E_DATA, routineName, "Atomic model %s in file %s does not have overlying continuum",
					  pa->ID, atom_file);
		goto failed;
	}

	/* --- Go through the bound-bound transitions --     -------------- */

	pa->line = (ParsedLine *) callocOrAbort(Nline > 0 ? Nline : 1, sizeof(ParsedLine));

	for (kr = 0; kr < Nline; kr++) {
		line = pa->line + kr;

		RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine,
					   "%d %d %lf " SCAN_FIELD " %d " SCAN_FIELD " %lf %lf " SCAN_FIELD " %lf %lf %lf %lf %lf %lf %lf",
					   &line->j, &line->i, &line->f, shapeTok, &line->Nlambda, symmTok,
					   &line->qcore, &line->qwing, vdWTok,
					   &line->cvdWaals[0], &line->cvdWaals[1],
					   &line->cvdWaals[2], &line->cvdWaals[3],
					   &line->Grad, &line->cStark, &line->g_Lande_eff);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 15, routineName, checkPoint = 4));
		RH_TRY_GOTO(result, failed, copyToken(rh, routineName, atom_file, "line-shape string", line->shape, sizeof(line->shape), shapeTok));
		RH_TRY_GOTO(result, failed, copyToken(rh, routineName, atom_file, "line-symmetry string", line->symm, sizeof(line->symm), symmTok));
		RH_TRY_GOTO(result, failed, copyToken(rh, routineName, atom_file, "van der Waals string", line->vdW, sizeof(line->vdW), vdWTok));
		if (Nread == 15) line->g_Lande_eff = 0.0;
		if (line->Nlambda < 1) {
			result = Fail(rh, RH_E_DATA, routineName,
						  "Line %d of file %s: the number of wavelengths must be positive, read %d",
						  kr, atom_file, line->Nlambda);
			goto failed;
		}

		/* --- Parse the shape string --                   -------------- */

		if (!strstr(line->shape, "PRD") &&
			!strstr(line->shape, "VOIGT") &&
			!strstr(line->shape, "GAUSS") &&
			!strstr(line->shape, "COMPOSIT")) {
			result = Fail(rh, RH_E_DATA, routineName, "Invalid value for line-shape string: %s",
						  line->shape);
			goto failed;
		}

		if (strstr(line->shape, "COMPOSIT")) {
			line->composite = TRUE;
			RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
			line->Ncomponent = 0;
			Nread            = sscanf(inputLine, "%d", &line->Ncomponent);
			if (Nread != 1 || line->Ncomponent < 1) {
				result = Fail(rh, RH_E_DATA, routineName,
							  "Line %d -> %d (record %d) of file %s: the COMPOSIT block must start with "
							  "the number of components (at least 1), read \"%.*s\"",
							  line->j, line->i, kr, atom_file, trimmedLength(inputLine), inputLine);
				goto failed;
			}
			line->c_shift = (double *) mallocOrAbort(line->Ncomponent * sizeof(double));
			line->c_fraction =
				(double *) mallocOrAbort(line->Ncomponent * sizeof(double));

			for (n = 0; n < line->Ncomponent; n++) {
				RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
				line->c_shift[n] = line->c_fraction[n] = 0.0;
				Nread                                  = sscanf(inputLine, "%lf %lf",
																&line->c_shift[n], &line->c_fraction[n]);
				if (Nread != 2) {
					result = Fail(rh, RH_E_DATA, routineName,
								  "Line %d -> %d (record %d) of file %s: component %d of %d of the COMPOSIT "
								  "block needs a shift and a fraction, read \"%.*s\"",
								  line->j, line->i, kr, atom_file, n, line->Ncomponent, trimmedLength(inputLine), inputLine);
					goto failed;
				}
			}
		}

		if (!strstr(line->vdW, "PARAMTR") && !strstr(line->vdW, "UNSOLD") &&
			!strstr(line->vdW, "BARKLEM") && !strstr(line->vdW, "ABO_EXPL")) {
			result = Fail(rh, RH_E_DATA, routineName, "Invalid value for vd Waals string: %s", line->vdW);
			goto failed;
		}

		/* --- The levels of the line must exist (the stages and
			   energies are read at these indices) -- ------------------ */

		if (line->i < 0 || line->i >= Nlevel || line->j < 0 || line->j >= Nlevel) {
			result = Fail(rh, RH_E_DATA, routineName,
						  "Line %d of file %s: level %d or %d is not one of the %d levels of the atom (0 to %d)",
						  kr, atom_file, line->j, line->i, Nlevel, Nlevel - 1);
			goto failed;
		}
	}
	/* --- Go through the bound-free transitions --      -------------- */

	pa->cont = (ParsedContinuum *) callocOrAbort(Ncont > 0 ? Ncont : 1, sizeof(ParsedContinuum));
	for (kr = 0; kr < Ncont; kr++) {
		continuum = pa->cont + kr;

		RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine, "%d %d %lf %d " SCAN_FIELD " %lf",
					   &j, &i, &continuum->alpha0, &continuum->Nlambda,
					   nuDepTok, &continuum->lambdamin);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 6, routineName, checkPoint = 5));
		RH_TRY_GOTO(result, failed, copyToken(rh, routineName, atom_file, "wavelength dependence string", continuum->nuDep, sizeof(continuum->nuDep), nuDepTok));

		if (continuum->Nlambda < 1) {
			result = Fail(rh, RH_E_DATA, routineName,
						  "Continuum %d of file %s: the number of wavelengths must be positive, read %d",
						  kr, atom_file, continuum->Nlambda);
			goto failed;
		}

		if (i < 0 || i >= Nlevel || j < 0 || j >= Nlevel) {
			result = Fail(rh, RH_E_DATA, routineName,
						  "Continuum %d of file %s: level %d or %d is not one of the %d levels of the atom (0 to %d)",
						  kr, atom_file, j, i, Nlevel, Nlevel - 1);
			goto failed;
		}

		continuum->j = MAX(i, j);
		continuum->i = MIN(i, j);
		j            = continuum->j;
		i            = continuum->i;

		continuum->lambda =
			(double *) mallocOrAbort(continuum->Nlambda * sizeof(double));
		continuum->alpha =
			(double *) mallocOrAbort(continuum->Nlambda * sizeof(double));

		if (strstr(continuum->nuDep, "EXPLICIT")) {
			continuum->hydrogenic = FALSE;
			for (la = continuum->Nlambda - 1; la >= 0; la--) {
				RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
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
				continuum->Ndup = Ndup;
			}
		} else if (strstr(continuum->nuDep, "HYDROGENIC")) {
			continuum->hydrogenic = TRUE;
		} else {
			result = Fail(rh, RH_E_DATA, routineName, "Invalid value for wavelength dependence string: %s",
						  continuum->nuDep);
			goto failed;
		}
	}

	/* --- Go through fixed transitions --               -------------- */

	if (Nfixed > 0) {
		pa->fixed = (ParsedFixed *) mallocOrAbort(Nfixed * sizeof(ParsedFixed));

		for (kf = 0; kf < Nfixed; kf++) {
			fixed = pa->fixed + kf;

			RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_atom, atom_file, COMMENT_CHAR, inputLine));
			Nread = sscanf(inputLine, "%d %d %lf %lf " SCAN_FIELD,
						   &j, &i, &fixed->strength,
						   &fixed->Trad, optionTok);
			RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 5, routineName, checkPoint = 6));
			RH_TRY_GOTO(result, failed, copyToken(rh, routineName, atom_file, "option string of a fixed transition", fixed->option, sizeof(fixed->option), optionTok));

			if (i < 0 || i >= Nlevel || j < 0 || j >= Nlevel) {
				result = Fail(rh, RH_E_DATA, routineName,
							  "Fixed transition %d of file %s: level %d or %d is not one of the %d levels of the atom (0 to %d)",
							  kf, atom_file, j, i, Nlevel, Nlevel - 1);
				goto failed;
			}

			fixed->j = MAX(i, j);
			fixed->i = MIN(i, j);
			j        = fixed->j;
			i        = fixed->i;

			for (kr = 0; kr < Nline; kr++) {
				line = pa->line + kr;
				if (MIN(line->i, line->j) == i && MAX(line->i, line->j) == j) {
					result = Fail(rh, RH_E_DATA, routineName, "Fixed transition j = %d, i = %d duplicates active line",
								  j, i);
					goto failed;
				}
			}
			for (kr = 0; kr < Ncont; kr++) {
				continuum = pa->cont + kr;
				if (continuum->i == i && continuum->j == j) {
					result = Fail(rh, RH_E_DATA, routineName, "Fixed transition j = %d,  i = %d"
															  " duplicates active continuum",
								  j, i);
					goto failed;
				}
			}
			if (!strstr(fixed->option, "TRAD_ATMOSPHERIC") &&
				!strstr(fixed->option, "TRAD_PHOTOSPHERIC") &&
				!strstr(fixed->option, "TRAD_CHROMOSPHERIC")) {
				result = Fail(rh, RH_E_DATA, routineName, "Invalid value for radiation temperature"
														  " option string: %s",
							  fixed->option);
				goto failed;
			}
		}
	}

	/* --- The collisional data (MULTI's GENCOL format) of an active
		   atom follow in the same file -- ------------------------- */

	if (active) RH_TRY_GOTO(result, failed, parseCollisionData(rh, pa->ID, atom_file, &fp_atom, &pa->coll));

	bufClose(&fp_atom);
	pa->file.present = TRUE;
	return RH_OK;

failed:
	bufClose(&fp_atom);
	freeParsedAtom(rh, pa); /* what was parsed; the record is empty */
	return result;
}
/* ------- end ---------------------------- parseAtomFile.c --------- */

/* ------- begin -------------------------- parseMolecularLines.c --- */

/* --- Molecular line data from Bob Kurucz's CO XX transitions

		  203.6264 -7.917  2.5    83.924  2.5 -49177.701 108X00     A07     16
	|    |    |    |    |    |    |    |    |    |    |    |    |    |    |
	0    5   10        20        30        40        50        60        70

	  NOTE: the trailing 200 in the file coxx.asc neeeds to be removed, as
			it confuses the Zeeman determination.

	   The records are parsed into MolecularLine, in the units of the
	   model; the molecule they belong to and whether they are
	   polarizable (the atmosphere has magnetic fields) are the
	   builder's -- ------------------------------------------------- */

/* --- Special case: C^13 fraction for CO --           -------------- */

#define C_13 0.011

/* --- Special case: TI fractions for TiO --           -------------- */

#define BRANCH_SIZE 2 /* the branch of a GOORVITCH94 line: P, Q or R, NUL included */

#define TI_46 0.08
#define TI_47 0.0743
#define TI_48 0.738
#define TI_49 0.055
#define TI_50 0.054

rh_status parseMolecularLines(RHState *rh, const char *line_data, ParsedMolLines *list)
{
	const char   routineName[] = "readMolecularLines";
	register int kr;

	/* --- The tokens of the first line and the branch go to scratch
		   buffers of a line's size (SCAN_FIELD, B-95): the branch is
		   one letter (the CO data fill its two bytes) -- ----------- */

	char inputLine[MAX_LINE_SIZE], branchStr[BRANCH_SIZE], type_string[PARSED_TYPE_SIZE],
		format_string[PARSED_FORMAT_SIZE], branchTok[FIELD_SCRATCH_SIZE], typeTok[FIELD_SCRATCH_SIZE],
		formatTok[FIELD_SCRATCH_SIZE], Lambdai[2], Lambdaj[2], Hundi[2], Hundj[2];
	enum type      line_type;
	int            Nrt, Nread, Nrequired, checkPoint, isotope, Nlambda, Ji, Jj;
	double         dipole, C, strength, gf, qwing, lambda_air, log_gf, lambda0;
	RHBuf          fp_lines;
	int            openErr;
	MolecularLine *mrt, *lines = NULL;
	SHA256_CTX     hash;
	rh_status      result = RH_OK;

	memset(list, 0, sizeof(*list));
	setFile(&list->file, line_data);

	C = 2.0 * PI * (Q_ELECTRON / EPSILON_0) * (Q_ELECTRON / M_ELECTRON) / CLIGHT;

	/* --- Open the data file: one that cannot be opened is absent -- - */

	if ((openErr = bufOpen(&rh->loader, line_data, &fp_lines)) != 0) {
		list->file.err = openErr;
		return RH_OK;
	}
	sha256_init(&hash); /* the key of a scratch file: the bytes of the list (rhReadSpecies) */
	sha256_update(&hash, (const BYTE *) fp_lines.data, fp_lines.size);
	sha256_final(&hash, list->sha256);
	/* --- Get count, type, and format of the lines in this file -- -- */

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_lines, line_data, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d " SCAN_FIELD " " SCAN_FIELD, &Nrt,
				   typeTok, formatTok);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 3, routineName, checkPoint = 1));
	RH_TRY_GOTO(result, failed, copyToken(rh, routineName, line_data, "line list type", type_string, sizeof(type_string), typeTok));
	RH_TRY_GOTO(result, failed, copyToken(rh, routineName, line_data, "line list format", format_string, sizeof(format_string), formatTok));

	if (strstr(type_string, "VIBRATION_ROTATION"))
		line_type = VIBRATION_ROTATION;
	else if (strstr(type_string, "MOLECULAR_ELECTRONIC"))
		line_type = MOLECULAR_ELECTRONIC;
	else {
		result = Fail(rh, RH_E_DATA, routineName, "Unknown molecular line type: %s", type_string);
		goto failed;
	}
	snprintf(list->type, sizeof(list->type), "%s", type_string);
	RH_TRY_GOTO(result, failed, RH_CALLOC(rh, lines, Nrt > 0 ? Nrt : 1));

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_lines, line_data, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d %lf", &Nlambda, &qwing);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 2, routineName, checkPoint = 2));

	/* --- Read line data line by line --                -------------- */

	if (strstr(format_string, "GOORVITCH94")) {
		for (kr = 0; kr < Nrt; kr++) {
			mrt = lines + kr;
			initMolLine(mrt, VIBRATION_ROTATION);

			strcpy(mrt->configi, "X");
			strcpy(mrt->configj, "X");

			mrt->Nlambda = Nlambda;
			mrt->qwing   = qwing;

			RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_lines, line_data, COMMENT_CHAR, inputLine));
			Nread = sscanf(inputLine, "%lf %lf %lf %lf %lf %lf %d %d " SCAN_FIELD " %d %d",
						   &mrt->lambda0, &dipole, &mrt->Aji, &mrt->Ei, &gf,
						   &strength, &mrt->vj, &mrt->vi, branchTok, &Ji,
						   &isotope);
			RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 11, routineName, checkPoint = 3));
			RH_TRY_GOTO(result, failed, copyToken(rh, routineName, line_data, "branch", branchStr, sizeof(branchStr), branchTok));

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

		for (kr = 0; kr < Nrt; kr++) {
			mrt = lines + kr;
			initMolLine(mrt, line_type);

			mrt->Nlambda      = Nlambda;
			mrt->qwing        = qwing;
			mrt->isotope_frac = 1.0;

			RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_lines, line_data, COMMENT_CHAR, inputLine));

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
				/* --- The record has Zeeman data: it is polarizable if the
						   atmosphere has magnetic fields, which the
						   builder decides --                      -------------- */

				mrt->polarizable = TRUE;
			} else
				mrt->polarizable = FALSE;
		}
	} else {
		result = Fail(rh, RH_E_DATA, routineName, "Unknown molecular line format: %s", format_string);
		goto failed;
	}
	bufClose(&fp_lines);
	list->N            = Nrt;
	list->mrt          = lines;
	list->file.present = TRUE;
	return RH_OK;

failed:
	bufClose(&fp_lines);
	free(lines);
	free(list->file.path);
	memset(list, 0, sizeof(*list));
	return result;
}
/* ------- end ---------------------------- parseMolecularLines.c --- */

/* ------- begin -------------------------- parseMoleculeFile.c ----- */

#define FIT_SIZE 20 /* the type of the temperature fit (SAUVAL_TATUM_84), NUL included */

rh_status parseMoleculeFile(RHState *rh, const char *fileName, ParsedMolecule *pm)
{
	const char   routineName[] = "readMolecule";
	register int n;

	char inputLine[MAX_LINE_SIZE], fitStr[FIT_SIZE], fitTok[FIELD_SCRATCH_SIZE], IDTok[FIELD_SCRATCH_SIZE],
		line_data[MAX_LINE_SIZE + 1], elementID[PARSED_ELEMENT_ID], elementTok[FIELD_SCRATCH_SIZE], *token, *saveptr;
	int       Nread, Nrequired, checkPoint, Nalloc = 0;
	RHBuf     fp_molecule;
	int       openErr;
	Molecule *molecule = &pm->mol;
	rh_status result   = RH_OK;

	memset(pm, 0, sizeof(*pm));
	setFile(&pm->file, fileName);
	initMolecule(molecule);

	/* --- Open the data file for current molecule: one that cannot be
		   opened is recorded as absent --               -------------- */

	if ((openErr = bufOpen(&rh->loader, fileName, &fp_molecule)) != 0) {
		pm->file.err = openErr;
		return RH_OK;
	}
	/* --- Read molecule ID --                           -------------- */

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, SCAN_FIELD, IDTok);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 1));
	RH_TRY_GOTO(result, failed, copyToken(rh, routineName, fileName, "molecule ID", molecule->ID, sizeof(molecule->ID), IDTok));

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine));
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

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine));
	molecule->Nelement = countTokens(inputLine, " ,");
	if (molecule->Nelement == 0) {
		result = Fail(rh, RH_E_DATA, routineName, "Could not identify constituents for molecule %s\n",
					  molecule->ID);
		goto failed;
	}
	molecule->pt_count =
		(int *) mallocOrAbort(molecule->Nelement * sizeof(int));
	pm->element       = (char(*)[PARSED_ELEMENT_ID]) callocOrAbort(molecule->Nelement, PARSED_ELEMENT_ID);
	molecule->Nnuclei = 0;

	token = strtok_r(inputLine, " ,", &saveptr);
	for (n = 0; n < molecule->Nelement; n++) {
		if (token == NULL) {
			result = Fail(rh, RH_E_DATA, routineName, "%s: the constituents of molecule %s: %d expected, %d found",
						  fileName, molecule->ID, molecule->Nelement, n);
			goto failed;
		}
		elementTok[0] = '\0';
		Nread         = sscanf(token, "%d" SCAN_FIELD, molecule->pt_count + n, elementTok);
		if (Nread == 0) {
			molecule->pt_count[n] = 1;
			Nread                 = sscanf(token, SCAN_FIELD, elementTok);
		}
		RH_TRY_GOTO(result, failed, copyToken(rh, routineName, fileName, "element symbol", elementID, sizeof(elementID), elementTok));
		UpperCase(elementID);
		if (strlen(elementID) == 1) strcat(elementID, " ");
		snprintf(pm->element[n], PARSED_ELEMENT_ID, "%s", elementID);

		molecule->Nnuclei += molecule->pt_count[n];
		token = strtok_r(NULL, " ,", &saveptr);
	}

	/* --- Read dissociation energy in eV, convert to Joule -- ------- */

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%lf", &molecule->Ediss);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 3));
	molecule->Ediss *= EV;

	/* --- Read identification string for type of temperature fit for
		   partition function and molecular equilibrium constant -- -- */

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, SCAN_FIELD, fitTok);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 4));
	RH_TRY_GOTO(result, failed, copyToken(rh, routineName, fileName, "fit type", fitStr, sizeof(fitStr), fitTok));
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

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%lf %lf", &molecule->Tmin, &molecule->Tmax);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 2, routineName, checkPoint = 5));

	/* --- Get fit parameters for partition function --  -------------- */

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine));
	token = strtok_r(inputLine, " ", &saveptr);
	Nread = (token != NULL) ? sscanf(token, "%d", &molecule->Npf) : 0;
	if (molecule->Npf > 0) {
		molecule->pf_coef = (double *) mallocOrAbort(molecule->Npf * sizeof(double));
		for (n = molecule->Npf - 1; n >= 0; n--) {
			if ((token = strtok_r(NULL, " ", &saveptr)) == NULL) break; /* checkNread fails below */
			Nread += sscanf(token, "%lf", molecule->pf_coef + n);
		}
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, molecule->Npf + 1, routineName, checkPoint = 6));
	}

	/* --- Get fit parameters for equilibrium constant -- ------------- */

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine));
	token = strtok_r(inputLine, " ", &saveptr);
	Nread = (token != NULL) ? sscanf(token, "%d", &molecule->Neqc) : 0;
	if (molecule->Neqc > 0) {
		molecule->eqc_coef = (double *) mallocOrAbort(molecule->Neqc * sizeof(double));
		for (n = molecule->Neqc - 1; n >= 0; n--) {
			if ((token = strtok_r(NULL, " ", &saveptr)) == NULL) break; /* checkNread fails below */
			Nread += sscanf(token, "%lf", molecule->eqc_coef + n);
		}
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, molecule->Neqc + 1, routineName, checkPoint = 7));
	}

	/* --- Collect the line transitions from separate data files: each
		   line list is parsed in its turn, one that cannot be opened is
		   recorded as absent -- -------------------------------------- */

	for (;;) {
		int length;

		RH_TRY_GOTO(result, failed, bufGetLineOrEOF(rh, &fp_molecule, fileName, COMMENT_CHAR, inputLine, &length));
		if (length == EOF) break;
		Nread = sscanf(inputLine, SCAN_TOKEN(MAX_LINE_SIZE), line_data);
		if (pm->Nlist == Nalloc) {
			Nalloc   = (Nalloc == 0) ? 4 : 2 * Nalloc;
			pm->list = (ParsedMolLines *) reallocOrAbort(pm->list, Nalloc * sizeof(ParsedMolLines));
		}
		pm->Nlist++;
		RH_TRY_GOTO(result, failed, parseMolecularLines(rh, line_data, &pm->list[pm->Nlist - 1]));
	}
	bufClose(&fp_molecule);
	pm->file.present = TRUE;
	return RH_OK;

failed:
	bufClose(&fp_molecule);
	freeParsedMolecule(pm);
	return result;
}
/* ------- end ---------------------------- parseMoleculeFile.c ----- */

/* ------- begin -------------------------- parseNonIceBytes.c ------ */

/* --- The layout of molecules.out (xdr_molecules of writemolec_xdr.c):
	   Nmolecule, then per molecule its counted-string ID, Nv, NJ, Ediss,
	   Tmin, Tmax, n[Nspace] and, when Nv and NJ are positive, the energy
	   table E[Nv][NJ]; then nHmin[Nspace]. The ID and the energy table are
	   read and dropped, bytes after the last array are ignored; a
	   file that ends early is an error -- --------------------------- */

rh_status parseNonIceBytes(RHState *rh, const unsigned char *bytes, size_t size, const char *path,
						   int Nspace, NonIce *ni)
{
	const char routineName[] = "readMolecules";

	XDR             xdrs;
	bool_t          ok = TRUE;
	int             n, Nmolecule = 0;
	char           *molecID = NULL;
	double        **E;
	NonIceMolecule *mol;

	freeNonIce(ni);
	if (size == 0 || size > UINT_MAX)
		return Fail(rh, RH_E_DATA, routineName, "Unable to read from input file %s", path);
	xdrmem_create(&xdrs, (char *) bytes, (unsigned int) size, XDR_DECODE);

	ok = xdr_int(&xdrs, &Nmolecule);
	if (ok && (Nmolecule < 0 || (size_t) Nmolecule > size)) ok = FALSE; /* every molecule needs bytes */
	if (ok) {
		ni->Nmolecule = Nmolecule;
		ni->mol       = (NonIceMolecule *) callocOrAbort(Nmolecule > 0 ? Nmolecule : 1, sizeof(NonIceMolecule));
	}
	for (n = 0; ok && n < Nmolecule; n++) {
		mol = &ni->mol[n];

		molecID = NULL;
		ok      = xdr_counted_string(&xdrs, &molecID);
		free(molecID);
		ok = ok && xdr_int(&xdrs, &mol->Nv);
		ok = ok && xdr_int(&xdrs, &mol->NJ);
		ok = ok && xdr_double(&xdrs, &mol->Ediss);
		ok = ok && xdr_double(&xdrs, &mol->Tmin);
		ok = ok && xdr_double(&xdrs, &mol->Tmax);
		if (!ok) break;

		mol->n = (double *) mallocOrAbort((Nspace > 0 ? Nspace : 1) * sizeof(double));
		ok     = xdr_vector(&xdrs, (char *) mol->n, Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);

		if (ok && mol->Nv > 0 && mol->NJ > 0) {
			if ((double) mol->Nv * (double) mol->NJ * 8.0 > (double) size) {
				ok = FALSE; /* more than the file holds */
			} else {
				E  = matrix_double(rh, mol->Nv, mol->NJ);
				ok = xdr_vector(&xdrs, (char *) E[0], mol->Nv * mol->NJ, sizeof(double), (xdrproc_t) rh_xdr_double);
				freeMatrix(rh, (void **) E);
			}
		}
	}
	if (ok) {
		ni->nHmin = (double *) mallocOrAbort((Nspace > 0 ? Nspace : 1) * sizeof(double));
		ok        = xdr_vector(&xdrs, (char *) ni->nHmin, Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	xdr_destroy(&xdrs);
	if (!ok) {
		freeNonIce(ni);
		return Fail(rh, RH_E_DATA, routineName, "Unable to read from input file %s", path);
	}
	ni->parsed = TRUE;
	ni->Nspace = Nspace;
	return RH_OK;
}
/* ------- end ---------------------------- parseNonIceBytes.c ------ */

/* ------- begin -------------------------- parseNonIce.c ----------- */

rh_status parseNonIce(RHState *rh)
{
	/* --- The NON_ICE file, decoded for the atmosphere that was just
		   read (its size is not in the file); a later atmosphere is
		   decoded again from the same bytes. One that is absent is
		   the core's error, where the background needs it -- ------ */

	ParsedSpecies *ps = &rh->model->files.species;

	freeNonIce(&rh->solver->nonIce);
	if (!rh->options->input.NonICE || !ps->nonIceFile.file.present) return RH_OK;
	if (ps->nonIceFile.from_h5) {
		/* the file of a TOML run: the points and the atmosphere (Q-100) */
		if (rh->readHooks.checkNonIceState == NULL)
			return Fail(rh, RH_E_INPUT, "rhCheckNonIceState", "The state file of an earlier run is not read by this program");
		RH_TRY(rh->readHooks.checkNonIceState(rh, &ps->nonIceFile));
	}
	return parseNonIceBytes(rh, ps->nonIceFile.bytes, ps->nonIceFile.size, ps->nonIceFile.file.path,
							rh->atmos->Nspace, &rh->solver->nonIce);
}

/* --- The same as the hook of RHSetAtmosParams (user is not used) -- */

rh_status parseNonIceHook(RHState *rh, void *user)
{
	(void) user;
	return parseNonIce(rh);
}
/* ------- end ---------------------------- parseNonIce.c ----------- */

/* ------- begin -------------------------- rhReadSpecies.c --------- */

static rh_status readNonIceFile(RHState *rh, NonIceFile *nf)
{
	/* --- The bytes of the file; not named, or one that cannot be
		   loaded, is recorded as absent -- ------------------------- */

	const char *path = rh->options->input.nonIceFile;
	RHBuf       buf;
	int         openErr;

	setFile(&nf->file, path);
	if (path[0] == '\0') return RH_OK;
	if (rh->options->toml) {
		/* --- The state.h5 of an earlier run: its /molecules, made into the bytes of molecules.out (Q-100).
			   The hook opens the file itself (HDF5, not the loader: the program that reads a state file has
			   files) and records a file that is not there as absent, as the others -- ----------------- */

		if (rh->readHooks.readNonIceState == NULL)
			return Fail(rh, RH_E_INPUT, "rhReadNonIceState", "The state file of an earlier run is not read by this program");
		RH_TRY(rh->readHooks.readNonIceState(rh, nf));
		nf->file.present = (nf->file.err == 0);
		return RH_OK;
	}
	if ((openErr = bufOpen(&rh->loader, path, &buf)) != 0) {
		nf->file.err = openErr;
		return RH_OK;
	}
	nf->bytes = (unsigned char *) mallocOrAbort(buf.size > 0 ? buf.size : 1);
	if (buf.size > 0) memcpy(nf->bytes, buf.data, buf.size);
	nf->size = buf.size;
	bufClose(&buf);
	nf->file.present = TRUE;
	return RH_OK;
}

rh_status rhReadSpecies(RHState *rh)
{
	/* --- The atom and molecule files of the lists of the options and
		   the NON_ICE file, parsed before the model is built; what an
		   earlier call read is freed first. The collision sections of
		   the active atoms are parsed with them -- ----------------- */

	ParsedSpecies      *ps = &rh->model->files.species;
	const SpeciesEntry *entry;
	int                 n;

	if (rh->loader.load == NULL)
		return Fail(rh, RH_E_STATE, "rhReadSpecies", "no loader: the library opens no file, the client sets one (rh_env_set_loader)");
	freeParsedSpecies(rh);

	ps->Natom = rh->options->atoms.count;
	if (ps->Natom > 0) ps->atom = (ParsedAtom *) callocOrAbort(ps->Natom, sizeof(ParsedAtom));
	for (n = 0; n < ps->Natom; n++) {
		entry = &rh->options->atoms.entry[n];
		RH_TRY(parseAtomFile(rh, entry->file, entry->active, &ps->atom[n]));
	}

	ps->Nmolecule = rh->options->molecules.count;
	if (ps->Nmolecule > 0) ps->molecule = (ParsedMolecule *) callocOrAbort(ps->Nmolecule, sizeof(ParsedMolecule));
	for (n = 0; n < ps->Nmolecule; n++) {
		entry = &rh->options->molecules.entry[n];
		RH_TRY(parseMoleculeFile(rh, entry->file, &ps->molecule[n]));
	}

	/* --- The bytes of the molecule line lists, for the key of a scratch
		   file: what the molecules parsed is freed when they are built.
		   Each list was hashed as it was loaded (parseMolecularLines) -- */

	{
		SHA256_CTX c;
		int        m;

		sha256_init(&c);
		for (n = 0; n < ps->Nmolecule; n++)
			for (m = 0; m < ps->molecule[n].Nlist; m++) {
				const ParsedMolLines *list = &ps->molecule[n].list[m];
				char                  tag  = list->file.present ? 'f' : 'a';

				sha256_update(&c, (const BYTE *) &tag, 1);
				if (tag == 'f') sha256_update(&c, list->sha256, sizeof list->sha256);
			}
		sha256_final(&c, ps->lists_sha256);
	}

	if (rh->options->input.NonICE) RH_TRY(readNonIceFile(rh, &ps->nonIceFile));
	return RH_OK;
}
/* ------- end ---------------------------- rhReadSpecies.c --------- */

/* ------- end ---------------------------- readspecies.c ----------- */
