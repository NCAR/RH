/* ------- file: -------------------------- readmodelfiles.c --------

	   The model files of a run that are neither atoms, molecules nor
	   the atmosphere (Q-74 a, layer 2, library rh_io): the abundance
	   file, the wavelength table, the opacity fudge file and the
	   Kurucz line lists, parsed before the model is built into
	   rh->model->files (modelfiles.h). The formats and the parsing code
	   are those of the readers that were in the core (abundance.c,
	   sortlambda.c, background.c, kurucz.c); the core now does what it
	   did with the values.

	   A file that cannot be opened is recorded as absent (rule R of
	   Q-74): the core fails where it first needs it, with the message
	   it always gave. A file that opens and does not parse is an error
	   here, also when the run would not have used it (the fudge file
	   with OLD_BACKGROUND, the line lists in static ray mode).

	   --------------------------                      ----------RH-- */

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "modelfiles.h"
#include "options.h"
#include "xdrdecode.h"

#define COMMENT_CHAR "#"

#define KURUCZ_CODE_SIZE 7 /* the element code of a record ("26.00"), NUL included */

/* --- The file is not named when the path is empty, or the keyword
	   says "none" (the wavelength table, the fudge file) -- ------- */

static void setFile(TableFile *file, const char *path)
{
	snprintf(file->path, sizeof(file->path), "%s", path);
	file->present = FALSE;
	file->err     = 0;
	file->derived = FALSE;
}

/* ------- begin -------------------------- readAbundTable.c -------- */

rh_status readAbundTable(RHState *rh, const char *filename, AbundTable *table)
{
	/* --- Lines "ID value" (comment lines and empty lines skipped), kept
		   in file order with the symbol upper-cased and padded to two
		   characters. A line without the two items is an error -- --- */

	const char routineName[] = "readAbundTable";
	char       ID[ABUND_ID_LENGTH], IDTok[FIELD_SCRATCH_SIZE], line[MAX_LINE_SIZE];
	int        Nalloc = 0, length;
	double     abund;
	RHBuf      fp_abund;
	int        openErr;
	rh_status  status;

	setFile(&table->file, filename);
	table->N     = 0;
	table->entry = NULL;
	if (filename[0] == '\0') return RH_OK;
	if ((openErr = bufOpen(&rh->loader, filename, &fp_abund)) != 0) {
		table->file.err = openErr;
		return RH_OK;
	}
	for (;;) {
		status = bufGetLineOrEOF(rh, &fp_abund, filename, COMMENT_CHAR, line, &length);
		if (status == RH_OK && length == EOF) break;
		if (status != RH_OK) {
			bufClose(&fp_abund);
			free(table->entry);
			table->entry = NULL;
			table->N     = 0;
			return status;
		}
		if (sscanf(line, SCAN_FIELD " %lf", IDTok, &abund) != 2)
			status = Fail(rh, RH_E_DATA, routineName, "Unable to read input file %s", filename);
		else
			status = copyToken(rh, routineName, filename, "element symbol", ID, sizeof(ID), IDTok);
		if (status != RH_OK) {
			bufClose(&fp_abund);
			free(table->entry);
			table->entry = NULL;
			table->N     = 0;
			return status;
		}
		UpperCase(ID);
		if (strlen(ID) == 1) strcat(ID, " ");

		if (table->N == Nalloc) {
			Nalloc = (Nalloc == 0) ? 128 : 2 * Nalloc;
			if ((status = RH_REALLOC(rh, table->entry, Nalloc)) != RH_OK) {
				bufClose(&fp_abund);
				free(table->entry);
				table->entry = NULL;
				table->N     = 0;
				return status;
			}
		}
		strcpy(table->entry[table->N].ID, ID);
		table->entry[table->N].value = abund;
		table->N++;
	}
	bufClose(&fp_abund);
	table->file.present = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- readAbundTable.c -------- */

/* ------- begin -------------------------- readWaveTable.c --------- */

rh_status readWaveTable(RHState *rh, const char *filename, WaveTable *table)
{
	/* --- XDR: the number of wavelengths, then the wavelengths [nm].
		   The count is checked before it sizes the table -- -------- */

	const char routineName[] = "readWaveTable";
	bool_t     result;
	int        Nwave;
	double    *wavetable = NULL;
	RHBuf      fp_wavetable;
	int        openErr;
	RHXdr      xdrs;
	rh_status  status;

	setFile(&table->file, filename);
	table->N      = 0;
	table->lambda = NULL;
	if (filename[0] == '\0') return RH_OK;
	if ((openErr = bufOpen(&rh->loader, filename, &fp_wavetable)) != 0) {
		table->file.err = openErr;
		return RH_OK;
	}
	rhXdrInit(&xdrs, fp_wavetable.data, fp_wavetable.size);

	result = rhXdrInt(&xdrs, &Nwave);
	if (result && Nwave < 0) {
		bufClose(&fp_wavetable);
		return Fail(rh, RH_E_DATA, routineName, "Wavelength table %s: negative number of wavelengths (%d)",
					filename, Nwave);
	}
	if (result) {
		if ((status = RH_MALLOC(rh, wavetable, Nwave)) != RH_OK) {
			bufClose(&fp_wavetable);
			return status;
		}
		result = rhXdrDoubles(&xdrs, wavetable, (size_t) Nwave);
	}
	bufClose(&fp_wavetable);
	if (!result) {
		free(wavetable);
		return Fail(rh, RH_E_DATA, routineName, "Unable to read from input file %s", filename);
	}
	table->N            = Nwave;
	table->lambda       = wavetable;
	table->file.present = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- readWaveTable.c --------- */

/* ------- begin -------------------------- readFudgeTable.c -------- */

rh_status readFudgeTable(RHState *rh, const char *filename, FudgeTable *table)
{
	/* --- Wavelength-dependent fudge factors to compensate for missing
		   UV background line haze: the first line is the number N of
		   wavelengths, then N lines "lambda f1 f2 f3", each f the
		   factor minus 1 for the H-minus, scattering and metal
		   opacities. The table is interpolated with Linear (at least
		   two wavelengths, strictly monotonic), and each value must be
		   at least -1 (a factor >= 0). Anything else is an error
		   (B-65): one wavelength made Linear read past the table, a
		   repeated one divided by zero, a value below -1 gave a
		   negative opacity. The 1 is added here: the table holds the
		   factors -- ------------------------------------------------ */

	const char routineName[] = "readFudgeTable";
	char       inputLine[MAX_LINE_SIZE];
	int        n, Nfudge;
	double    *lambda_fudge = NULL, **fudge = NULL;
	RHBuf      fp_fudge;
	int        openErr;
	rh_status  result;

	setFile(&table->file, filename);
	table->N      = 0;
	table->lambda = NULL;
	table->fudge  = NULL;
	if (filename[0] == '\0') return RH_OK;
	if ((openErr = bufOpen(&rh->loader, filename, &fp_fudge)) != 0) {
		table->file.err = openErr;
		return RH_OK;
	}

	RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_fudge, filename, COMMENT_CHAR, inputLine));
	if (sscanf(inputLine, "%d", &Nfudge) != 1 || Nfudge < 2) {
		result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s: the first line must give the number"
												  " of wavelengths, at least 2 (read \"%.40s\")",
					  filename, inputLine);
		goto failed;
	}
	RH_TRY_GOTO(result, failed, RH_MALLOC(rh, lambda_fudge, Nfudge));
	RH_TRY_GOTO(result, failed, allocMatrixDouble(rh, 3, Nfudge, &fudge));
	for (n = 0; n < Nfudge; n++) {
		RH_TRY_GOTO(result, failed, bufGetLine(rh, &fp_fudge, filename, COMMENT_CHAR, inputLine));
		if (sscanf(inputLine, "%lf %lf %lf %lf", &lambda_fudge[n],
				   &fudge[0][n], &fudge[1][n], &fudge[2][n]) != 4 ||
			!isfinite(lambda_fudge[n]) || !isfinite(fudge[0][n]) ||
			!isfinite(fudge[1][n]) || !isfinite(fudge[2][n])) {
			result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s, wavelength %d of %d: need four"
													  " numbers, wavelength and three factors minus 1 (read \"%.60s\")",
						  filename, n + 1, Nfudge, inputLine);
			goto failed;
		}
		for (int i = 0; i < 3; i++) {
			if (fudge[i][n] < -1.0) {
				result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s, wavelength %g nm: value %g"
														  " below -1 (the file gives factor - 1, and the factor"
														  " multiplies an opacity: it must be >= 0)",
							  filename, lambda_fudge[n], fudge[i][n]);
				goto failed;
			}
		}
		if (n >= 2 && (lambda_fudge[n] - lambda_fudge[n - 1]) *
							  (lambda_fudge[1] - lambda_fudge[0]) <=
						  0.0) {
			result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s: wavelengths must be strictly"
													  " increasing or decreasing (%g nm after %g nm)",
						  filename, lambda_fudge[n], lambda_fudge[n - 1]);
			goto failed;
		}
	}
	if (lambda_fudge[1] == lambda_fudge[0]) {
		result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s: wavelengths must be strictly"
												  " increasing or decreasing (%g nm repeated)",
					  filename, lambda_fudge[0]);
		goto failed;
	}
	for (n = 0; n < 3 * Nfudge; n++) fudge[0][n] += 1.0;
	bufClose(&fp_fudge);

	table->N            = Nfudge;
	table->lambda       = lambda_fudge;
	table->fudge        = fudge;
	table->file.present = TRUE;
	return RH_OK;

failed:
	bufClose(&fp_fudge);
	free(lambda_fudge);
	if (fudge != NULL) freeMatrix(rh, (void **) fudge);
	return result;
}
/* ------- end ---------------------------- readFudgeTable.c -------- */

/* ------- begin -------------------------- readKuruczFile.c -------- */

rh_status readKuruczFile(RHState *rh, const char *filename, char *inputLine, KuruczFile *file)
{
	/* --- The fixed-column records of one Kurucz line list (160
		   characters, comment lines and empty lines skipped), as they
		   stand: the sscanf calls at the offsets are those of the
		   reader that was in the core, and the one buffer of the
		   caller (KURUCZ_RECORD_LENGTH + 1 characters) is used for
		   all records of all files, as it was. A record that does not
		   give 17 items is an error -- ------------------------------ */

	const char    routineName[] = "readKuruczFile";
	const char   *commentChar   = COMMENT_CHAR;
	char          Gvalues[20 + 1], elem_code[KURUCZ_CODE_SIZE], codeTok[FIELD_SCRATCH_SIZE];
	int           Nline, Nread, Nrequired, checkPoint;
	KuruczRecord *rec;
	RHBuf         fp_linelist;
	int           openErr;
	rh_status     status;

	RH_TRY(RH_MALLOC(rh, file->path, strlen(filename) + 1));
	strcpy(file->path, filename);
	file->present = FALSE;
	file->err     = 0;
	file->N       = 0;
	file->record  = NULL;
	if ((openErr = bufOpen(&rh->loader, filename, &fp_linelist)) != 0) {
		file->err = openErr;
		return RH_OK;
	}
	/* --- Count the number of lines in this file --       -------------- */

	Nline = 0;
	while (bufGets(inputLine, KURUCZ_RECORD_LENGTH + 1, &fp_linelist) != NULL)
		if (*inputLine != *commentChar && *inputLine != '\n') Nline++;
	bufRewind(&fp_linelist);

	file->record = NULL;
	if ((status = RH_MALLOC(rh, file->record, Nline > 0 ? Nline : 1)) != RH_OK) {
		bufClose(&fp_linelist);
		return status;
	}

	rec = file->record;
	while (bufGets(inputLine, KURUCZ_RECORD_LENGTH + 1, &fp_linelist) != NULL) {
		if (*inputLine != *commentChar && *inputLine != '\n') {
			memset(rec, 0, sizeof(*rec));

			codeTok[0] = '\0';
			Nread      = sscanf(inputLine, "%lf %lf " SCAN_FIELD " %lf", &rec->lambda_air,
								&rec->gf, codeTok, &rec->Ei);
			if ((status = copyToken(rh, routineName, filename, "element code", elem_code, sizeof(elem_code),
									codeTok)) != RH_OK) {
				bufClose(&fp_linelist);
				free(file->record);
				file->record = NULL;
				return status;
			}

			/* --- Ionization stage and periodic table index -- --------- */

			sscanf(elem_code, "%d.%d", &rec->pt_index, &rec->stage);

			Nread += sscanf(inputLine + 53, "%lf", &rec->Ej);
			rec->Ei = fabs(rec->Ei);
			rec->Ej = fabs(rec->Ej);

			snprintf(rec->labeli, KURUCZ_RECORD_LABEL + 1, "%.*s", KURUCZ_RECORD_LABEL, inputLine + 41);
			snprintf(rec->labelj, KURUCZ_RECORD_LABEL + 1, "%.*s", KURUCZ_RECORD_LABEL, inputLine + 69);

			Nread += sscanf(inputLine + 35, "%lf", &rec->Ji);
			Nread += sscanf(inputLine + 63, "%lf", &rec->Jj);

			/* --- Line broadening, JdlCR: read 3 more characters from
				   the vdW label --                          -------------- */

			strncpy(Gvalues, inputLine + 79, 20);
			Gvalues[20] = '\0';
			Nread += sscanf(Gvalues, "%lf %lf %lf", &rec->Grad, &rec->GStark, &rec->GvdWaals);

			/* --- Isotope and hyperfine fractions and splittings -- ---- */

			Nread += sscanf(inputLine + 106, "%d", &rec->isotope);
			Nread += sscanf(inputLine + 108, "%lf", &rec->isotope_frac);
			Nread += sscanf(inputLine + 117, "%lf", &rec->hyperfine_frac);
			Nread += sscanf(inputLine + 123, "%5d%5d", &rec->hfs_i, &rec->hfs_j);

			/* --- Effective Lande factors --              -------------- */

			Nread += sscanf(inputLine + 143, "%5d%5d", &rec->gL_i, &rec->gL_j);

			if ((status = checkNread(rh, Nread, Nrequired = 17, routineName,
									 checkPoint = 1)) != RH_OK) {
				bufClose(&fp_linelist);
				free(file->record);
				file->record = NULL;
				return status;
			}
			rec++;
		}
	}
	bufClose(&fp_linelist);
	file->N       = Nline;
	file->present = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- readKuruczFile.c -------- */

/* ------- begin -------------------------- rhReadModelFiles.c ------ */

static const char *named(const char *value)
{
	return (strcmp(value, "none") == 0) ? "" : value;
}

rh_status rhReadModelFiles(RHState *rh)
{
	/* --- The abundance file, the wavelength table, the opacity fudge
		   file and the Kurucz line lists the options name; a read of
		   an earlier call is freed first. The line lists are read in
		   the order of the list file -- ----------------------------- */

	const InputData *in = &rh->options->input;
	ModelFiles      *f  = &rh->model->files;
	char             inputLine[KURUCZ_RECORD_LENGTH + 1];
	int              n;

	if (rh->loader.load == NULL)
		return Fail(rh, RH_E_STATE, "rhReadModelFiles", "no loader: the library opens no file, the client sets one (rh_env_set_loader)");
	freeModelFiles(rh);

	RH_TRY(readAbundTable(rh, in->abund_input, &f->abund));
	RH_TRY(readWaveTable(rh, named(in->wavetable_input), &f->wave));
	RH_TRY(readFudgeTable(rh, named(in->fudgeData), &f->fudge));

	if (rh->options->kurucz.named && rh->options->kurucz.count > 0) {
		memset(inputLine, 0, sizeof(inputLine));
		RH_TRY(RH_CALLOC(rh, f->kurucz.file, rh->options->kurucz.count));
		for (n = 0; n < rh->options->kurucz.count; n++) {
			f->kurucz.Nfile = n + 1; /* what freeModelFiles frees after a failure */
			RH_TRY(readKuruczFile(rh, rh->options->kurucz.file[n], inputLine, &f->kurucz.file[n]));
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhReadModelFiles.c ------ */

/* ------- end ---------------------------- readmodelfiles.c -------- */
