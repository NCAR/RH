/* ------- file: -------------------------- readtables.c ------------

	   The physics tables of a run (Q-74 a, library rh_io): the
	   parsers of the Barklem tables, the H-minus bound-free table, the
	   free-free Gaunt factors and the Kurucz partition functions, and
	   rhReadData, which reads every table the configuration names
	   before the model is built and fills rh->tables (tables.h) for
	   the core, which opens none of these files any more.

	   A table that cannot be opened is recorded as absent (path and
	   errno) and is not an error here: the core fails where it first
	   needs the table, with the message the reader gave before (rule R
	   of Q-74, as a run that never needed the table keeps working). A
	   table that opens and does not parse is an error here. The
	   formats and the parsing code are those of the readers that were
	   in the core (barklem.c, hydrogen.c, abundance.c): the numbers are
	   the same doubles.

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
#include "tables.h"
#include "modelfiles.h"
#include "xdrdecode.h"
#include "atomweights.h"

/* ------- begin -------------------------- readBarklemTable.c ------ */

rh_status readBarklemTable(RHState *rh, enum Barklemtype type, const char *filename, BarklemTable *table)
{
	/* --- One of the three tables of Anstee & O'Mara, Barklem &
		   O'Mara, and Barklem, O'Mara & Ross: 3 header lines, the
		   cross sections, 2 header lines, the alpha values; the grids
		   of the effective principal quantum numbers follow from the
		   sizes. A file that cannot be opened leaves the table absent
		   (no error) -- ------------------------------------------ */

	register int n, i, j;
	const char   routineName[] = "readBarklemTable";

	char           inputLine[MAX_LINE_SIZE], *charptr;
	int            nread;
	double         neff1_0 = 0.0, neff2_0 = 0.0;
	RHBuf          fp_Barklem;
	int            openErr;
	rh_status      result;
	Barklemstruct *bs = &table->bs;

	snprintf(table->file.path, sizeof(table->file.path), "%s", filename);
	table->file.present = FALSE;
	table->file.err     = 0;
	if (filename[0] == '\0') return RH_OK;

	switch (type) {
	case SP:
		bs->N1 = BARKLEM_SP_NS;
		bs->N2 = BARKLEM_SP_NP;

		neff1_0 = BARKLEM_SP_NEFF1;
		neff2_0 = BARKLEM_SP_NEFF2;
		break;

	case PD:
		bs->N1 = BARKLEM_PD_NP;
		bs->N2 = BARKLEM_PD_ND;

		neff1_0 = BARKLEM_PD_NEFF1;
		neff2_0 = BARKLEM_PD_NEFF2;
		break;

	case DF:
		bs->N1 = BARKLEM_DF_ND;
		bs->N2 = BARKLEM_DF_NF;

		neff1_0 = BARKLEM_DF_NEFF1;
		neff2_0 = BARKLEM_DF_NEFF2;
		break;
	}

	bs->neff1 = bs->neff2 = NULL;
	bs->cross = bs->alpha = NULL;
	if ((openErr = bufOpen(&rh->loader, filename, &fp_Barklem)) != 0) {
		table->file.err = openErr;
		bs->N1 = bs->N2 = 0;
		return RH_OK;
	}

	bs->neff1 = (double *) mallocOrAbort(bs->N1 * sizeof(double));
	for (n = 0; n < bs->N1; n++)
		bs->neff1[n] = neff1_0 + n * BARKLEM_DELTA_NEFF;

	bs->neff2 = (double *) mallocOrAbort(bs->N2 * sizeof(double));
	for (n = 0; n < bs->N2; n++)
		bs->neff2[n] = neff2_0 + n * BARKLEM_DELTA_NEFF;

	RH_TRY_GOTO(result, failed, allocMatrixDouble(rh, bs->N1, bs->N2, &bs->cross));
	RH_TRY_GOTO(result, failed, allocMatrixDouble(rh, bs->N1, bs->N2, &bs->alpha));

	for (n = 0; n < 3; n++) {
		charptr = bufGets(inputLine, MAX_LINE_SIZE, &fp_Barklem);
		if (charptr == NULL) {
			result = Fail(rh, RH_E_DATA, routineName, "Unable to read header of Barklem table %s",
						  filename);
			goto failed;
		}
	}

	for (i = 0; i < bs->N1; i++)
		for (j = 0; j < bs->N2; j++) {
			nread = bufScanDouble(&fp_Barklem, &bs->cross[i][j]);
			if (nread != 1) {
				result = Fail(rh, RH_E_DATA, routineName,
							  "Unable to read cross[%d][%d] from Barklem table %s", i, j, filename);
				goto failed;
			}
		}
	for (n = 0; n < 2; n++) {
		charptr = bufGets(inputLine, MAX_LINE_SIZE, &fp_Barklem);
		if (charptr == NULL) {
			result = Fail(rh, RH_E_DATA, routineName, "Unable to read header of Barklem table %s",
						  filename);
			goto failed;
		}
	}

	for (i = 0; i < bs->N1; i++)
		for (j = 0; j < bs->N2; j++) {
			nread = bufScanDouble(&fp_Barklem, &bs->alpha[i][j]);
			if (nread != 1) {
				result = Fail(rh, RH_E_DATA, routineName,
							  "Unable to read alpha[%d][%d] from Barklem table %s", i, j, filename);
				goto failed;
			}
		}

	bufClose(&fp_Barklem);
	table->file.present = TRUE;
	return RH_OK;

	/* --- After a failure: the file closed, the arrays freed -- ----- */

failed:
	bufClose(&fp_Barklem);
	free(bs->neff1);
	free(bs->neff2);
	freeMatrixClear(rh, (void ***) &bs->cross); /* NULL after a failed allocation (Q-153) */
	freeMatrixClear(rh, (void ***) &bs->alpha);
	bs->neff1 = bs->neff2 = NULL;
	bs->N1 = bs->N2 = 0;
	return result;
}
/* ------- end ---------------------------- readBarklemTable.c------- */

/* ------- begin -------------------------- readPartitionTable.c ---- */

rh_status readPartitionTable(RHState *rh, const char *filename, PartitionTable *table)
{
	/* --- The Kurucz partition functions, XDR: Npf, Tpf[Npf], then for
		   each element of the periodic table (atomweights.h) pti, the
		   number of stages, pf[Nstage][Npf] and ionpot[Nstage] [cm^-1],
		   as the file has them. A file that cannot be opened leaves the
		   table absent. Every XDR result is checked, and the sizes
		   before they size an array -- ------------------------------ */

	const char routineName[] = "readPartitionTable";
	const int  Nelem         = sizeof(atomweight) / sizeof(struct AtomWeight);
	int        n, pti;
	bool_t     result = TRUE;
	rh_status  status = RH_OK;
	long       size;
	char       why[MAX_MESSAGE_LENGTH];
	RHBuf      fp_pf;
	int        openErr;
	RHXdr      xdrs;

	snprintf(table->file.path, sizeof(table->file.path), "%s", filename);
	table->file.present = FALSE;
	table->file.err     = 0;
	if (filename[0] == '\0') return RH_OK;
	if ((openErr = bufOpen(&rh->loader, filename, &fp_pf)) != 0) {
		table->file.err = openErr;
		return RH_OK;
	}
	rhXdrInit(&xdrs, fp_pf.data, fp_pf.size);

	/* --- The counts size the arrays before the data are read, so a
		   count that needs more bytes than the file has is a truncated or
		   corrupt file: refused before anything is allocated (B-81). The
		   size of the file bounds them -- ----------------------------- */

	size   = (long) fp_pf.size;
	why[0] = '\0';

	table->Nelem  = Nelem;
	table->Npf    = 0;
	table->Tpf    = NULL;
	table->Nstage = (int *) callocOrAbort(Nelem, sizeof(int));
	table->pf     = (double ***) callocOrAbort(Nelem, sizeof(double **));
	table->ionpot = (double **) callocOrAbort(Nelem, sizeof(double *));

	result &= rhXdrInt(&xdrs, &table->Npf);
	if (!result) {
		snprintf(why, sizeof(why), "the file ends before the number of temperatures");
		goto bad;
	}
	if (table->Npf < 2 || (long long) table->Npf * (long long) sizeof(double) > (long long) size) {
		snprintf(why, sizeof(why), "the number of temperatures, %d, is below 2 or needs more than the %ld bytes of the file",
				 table->Npf, size);
		table->Npf = 0;
		goto bad;
	}
	RH_TRY_GOTO(status, release, RH_MALLOC(rh, table->Tpf, table->Npf));
	result &= rhXdrDoubles(&xdrs, table->Tpf, table->Npf);
	if (!result) {
		snprintf(why, sizeof(why), "the file ends within the %d temperatures", table->Npf);
		goto bad;
	}

	for (n = 0; n < Nelem; n++) {
		result &= rhXdrInt(&xdrs, &pti);
		result &= rhXdrInt(&xdrs, &table->Nstage[n]);
		if (!result) {
			snprintf(why, sizeof(why), "the file ends before the table of element %d of %d", n + 1, Nelem);
			goto bad;
		}
		if (table->Nstage[n] < 1 ||
			(long long) table->Nstage[n] * ((long long) table->Npf + 1) * (long long) sizeof(double) >
				(long long) size - (long long) rhXdrPos(&xdrs)) {
			snprintf(why, sizeof(why),
					 "element %d of %d has %d stages, which is below 1 or needs more data than the %ld bytes of the file hold",
					 n + 1, Nelem, table->Nstage[n], size);
			table->Nstage[n] = 0;
			goto bad;
		}
		RH_TRY_GOTO(status, release, allocMatrixDouble(rh, table->Nstage[n], table->Npf, &table->pf[n]));
		RH_TRY_GOTO(status, release, RH_MALLOC(rh, table->ionpot[n], table->Nstage[n]));

		result &= rhXdrDoubles(&xdrs, table->pf[n][0], (size_t) table->Nstage[n] * (size_t) table->Npf);
		result &= rhXdrDoubles(&xdrs, table->ionpot[n], table->Nstage[n]);
		if (!result) {
			snprintf(why, sizeof(why), "the file ends within the table of element %d of %d", n + 1, Nelem);
			goto bad;
		}
	}
	bufClose(&fp_pf);
	table->file.present = TRUE;
	return RH_OK;

bad:
	status = Fail(rh, RH_E_DATA, routineName, "Unable to read partition function data from %s: %s", filename,
				  why[0] != '\0' ? why : "not a table");

	/* --- Also after a failed allocation: the file closed, the
		   arrays freed (status holds the error) -- ------------------ */

release:
	bufClose(&fp_pf);
	for (n = 0; n < Nelem; n++) {
		if (table->pf[n] != NULL) freeMatrix(rh, (void **) table->pf[n]);
		free(table->ionpot[n]);
	}
	free(table->pf);
	free(table->ionpot);
	free(table->Nstage);
	free(table->Tpf);
	table->pf     = NULL;
	table->ionpot = NULL;
	table->Nstage = NULL;
	table->Tpf    = NULL;
	table->Npf = table->Nelem = 0;
	return status;
}
/* ------- end ---------------------------- readPartitionTable.c ---- */

/* ------- begin -------------------------- Gaunt_ff_readTable.c ---- */

RH_NODISCARD rh_status Gaunt_ff_readTable(const RHLoader *loader, const char *fileName, GauntFfTable *table, char *errmsg, size_t len,
										  int *outcome)
{
	/* --- Read the thermally averaged table of van Hoof et al. (2014)
		   (gauntff.dat: comment lines start with '#'; the magic number
		   20140210; the numbers of points in log gamma^2 and log u;
		   the first log gamma^2, the first log u, the step in dex;
		   then the Gaunt factors, one row per log u. A second block
		   of the same size, the uncertainties, is not read.) *outcome
		   is 0 and the table filled, 1 if the file could not be opened
		   (errno in table->file.err; the message of the old reader in
		   errmsg), or -1 with a message in errmsg (a table that is not
		   what it says). Replaces a table read before. The return is
		   RH_OK, or RH_E_NOMEM (not recorded: no state here, the
		   message with the bytes is in errmsg, the caller fails with
		   it; *outcome is -1 and the table is unchanged). --  ------ */

	char      line[GFF_MAX_LINE], *p, *end;
	int       Ng = 0, Nu = 0, n = 0, Ntot = 0, field = 0, lineNo = 0, status = -1;
	rh_status rc = RH_OK;
	long      magic;
	double    lg0 = 0.0, lu0 = 0.0, step = 0.0, v, *lng = NULL;
	RHBuf     fp;
	int       openErr;

	snprintf(table->file.path, sizeof(table->file.path), "%s", fileName);
	if ((openErr = bufOpen(loader, fileName, &fp)) != 0) {
		table->file.err     = openErr;
		table->file.present = FALSE;
		snprintf(errmsg, len, "Unable to open free-free Gaunt factor table %s",
				 fileName);
		*outcome = 1;
		return RH_OK;
	}
	while (bufGets(line, sizeof(line), &fp) != NULL) {
		lineNo++;
		if (strchr(line, '\n') == NULL && !bufEof(&fp)) {
			snprintf(errmsg, len, "%s:%d: line too long", fileName, lineNo);
			goto done;
		}
		if (line[0] == '#') continue;
		switch (field) {
		case 0:
			if (sscanf(line, "%ld", &magic) != 1) continue; /* blank */
			if (magic != GFF_MAGIC) {
				snprintf(errmsg, len,
						 "%s:%d: magic number %ld, expected %d (the thermally "
						 "averaged table of van Hoof et al. 2014)",
						 fileName, lineNo, magic, GFF_MAGIC);
				goto done;
			}
			field++;
			continue;
		case 1:
			if (sscanf(line, "%d %d", &Ng, &Nu) != 2 || Ng < 4 || Nu < 4) {
				snprintf(errmsg, len,
						 "%s:%d: expected at least 4 x 4 grid points",
						 fileName, lineNo);
				goto done;
			}
			Ntot = Ng * Nu;
			lng  = (double *) mallocOrNull((size_t) Ntot * sizeof(double), "Gaunt_ff_readTable", "lng");
			if (lng == NULL) {
				snprintf(errmsg, len, "Gaunt_ff_readTable: out of memory for lng (%zu bytes)", (size_t) Ntot * sizeof(double));
				rc = RH_E_NOMEM;
				goto done;
			}
			field++;
			continue;
		case 2:
		case 3:
		case 4:
			if (sscanf(line, "%lf", &v) != 1 || !isfinite(v)) {
				snprintf(errmsg, len, "%s:%d: expected a number", fileName,
						 lineNo);
				goto done;
			}
			if (field == 2) lg0 = v;
			if (field == 3) lu0 = v;
			if (field == 4) step = v;
			if (field == 4 && !(step > 0.0)) {
				snprintf(errmsg, len, "%s:%d: step must be positive",
						 fileName, lineNo);
				goto done;
			}
			field++;
			continue;
		}
		for (p = line; n < Ntot; p = end) {
			v = strtod(p, &end);
			if (end == p) break;
			if (!(v > 0.0) || !isfinite(v)) {
				snprintf(errmsg, len,
						 "%s:%d: Gaunt factors must be positive and finite",
						 fileName, lineNo);
				goto done;
			}
			lng[n++] = log(v);
		}
		if (n == Ntot) break;
		while (isspace((unsigned char) *p)) p++;
		if (*p != '\0') {
			snprintf(errmsg, len, "%s:%d: not a number: %.20s", fileName,
					 lineNo, p);
			goto done;
		}
	}
	if (field < 5 || n < Ntot) {
		snprintf(errmsg, len, "%s: incomplete table (%d of %d Gaunt factors)",
				 fileName, n, Ntot);
		goto done;
	}
	free(table->lng);
	table->Ng           = Ng;
	table->Nu           = Nu;
	table->lg0          = lg0;
	table->lu0          = lu0;
	table->step         = step;
	table->lng          = lng;
	table->file.present = TRUE;
	table->file.err     = 0;
	lng                 = NULL;
	status              = 0;

done:
	bufClose(&fp);
	free(lng);
	*outcome = status;
	return rc;
}
/* ------- end ---------------------------- Gaunt_ff_readTable.c ---- */

/* ------- begin -------------------------- Hmbf_column.c ----------- */

static bool_t Hmbf_column(const char *line, const char *name,
						  const char *unit)
{
	/* --- Whether an ECSV datatype line declares column name with
		   unit, e.g. "# - {name: lambda, unit: nm, ...}". -- ---- */

	char        key[64];
	const char *p;

	snprintf(key, sizeof(key), "name: %s,", name);
	if ((p = strstr(line, key)) == NULL) return FALSE;
	snprintf(key, sizeof(key), "unit: %s", unit);
	if ((p = strstr(p, key)) == NULL) return FALSE;
	p += strlen(key);
	return (*p == ',' || *p == '}');
}
/* ------- end ---------------------------- Hmbf_column.c ----------- */

/* ------- begin -------------------------- Hminus_bf_readTable.c --- */

RH_NODISCARD rh_status Hminus_bf_readTable(const RHLoader *loader, const char *fileName, HminusBfTable *table, char *errmsg, size_t len,
										   int *outcome)
{
	/* --- Read the table of Hminus_bf from an ECSV file (the subset
		   written by docs/opacity/hminus_bf_table.py: space-delimited,
		   columns lambda [nm] and sigma [Mbarn]). Returns 0 and the
		   table filled, 1 if the file could not be opened (errno in
		   table->file.err; the message of the old reader in errmsg),
		   or -1 with a message in errmsg. Replaces a table read
		   before. --                                    -------------- */

	char      line[HMBF_MAX_LINE], first[64], second[64], extra[2];
	bool_t    header = TRUE, has_lambda = FALSE, has_sigma = FALSE;
	int       N = 0, Nmax = 0, lineNo = 0, status = -1;
	rh_status rc     = RH_OK;
	double   *lambda = NULL, *sigma = NULL, l, s;
	RHBuf     fp;
	int       openErr;

	snprintf(table->file.path, sizeof(table->file.path), "%s", fileName);
	if ((openErr = bufOpen(loader, fileName, &fp)) != 0) {
		table->file.err     = openErr;
		table->file.present = FALSE;
		snprintf(errmsg, len, "Unable to open H-minus bound-free table %s",
				 fileName);
		*outcome = 1;
		return RH_OK;
	}
	while (bufGets(line, sizeof(line), &fp) != NULL) {
		lineNo++;
		if (strchr(line, '\n') == NULL && !bufEof(&fp)) {
			snprintf(errmsg, len, "%s:%d: line too long", fileName, lineNo);
			goto done;
		}
		if (lineNo == 1 && strncmp(line, "# %ECSV ", 8) != 0) {
			snprintf(errmsg, len, "%s: not an ECSV file (no \"# %%ECSV\")",
					 fileName);
			goto done;
		}
		if (line[0] == '#') {
			if (!header) continue;
			if (Hmbf_column(line, "lambda", "nm")) has_lambda = TRUE;
			if (Hmbf_column(line, "sigma", "Mbarn")) has_sigma = TRUE;
			if (strstr(line, "delimiter:") != NULL &&
				strstr(line, "delimiter: ' '") == NULL) {
				snprintf(errmsg, len,
						 "%s:%d: only space-delimited ECSV is supported",
						 fileName, lineNo);
				goto done;
			}
			continue;
		}
		if (sscanf(line, "%1s", extra) != 1) continue; /* blank line */

		if (header) {
			/* --- The column-name line ends the header -- -------------- */

			if (!has_lambda || !has_sigma ||
				sscanf(line, "%63s %63s %1s", first, second, extra) != 2 ||
				strcmp(first, "lambda") != 0 || strcmp(second, "sigma") != 0) {
				snprintf(errmsg, len,
						 "%s: need exactly the columns lambda [nm] and sigma "
						 "[Mbarn], in this order",
						 fileName);
				goto done;
			}
			header = FALSE;
			continue;
		}
		if (sscanf(line, "%lf %lf %1s", &l, &s, extra) != 2) {
			snprintf(errmsg, len, "%s:%d: expected two numbers", fileName,
					 lineNo);
			goto done;
		}
		if (s < 0.0 || (N > 0 && l <= lambda[N - 1])) {
			snprintf(errmsg, len,
					 "%s:%d: need sigma >= 0 and lambda strictly increasing",
					 fileName, lineNo);
			goto done;
		}
		if (N == Nmax) {
			int     NmaxNew = (Nmax == 0) ? 64 : 2 * Nmax;
			double *lNew    = (double *) mallocOrNull((size_t) NmaxNew * sizeof(double), "Hminus_bf_readTable", "lambda");
			double *sNew    = (double *) mallocOrNull((size_t) NmaxNew * sizeof(double), "Hminus_bf_readTable", "sigma");

			if (lNew == NULL || sNew == NULL) {
				free(lNew);
				free(sNew);
				snprintf(errmsg, len, "Hminus_bf_readTable: out of memory for lambda and sigma (%zu bytes each)",
						 (size_t) NmaxNew * sizeof(double));
				rc = RH_E_NOMEM;
				goto done;
			}
			if (N > 0) {
				memcpy(lNew, lambda, (size_t) N * sizeof(double));
				memcpy(sNew, sigma, (size_t) N * sizeof(double));
			}
			free(lambda);
			free(sigma);
			lambda = lNew;
			sigma  = sNew;
			Nmax   = NmaxNew;
		}
		lambda[N] = l;
		sigma[N]  = s;
		N++;
	}
	if (N < 2 || lambda[0] > HMBF_SHORT_MAX || lambda[N - 1] < HMBF_LONG_MIN ||
		lambda[N - 1] >= HMBF_LAMBDA0) {
		snprintf(errmsg, len,
				 "%s: the table must have at least two rows and cover "
				 "%.0f-%.0f nm, below threshold (%.2f nm)",
				 fileName, HMBF_SHORT_MAX, HMBF_LONG_MIN, HMBF_LAMBDA0);
		goto done;
	}
	free(table->lambda);
	free(table->sigma);
	table->N            = N;
	table->lambda       = lambda;
	table->sigma        = sigma;
	table->file.present = TRUE;
	table->file.err     = 0;
	lambda = sigma = NULL;
	status         = 0;

done:
	bufClose(&fp);
	free(lambda);
	free(sigma);
	*outcome = status;
	return rc;
}
/* ------- end ---------------------------- Hminus_bf_readTable.c --- */

/* ------- begin -------------------------- rhReadData.c ----------- */

static rh_status failedTable(RHState *rh, rh_status status, int outcome, const char *message)
{
	if (status != RH_OK) return Fail(rh, status, "rhReadTables", "%s", message); /* RH_E_NOMEM, the message has the bytes */
	return (outcome < 0) ? Fail(rh, RH_E_DATA, "rhReadData", "%s", message) : RH_OK;
}

rh_status rhReadTables(RHState *rh)
{
	/* --- Every physics table the configuration names, read before the
		   model is built into rh->tables; the tables of an earlier read
		   are freed first. A table that cannot be opened is recorded as
		   absent: the core fails where it first needs it. The tables
		   are shared by reference count (Q-85 a4): tables that another
		   state or model uses are not read again over its head --- */

	const InputData *in = &rh->options->input;
	RHTables        *t  = rh->tables;
	char             msg[MAX_MESSAGE_LENGTH];
	int              n;

	if (t->refs > 1 + (rh->model != NULL && rh->model->tables == t))
		return Fail(rh, RH_E_STATE, "rhReadTables",
					"The tables are shared with another state or model and are not read again: they are read once,"
					" by the state that made them");
	if (rh->loader.load == NULL)
		return Fail(rh, RH_E_STATE, "rhReadTables", "no loader: the library opens no file, the client sets one (rh_env_set_loader)");
	freeTablesData(rh);

	RH_TRY(readPartitionTable(rh, in->pfData, &t->pf));
	msg[0] = '\0';
	if (in->HminusBfData[0] != '\0') {
		int       outcome;
		rh_status st = Hminus_bf_readTable(&rh->loader, in->HminusBfData, &t->hminus_bf, msg, sizeof(msg), &outcome);

		RH_TRY(failedTable(rh, st, outcome, msg));
	} else
		t->hminus_bf.file.path[0] = '\0';
	if (in->GauntFfData[0] != '\0') {
		int       outcome;
		rh_status st = Gaunt_ff_readTable(&rh->loader, in->GauntFfData, &t->gaunt_ff, msg, sizeof(msg), &outcome);

		RH_TRY(failedTable(rh, st, outcome, msg));
	} else
		t->gaunt_ff.file.path[0] = '\0';
	for (n = 0; n < 3; n++) RH_TRY(readBarklemTable(rh, (enum Barklemtype) n, in->BarklemData[n], &t->barklem[n]));

	/* --- Which paths a TOML run made from data.dir, for the message of
		   a table that is not there -- ---------------------------- */

	if (rh->options->toml) {
		const enum KeyState *set = rh->options->keySet;

		t->pf.file.derived         = (set[KEY_DATA_KURUCZ_PF] == KEY_DERIVED);
		t->hminus_bf.file.derived  = (set[KEY_DATA_HMINUS_BF] == KEY_DERIVED);
		t->gaunt_ff.file.derived   = (set[KEY_DATA_GAUNT_FF] == KEY_DERIVED);
		t->barklem[0].file.derived = (set[KEY_DATA_BARKLEM_SP] != KEY_SET);
		t->barklem[1].file.derived = (set[KEY_DATA_BARKLEM_PD] != KEY_SET);
		t->barklem[2].file.derived = (set[KEY_DATA_BARKLEM_DF] != KEY_SET);
	}
	t->read = TRUE;
	return RH_OK;
}

rh_status rhReadData(RHState *rh)
{
	/* --- Everything the program reads before the model is built: the
		   tables (rhReadTables), the other files of the model (modelfiles.h,
		   rhReadModelFiles), then the atoms, the molecules and the
		   NON_ICE file (species.h, rhReadSpecies) -- ------------------- */

	RH_TRY(rhReadTables(rh));
	RH_TRY(rhReadModelFiles(rh));
	return rhReadSpecies(rh);
}
/* ------- end ---------------------------- rhReadData.c ----------- */

/* ------- end ---------------------------- readtables.c ------------ */
