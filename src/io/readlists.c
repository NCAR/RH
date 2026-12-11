/* ------- file: -------------------------- readlists.c -------------

	   The list files of the legacy front end (Q-72 b1, library rh_io):
	   atoms.input, molecules.input and the Kurucz list file are read
	   into the lists of the options (rh->options->atoms, .molecules,
	   .kurucz, the types are in inputs.h), and the core builds the
	   model from those (readAtomicModels, readMolecularModels,
	   readKuruczLines). The model files and line-list files named in
	   them are still opened by the core.

	   The quirks of the legacy lists are kept as they were in the core:
	   a list line is "file ACTIVE|PASSIVE initial [populations file]",
	   active is the substring ACTIVE in its second field (B-101), the
	   initial solution is found by substring (a field that names none
	   is kept as UNKNOWN, which the core reports with the ID of the
	   atom), the fourth field is kept even where it is not used (the
	   core warns about it for a passive LTE atom), and the Kurucz list
	   skips blank lines and lines that start with #. The messages of a
	   list file that cannot be read (opened, a bad count or line)
	   keep their text and the routine names of the core, which read
	   the lists when it built the model: they now appear when the
	   keywords are read.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"

#define COMMENT_CHAR "#"

/* --- Function prototypes --                          -------------- */

static rh_status readSpeciesList(RHState *rh, const char *routineName, const char *listFile,
								 bool_t isAtom, SpeciesList *list);
static rh_status readKuruczList(RHState *rh);

/* ------- begin -------------------------- readSpeciesLists.c ------ */

rh_status readSpeciesLists(RHState *rh)
{
	/* --- The lists the keywords name, into rh->options-> Called after
		   optionsFinish, which sets ATOMS_FILE and the others -- --- */

	optionsFree(rh->options); /* what an earlier read left */

	RH_TRY(readSpeciesList(rh, "readAtomicModels", rh->options->input.atoms_input, TRUE,
						   &rh->options->atoms));
	RH_TRY(readSpeciesList(rh, "readMolecularModels", rh->options->input.molecules_input, FALSE,
						   &rh->options->molecules));
	return readKuruczList(rh);
}
/* ------- end ---------------------------- readSpeciesLists.c ------ */

/* ------- begin -------------------------- readSpeciesList.c ------- */

static enum solution initialSolution(const char *key, bool_t isAtom)
{
	if (strstr(key, "OLD_POPULATIONS")) return OLD_POPULATIONS;
	if (strstr(key, "LTE_POPULATIONS")) return LTE_POPULATIONS;
	if (isAtom && strstr(key, "ZERO_RADIATION")) return ZERO_RADIATION;
	return UNKNOWN;
}

static char *copyString(const char *string)
{
	char *copy = (char *) mallocOrAbort(strlen(string) + 1);

	strcpy(copy, string);
	return copy;
}

static rh_status readSpeciesList(RHState *rh, const char *routineName, const char *listFile,
								 bool_t isAtom, SpeciesList *list)
{
	/* --- The tokens are at most as long as the line: buffers one
		   larger take any of them (B-95) -- ----------------------- */

	char filename[MAX_LINE_SIZE + 1], actionKey[MAX_LINE_SIZE + 1], popsKey[MAX_LINE_SIZE + 1],
		popsFile[MAX_LINE_SIZE + 1], inputLine[MAX_LINE_SIZE];
	int       n, Nread, Nrequired, checkPoint, count;
	FILE     *fp;
	rh_status result = RH_OK;

	if ((fp = fopen(listFile, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", listFile);
	}
	/* --- The number of models --                       -------------- */

	RH_TRY_GOTO(result, failed, getLine(rh, fp, listFile, COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, "%d", &count);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 1, routineName, checkPoint = 1));

	list->count = count;
	list->entry = (count > 0) ? (SpeciesEntry *) callocOrAbort(count, sizeof(SpeciesEntry)) : NULL;

	for (n = 0; n < count; n++) {
		popsFile[0] = '\0';
		RH_TRY_GOTO(result, failed, getLine(rh, fp, listFile, COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine,
					   SCAN_TOKEN(MAX_LINE_SIZE) " " SCAN_TOKEN(MAX_LINE_SIZE) " " SCAN_TOKEN(MAX_LINE_SIZE) " " SCAN_TOKEN(MAX_LINE_SIZE) " ",
					   filename, actionKey, popsKey, popsFile);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 3, routineName, checkPoint = 2));

		list->entry[n].file             = copyString(filename);
		list->entry[n].active           = (strstr(actionKey, "ACTIVE") != NULL);
		list->entry[n].initial          = initialSolution(popsKey, isAtom);
		list->entry[n].populations_file = (Nread == 4) ? copyString(popsFile) : NULL;
	}
failed:
	fclose(fp);
	return result;
}
/* ------- end ---------------------------- readSpeciesList.c ------- */

/* ------- begin -------------------------- readKuruczList.c -------- */

static rh_status readKuruczList(RHState *rh)
{
	const char  routineName[] = "readKuruczLines";
	KuruczList *kurucz        = &rh->options->kurucz;
	char        listName[MAX_LINE_SIZE], filename[MAX_LINE_SIZE + 1];
	int         size = 0, length;
	FILE       *fp;

	kurucz->named = (strcmp(rh->options->input.KuruczData, "none") != 0);
	if (!kurucz->named) return RH_OK;

	if ((fp = fopen(rh->options->input.KuruczData, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s",
					rh->options->input.KuruczData);
	}
	for (;;) {
		rh_status status = getLineOrEOF(rh, fp, rh->options->input.KuruczData, COMMENT_CHAR, listName, &length);

		if (status != RH_OK) {
			fclose(fp);
			return status;
		}
		if (length == EOF) break;
		(void) sscanf(listName, SCAN_TOKEN(MAX_LINE_SIZE), filename);
		if (kurucz->count == size) {
			size         = (size == 0) ? 8 : 2 * size;
			kurucz->file = (char **) reallocOrAbort(kurucz->file, size * sizeof(char *));
			kurucz->line = (char **) reallocOrAbort(kurucz->line, size * sizeof(char *));
		}
		kurucz->file[kurucz->count]   = copyString(filename);
		kurucz->line[kurucz->count++] = copyString(listName);
	}
	fclose(fp);
	return RH_OK;
}
/* ------- end ---------------------------- readKuruczList.c -------- */
