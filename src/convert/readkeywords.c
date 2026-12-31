/* ------- file: -------------------------- readkeywords.c ----------

	   Reads a keyword file (Q-71, library rh_convert since Q-120): the
	   file named by -i/--input of rh-convert, with the list files it names
	   (readlists.c) and, in ray mode (Q-73 c), ray.input (readrayinput.c),
	   into the options object of the core (model/options.c), through the
	   keyword table of rh-convert (legacykeywords.c, F-24 Q-163). rh itself
	   reads TOML only (readInput, src/io/readinput.c, Q-123); this is
	   what rh-convert reads.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "legacykeywords.h"
#include "legacyrestart.h"
#include "readkeywords.h"

#define COMMENT_CHAR "#"

/* ------- begin -------------------------- readkeywords.c ---------- */

/* --- What follows reading the options of a keyword file: the keyword
	   table for --show-keywords, the configuration (--show-config), or the
	   TOML document of a keyword file (--convert, Q-72 c) -- ----------- */

static rh_status printConverted(RHState *rh, const LegacyKeywords *lk)
{
	/* --- The TOML document of the keyword file, to stdout. The same text is kept in the options
		   (Options.convertedConfig, Q-169): a converted run records it as the /provenance/config_toml of
		   the files it writes -- ------------------------------------------------------------------- */

	char     *text = NULL;
	size_t    size = 0;
	FILE     *fp   = open_memstream(&text, &size);
	rh_status status;

	if (fp == NULL) return convertConfig(rh, lk, stdout);
	status = convertConfig(rh, lk, fp);
	fclose(fp);
	if (status == RH_OK && text != NULL) {
		/* --- A full disk or an exceeded quota must not leave a truncated document and status 0 -- */

		if (fwrite(text, 1, size, stdout) != size || fflush(stdout) != 0 || ferror(stdout))
			status = Fail(rh, RH_E_DATA, "convertConfig", "Cannot write the converted configuration to standard output (disk full?)");
		free(rh->options->convertedConfig);
		rh->options->convertedConfig = text;
		return status;
	}
	free(text);
	return status;
}

static rh_status finishInput(RHState *rh, const LegacyKeywords *lk)
{
	/* --- --show-keywords never needed the list files -- ------------- */

	if (rh->commandline.showkeywords && !rh->commandline.showconfig && !rh->commandline.convert) {
		legacyShow(lk);
		return RH_OK;
	}
	RH_TRY(readSpeciesLists(rh));
	if (rh->commandline.toState) RH_TRY(toStateLists(rh));

	/* --- Ray mode: ray.input is part of the input (a TOML file has
		   [ray]) -- ---------------------------------------------- */

	if (rh->commandline.mode == RUN_MODE_RAY) RH_TRY(readRayInput(rh));
	if (rh->commandline.showconfig) return printConfig(rh, stdout);
	if (rh->commandline.convert) {
		RH_TRY(printConverted(rh, lk));
		if (!rh->commandline.toState) return RH_OK;
		fflush(stdout); /* --to-state goes on to read the files: the document is out first */
	}

	/* --- What the core did itself: a restart starts the ACTIVE atoms
		   from their old populations (Q-77), after --show-config and
		   --convert have printed the list as the file says it -- ----- */

	popsRestartForce(rh);
	legacyRestartNames(rh);
	legacyOutputNames(rh);

	/* --- PRINT_CPU wrote the CPU times to time.out: they go to
		   stats.toml, which a keyword file run always writes (Q-79) -- */

	rh->options->outputStats = TRUE;
	if (rh->commandline.toState) toStateOptions(rh);
	snprintf(rh->options->stopFile, sizeof(rh->options->stopFile), "%s", "STOP_RH");
	if (legacyFind(lk, "PRINT_CPU")->set && rh->options->printCPU)
		Warning(rh, "readInput", "PRINT_CPU is no longer used: run statistics go to stats.toml");
	return RH_OK;
}

bool_t isTomlName(const char *name)
{
	size_t n = strlen(name);

	return n >= 5 && !strcmp(name + n - 5, ".toml");
}

/* ------- begin -------------------------- readInputKeywords.c ----- */

/* --- The keyword file read line by line into the table lk
	   with legacySet, then legacyFinish (the setters, optionsDerive and
	   the legacy checks, optionsCheckLegacy), optionsApply and what follows. The readers of the
	   restart files of an earlier keyword run (legacyrestart.c) are
	   installed for the state: rh_io_write calls them by hook -- ------- */

rh_status readInputKeywords(RHState *rh, LegacyKeywords *lk)
{
	const char routineName[] = "readInput";
	rh_status  status;
	FILE      *fp_keyword;
	int        length;
	char       keyword[MAX_KEYWORD_LENGTH], value[MAX_VALUE_LENGTH],
		line[MAX_LINE_SIZE];

	rhLegacyInstallHooks(rh);
	optionsInit(rh);
	legacyKeywordsInit(lk);
	legacyDataDefaults(rh, lk); /* the paths of the tables the keyword file may leave out (Q-74) */

	/* --- Open the input data file --                    ------------- */

	if ((fp_keyword = fopen(rh->commandline.inputFile, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s",
					rh->commandline.inputFile);
	}

	/* --- Read input data line-by-line --                ------------- */

	status = RH_OK;
	for (;;) {
		status = getLineOrEOF(rh, fp_keyword, rh->commandline.inputFile, COMMENT_CHAR, line, &length);
		if (status != RH_OK || length == EOF) break;
		if (sscanf(line, "%s = %s", keyword, value) != 2) {
			status = Fail(rh, RH_E_INPUT, "readValues",
						  "Missing input value for keyword %s", keyword);
			break;
		}
		status = legacySet(rh, lk, keyword, value);
		if (status != RH_OK) break;
	}
	fclose(fp_keyword);
	if (status != RH_OK) return status;

	/* --- Ray mode solves for the J of an earlier run: STARTING_J =
		   OLD_J, whatever the file says (solveray set it after reading
		   the input; it is part of the input now, so that --convert,
		   --show-config and the model readers all see it) -- --------- */

	if ((rh->commandline.mode == RUN_MODE_RAY || rh->commandline.toState) &&
		legacyFind(lk, "STARTING_J")->set)
		RH_TRY(legacySetSynthesised(rh, lk, "STARTING_J", "OLD_J")); /* --to-state: the files of a restart are read (Q-107) */

	status = legacyFinish(rh, lk);
	if (status != RH_OK) return status;
	RH_TRY(optionsApply(rh));

	RH_TRY(finishInput(rh, lk));

	return RH_OK;
}
/* ------- end ---------------------------- readInputKeywords.c ----- */

/* ------- end ---------------------------- readkeywords.c ---------- */
