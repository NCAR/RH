/* ------- file: -------------------------- readkeywords.c ----------

	   Reads the configuration (Q-71, library rh_io): the file side of
	   the options object of the core (model/options.c). The file named
	   by -i/--input is a TOML configuration (readConfigToml,
	   readtoml.c, Q-72 b2) when its name ends in .toml, else a keyword
	   file, read here, with the list files it names (readlists.c) and,
	   in ray mode (Q-73 c), ray.input (readray.c).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"

#define COMMENT_CHAR "#"

/* ------- begin -------------------------- readkeywords.c ---------- */

bool_t isTomlName(const char *name)
{
	size_t n = strlen(name);

	return n >= 5 && !strcmp(name + n - 5, ".toml");
}

/* --- What follows reading the options, for either front end: the
	   keyword table for --show-keywords, the configuration
	   (--show-config), or the TOML document of a keyword file
	   (--convert, Q-72 c) -- ------------------------------------------- */

static rh_status finishInput(RHState *rh, bool_t legacy)
{
	/* --- --show-keywords never needed the list files -- ------------- */

	if (rh->commandline.showkeywords && !rh->commandline.showconfig && !rh->commandline.convert) {
		optionsShow(rh);
		return RH_OK;
	}
	if (legacy) RH_TRY(readSpeciesLists(rh));
	if (legacy && rh->commandline.toState) toStateLists(rh);

	/* --- Ray mode: ray.input is part of the input (a TOML file has
		   [ray]) -- ---------------------------------------------- */

	if (legacy && rh->commandline.mode == RUN_MODE_RAY) RH_TRY(readRayInput(rh));
	if (rh->commandline.showconfig) return printConfig(rh, stdout);
	if (rh->commandline.convert) {
		RH_TRY(convertConfig(rh, stdout));
		if (!rh->commandline.toState) return RH_OK;
		fflush(stdout); /* --to-state goes on to read the files: the document is out first */
	}

	/* --- What the core did itself: a restart starts the ACTIVE atoms
		   from their old populations (Q-77), after --show-config and
		   --convert have printed the list as the file says it -- ----- */

	if (legacy) {
		popsRestartForce(rh);
		legacyRestartNames(rh);
		legacyOutputNames(rh);

		/* --- PRINT_CPU wrote the CPU times to time.out: they go to
			   stats.toml, which a keyword file run always writes (Q-79) -- */

		rh->options->outputStats = TRUE;
		if (rh->commandline.toState) toStateOptions(rh);
		snprintf(rh->options->stopFile, sizeof(rh->options->stopFile), "%s", "STOP_RH");
		if (optionsFind(rh, "PRINT_CPU")->set && rh->options->printCPU)
			Warning(rh, "readInput", "PRINT_CPU is no longer used: run statistics go to stats.toml");
	}
	return RH_OK;
}

rh_status readInput(RHState *rh)
{
	const char routineName[] = "readInput";
	rh_status  status;
	FILE      *fp_keyword;
	int        length;
	char       keyword[MAX_KEYWORD_LENGTH], value[MAX_VALUE_LENGTH],
		line[MAX_LINE_SIZE];

	if (isTomlName(rh->commandline.keyword_input)) {
		if (rh->commandline.convert)
			return Fail(rh, RH_E_INPUT, routineName,
						"--convert converts a keyword file, but %s is a TOML configuration (its name"
						" ends in .toml)",
						rh->commandline.keyword_input);
		RH_TRY(readConfigToml(rh));
		RH_TRY(optionsApply(rh));
		return finishInput(rh, FALSE);
	}
	optionsInit(rh);
	dataLegacyDefaults(rh); /* the paths of the tables the keyword file may leave out (Q-74) */

	/* --- Open the input data file --                    ------------- */

	if ((fp_keyword = fopen(rh->commandline.keyword_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s",
					rh->commandline.keyword_input);
	}

	/* --- Read input data line-by-line --                ------------- */

	status = RH_OK;
	for (;;) {
		status = getLineOrEOF(rh, fp_keyword, rh->commandline.keyword_input, COMMENT_CHAR, line, &length);
		if (status != RH_OK || length == EOF) break;
		if (sscanf(line, "%s = %s", keyword, value) != 2) {
			status = Fail(rh, RH_E_INPUT, "readValues",
						  "Missing input value for keyword %s", keyword);
			break;
		}
		status = optionsSet(rh, keyword, value);
		if (status != RH_OK) break;
	}
	fclose(fp_keyword);
	if (status != RH_OK) return status;

	/* --- Ray mode solves for the J of an earlier run: STARTING_J =
		   OLD_J, whatever the file says (solveray set it after reading
		   the input; it is part of the input now, so that --convert,
		   --show-config and the model readers all see it) -- --------- */

	if ((rh->commandline.mode == RUN_MODE_RAY || rh->commandline.toState) &&
		optionsFind(rh, "STARTING_J")->set)
		RH_TRY(optionsSetSynthesised(rh, "STARTING_J", "OLD_J")); /* --to-state: the files of a restart are read (Q-107) */

	status = optionsFinish(rh);
	if (status != RH_OK) return status;
	RH_TRY(optionsApply(rh));

	return finishInput(rh, TRUE);
}
/* ------- end ---------------------------- readkeywords.c ---------- */
