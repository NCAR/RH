/* ------- file: -------------------------- readkeywords.c ----------

	   Reads the configuration (Q-71, library rh_convert since Q-120): the
	   file side of the options object of the core (model/options.c).
	   readInput chooses by the name of the file named by -i/--input: a
	   TOML configuration (readInputToml, src/io/readinput.c, rh_io_read)
	   when it ends in .toml, else a keyword file, read here, with the list
	   files it names (readlists.c) and, in ray mode (Q-73 c), ray.input
	   (readrayinput.c). The keyword branch is also what rh-convert reads.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "legacyrestart.h"

#define COMMENT_CHAR "#"

/* ------- begin -------------------------- readkeywords.c ---------- */

/* --- What follows reading the options of a keyword file: the keyword
	   table for --show-keywords, the configuration (--show-config), or the
	   TOML document of a keyword file (--convert, Q-72 c) -- ----------- */

static rh_status finishInput(RHState *rh)
{
	/* --- --show-keywords never needed the list files -- ------------- */

	if (rh->commandline.showkeywords && !rh->commandline.showconfig && !rh->commandline.convert) {
		optionsShow(rh);
		return RH_OK;
	}
	RH_TRY(readSpeciesLists(rh));
	if (rh->commandline.toState) toStateLists(rh);

	/* --- Ray mode: ray.input is part of the input (a TOML file has
		   [ray]) -- ---------------------------------------------- */

	if (rh->commandline.mode == RUN_MODE_RAY) RH_TRY(readRayInput(rh));
	if (rh->commandline.showconfig) return printConfig(rh, stdout);
	if (rh->commandline.convert) {
		RH_TRY(convertConfig(rh, stdout));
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
	if (optionsFind(rh, "PRINT_CPU")->set && rh->options->printCPU)
		Warning(rh, "readInput", "PRINT_CPU is no longer used: run statistics go to stats.toml");
	return RH_OK;
}

/* ------- begin -------------------------- readInputKeywords.c ----- */

/* --- The keyword branch of readInput: the keyword file read line by line
	   with optionsSet, then optionsFinish (with its legacy checks,
	   optionsCheckLegacy), optionsApply and what follows. The readers of the
	   restart files of an earlier keyword run (legacyrestart.c) are
	   installed for the state: rh_io_write calls them by hook -- ------- */

static rh_status readInputKeywords(RHState *rh)
{
	const char routineName[] = "readInput";
	rh_status  status;
	FILE      *fp_keyword;
	int        length;
	char       keyword[MAX_KEYWORD_LENGTH], value[MAX_VALUE_LENGTH],
		line[MAX_LINE_SIZE];

	/* --- Test-only, until Q-123 makes rh refuse keyword files: with RH_REFUSE_KEYWORD set in the
		   environment this is a fatal error, so that ctest proves that no test needs rh to read a
		   keyword file (Q-122). rh-convert removes the variable from its environment at start -- ---- */

	if (getenv("RH_REFUSE_KEYWORD") != NULL && getenv("RH_REFUSE_KEYWORD")[0] != '\0')
		return Fail(rh, RH_E_INPUT, routineName, "RH_REFUSE_KEYWORD is set: %s is a keyword file, which rh does not read in the tests (Q-122)",
					rh->commandline.keyword_input);

	rhLegacyInstallHooks(rh);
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

	RH_TRY(finishInput(rh));

	/* --- Reading a keyword file for a run (not for --convert, --to-state, --show-config or --show-keywords, which
		   set showkeywords) is deprecated: rh-convert makes the TOML configuration (Q-120). A warning, which sets no
		   exit flag and changes no output file -- ------------------------------------------------------- */

	if (!rh->commandline.showkeywords) {
		const char *geometry = (rh->model->topology == TWO_D_PLANE) ? "plane_2d" : (rh->model->topology == THREE_D_PLANE) ? "plane_3d"
																														  : "plane_1d";

		Warning(rh, "readInput",
				"%s is a keyword file: keyword files are read for the last time in this version of rh. Convert it"
				" with rh-convert (rh-convert --geometry=%s -i %s -o run.toml) and run the TOML configuration",
				rh->commandline.keyword_input, geometry, rh->commandline.keyword_input);
	}
	return RH_OK;
}
/* ------- end ---------------------------- readInputKeywords.c ----- */

rh_status readInput(RHState *rh)
{
	if (isTomlName(rh->commandline.keyword_input)) return readInputToml(rh);
	return readInputKeywords(rh);
}
/* ------- end ---------------------------- readkeywords.c ---------- */
