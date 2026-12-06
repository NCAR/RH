/* ------- file: -------------------------- readkeywords.c ----------

	   Reads the keyword input file (Q-71, library rh_io): the file
	   side of the options object of the core (model/options.c).

	   --------------------------                      ----------RH-- */

#include <stdio.h>

#include "rh.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"

#define COMMENT_CHAR "#"

/* ------- begin -------------------------- readkeywords.c ---------- */

rh_status readInput(RHState *rh)
{
	const char routineName[] = "readInput";
	rh_status  status;
	FILE      *fp_keyword;
	char       keyword[MAX_KEYWORD_LENGTH], value[MAX_VALUE_LENGTH],
		line[MAX_LINE_SIZE];

	optionsInit(rh);

	/* --- Open the input data file --                    ------------- */

	if ((fp_keyword = fopen(rh->commandline.keyword_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s",
					rh->commandline.keyword_input);
	}

	/* --- Read input data line-by-line --                ------------- */

	status = RH_OK;
	while (getLineOrEOF(fp_keyword, COMMENT_CHAR, line) != EOF) {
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

	status = optionsFinish(rh);
	if (status != RH_OK) return status;

	/* --- --show-keywords never needed the list files -- ------------- */

	if (rh->commandline.showkeywords) {
		optionsShow(rh);
		return RH_OK;
	}
	return readSpeciesLists(rh);
}
/* ------- end ---------------------------- readkeywords.c ---------- */
