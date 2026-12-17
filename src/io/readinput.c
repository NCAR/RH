/* ------- file: -------------------------- readinput.c -----------------

	   The TOML branch of readInput (Q-71, Q-120, library rh_io_read): the
	   file named by -i/--input is a TOML configuration (readConfigToml,
	   readtoml.c, Q-72 b2) when its name ends in .toml. The keyword
	   branch, the list files it names and ray.input are in
	   src/convert/readkeywords.c (rh_convert), which also holds readInput
	   itself: it chooses between the two.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"

/* ------- begin -------------------------- readinput.c ---------------- */

bool_t isTomlName(const char *name)
{
	size_t n = strlen(name);

	return n >= 5 && !strcmp(name + n - 5, ".toml");
}

rh_status readInputToml(RHState *rh)
{
	const char routineName[] = "readInput";

	if (rh->commandline.convert)
		return Fail(rh, RH_E_INPUT, routineName,
					"--convert converts a keyword file, but %s is a TOML configuration (its name"
					" ends in .toml)",
					rh->commandline.keyword_input);
	RH_TRY(readConfigToml(rh));
	RH_TRY(optionsApply(rh));

	/* --- What follows reading the options: the keyword table for
		   --show-keywords (it never needed more) or the configuration
		   (--show-config) -- --------------------------------------- */

	if (rh->commandline.showkeywords && !rh->commandline.showconfig) {
		optionsShow(rh);
		return RH_OK;
	}
	if (rh->commandline.showconfig) return printConfig(rh, stdout);
	return RH_OK;
}
/* ------- end ---------------------------- readinput.c ---------------- */
