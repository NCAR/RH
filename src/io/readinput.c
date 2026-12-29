/* ------- file: -------------------------- readinput.c -----------------

	   readInput (Q-71, Q-120, Q-123; library rh_io_read): the input of a
	   run is the TOML configuration named by -i/--input (readConfigToml,
	   readtoml.c, Q-72 b2), whatever the name of the file. rh reads no
	   keyword file: one is a parse error, with the hint to convert it
	   with rh-convert (readtoml.c, which looks at the file only after the
	   parse has failed). The keyword reader, the list files it names and
	   ray.input are in src/convert (rh_convert, readkeywords.c).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"

/* ------- begin -------------------------- readinput.c ---------------- */

rh_status readInput(RHState *rh)
{
	RH_TRY(readConfigToml(rh));
	RH_TRY(optionsApply(rh));

	/* --- What follows reading the options: the configuration, for
		   --show-config -- ----------------------------------------- */

	if (rh->commandline.showconfig) return printConfig(rh, stdout);
	if (rh->commandline.dumpOptions) optionsDump(rh->options, stdout);
	return RH_OK;
}
/* ------- end ---------------------------- readinput.c ---------------- */
