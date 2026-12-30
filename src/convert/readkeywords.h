/* ------- file: -------------------------- readkeywords.h ----------

	   The keyword reader of rh-convert (src/convert/readkeywords.c,
	   library rh_convert; Q-123): rh reads TOML only (readInput,
	   inputs.h).

	   --------------------------                      ----------RH-- */

#ifndef RH_READKEYWORDS_H
#define RH_READKEYWORDS_H

#include "rh.h"
#include "inputs.h"
#include "legacykeywords.h"

/* The keyword file named by -i/--input (rh->commandline.inputFile) and the list files it names (and ray.input in
   ray mode) read into the options of the state, through the keyword table lk (made afresh here; the caller owns it,
   and it holds the value strings and set flags afterwards); then the keyword table (--show-keywords), or the TOML
   document (--convert, which is what rh-convert does) written to standard output, or what --to-state goes on with */
RH_NODISCARD rh_status readInputKeywords(RHState *rh, LegacyKeywords *lk);

/* a file whose name ends in .toml is a TOML configuration, not a keyword file: rh-convert says so, as a diagnostic
   (rh does not look at names, Q-123) */
bool_t isTomlName(const char *name);

#endif
