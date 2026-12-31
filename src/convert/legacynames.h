/* ------- file: -------------------------- legacynames.h -------------

	   What the keyword file front end sets that a TOML configuration
	   names itself (legacynames.c, rh-convert, Q-170: the declarations
	   were in inputs.h): the rule that a restart starts the active atoms
	   from their old populations (popsRestartForce: with STARTING_J =
	   OLD_J an ACTIVE atom starts from OLD_POPULATIONS), and the names
	   of the output and restart files.

	   --------------------------                      ----------RH-- */

#ifndef RH_LEGACYNAMES_H
#define RH_LEGACYNAMES_H

#include "rh.h"

void popsRestartForce(RHState *rh);
void legacyRestartNames(RHState *rh);
void legacyOutputNames(RHState *rh);

#endif /* RH_LEGACYNAMES_H */

/* ------- end ---------------------------- legacynames.h ------------- */
