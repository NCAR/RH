/* ------- file: -------------------------- legacyrestart.h ---------

	   The readers of the files of an earlier keyword run (Q-120,
	   legacyrestart.c, library rh_convert). rhLegacyInstallHooks sets the
	   hooks of rh->readHooks (species.h) through which rh_io_write reads
	   them; the keyword reader (readInput) calls it. The decoders are
	   exported for the unit tests and for --to-state.

	   --------------------------                      ----------RH-- */

#ifndef RH_LEGACYRESTART_H
#define RH_LEGACYRESTART_H

#include "rh.h"
#include "inputs.h"

void rhLegacyInstallHooks(RHState *rh);

#endif /* RH_LEGACYRESTART_H */
