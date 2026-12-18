/* ------- file: -------------------------- legacyrestart.h ---------

	   The readers of the files of an earlier keyword run (Q-120,
	   legacyrestart.c, library rh_convert). rhLegacyInstallHooks sets the
	   hooks of rh->readHooks (species.h) through which rh_io_write reads
	   them; the keyword reader (readInput) calls it. The decoders are
	   exported for the unit tests and for --to-state.

	   --------------------------                      ----------RH-- */

#ifndef __LEGACYRESTART_H__
#define __LEGACYRESTART_H__

#include "rh.h"
#include "inputs.h"

void rhLegacyInstallHooks(RHState *rh);

#endif /* !__LEGACYRESTART_H__ */
