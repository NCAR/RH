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

/* The J20.out that goes with the J file of a keyword run: "J20.out" of the working directory, whatever the
   directory of the J file. */
RH_NODISCARD rh_status legacyJ20Path(RHState *rh, const char *who, const char *jpath, char *path, size_t size);

#endif /* RH_LEGACYRESTART_H */
