/* ------- file: -------------------------- atmosread.h -------------

	   The atmosphere and its boundary radiation, as the programs read
	   them (Q-74 c): parse with rh_io (atmosio.h), then build in the
	   core through the GeometryProgram of the geometry. The reader
	   context is the program's (rhRunProgram, rhRunRay, the test
	   drivers): it holds the open atmosphere file of 2-D and 3-D
	   between the atmosphere and the boundary radiation, and its owner
	   closes it (atmosReaderClose) when the run ends.

	   --------------------------                      ----------RH-- */

#ifndef __ATMOSREAD_H__
#define __ATMOSREAD_H__

#include "rh.h"
#include "atmosio.h"

struct GeometryProgram;

/* --- The atmosphere: the file named by rh->options->input.atmos_input
	   (and the magnetic field of STOKES_INPUT) parsed, rh->atmos and the
	   grid built from it, and the NON_ICE file decoded for it
	   (parseNonIce). An older atmosphere stays until the build; a
	   file that does not parse leaves it as it was. The time is
	   counted as "Read Atmosphere" -- ------------------------------ */

RH_NODISCARD rh_status rhReadAtmosphere(RHState *rh, const struct GeometryProgram *gp, AtmosReader *ctx);

/* --- The boundary radiation, after SortLambda (it needs Nspect and
	   Nrays, taken from rh now): parsed (1-D: the file ATMOS_ITOP; 2-D
	   and 3-D: the rest of the atmosphere file, which the context
	   closes) and assigned to the grid -- ---------------------------- */

RH_NODISCARD rh_status rhReadBoundary(RHState *rh, const struct GeometryProgram *gp, AtmosReader *ctx);

#endif /* !__ATMOSREAD_H__ */

/* ------- end ---------------------------- atmosread.h ------------- */
