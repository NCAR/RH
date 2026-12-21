/* ------- file: -------------------------- atmosinput.h ------------

	   The program's side of the atmosphere (the core's four steps are
	   setatmos.h, Q-86; Q-87 a moved them into librh and left here what
	   needs the files of rh_io).

	   The parsers: the 1-D atmosphere and the top boundary radiation
	   into an RHAtmosInput (an Atmos1DData, a FieldData and the boundary
	   table) without touching the model. The boundary needs Nspect and
	   Nrays, so it is parsed after the model is built. rhFreeAtmosInput
	   frees what the caller still holds.

	   rhSetAtmosReader: a 2-D or 3-D atmosphere, which the program's
	   reader has built before the model (rhReadAtmosphere, Bproject,
	   fill_mesh), set as rhSetAtmos does a 1-D one: the rest of the
	   stream (the boundary radiation) is read by rhReadBoundary.

	   --------------------------                      ----------RH-- */

#ifndef RH_ATMOSINPUT_H
#define RH_ATMOSINPUT_H

#include "rh.h"
#include "atmosio.h"
#include "setatmos.h"

struct GeometryProgram;

RH_NODISCARD rh_status rhParseAtmosInput(RHState *rh, AtmosReader *ctx, RHAtmosInput *in);
RH_NODISCARD rh_status rhParseBoundaryInput(RHState *rh, RHAtmosInput *in);
void                   rhFreeAtmosInput(RHState *rh, RHAtmosInput *in);

RH_NODISCARD rh_status rhSetAtmosReader(RHState *rh, const struct GeometryProgram *gp, AtmosReader *ctx,
										const RHSetAtmosParams *params);

#endif /* RH_ATMOSINPUT_H */

/* ------- end ---------------------------- atmosinput.h ------------ */
