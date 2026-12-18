/* ------- file: -------------------------- atmosinput.c -------------

	   The program's side of the atmosphere (atmosinput.h, Q-86; the
	   core's four steps, setatmos.c, are in librh since Q-87 a): the
	   parsers of rh_io into a descriptor, and the 2-D and 3-D atmosphere
	   set. They need the files of rh_io, which the core does not have.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "geometryprogram.h"
#include "atmosio.h"
#include "atmosread.h"
#include "setatmos.h"
#include "atmosinput.h"

/* ------- begin -------------------------- parseInput.c ------------ */

rh_status rhParseAtmosInput(RHState *rh, AtmosReader *ctx, RHAtmosInput *in)
{
	rh_status status;

	/* --- The atmosphere file and then the magnetic field, which needs
		   Ndep (as rhReadAtmosphere) -- -------------------------------- */

	memset(in, 0, sizeof(*in));
	RH_TRY(parseAtmos1D(rh, ctx, &in->atmos));
	status = readB(rh, in->atmos.Ndep, &in->field);
	if (status != RH_OK) {
		rhFreeAtmosInput(rh, in);
		atmosReaderClose(ctx);
		return status;
	}
	Message(rh, "\n -- reading input file: %s\n\n", rh->options->input.atmos_input);
	return RH_OK;
}

rh_status rhParseBoundaryInput(RHState *rh, RHAtmosInput *in)
{
	BoundaryData bd;
	int          Nspect = rh->model->spectrum.Nspect, Nrays = rh->model->rays.Nrays;

	/* --- The irradiation at the top, if the options name a file: the
		   boundary is irradiated then (the file "none" is a top without) -- */

	if (!strcmp(rh->options->input.Itop, "none")) return RH_OK;
	Message(rh, "\n -- reading irradiance input file: %s\n\n", rh->options->input.Itop);
	RH_TRY(parseBoundary1D(rh, Nspect, Nrays, &bd));
	in->Itop       = bd.Itop;
	in->NspectItop = Nspect;
	in->NraysItop  = Nrays;
	return RH_OK;
}

void rhFreeAtmosInput(RHState *rh, RHAtmosInput *in)
{
	AtmosData ad;

	memset(&ad, 0, sizeof(ad));
	ad.topology = ONE_D_PLANE;
	ad.u.d1     = in->atmos;
	ad.field    = in->field;
	freeAtmosData(rh, &ad);
	if (in->Itop != NULL) freeMatrix(rh, (void **) in->Itop);
	memset(in, 0, sizeof(*in));
}
/* ------- end ---------------------------- parseInput.c ------------ */

/* ------- begin -------------------------- rhSetAtmosReader.c ------ */

typedef struct {
	const GeometryProgram *gp;
	AtmosReader           *ctx;
} ReaderBoundary;

static rh_status readerBoundary(RHState *rh, void *data)
{
	ReaderBoundary *rb = (ReaderBoundary *) data;

	return rhReadBoundary(rh, rb->gp, rb->ctx); /* 2-D and 3-D: the rest of the atmosphere stream */
}

rh_status rhSetAtmosReader(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx, const RHSetAtmosParams *params)
{
	ReaderBoundary rb = {gp, ctx};

	return rhSetAtmosFinish(rh, params, readerBoundary, &rb);
}
/* ------- end ---------------------------- rhSetAtmosReader.c ------ */
