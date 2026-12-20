/* ------- file: -------------------------- atmosread.c -------------

	   The atmosphere, the magnetic field and the boundary radiation
	   read by the program (Q-74 c, phase 5 of the library track): the
	   parsers of rh_io fill the plain structures of atmosio.h, and
	   the core builds rh->atmos and the grid from them through the
	   GeometryProgram of the geometry (build_atmos, assign_boundary),
	   at the time the geometry's readers ran before: the atmosphere
	   after the abundances, the boundary radiation after SortLambda.

	   --------------------------                      ----------RH-- */

#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "statistics.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "species.h"
#include "geometryprogram.h"
#include "atmosio.h"
#include "atmosread.h"

/* ------- begin -------------------------- rhReadAtmosphere.c ------ */

rh_status rhReadAtmosphere(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx)
{
	AtmosData ad;
	int       Nspace = 0;
	rh_status status;

	RH_TRY(stageTimer(rh, 2, STAGE_START, NULL));

	/* --- Parse the atmosphere (an older reader context is closed)
		   and then the magnetic field, which needs Nspace -- -------- */

	memset(&ad, 0, sizeof(ad));
	ad.topology = gp->topology;
	switch (gp->topology) {
	case ONE_D_PLANE:
		status = parseAtmos1D(rh, ctx, &ad.u.d1);
		Nspace = ad.u.d1.Ndep;
		break;
	case TWO_D_PLANE:
		status = parseAtmos2D(rh, ctx, &ad.u.d2);
		Nspace = ad.u.d2.Nx * ad.u.d2.Nz;
		break;
	case THREE_D_PLANE:
		status = parseAtmos3D(rh, ctx, &ad.u.d3);
		Nspace = ad.u.d3.Nx * ad.u.d3.Ny * ad.u.d3.Nz;
		break;
	default:
		return Fail(rh, RH_E_INPUT, "rhReadAtmosphere", "No atmosphere reader for topology %d", (int) gp->topology);
	}
	if (status != RH_OK) return status;

	status = readB(rh, Nspace, &ad.field);
	if (status != RH_OK) {
		freeAtmosData(rh, &ad);
		atmosReaderClose(ctx);
		return status;
	}

	/* --- The message of the 1-D build, which does not know the file
		   (the descriptor of rhSetAtmos has none) -- ---------------- */

	if (gp->topology == ONE_D_PLANE)
		Message(rh, "\n -- reading input file: %s\n\n", rh->options->input.atmos_input);

	/* --- Build: rh->atmos and the grid (freed first, as the
		   readers did) -- ----------------------------------------- */

	status = gp->build_atmos(rh, &ad, ctx);
	freeAtmosData(rh, &ad);
	if (status != RH_OK) {
		atmosReaderClose(ctx);
		return status;
	}
	if ((status = stageTimer(rh, 2, STAGE_POLL, "Read Atmosphere")) != RH_OK) {
		atmosReaderClose(ctx);
		return status;
	}

	/* --- The NON_ICE file, for this atmosphere (Q-74 b) -- ---------- */

	return parseNonIce(rh);
}
/* ------- end ---------------------------- rhReadAtmosphere.c ------ */

/* ------- begin -------------------------- rhReadBoundary.c -------- */

rh_status rhReadBoundary(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx)
{
	BoundaryData bd;
	int          Nspect = rh->model->spectrum.Nspect;
	rh_status    status;

	memset(&bd, 0, sizeof(bd));
	switch (gp->topology) {
	case ONE_D_PLANE:
		status = RH_OK;
		if (ctx->plan.top) {
			Message(rh, "\n -- reading irradiance input file: %s\n\n",
					rh->options->input.Itop);
			status = parseBoundary1D(rh, Nspect, rh->model->rays.Nrays, &bd);
		}
		break;
	case TWO_D_PLANE:
		status = parseBoundary2D(rh, ctx, Nspect, &bd);
		break;
	case THREE_D_PLANE:
		status = parseBoundary3D(rh, ctx, Nspect, &bd);
		break;
	default:
		return Fail(rh, RH_E_INPUT, "rhReadBoundary", "No boundary reader for topology %d", (int) gp->topology);
	}
	if (status != RH_OK) return status;

	status = gp->assign_boundary(rh, &bd);
	freeBoundaryData(rh, &bd); /* what the geometry did not adopt */
	return status;
}
/* ------- end ---------------------------- rhReadBoundary.c -------- */
