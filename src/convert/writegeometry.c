/* ------- file: -------------------------- writegeometry.c ---------

	   The XDR writers of the geometries by topology (geometry.out and
	   flux.out of a keyword run; rh_convert since Q-123, as the rest of
	   the XDR writers: rh writes HDF5 only). rh-convert --to-state
	   writes them to a temporary file to compare them with the files of
	   the old run (tostateresult.c). The writers of each geometry are
	   src/geometry/<dir>/writegeom_xdr.c and writeflux_xdr.c. Includes
	   none of the geometry.h of the geometries (their types clash): the
	   writers are declared here with the type of the state's pointer to
	   the geometry, which is what they take.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>

#include "rh.h"
#include "error.h"
#include "state.h"
#include "geomwriters.h"

struct Geometry;

RH_NODISCARD rh_status writeGeometry_1D(RHState *rh, struct Geometry *geometry);
RH_NODISCARD rh_status writeGeometry_2D(RHState *rh, struct Geometry *geometry);
RH_NODISCARD rh_status writeGeometry_3D(RHState *rh, struct Geometry *geometry);
RH_NODISCARD rh_status writeFlux_1D(RHState *rh, char *fileName);
RH_NODISCARD rh_status writeFlux_2D(RHState *rh, char *fileName);
RH_NODISCARD rh_status writeFlux_3D(RHState *rh, char *fileName);

static rh_status noGeometry(RHState *rh, const char *who)
{
	return Fail(rh, RH_E_INPUT, who, "No geometry for topology %d", (int) rh->model->topology);
}

/* ------- begin -------------------------- rhWriteGeometry.c ------ */

rh_status rhWriteGeometry(RHState *rh)
{
	switch (rh->model->topology) {
	case ONE_D_PLANE:
		return writeGeometry_1D(rh, rh->solver->geometry);
	case TWO_D_PLANE:
		return writeGeometry_2D(rh, rh->solver->geometry);
	case THREE_D_PLANE:
		return writeGeometry_3D(rh, rh->solver->geometry);
	default:
		return noGeometry(rh, "rhWriteGeometry");
	}
}
/* ------- end ---------------------------- rhWriteGeometry.c ------ */

/* ------- begin -------------------------- rhWriteFlux.c ---------- */

rh_status rhWriteFlux(RHState *rh, char *fileName)
{
	switch (rh->model->topology) {
	case ONE_D_PLANE:
		return writeFlux_1D(rh, fileName);
	case TWO_D_PLANE:
		return writeFlux_2D(rh, fileName);
	case THREE_D_PLANE:
		return writeFlux_3D(rh, fileName);
	default:
		return noGeometry(rh, "rhWriteFlux");
	}
}
/* ------- end ---------------------------- rhWriteFlux.c ---------- */
