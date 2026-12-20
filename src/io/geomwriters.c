/* ------- file: -------------------------- geomwriters.c ----------

	   The writers of the geometries by topology (geomwriters.h, rh_io,
	   Q-78 b). Includes none of the geometry.h of the geometries (their
	   types clash): the writers are declared here with the type of the
	   state's pointer to the geometry, which is what they take.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>

#include "rh.h"
#include "error.h"
#include "state.h"
#include "geomwriters.h"
#include "h5writers.h"

struct Geometry;

RH_NODISCARD rh_status readGeometry_1D(RHState *rh, struct Geometry *geometry, const char *path, bool_t overlay, double rtol, double *maxRel, bool_t *same);
RH_NODISCARD rh_status writeRayTable_1D(RHState *rh, const RayOptions *ray);

/* result.h5 (Q-99): the parts of the geometry (h5result.c of each) */
void h5Coordinates_1D(RHState *rh, struct Geometry *geometry, H5Out *out);
void h5Coordinates_2D(RHState *rh, struct Geometry *geometry, H5Out *out);
void h5Coordinates_3D(RHState *rh, struct Geometry *geometry, H5Out *out);
void h5ResultGeometry_1D(RHState *rh, struct Geometry *geometry, H5Out *out);
void h5ResultGeometry_2D(RHState *rh, struct Geometry *geometry, H5Out *out);
void h5ResultGeometry_3D(RHState *rh, struct Geometry *geometry, H5Out *out);
void h5StateGeometry_1D(RHState *rh, struct Geometry *geometry, H5Out *out);
void h5ResultFlux_1D(RHState *rh, H5Out *out);
void h5ResultFlux_2D(RHState *rh, H5Out *out);
void h5ResultFlux_3D(RHState *rh, H5Out *out);

rh_status rhReadGeometryOut(RHState *rh, const char *path, bool_t overlay, double rtol, double *maxRel, bool_t *same)
{
	*same = TRUE;
	if (rh->model->topology != ONE_D_PLANE) return RH_OK;
	return readGeometry_1D(rh, rh->solver->geometry, path, overlay, rtol, maxRel, same);
}

/* ------- begin -------------------------- rhResultH5.c ---------- */

void rhCoordinatesH5(RHState *rh, H5Out *out)
{
	switch (rh->model->topology) {
	case ONE_D_PLANE:
		h5Coordinates_1D(rh, rh->solver->geometry, out);
		break;
	case TWO_D_PLANE:
		h5Coordinates_2D(rh, rh->solver->geometry, out);
		break;
	case THREE_D_PLANE:
		h5Coordinates_3D(rh, rh->solver->geometry, out);
		break;
	default:
		break;
	}
}

void rhResultGeometryH5(RHState *rh, H5Out *out)
{
	switch (rh->model->topology) {
	case ONE_D_PLANE:
		h5ResultGeometry_1D(rh, rh->solver->geometry, out);
		break;
	case TWO_D_PLANE:
		h5ResultGeometry_2D(rh, rh->solver->geometry, out);
		break;
	case THREE_D_PLANE:
		h5ResultGeometry_3D(rh, rh->solver->geometry, out);
		break;
	default:
		break; /* (rhWriteResultH5 is not called for another topology: the sphere has no writer) */
	}
}

void rhStateGeometryH5(RHState *rh, H5Out *out)
{
	if (rh->model->topology == ONE_D_PLANE) h5StateGeometry_1D(rh, rh->solver->geometry, out);
}

void rhResultFluxH5(RHState *rh, H5Out *out)
{
	switch (rh->model->topology) {
	case ONE_D_PLANE:
		h5ResultFlux_1D(rh, out);
		break;
	case TWO_D_PLANE:
		h5ResultFlux_2D(rh, out);
		break;
	case THREE_D_PLANE:
		h5ResultFlux_3D(rh, out);
		break;
	default:
		break;
	}
}
/* ------- end ---------------------------- rhResultH5.c ---------- */

/* ------- begin -------------------------- rhWriteRayTable.c ------ */

rh_status rhWriteRayTable(RHState *rh, const RayOptions *ray)
{
	/* --- Only the 1-D ray mode has a table -- ----------------------- */

	if (rh->model->topology != ONE_D_PLANE) return RH_OK;
	return writeRayTable_1D(rh, ray);
}
/* ------- end ---------------------------- rhWriteRayTable.c ------ */
