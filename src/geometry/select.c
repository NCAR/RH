/* ------- file: -------------------------- select.c ----------------

	   The geometry of a run from its topology (Q-73): rh->ops for
	   the core and the GeometryProgram for the program. Includes
	   none of the geometry.h of the geometries (their types clash),
	   only the tables.
	   --                                              -------------- */

#include <stdlib.h>

#include "rh.h"
#include "error.h"
#include "state.h"
#include "spectrum.h"
#include "geometryops.h"
#include "geometryprogram.h"

rh_status rhSelectGeometry(RHState *rh, const GeometryProgram **program)
{
	const char routineName[] = "rhSelectGeometry";

	const GeometryProgram *gp = NULL;

	switch (rh->model->topology) {
	case ONE_D_PLANE:
		gp = &geometryProgram1D;
		break;
	case TWO_D_PLANE:
		gp = &geometryProgram2D;
		break;
	case THREE_D_PLANE:
		gp = &geometryProgram3D;
		break;
	default:
		break;
	}
	rh->ops           = (gp) ? gp->ops : NULL;
	rh->solver->gprog = gp;
	if (program) *program = gp;
	if (gp == NULL) {
		return Fail(rh, RH_E_INPUT, routineName,
					"No geometry for topology %d", (int) rh->model->topology);
	}
	return RH_OK;
}
/* ------- end ---------------------------- select.c ---------------- */
