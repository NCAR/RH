/* ------- file: -------------------------- select1d.c --------------
	   The geometry of a run from its topology (select.c), for librh.so
	   (Q-87 c): the API is 1-D only, so the shared library has the
	   plane-parallel geometry and not the other two. The programs link
	   select.c.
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

	const GeometryProgram *gp = (rh->model->topology == ONE_D_PLANE) ? &geometryProgram1D : NULL;

	rh->ops           = (gp) ? gp->ops : NULL;
	rh->solver->gprog = gp;
	if (program) *program = gp;
	if (gp == NULL) {
		return Fail(rh, RH_E_INPUT, routineName, "No geometry for topology %d in the shared library (1-D only)",
					(int) rh->model->topology);
	}
	return RH_OK;
}
/* ------- end ---------------------------- select1d.c -------------- */
