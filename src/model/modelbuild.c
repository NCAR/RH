/* ------- file: -------------------------- modelbuild.c ------------

	   rhModelBuildBegin and rhModelBuildEnd (modelbuild.h, Q-87 a):
	   the calls of run.c around the atmosphere of a run, in its order.

	   --------------------------                      ----------RH-- */

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "error.h"
#include "state.h"
#include "geometryprogram.h"
#include "modelbuild.h"

/* ------- begin -------------------------- rhModelBuildBegin.c ----- */

rh_status rhModelBuildBegin(RHState *rh)
{
	const GeometryProgram *gp = rh->solver->gprog;

	if (gp == NULL)
		return Fail(rh, RH_E_STATE, "rhModelBuildBegin", "No geometry is selected for the state (rhSelectGeometry)");
	RH_TRY(gp->init_rays(rh));
	return readAbundance(rh);
}
/* ------- end ---------------------------- rhModelBuildBegin.c ----- */

/* ------- begin -------------------------- rhModelBuildEnd.c ------- */

rh_status rhModelBuildEnd(RHState *rh)
{
	RH_TRY(readAtomicModels(rh));
	RH_TRY(readMolecularModels(rh));
	RH_TRY(SortLambda(rh));
	RH_TRY(buildBackgroundLines(rh));
	rh->model->built = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- rhModelBuildEnd.c ------- */
