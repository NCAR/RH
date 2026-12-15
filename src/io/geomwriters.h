/* ------- file: -------------------------- geomwriters.h ----------

	   The output files of the geometries (rh_io, Q-78 b): geometry.out,
	   flux.out and the ASCII table of the 1-D ray mode. The writers are
	   per geometry (writeGeometry_1D, writeFlux_2D, ... in
	   rh_io_geom1d, 2d, 3d, with the geometry.h of each: the types of
	   the geometries clash); these three choose the geometry from
	   rh->model->topology, as rhSelectGeometry does for the program. The
	   core and the geometry libraries write no file.

	   --------------------------                      ----------RH-- */

#ifndef __GEOMWRITERS_H__
#define __GEOMWRITERS_H__

#include "rh.h"
#include "inputs.h"

/* geometry.out: the geometry of rh->solver->geometry */
RH_NODISCARD rh_status rhWriteGeometry(RHState *rh);

/* geometry.out of an earlier 1-D run (Q-107): *same says whether its rays are the model's; with overlay the depth scales and the
   velocity of the file replace the grid's. RH_OK and *same TRUE, nothing done, in 2-D and 3-D (whose geometry.out holds nothing
   the solve changes: the caller compares it with what rhWriteGeometry writes) */
RH_NODISCARD rh_status rhReadGeometryOut(RHState *rh, const char *path, bool_t overlay, bool_t *same);

/* flux.out: the radiative flux in the z-direction, to the file fileName */
RH_NODISCARD rh_status rhWriteFlux(RHState *rh, char *fileName);

/* spectrum_<muz>.asc: the ASCII table of the ray (1-D only; RH_OK, and no
   file, in the other geometries) */
RH_NODISCARD rh_status rhWriteRayTable(RHState *rh, const RayOptions *ray);

#endif /* !__GEOMWRITERS_H__ */

/* ------- end ---------------------------- geomwriters.h ----------- */
