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

/* flux.out: the radiative flux in the z-direction, to the file fileName */
RH_NODISCARD rh_status rhWriteFlux(RHState *rh, char *fileName);

/* spectrum_<muz>.asc: the ASCII table of the ray (1-D only; RH_OK, and no
   file, in the other geometries) */
RH_NODISCARD rh_status rhWriteRayTable(RHState *rh, const RayOptions *ray);

#endif /* !__GEOMWRITERS_H__ */

/* ------- end ---------------------------- geomwriters.h ----------- */
