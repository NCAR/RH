/* ------- file: -------------------------- geomwriters.h ----------

	   The output files of the geometries (rh_io, Q-78 b): the HDF5 parts
	   of the geometry, the reader of the geometry.out of a keyword run,
	   and the ASCII table of the 1-D ray mode. The writers are per
	   geometry (in rh_io_geom1d, 2d, 3d, with the geometry.h of each:
	   the types of the geometries clash); these choose the geometry from
	   rh->model->topology, as rhSelectGeometry does for the program. The
	   core and the geometry libraries write no file. The XDR writers of
	   geometry.out and flux.out (rhWriteGeometry, rhWriteFlux) are in
	   rh_convert (src/convert/writegeometry.c, with the writers of each
	   geometry in rh_convert_geom1d, 2d, 3d): rh writes no XDR file
	   (Q-123).

	   --------------------------                      ----------RH-- */

#ifndef __GEOMWRITERS_H__
#define __GEOMWRITERS_H__

#include "rh.h"
#include "inputs.h"

/* geometry.out: the geometry of rh->solver->geometry (rh_convert) */
RH_NODISCARD rh_status rhWriteGeometry(RHState *rh);

/* The relative difference up to which the checks of rh-convert --to-state/--to-result take numbers read from an old run's
   files to be those the inputs give (B-150): the files are XDR, and two machines compute the last bits differently */
#define RH_CONVERT_RTOL 1e-12

/* geometry.out of an earlier 1-D run (Q-107): *same says whether its rays are the model's (to a relative rtol; *maxRel, if not
   NULL, is raised to the largest relative difference of them); with overlay the depth scales and the
   velocity of the file replace the grid's. RH_OK and *same TRUE, nothing done, in 2-D and 3-D (whose geometry.out holds nothing
   the solve changes: the caller compares it with what rhWriteGeometry writes) */
RH_NODISCARD rh_status rhReadGeometryOut(RHState *rh, const char *path, bool_t overlay, double rtol,
                                         double *maxRel, bool_t *same);

/* flux.out: the radiative flux in the z-direction, to the file fileName (rh_convert) */
RH_NODISCARD rh_status rhWriteFlux(RHState *rh, char *fileName);

/* spectrum_<muz>.asc: the ASCII table of the ray (1-D only; RH_OK, and no
   file, in the other geometries) */
RH_NODISCARD rh_status rhWriteRayTable(RHState *rh, const RayOptions *ray);

#endif /* !__GEOMWRITERS_H__ */

/* ------- end ---------------------------- geomwriters.h ----------- */
