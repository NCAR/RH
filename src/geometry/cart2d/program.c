/* ------- file: -------------------------- program.c ---------------

	   What the programs call of the 2-D Cartesian geometry
	   (geometryprogram.h, Q-73), and its operations for the core
	   (formal.c).
	   --                                              -------------- */

#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "state.h"
#include "geometryops.h"
#include "geometryprogram.h"

const GeometryProgram geometryProgram2D = {.name           = "2-D Cartesian",
										   .topology       = TWO_D_PLANE,
										   .ops            = &geometryOps2D,
										   .geometry_size  = sizeof(Geometry),
										   .grid_size      = sizeof(Grid),
										   .link_geometry  = linkGeometry_2D,
										   .init_rays      = initRays_2D,
										   .read_atmos     = readAtmos_2D,
										   .Bproject       = Bproject_2D,
										   .fill_mesh      = fillMesh_2D,
										   .get_boundary   = getBoundary_2D,
										   .convert_scales = NULL,
										   .write_geometry = writeGeometry_2D,
										   .write_flux     = writeFlux_2D,
										   .free_geometry  = freeGeometry_2D,
										   .free_grid      = freeGrid_2D};

/* ------- end ---------------------------- program.c --------------- */
