/* ------- file: -------------------------- program.c ---------------

	   What the programs call of the 3-D Cartesian geometry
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

const GeometryProgram geometryProgram3D = {.name           = "3-D Cartesian",
										   .topology       = THREE_D_PLANE,
										   .ops            = &geometryOps3D,
										   .geometry_size  = sizeof(Geometry),
										   .grid_size      = sizeof(Grid),
										   .link_geometry  = linkGeometry_3D,
										   .init_rays      = initRays_3D,
										   .read_atmos     = readAtmos_3D,
										   .Bproject       = Bproject_3D,
										   .fill_mesh      = fillMesh_3D,
										   .get_boundary   = getBoundary_3D,
										   .convert_scales = NULL,
										   .write_geometry = writeGeometry_3D,
										   .write_flux     = writeFlux_3D,
										   .free_geometry  = freeGeometry_3D,
										   .free_grid      = freeGrid_3D};

/* ------- end ---------------------------- program.c --------------- */
