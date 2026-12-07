/* ------- file: -------------------------- program.c ---------------

	   What the programs call of the 1-D plane-parallel geometry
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

/* --- The depth scale of a hydrostatic run goes to the column mass
	   for the output -- ----------------------------------------- */

static rh_status rescaleColumnMass_1D(RHState *rh)
{
	rh->solver.geometry->grid->scale = COLUMN_MASS;
	return convertScales(rh, rh->solver.geometry);
}

const GeometryProgram geometryProgram1D = {.name                = "1-D plane-parallel",
										   .topology            = ONE_D_PLANE,
										   .ops                 = &geometryOps1D,
										   .geometry_size       = sizeof(Geometry),
										   .grid_size           = sizeof(Grid),
										   .link_geometry       = linkGeometry_1D,
										   .init_rays           = initRays_1D,
										   .read_atmos          = MULTIatmos,
										   .Bproject            = Bproject_1D,
										   .fill_mesh           = NULL,
										   .get_boundary        = getBoundary_1D,
										   .convert_scales      = convertScales,
										   .rescale_column_mass = rescaleColumnMass_1D,
										   .write_geometry      = writeGeometry_1D,
										   .write_flux          = writeFlux_1D,
										   .free_geometry       = freeGeometry_1D,
										   .free_grid           = freeGrid_1D};

/* ------- end ---------------------------- program.c --------------- */
