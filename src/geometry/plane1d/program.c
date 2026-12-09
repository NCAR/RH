/* ------- file: -------------------------- program.c ---------------

	   What the programs call of the 1-D plane-parallel geometry
	   (geometryprogram.h, Q-73), and its operations for the core
	   (formal.c).
	   --                                              -------------- */

#include <stdio.h>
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

/* --- Ray mode: one column, the file is named by muz, which heads it
	   (the ASCII table of 1-D is written by rh_io, writeraytable.c) -- */

static int rayColumns_1D(RHState *rh)
{
	(void) rh;
	return 1;
}

static void rayFileName_1D(const RayOptions *ray, char *name, size_t size)
{
	snprintf(name, size, "spectrum_%4.2f", ray->muz);
}

static int rayHeader_1D(const RayOptions *ray, double value[2])
{
	value[0] = ray->muz;
	return 1;
}

const GeometryProgram geometryProgram1D = {.name                = "1-D plane-parallel",
										   .topology            = ONE_D_PLANE,
										   .ops                 = &geometryOps1D,
										   .geometry_size       = sizeof(Geometry),
										   .grid_size           = sizeof(Grid),
										   .link_geometry       = linkGeometry_1D,
										   .init_rays           = initRays_1D,
										   .build_atmos         = buildAtmos_1D,
										   .Bproject            = Bproject_1D,
										   .fill_mesh           = NULL,
										   .assign_boundary     = assignBoundary_1D,
										   .convert_scales      = convertScales,
										   .rescale_column_mass = rescaleColumnMass_1D,
										   .free_geometry       = freeGeometry_1D,
										   .free_grid           = freeGrid_1D,
										   .ray_reads_boundary  = TRUE,
										   .ray_columns         = rayColumns_1D,
										   .ray_file_name       = rayFileName_1D,
										   .ray_header          = rayHeader_1D};

/* ------- end ---------------------------- program.c --------------- */
