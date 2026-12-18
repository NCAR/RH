/* ------- file: -------------------------- program.c ---------------

	   What the programs call of the 2-D Cartesian geometry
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

/* --- Ray mode: the columns of the atmosphere, the file is named by
	   mux and muz, which head it -- ------------------------------ */

static int rayColumns_2D(RHState *rh)
{
	return rh->atmos->N[0];
}

static void rayFileName_2D(const RayOptions *ray, char *name, size_t size)
{
	snprintf(name, size, (ray->mux >= 0.0) ? "spectrum_%4.2f_%4.2f" : "spectrum_%5.2f_%4.2f", ray->mux, ray->muz);
}

static int rayHeader_2D(const RayOptions *ray, double value[2])
{
	value[0] = ray->mux;
	value[1] = ray->muz;
	return 2;
}

static int velocities_2D(RHState *rh, const double *v[3])
{
	v[0] = rh->atmos->grid->vx;
	v[1] = rh->atmos->grid->vz;
	return 2;
}

const GeometryProgram geometryProgram2D = {.name               = "2-D Cartesian",
										   .topology           = TWO_D_PLANE,
										   .ops                = &geometryOps2D,
										   .geometry_size      = sizeof(Geometry),
										   .grid_size          = sizeof(Grid),
										   .link_geometry      = linkGeometry_2D,
										   .init_rays          = initRays_2D,
										   .build_atmos        = buildAtmos_2D,
										   .Bproject           = Bproject_2D,
										   .fill_mesh          = fillMesh_2D,
										   .assign_boundary    = assignBoundary_2D,
										   .convert_scales     = NULL,
										   .free_geometry      = freeGeometry_2D,
										   .free_grid          = freeGrid_2D,
										   .velocities         = velocities_2D,
										   .ray_reads_boundary = TRUE,
										   .ray_columns        = rayColumns_2D,
										   .ray_file_name      = rayFileName_2D,
										   .ray_header         = rayHeader_2D};

/* ------- end ---------------------------- program.c --------------- */
