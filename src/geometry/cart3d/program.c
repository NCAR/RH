/* ------- file: -------------------------- program.c ---------------

	   What the programs call of the 3-D Cartesian geometry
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

/* --- Ray mode: the columns of the plane, the file is named by mux
	   and muy, which head it. The 3-D solveray did not read the
	   boundary condition (B-102); ray_reads_boundary keeps that -- - */

static int rayColumns_3D(RHState *rh)
{
	return rh->solver->geometry->grid->Nplane;
}

static void rayFileName_3D(const RayOptions *ray, char *name, size_t size)
{
	snprintf(name, size, "spectrum_%*.2f_%*.2f", (ray->mux < 0.0) ? 5 : 4, ray->mux, (ray->muy < 0.0) ? 5 : 4,
			 ray->muy);
}

static int rayHeader_3D(const RayOptions *ray, double value[2])
{
	value[0] = ray->mux;
	value[1] = ray->muy;
	return 2;
}

static int velocities_3D(RHState *rh, const double *v[3])
{
	v[0] = rh->atmos->grid->vx;
	v[1] = rh->atmos->grid->vy;
	v[2] = rh->atmos->grid->vz;
	return 3;
}

const GeometryProgram geometryProgram3D = {.name               = "3-D Cartesian",
										   .topology           = THREE_D_PLANE,
										   .ops                = &geometryOps3D,
										   .geometry_size      = sizeof(Geometry),
										   .grid_size          = sizeof(Grid),
										   .link_geometry      = linkGeometry_3D,
										   .init_rays          = initRays_3D,
										   .build_atmos        = buildAtmos_3D,
										   .Bproject           = Bproject_3D,
										   .fill_mesh          = fillMesh_3D,
										   .assign_boundary    = assignBoundary_3D,
										   .convert_scales     = NULL,
										   .free_geometry      = freeGeometry_3D,
										   .free_grid          = freeGrid_3D,
										   .velocities         = velocities_3D,
										   .ray_reads_boundary = FALSE,
										   .ray_columns        = rayColumns_3D,
										   .ray_file_name      = rayFileName_3D,
										   .ray_header         = rayHeader_3D};

/* ------- end ---------------------------- program.c --------------- */
