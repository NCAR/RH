/* ------- file: -------------------------- program.c ---------------

	   What the programs call of the 1-D plane-parallel geometry
	   (geometryprogram.h, Q-73), and its operations for the core
	   (formal.c).
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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
	rh->solver->geometry->grid->scale = COLUMN_MASS;
	return convertScales(rh, rh->solver->geometry);
}

/* --- The depth scale of a hydrostatic main run, for the ray state of that
	   run (Q-80 a): its column mass, as rescaleColumnMass_1D leaves the
	   main's, and the scale COLUMN_MASS, from which convertScales makes the
	   others -- ----------------------------------------------------- */

static rh_status adoptColumnMass_1D(RHState *to, const double *cmass)
{
	Grid *gto = to->atmos->grid;

	if (cmass == NULL || gto->cmass == NULL) return Fail(to, RH_E_STATE, "adoptColumnMass", "There is no column mass to adopt");
	memcpy(gto->cmass, cmass, (size_t) gto->Ndep * sizeof(double));
	gto->scale = COLUMN_MASS;
	return RH_OK;
}

static rh_status adoptDepthScale_1D(RHState *to, const RHState *from)
{
	const Grid *gfrom = from->atmos->grid;
	Grid       *gto   = to->atmos->grid;

	if (gfrom->Ndep != gto->Ndep || gfrom->cmass == NULL || gto->cmass == NULL)
		return Fail(to, RH_E_STATE, "adoptDepthScale",
					"The depth scale of the main run (%d points) does not fit that of the ray state (%d points)",
					gfrom->Ndep, gto->Ndep);
	return adoptColumnMass_1D(to, gfrom->cmass);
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

static int velocities_1D(RHState *rh, const double *v[3])
{
	v[0] = rh->atmos->grid->vel;
	return 1;
}

static int depthScales_1D(const RHState *rh, const double **height, const double **tau_ref)
{
	*height  = rh->atmos->grid->height;
	*tau_ref = rh->atmos->grid->tau_ref;
	return rh->atmos->grid->Ndep;
}

static int columnMass_1D(const RHState *rh, const double **cmass)
{
	*cmass = rh->atmos->grid->cmass;
	return (*cmass != NULL) ? rh->atmos->grid->Ndep : 0;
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
										   .adopt_depth_scale   = adoptDepthScale_1D,
										   .adopt_column_mass   = adoptColumnMass_1D,
										   .free_geometry       = freeGeometry_1D,
										   .free_grid           = freeGrid_1D,
										   .velocities          = velocities_1D,
										   .depth_scales        = depthScales_1D,
										   .column_mass         = columnMass_1D,
										   .ray_columns         = rayColumns_1D,
										   .ray_file_name       = rayFileName_1D,
										   .ray_header          = rayHeader_1D};

/* ------- end ---------------------------- program.c --------------- */
