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

/* --- Ray mode: one column, the file is named by muz, which heads it;
	   and the ASCII table of 1-D -- ------------------------------ */

#define ASCII_SPECTRUM_FILE "spectrum_%4.2f.asc"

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

static rh_status writeRayTable_1D(RHState *rh, const RayOptions *ray)
{
	const char *who = (rh->commandline.program) ? rh->commandline.program : "writeRayTable";
	char        ascFilename[64];
	FILE       *fp_out_asc;
	int         la;

	snprintf(ascFilename, sizeof(ascFilename), ASCII_SPECTRUM_FILE, ray->muz);
	if ((fp_out_asc = fopen(ascFilename, "w")) == NULL)
		return Fail(rh, RH_E_DATA, who, "Unable to open output file %s", ascFilename);
	fprintf(fp_out_asc, "%d\n", rh->model.spectrum.Nspect);

	if (rh->atmos.Stokes || rh->model.input.backgr_pol) {
		for (la = 0; la < rh->model.spectrum.Nspect; la++) {
			fprintf(fp_out_asc, "%15.6lg %12.5lg %12.5lg %12.5lg %12.5lg\n", rh->model.spectrum.lambda[la],
					rh->solver.radiation.I[0][la], rh->solver.radiation.Stokes_Q[0][la],
					rh->solver.radiation.Stokes_U[0][la], rh->solver.radiation.Stokes_V[0][la]);
		}
	} else {
		for (la = 0; la < rh->model.spectrum.Nspect; la++) {
			fprintf(fp_out_asc, "%15.6lg %12.5lg %12.5lg %12.5lg %12.5lg\n", rh->model.spectrum.lambda[la],
					rh->solver.radiation.I[0][la], 0.0, 0.0, 0.0);
		}
	}
	fclose(fp_out_asc);
	return RH_OK;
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
										   .write_geometry      = writeGeometry_1D,
										   .write_flux          = writeFlux_1D,
										   .free_geometry       = freeGeometry_1D,
										   .free_grid           = freeGrid_1D,
										   .ray_reads_boundary  = TRUE,
										   .ray_columns         = rayColumns_1D,
										   .ray_file_name       = rayFileName_1D,
										   .ray_header          = rayHeader_1D,
										   .write_ray_table     = writeRayTable_1D};

/* ------- end ---------------------------- program.c --------------- */
