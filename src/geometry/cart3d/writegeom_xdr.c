/* ------- file: -------------------------- writegeom_xdr.c ---------

	   Version:       rh2.0, 3-D Cartesian
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Dec 13 1996

	   --------------------------                      ----------RH-- */

/* --- Writes geometry data for 3-D Cartesian version to output file.
	   XDR (external data representation) version. --  -------------- */

#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeGeometry.c --------- */

rh_status writeGeometry_3D(RHState *rh, Geometry *geometry)
{
	const char routineName[] = "writeGeometry";
	char       path[OUTPUT_PATH_LENGTH];

	int result, Nrays = geometry->rays->Nrays,
				Nspace = (geometry->grid->Nx * geometry->grid->Ny * geometry->grid->Nz);
	FILE *fp_out;
	XDR   xdrs;

	if (!strcmp(rh->options->input.geometry_output, "none")) return RH_OK;

	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.geometry_output, path, sizeof(path)));
	if ((fp_out = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s",
					path);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	result = xdr_enum(&xdrs, (enum_t *) &rh->model->topology);
	result &= xdr_int(&xdrs, &geometry->rays->Nrays);
	result &= xdr_int(&xdrs, &geometry->grid->Nx);
	result &= xdr_int(&xdrs, &geometry->grid->Ny);
	result &= xdr_int(&xdrs, &geometry->grid->Nz);
	result &= xdr_enum(&xdrs, (enum_t *) &rh->model->rays.angleSet.set);

	result &= xdr_vector(&xdrs, (char *) geometry->rays->mux, Nrays,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->rays->muy, Nrays,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->rays->wmu, Nrays,
						 sizeof(double), (xdrproc_t) rh_xdr_double);

	result &= xdr_double(&xdrs, &geometry->grid->dx);
	result &= xdr_double(&xdrs, &geometry->grid->dy);
	result &= xdr_vector(&xdrs, (char *) geometry->grid->z, geometry->grid->Nz,
						 sizeof(double), (xdrproc_t) rh_xdr_double);

	result &= xdr_vector(&xdrs, (char *) geometry->grid->vx, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->grid->vy, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->grid->vz, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		xdr_destroy(&xdrs);
		fclose(fp_out);
		return Fail(rh, RH_E_DATA, routineName, "Unable to write geometry to file %s", path);
	}

	xdr_destroy(&xdrs);
	fclose(fp_out);
	return RH_OK;
}
/* ------- end ---------------------------- writeGeometry.c --------- */
