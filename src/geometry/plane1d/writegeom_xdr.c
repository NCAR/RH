/* ------- file: -------------------------- writegeom_xdr.c ---------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Jan 26 17:34:29 2000 --

	   --------------------------                      ----------RH-- */

/* --- Writes geometry data for 1-D plane-parallel version to output.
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

rh_status writeGeometry_1D(RHState *rh, Geometry *geometry)
{
	const char routineName[] = "writeGeometry";
	char       path[OUTPUT_PATH_LENGTH];

	bool_t result      = TRUE;
	int    theTopology = (int) rh->model->topology;
	FILE  *fp_out;
	XDR    xdrs;

	if (!strcmp(rh->options->input.geometry_output, "none")) return RH_OK;

	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.geometry_output, path, sizeof(path)));
	if ((fp_out = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s",
					path);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	result &= xdr_int(&xdrs, &theTopology);
	result &= xdr_int(&xdrs, &geometry->rays->Nrays);
	result &= xdr_int(&xdrs, &geometry->grid->Ndep);

	result &= xdr_vector(&xdrs, (char *) geometry->rays->muz, geometry->rays->Nrays,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->rays->wmu, geometry->rays->Nrays,
						 sizeof(double), (xdrproc_t) rh_xdr_double);

	result &= xdr_vector(&xdrs, (char *) geometry->grid->height, geometry->grid->Ndep,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->grid->cmass, geometry->grid->Ndep,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->grid->tau_ref, geometry->grid->Ndep,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->grid->vel, geometry->grid->Ndep,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		xdr_destroy(&xdrs);
		fclose(fp_out);
		return Fail(rh, RH_E_DATA, routineName, "Unable to write geometry to file %s",
					path);
	}

	xdr_destroy(&xdrs);
	fclose(fp_out);
	return RH_OK;
}
/* ------- end ---------------------------- writeGeometry.c --------- */
