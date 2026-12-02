/* ------- file: -------------------------- readb_xdr.c -------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Jan 19 16:51:09 2012 --

	   --------------------------                      ----------RH-- */

/* --- Reads the atmospheric magnetic field.
	   XDR (external data representation) version. --  -------------- */

/* --- Read the absolute value of the magnetic field, and the angles
	   gamma (the angle of the field with the normal direction to the
	   atmosphere) and chi (the angle of the field with the positive
	   x-axis, measured counter-clockwise).

 Note: Magnetic field strength should be given in Tesla (1 T = 10^4 Gauss)
	   Angles should be given in radians.

	   --                                              -------------- */

#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- readB.c ----------------- */

rh_status readB(RHState *rh, bool_t *stokes)
{
	const char routineName[] = "readB";

	bool_t    result = TRUE;
	size_t    recordsize;
	FILE     *fp_stokes;
	XDR       xdrs;
	rh_status status;

	/* --- *stokes: whether a magnetic field was read -- -------------- */

	*stokes = FALSE;
	if (!strcmp(rh->model.input.Stokes_input, "none")) return RH_OK;

	if ((fp_stokes = fopen(rh->model.input.Stokes_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->model.input.Stokes_input);
	}

	rh->atmos.B       = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
	rh->atmos.gamma_B = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
	rh->atmos.chi_B   = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));

	if (rh->model.input.xdr_endian) {
		xdrstdio_create(&xdrs, fp_stokes, XDR_DECODE);

		result &= xdr_vector(&xdrs, (char *) rh->atmos.B, rh->atmos.Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) rh->atmos.gamma_B, rh->atmos.Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) rh->atmos.chi_B, rh->atmos.Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);

		xdr_destroy(&xdrs);
	} else {
		recordsize = rh->atmos.Nspace;

		result &= (fread(rh->atmos.B, sizeof(double), recordsize,
						 fp_stokes) == recordsize);
		result &= (fread(rh->atmos.gamma_B, sizeof(double), recordsize,
						 fp_stokes) == recordsize);
		result &= (fread(rh->atmos.chi_B, sizeof(double), recordsize,
						 fp_stokes) == recordsize);
	}
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read from input file %s",
					  rh->model.input.Stokes_input);
		fclose(fp_stokes);
		return status;
	}
	fclose(fp_stokes);
	*stokes = result;
	return RH_OK;
}
/* ------- end ---------------------------- readB.c ----------------- */
