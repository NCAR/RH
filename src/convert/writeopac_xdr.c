/* ------- file: -------------------------- writeopac_xdr.c ---------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri May 15 03:09:38 2009 --

	   --------------------------                      ----------RH-- */

/* --- Writes opacity and emissivity of active set of transitions for
	   each wavelength in the spectrum to file. If atmos.moving == TRUE
	   only write the quantities for the upward ray to file.

	   Write the record structure of the output file to a separate file
	   (ASRS_DOT_OUT). The record structure is an integer array of size
	   Nspect in a static atmosphere and Nspect * Nrays otherwise.
	   Whenever a wavelength has no overlap with an active transition
	   the record number for that wavelength is set to -1;

	   XDR (external data representation) version. The records come from
	   the pass of the opacities of src/io/opacitystream.c (Q-123: this
	   writer is in rh_convert; rh writes no XDR file). --  ----------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"
#include "h5writers.h"

#define ASRS_DOT_OUT "asrs.out"

/* ------- begin -------------------------- writeOpacity.c ---------- */

typedef struct {
	XDR *xdrs;
	int  Nspace;
} XdrSink;

static bool_t xdrSink(void *ctx, const double *chi, const double *eta)
{
	XdrSink *k      = (XdrSink *) ctx;
	bool_t   result = TRUE;

	result &= xdr_vector(k->xdrs, (char *) chi, k->Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(k->xdrs, (char *) eta, k->Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
	return result;
}

rh_status writeOpacity(RHState *rh)
{
	const char routineName[] = "writeOpacity";

	int       Nspace = rh->atmos->Nspace, *as_rn, Nrecord, Nrec;
	FILE     *fp_out;
	XDR       xdrs;
	XdrSink   sink;
	rh_status status;
	char      path[OUTPUT_PATH_LENGTH];

	if (!strcmp(rh->options->input.opac_output, "none")) return RH_OK;

	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.opac_output, path, sizeof(path)));
	if ((fp_out = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	RH_TRY_GOTO(status, failed, rhOpacityCount(rh, &Nrecord, &Nrec));
	as_rn = (int *) mallocOrAbort((size_t) (Nrecord > 0 ? Nrecord : 1) * sizeof(int));

	sink.xdrs   = &xdrs;
	sink.Nspace = Nspace;
	status      = rhOpacityStream(rh, xdrSink, &sink, as_rn);
	xdr_destroy(&xdrs);
	fclose(fp_out);
	if (status != RH_OK) {
		free(as_rn);
		return status;
	}

	if ((status = rhOutputPath(rh, routineName, ASRS_DOT_OUT, path, sizeof(path))) != RH_OK) {
		free(as_rn);
		return status;
	}
	if ((fp_out = fopen(path, "w")) == NULL) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
		free(as_rn);
		return status;
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	status = RH_OK;
	if (!xdr_vector(&xdrs, (char *) as_rn, Nrecord, sizeof(int), (xdrproc_t) rh_xdr_int)) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write record numbers to file %s",
					  path);
	}
	free(as_rn);
	xdr_destroy(&xdrs);
	fclose(fp_out);
	return status;

failed:
	xdr_destroy(&xdrs);
	fclose(fp_out);
	return status;
}
/* ------- end ---------------------------- writeOpacity.c ---------- */
