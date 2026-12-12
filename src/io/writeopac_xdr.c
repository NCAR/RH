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

	   XDR (external data representation) version. --  -------------- */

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

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- opacityPass.c --------- */

/* --- The opacity and emissivity of the active transitions at the
	   wavelengths that have an active set, as the records of opacity.out
	   and the table of the numbers of the records (asrs.out). sink is
	   called with chi and eta of every record, in the order of the
	   file, and returns whether it worked; as_rn gets the record number
	   (-1: none) of every wavelength, and of every ray when the
	   opacity depends on it. The XDR writer (writeOpacity) and the
	   HDF5 writer (rhOpacityRecords) share this -- ----------------- */

typedef bool_t (*OpacitySink)(void *ctx, const double *chi, const double *eta);

static bool_t angleRecords(RHState *rh)
{
	return rh->atmos->moving || rh->atmos->Stokes || (rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep);
}

static int opacityNrecord(RHState *rh)
{
	return angleRecords(rh) ? rh->model->rays.Nrays * rh->model->spectrum.Nspect : rh->model->spectrum.Nspect;
}

static rh_status opacityPass(RHState *rh, OpacitySink sink, void *ctx, int *as_rn, bool_t *result)
{
	register int nspect, mu;

	bool_t         to_obs, initialize, crosscoupling;
	int            record;
	ActiveSet     *as;
	ActiveBuffers *ab;
	rh_status      status;

	record = -1;
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		as = &rh->model->spectrum.as[nspect];

		if (containsActive(rh, as)) {
			bool_t boundbound, PRD_angle_dep, polarized;

			alloc_as(rh, nspect, crosscoupling = FALSE);
			ab = &rh->solver->opacity.buf[nspect];

			/* --- Check whether current active set includes a bound-bound
				   and/or polarized transition and/or angledependent PRD
				   transition. Otherwise, only angle-independent opacity and
				   source functions are needed --            -------------- */

			boundbound    = containsBoundBound(rh, as);
			PRD_angle_dep = (containsPRDline(rh, as) && rh->options->input.PRD_angle_dep);
			polarized     = containsPolarized(rh, as);

			/* --- Case of angle-dependent opacity and source function -- - */

			if (polarized || PRD_angle_dep || (rh->atmos->moving && boundbound)) {
				for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
					initialize = (mu == 0);
					RH_TRY_GOTO(status, failed_as, Opacity(rh, nspect, mu, to_obs = TRUE, initialize));
					*result &= sink(ctx, ab->chi, ab->eta);
					as_rn[nspect * rh->model->rays.Nrays + mu] = ++record;
				}
			} else {
				RH_TRY_GOTO(status, failed_as, Opacity(rh, nspect, 0, to_obs = TRUE, initialize = TRUE));
				*result &= sink(ctx, ab->chi, ab->eta);
				if (angleRecords(rh)) {
					record++;
					for (mu = 0; mu < rh->model->rays.Nrays; mu++)
						as_rn[nspect * rh->model->rays.Nrays + mu] = record;
				} else
					as_rn[nspect] = ++record;
			}
			free_as(rh, nspect, crosscoupling = FALSE);
		} else {
			if (angleRecords(rh))
				for (mu = 0; mu < rh->model->rays.Nrays; mu++)
					as_rn[nspect * rh->model->rays.Nrays + mu] = -1;
			else
				as_rn[nspect] = -1;
		}
	}
	return RH_OK;

	/* --- Opacity failed: free what this call holds -- -------------- */

failed_as:
	free_as(rh, nspect, crosscoupling = FALSE);
	return status;
}
/* ------- end ---------------------------- opacityPass.c --------- */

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

	bool_t    result = TRUE;
	int       Nspace = rh->atmos->Nspace, *as_rn, Nrecord;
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

	Nrecord = opacityNrecord(rh);
	as_rn   = (int *) mallocOrAbort(Nrecord * sizeof(int));

	sink.xdrs   = &xdrs;
	sink.Nspace = Nspace;
	status      = opacityPass(rh, xdrSink, &sink, as_rn, &result);
	if (status != RH_OK) {
		xdr_destroy(&xdrs);
		fclose(fp_out);
		free(as_rn);
		return status;
	}
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write opacities to file %s",
					  path);
		xdr_destroy(&xdrs);
		fclose(fp_out);
		free(as_rn);
		return status;
	}
	xdr_destroy(&xdrs);
	fclose(fp_out);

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

	result &= xdr_vector(&xdrs, (char *) as_rn, Nrecord,
						 sizeof(int), (xdrproc_t) rh_xdr_int);
	free(as_rn);
	status = RH_OK;
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write record numbers to file %s",
					  path);
	}
	xdr_destroy(&xdrs);
	fclose(fp_out);
	return status;
}
/* ------- end ---------------------------- writeOpacity.c ---------- */

/* ------- begin -------------------------- rhOpacityRecords.c ----- */

typedef struct {
	OpacityRecords *r;
	size_t          Nspace, alloc;
} RecordSink;

static bool_t recordSink(void *ctx, const double *chi, const double *eta)
{
	RecordSink     *k = (RecordSink *) ctx;
	OpacityRecords *r = k->r;

	if ((size_t) r->Nrec == k->alloc) {
		k->alloc = k->alloc ? 2 * k->alloc : 16;
		r->chi   = (double *) reallocOrAbort(r->chi, k->alloc * k->Nspace * sizeof(double));
		r->eta   = (double *) reallocOrAbort(r->eta, k->alloc * k->Nspace * sizeof(double));
	}
	memcpy(r->chi + (size_t) r->Nrec * k->Nspace, chi, k->Nspace * sizeof(double));
	memcpy(r->eta + (size_t) r->Nrec * k->Nspace, eta, k->Nspace * sizeof(double));
	r->Nrec++;
	return TRUE;
}

rh_status rhOpacityRecords(RHState *rh, OpacityRecords *r)
{
	RecordSink sink;
	bool_t     result = TRUE;
	rh_status  status;

	memset(r, 0, sizeof *r);
	r->perRay   = angleRecords(rh);
	r->Nrecord  = opacityNrecord(rh);
	r->record   = (int *) mallocOrAbort((size_t) (r->Nrecord > 0 ? r->Nrecord : 1) * sizeof(int));
	sink.r      = r;
	sink.Nspace = (size_t) rh->atmos->Nspace;
	sink.alloc  = 0;
	status      = opacityPass(rh, recordSink, &sink, r->record, &result);
	if (status != RH_OK) rhOpacityRecordsFree(r);
	return status;
}

void rhOpacityRecordsFree(OpacityRecords *r)
{
	free(r->record);
	free(r->chi);
	free(r->eta);
	memset(r, 0, sizeof *r);
}
/* ------- end ---------------------------- rhOpacityRecords.c ----- */
