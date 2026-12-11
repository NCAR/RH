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

#define ASRS_DOT_OUT "asrs.out"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeOpacity.c ---------- */

rh_status writeOpacity(RHState *rh)
{
	const char   routineName[] = "writeOpacity";
	register int nspect, mu;

	bool_t to_obs, initialize, crosscoupling, boundbound, polarized,
		PRD_angle_dep, result = TRUE;
	int            Nspace = rh->atmos->Nspace, record, *as_rn, Nrecord;
	FILE          *fp_out;
	XDR            xdrs;
	ActiveSet     *as;
	ActiveBuffers *ab;
	rh_status      status;
	char           path[OUTPUT_PATH_LENGTH];

	if (!strcmp(rh->options->input.opac_output, "none")) return RH_OK;

	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.opac_output, path, sizeof(path)));
	if ((fp_out = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	if (rh->atmos->moving || rh->atmos->Stokes ||
		(rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep))
		Nrecord = rh->model->rays.Nrays * rh->model->spectrum.Nspect;
	else
		Nrecord = rh->model->spectrum.Nspect;
	as_rn = (int *) mallocOrAbort(Nrecord * sizeof(int));

	record = -1;
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		as = &rh->model->spectrum.as[nspect];

		if (containsActive(rh, as)) {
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
					result &= xdr_vector(&xdrs, (char *) ab->chi, Nspace,
										 sizeof(double), (xdrproc_t) rh_xdr_double);
					result &= xdr_vector(&xdrs, (char *) ab->eta, Nspace,
										 sizeof(double), (xdrproc_t) rh_xdr_double);
					as_rn[nspect * rh->model->rays.Nrays + mu] = ++record;
				}
			} else {
				RH_TRY_GOTO(status, failed_as, Opacity(rh, nspect, 0, to_obs = TRUE, initialize = TRUE));
				result &= xdr_vector(&xdrs, (char *) ab->chi, Nspace,
									 sizeof(double), (xdrproc_t) rh_xdr_double);
				result &= xdr_vector(&xdrs, (char *) ab->eta, Nspace,
									 sizeof(double), (xdrproc_t) rh_xdr_double);
				if (rh->atmos->moving || rh->atmos->Stokes ||
					(rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep)) {
					record++;
					for (mu = 0; mu < rh->model->rays.Nrays; mu++)
						as_rn[nspect * rh->model->rays.Nrays + mu] = record;
				} else
					as_rn[nspect] = ++record;
			}
			free_as(rh, nspect, crosscoupling = FALSE);
		} else {
			if (rh->atmos->moving || rh->atmos->Stokes ||
				(rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep))
				for (mu = 0; mu < rh->model->rays.Nrays; mu++)
					as_rn[nspect * rh->model->rays.Nrays + mu] = -1;
			else
				as_rn[nspect] = -1;
		}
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

	/* --- Opacity failed: free what this call holds -- -------------- */

failed_as:
	free_as(rh, nspect, crosscoupling = FALSE);
	xdr_destroy(&xdrs);
	fclose(fp_out);
	free(as_rn);
	return status;
}
/* ------- end ---------------------------- writeOpacity.c ---------- */
