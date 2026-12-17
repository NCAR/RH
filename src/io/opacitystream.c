/* ------- file: -------------------------- opacitystream.c ---------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri May 15 03:09:38 2009 --

	   --------------------------                      ----------RH-- */

/* --- The opacity and emissivity of the active set of transitions for
	   each wavelength in the spectrum, as the records of opacity.out
	   (the HDF5 writer of diagnostics.h5 takes them from here; the XDR
	   writer of opacity.out, writeOpacity, is in src/convert since
	   Q-123, and calls this too).

	   The record structure is an integer array of size Nspect in a
	   static atmosphere and Nspect * Nrays otherwise.  Whenever a
	   wavelength has no overlap with an active transition the record
	   number for that wavelength is set to -1. --  --------------- */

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

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- opacityPass.c --------- */

/* --- The opacity and emissivity of the active transitions at the
	   wavelengths that have an active set, as the records of opacity.out
	   and the table of the numbers of the records (asrs.out). sink is
	   called with chi and eta of every record, in the order of the
	   file, and returns whether it worked; as_rn gets the record number
	   (-1: none) of every wavelength, and of every ray when the
	   opacity depends on it. The HDF5 writer (rhOpacityStream) and
	   the XDR writer (writeOpacity, rh_convert) use this -- ----------------- */

static bool_t angleRecords(RHState *rh)
{
	return rh->atmos->moving || rh->atmos->Stokes || (rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep);
}

static int opacityNrecord(RHState *rh)
{
	return angleRecords(rh) ? rh->model->rays.Nrays * rh->model->spectrum.Nspect : rh->model->spectrum.Nspect;
}

/* sink NULL: only count (Nrec, the number of records), nothing is computed */
static rh_status opacityPass(RHState *rh, OpacitySink sink, void *ctx, int *as_rn, bool_t *result, int *Nrec)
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

			if (sink != NULL) RH_TRY(alloc_as(rh, nspect, crosscoupling = FALSE));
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
					if (sink != NULL) {
						RH_TRY_GOTO(status, failed_as, Opacity(rh, nspect, mu, to_obs = TRUE, initialize));
						*result &= sink(ctx, ab->chi, ab->eta);
					}
					as_rn[nspect * rh->model->rays.Nrays + mu] = ++record;
				}
			} else {
				if (sink != NULL) {
					RH_TRY_GOTO(status, failed_as, Opacity(rh, nspect, 0, to_obs = TRUE, initialize = TRUE));
					*result &= sink(ctx, ab->chi, ab->eta);
				}
				if (angleRecords(rh)) {
					record++;
					for (mu = 0; mu < rh->model->rays.Nrays; mu++)
						as_rn[nspect * rh->model->rays.Nrays + mu] = record;
				} else
					as_rn[nspect] = ++record;
			}
			if (sink != NULL) free_as(rh, nspect, crosscoupling = FALSE);
		} else {
			if (angleRecords(rh))
				for (mu = 0; mu < rh->model->rays.Nrays; mu++)
					as_rn[nspect * rh->model->rays.Nrays + mu] = -1;
			else
				as_rn[nspect] = -1;
		}
	}
	if (Nrec != NULL) *Nrec = record + 1;
	return RH_OK;

	/* --- Opacity failed: free what this call holds -- -------------- */

failed_as:
	free_as(rh, nspect, crosscoupling = FALSE);
	return status;
}
/* ------- end ---------------------------- opacityPass.c --------- */

/* ------- begin -------------------------- rhOpacityStream.c ----- */

/* --- The writer asks for the number of records first (it makes the
	   datasets of their full size) and then has them one by one, in
	   the order of opacity.out: nothing is kept -- ----------------- */

bool_t rhOpacityPerRay(RHState *rh)
{
	return angleRecords(rh);
}

rh_status rhOpacityCount(RHState *rh, int *Nrecord, int *Nrec)
{
	bool_t    result = TRUE;
	rh_status status;
	int      *as_rn;

	*Nrecord = opacityNrecord(rh);
	as_rn    = (int *) mallocOrAbort((size_t) (*Nrecord > 0 ? *Nrecord : 1) * sizeof(int));
	status   = opacityPass(rh, NULL, NULL, as_rn, &result, Nrec);
	free(as_rn);
	return status;
}

/* record[Nrecord] gets the record number of every wavelength (and ray) */
rh_status rhOpacityStream(RHState *rh, OpacitySink sink, void *ctx, int *record)
{
	bool_t result = TRUE;

	RH_TRY(opacityPass(rh, sink, ctx, record, &result, NULL));
	if (!result) return Fail(rh, RH_E_DATA, "rhOpacityStream", "Unable to write the opacities");
	return RH_OK;
}
/* ------- end ---------------------------- rhOpacityStream.c ----- */
