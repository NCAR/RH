/* ------- file: -------------------------- writeflux_xdr.c ---------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Jan 20 09:29:21 2004 --

	   --------------------------                      ----------RH-- */

#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "constant.h"
#include "error.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeFlux.c ------------- */

rh_status writeFlux_1D(RHState *rh, char *flux_output)
{
	const char   routineName[] = "writeFlux";
	char         path[OUTPUT_PATH_LENGTH];
	register int mu, nspect;

	double *flux, *wmuz;
	FILE   *fp_flux;
	XDR     xdrs;

	/* --- Write the radiative flux in the z-direction. A failed write
		   goes unreported, as before --                -------------- */

	RH_TRY(rhOutputPath(rh, routineName, flux_output, path, sizeof(path)));
	if ((fp_flux = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open outputfile %s", path);
	}
	xdrstdio_create(&xdrs, fp_flux, XDR_ENCODE);

	wmuz = (double *) mallocOrAbort(rh->model->rays.Nrays * sizeof(double));
	for (mu = 0; mu < rh->model->rays.Nrays; mu++)
		wmuz[mu] = rh->model->rays.muz[mu] * rh->model->rays.wmu[mu];

	flux = (double *) callocOrAbort(rh->model->spectrum.Nspect, sizeof(double));
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		for (mu = 0; mu < rh->model->rays.Nrays; mu++)
			flux[nspect] += rh->solver->radiation.I[nspect][mu] * wmuz[mu];
		flux[nspect] *= 2.0 * PI;
	}
	xdr_vector(&xdrs, (char *) flux, rh->model->spectrum.Nspect,
			   sizeof(double), (xdrproc_t) rh_xdr_double);

	xdr_destroy(&xdrs);
	fclose(fp_flux);
	free(wmuz);
	free(flux);

	return RH_OK;
}
/* ------- end ---------------------------- writeFlux.c ------------- */
