/* ------- file: -------------------------- writeflux_xdr.c ---------

	   Version:       rh2.0, 3-D Cartesian, short characteristics
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Nov  7 11:27:59 2000 --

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

rh_status writeFlux_3D(RHState *rh, char *fileName)
{
	const char   routineName[] = "writeFlux";
	char         path[OUTPUT_PATH_LENGTH];
	register int k, mu, nspect;

	int     Nrays = rh->model->rays.Nrays, Nplane = rh->solver->geometry->grid->Nplane;
	double *flux, *wmuz;
	FILE   *fp_flux;
	XDR     xdrs;

	/* --- Write the radiative flux in the z-direction. A failed write
		   goes unreported, as before --                -------------- */

	RH_TRY(rhOutputPath(rh, routineName, fileName, path, sizeof(path)));
	if ((fp_flux = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp_flux, XDR_ENCODE);

	flux = (double *) mallocOrAbort(Nplane * sizeof(double));
	wmuz = (double *) mallocOrAbort(Nrays * sizeof(double));
	for (mu = 0; mu < Nrays; mu++)
		wmuz[mu] = rh->model->rays.muz[mu] * rh->model->rays.wmu[mu];

	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		for (k = 0; k < Nplane; k++) flux[k] = 0.0;
		for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
			for (k = 0; k < Nplane; k++)
				flux[k] += rh->solver->radiation.I[nspect * Nrays + mu][k] * wmuz[mu];
		}
		for (k = 0; k < Nplane; k++) flux[k] *= 2.0 * PI;
		xdr_vector(&xdrs, (char *) flux, Nplane,
				   sizeof(double), (xdrproc_t) rh_xdr_double);
	}

	xdr_destroy(&xdrs);
	fclose(fp_flux);
	free(wmuz);
	free(flux);

	return RH_OK;
}
/* ------- end ---------------------------- writeFlux.c ------------- */
