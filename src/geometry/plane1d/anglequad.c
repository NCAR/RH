/* ------- file: -------------------------- anglequad.c -------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri Jun 17 16:18:00 2022 --

	   By default the quadrature points are the zeroes of the Gauss-
	   Legendre polynomials.

	   There is an option for Gauss-Lobatto
	   quadrature, which includes the vertical direction
		 See: Abramowitz & Stegun 1972, p. 888

	   --------------------------                      ----------RH-- */

/* --- Get angle quadrature. --                        -------------- */

#include <stdlib.h>
#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- initRays.c ------------- */

rh_status initRays_1D(RHState *rh)
{
	Rays        *rays = &rh->model->rays;
	register int mu;

	/* --- Points and Weights for the Gauss-Lobatto quadrature -- ----- */

	double muz_GLOB_4[NRO_GLOB_4] = {sqrt(1.0 / 5.0), 1.0};
	double wmu_GLOB_4[NRO_GLOB_4] = {5.0 / 6.0, 1.0 / 6.0};

	double muz_GLOB_6[NRO_GLOB_6] = {sqrt(1.0 / 3.0 - (2.0 * sqrt(7.0) / 21.0)),
									 sqrt(1.0 / 3.0 + (2.0 * sqrt(7.0) / 21.0)),
									 1.0};
	double wmu_GLOB_6[NRO_GLOB_6] = {(14.0 + sqrt(7.0)) / 30.0,
									 (14.0 - sqrt(7.0)) / 30.0,
									 1.0 / 15.0};

	/* --- Once: the model's rays are the same for every atmosphere.
		   Nrays is read into the model's rays in options.c -- ------ */

	if (rays->mux != NULL) return RH_OK;

	rays->mux = (double *) mallocOrAbort(rays->Nrays * sizeof(double));
	rays->muy = (double *) mallocOrAbort(rays->Nrays * sizeof(double));
	rays->muz = (double *) mallocOrAbort(rays->Nrays * sizeof(double));
	rays->wmu = (double *) mallocOrAbort(rays->Nrays * sizeof(double));

	switch (rays->angleSet.set) {
	case SET_VERTICAL:
		rays->muz[0] = 1.0;
		rays->wmu[0] = 1.0;
		break;
	case SET_EDDINGTON:
		rays->muz[0] = 1.0 / sqrt(3.0);
		rays->wmu[0] = 1.0;
		break;
	case SET_GAUSS_LOBATTO:
		switch (rays->Nrays) {
		case NRO_GLOB_4:
			for (mu = 0; mu < NRO_GLOB_4; mu++) {
				rays->muz[mu] = muz_GLOB_4[mu];
				rays->wmu[mu] = wmu_GLOB_4[mu];
			}
			break;
		case NRO_GLOB_6:
			for (mu = 0; mu < NRO_GLOB_6; mu++) {
				rays->muz[mu] = muz_GLOB_6[mu];
				rays->wmu[mu] = wmu_GLOB_6[mu];
			}
			break;
		}
		break;
	default:
		GaussLeg(0.0, 1.0, rays->muz, rays->wmu, rays->Nrays);
	}

	/* --- In the 1-D plane case assume that all the rays lie in the z-x
		   plane and are pointed in the direction of positive x. -- --- */

	for (mu = 0; mu < rays->Nrays; mu++) {
		rays->muy[mu] = 0.0;
		rays->mux[mu] = sqrt(1.0 - SQ(rays->muz[mu]));
	}

	return RH_OK;
}
/* ------- end ---------------------------- initRays.c ------------- */

/* ------- begin -------------------------- linkGeometry.c ---------- */

void linkGeometry_1D(RHState *rh)
{
	if (rh->solver->geometry != NULL) {
		rh->solver->geometry->grid = rh->atmos->grid;
		rh->solver->geometry->rays = &rh->model->rays;
	}
}
/* ------- end ---------------------------- linkGeometry.c ---------- */
