/* ------- file: -------------------------- vproject.c --------------

	   Version:       rh2.0, 3-D Cartesian, short characteristics
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Nov 17 08:58:43 2010 --

	   --------------------------                      ----------RH-- */

/* --- Calculate projected velocity along ray mu at depth k

   See: A. van Ballegooijen in "Numerical Radiative Transfer",
		ed. W. Kalkofen. p282., eq. 2.1
									--             -------------- */

#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- vproject.c -------------- */

double vproject_3D(RHState *rh, int k, int mu)
{
	return rh->model->rays.mux[mu] * rh->atmos->grid->vx[k] +
		   rh->model->rays.muy[mu] * rh->atmos->grid->vy[k] +
		   rh->model->rays.muz[mu] * rh->atmos->grid->vz[k];
}

double vprojectDir_3D(RHState *rh, int k, const RayDir *n)
{
	return n->mux * rh->atmos->grid->vx[k] + n->muy * rh->atmos->grid->vy[k] + n->muz * rh->atmos->grid->vz[k];
}
/* ------- end ---------------------------- vproject.c -------------- */

/* ------- begin -------------------------- Bproject.c -------------- */

rh_status Bproject_3D(RHState *rh)
{
	/* --- Compute the cosine of gamma, the angle of B with the line of
		   sight, and the sine and cosine of 2*chi, the angle of B
		   with e1 --                                    -------------- */

	register int k, mu;

	double bx, by, bz, b1, b2, b3, csc_theta, sin_gamma;

	freeMatrixClear(rh, (void ***) &rh->solver->cos_gamma); /* an earlier atmosphere's (Q-68) */
	freeMatrixClear(rh, (void ***) &rh->solver->cos_2chi);
	freeMatrixClear(rh, (void ***) &rh->solver->sin_2chi);
	RH_TRY(allocMatrixDouble(rh, rh->model->rays.Nrays, rh->atmos->Nspace, &rh->solver->cos_gamma));
	RH_TRY(allocMatrixDouble(rh, rh->model->rays.Nrays, rh->atmos->Nspace, &rh->solver->cos_2chi));
	RH_TRY(allocMatrixDouble(rh, rh->model->rays.Nrays, rh->atmos->Nspace, &rh->solver->sin_2chi));

	for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
		if (rh->model->rays.muz[mu] == 1.0) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				rh->solver->cos_gamma[mu][k] = cos(rh->atmos->gamma_B[k]);
				rh->solver->cos_2chi[mu][k]  = cos(2.0 * rh->atmos->chi_B[k]);
				rh->solver->sin_2chi[mu][k]  = sin(2.0 * rh->atmos->chi_B[k]);
			}
		} else {
			csc_theta = 1.0 / sqrt(1.0 - SQ(rh->model->rays.muz[mu]));
			for (k = 0; k < rh->atmos->Nspace; k++) {
				sin_gamma = sin(rh->atmos->gamma_B[k]);
				bx        = sin_gamma * cos(rh->atmos->chi_B[k]);
				by        = sin_gamma * sin(rh->atmos->chi_B[k]);
				bz        = cos(rh->atmos->gamma_B[k]);

				b3 = rh->model->rays.mux[mu] * bx + rh->model->rays.muy[mu] * by +
					 rh->model->rays.muz[mu] * bz;
				b1 = csc_theta * (bz - rh->model->rays.muz[mu] * b3);
				b2 = csc_theta * (rh->model->rays.muy[mu] * bx - rh->model->rays.mux[mu] * by);

				rh->solver->cos_gamma[mu][k] = b3;
				/* --- No transverse field (B along the ray): the angle chi is
					   undefined, and the terms it enters carry a factor
					   sin^2(gamma) = 0 (B-28) --         -------------- */

				if (1.0 - SQ(b3) > 0.0) {
					rh->solver->cos_2chi[mu][k] = (SQ(b1) - SQ(b2)) / (1.0 - SQ(b3));
					rh->solver->sin_2chi[mu][k] = 2.0 * b1 * b2 / (1.0 - SQ(b3));
				} else {
					rh->solver->cos_2chi[mu][k] = 1.0;
					rh->solver->sin_2chi[mu][k] = 0.0;
				}
			}
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- Bproject.c -------------- */
