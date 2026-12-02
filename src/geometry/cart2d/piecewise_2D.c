/* ------- file: -------------------------- piecewise_2D.c ----------

	   Version:       rh2.0, 2-D Cartesian
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Sep 23 12:22:05 2025 --

	   --------------------------                      ----------RH-- */

/* --- Formal 2-D radiative transfer solver using the method of short
	   characteristics. The transfer equation is solved in one direction
	   along the ray only. Use keyword to_observer=TRUE to solve in the
	   upward direction, and to_observer=FALSE to solve in opposite
	   direction.

  See: P. B. Kunasz and  L. H. Auer 1988, JQSRT 39, 67-79

	   For now it implements fixed and periodic boundary
	   conditions in the horizontal direction.

  See: L. H. Auer, P. Fabiani Bendicho and J. Trujillo Bueno 1994,
	   A&A, 292, 599-615

	   At the top and bottom only a fixed boundary is allowed.

  See: L. H. Auer 2003, Formal Solution: EXPLICIT Answers, in
	   Stellar Atmosphere Modeling, ASP Conference Proceedings, Vol. 288,
	   eds. Hubeny, Mihalas & Werner.


 Note: Rays with to_observer == TRUE go from BOTTOM to TOP.

	   --                                              -------------- */

#include <math.h>
#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "geometry.h"
#include "inputs.h"
#include "error.h"
#include "bezier.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- Piecewise_Linear_2D.c --- */

rh_status Piecewise_Linear_2D(RHState *rh, Geometry *geometry, int nspect, int mu,
							  bool_t to_observer, double *chi, double *S,
							  double *I, double *Psi)
{
	/* --- Linear interpolation of source function --    -------------- */

	const char   routineName[] = "Piecewise_Linear_2D";
	register int l, k, n;

	enum boundval  bvalue;
	enum direction upwind;
	enum sweep     sweep;
	int            Nx = geometry->grid->Nx, Nz = geometry->grid->Nz, local, dl, lstart,
		Nrow, row_left, row_right, dk, kstart, kend;
	double mux = geometry->rays->mux[mu], I_uw, *Iboundary, dtau_uw,
		   c1, S_uw, chi_uw, w[2],
		   Bnu_uw, Bnu, T_uw;
	Stencil  *st;
	LongChar *lc = NULL;

	/* --- In case of FIXED left and right boundary conditions treat
		   the left and right columns --                 -------------- */

	if (geometry->grid->hboundary == FIXED) {
		if ((to_observer && mux > 0.0) || (!to_observer && mux < 0.0)) {

			/* --- Rays that begin at the LEFT boundary and end at the RIGHT
			   boundary --                               -------------- */

			for (k = 0; k < Nz; k++) I[k * Nx] = geometry->grid->Ileft[nspect][k];
			if (Psi)
				for (k = 0; k < Nz; k++) Psi[k * Nx] = 0.0;
		} else if ((to_observer && mux < 0.0) || (!to_observer && mux > 0.0)) {

			/* --- Rays that begin at the RIGHT boundary and end at the
				   LEFT boundary --                          -------------- */

			for (k = 0; k < Nz; k++)
				I[(k + 1) * Nx - 1] = geometry->grid->Iright[nspect][k];
			if (Psi)
				for (k = 0; k < Nz; k++) Psi[(k + 1) * Nx - 1] = 0.0;
		}
	}
	/* --- Boundary conditions in row at the top or bottom -- --------- */

	if (to_observer) {
		row_left = (Nz - 1) * Nx;
		bvalue   = geometry->grid->bvalue[BOTTOM];
	} else {
		row_left = 0;
		bvalue   = geometry->grid->bvalue[TOP];
	}
	row_right = row_left + Nx;

	switch (bvalue) {
	case IRRADIATED:
		if (to_observer)
			Iboundary = geometry->grid->Ibottom[nspect];
		else
			Iboundary = geometry->grid->Itop[nspect];
		for (l = 0; l < Nx; l++) I[row_left + l] = Iboundary[l];
		break;
	case ZERO:
		for (l = row_left; l < row_right; l++) I[l] = 0.0;
		break;
	case THERMALIZED:
		if (to_observer) {
			local = (Nz - 1) * Nx;
			for (l = 0; l < Nx; l++) {
				st = &geometry->stencil[mu][local];

				T_uw = Interp_2D(rh->atmos.T, st, UPWIND);
				Planck(1, &T_uw, rh->model.spectrum.lambda[nspect], &Bnu_uw);
				Planck(1, &rh->atmos.T[local], rh->model.spectrum.lambda[nspect], &Bnu);

				chi_uw  = Interp_2D(chi, st, UPWIND);
				dtau_uw = 0.5 * (chi_uw + chi[local]) * st->ds[UPWIND];

				I[local] = Bnu - (Bnu_uw - Bnu) / dtau_uw;
				local++;
			}
		} else {
			return Fail(rh, RH_E_DATA, routineName,
						"Boundary condition THERMALIZED not implemented for TOP");
		}
		break;
	case REFLECTIVE:
		RH_ASSERT(rh, FALSE, routineName,
				  "Boundary condition REFLECTIVE not implemented");
		break;
	}

	if (Psi)
		for (l = row_left; l < row_right; l++) Psi[l] = 0.0;

	/* --- Finally, go through the grid to solve the non-local transfer
		   equation --                                   -------------- */

	if (to_observer) {
		if (mux >= 0)
			dl = 1;
		else
			dl = -1;
		sweep  = UP;
		dk     = -1;
		kstart = Nz - 2;
		kend   = 0;
		upwind = DOWNWIND;
	} else {
		if (mux <= 0)
			dl = 1;
		else
			dl = -1;
		sweep  = DOWN;
		dk     = 1;
		kstart = 1;
		kend   = Nz - 1;
		upwind = UPWIND;
	}

	for (k = kstart; k != kend + dk; k += dk) {

		if (geometry->grid->hboundary == PERIODIC) {
			lc     = &geometry->longchar[mu][sweep * Nz + k];
			lstart = lc->lstart;
			Nrow   = Nx;
		} else {
			if (mux == 0.0) {
				lstart = 0;
				Nrow   = Nx;
			} else {
				if ((to_observer && mux > 0.0) || (!to_observer && mux < 0.0))
					lstart = 1;
				else
					lstart = Nx - 2;

				Nrow = Nx - 1;
			}
		}

		for (n = 0, l = lstart; n < Nrow; n++, l += dl) {
			if (geometry->grid->hboundary == PERIODIC)
				local = k * Nx + MODULO(l, Nx);
			else
				local = k * Nx + l;
			st = &geometry->stencil[mu][local];

			chi_uw  = Interp_2D(chi, st, upwind);
			dtau_uw = 0.5 * (chi_uw + chi[local]) * st->ds[upwind];
			S_uw    = Interp_2D(S, st, upwind);

			if (geometry->grid->hboundary == PERIODIC && l == lc->lstart && lc->Nlc > 0)
				I_uw = SolveLong(rh, lc, local, chi, S, I);
			else
				I_uw = Interp_2D(I, st, upwind);

			w2(dtau_uw, w);

			c1       = (S_uw - S[local]) / dtau_uw;
			I[local] = (1.0 - w[0]) * I_uw + w[0] * S[local] + w[1] * c1;

			if (Psi) Psi[local] = w[0] - w[1] / dtau_uw;
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- Piecewise_Linear_2D.c --- */
