/* ------- file: -------------------------- readatmos_xdr.c ---------

	   Version:       rh2.0, 2-D Cartesian
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Jan 28 1997

	   --------------------------                      ----------RH-- */

/* --- Reads the atmospheric data and fills Atmos structure.
	   XDR (external data representation) version. --  -------------- */

/* --- Required input:

		 Nx, Nz      -- dimensions of grid            -- 2 4-byte integers
		 NHydr       -- number of Hydrogen levels     -- 4-byte integer
						(this includes the proton number)
		 hboundary   -- horizontal boundary condition -- 4-byte integer
						FIXED=0, PERIODIC=1
		 bvalue      -- vertical boundary values      -- 2 4-byte integers
						IRRADIATED=0, ZERO=1, THERMALIZED=2
						[TOPvalue, BOTTOMvalue]
		 dx          -- horizontal grid distances     -- double[Nx]
						(if hboundary == FIXED set the last value to 0.0)
		 z           -- vertical grid [km]            -- double[Nz]
		 T           -- temperature [K]               -- double[Nx*Nz]
		 ne          -- electron density [m^-3]       -- double[Nx*Nz]
		 vturb       -- microturbulence [km/s]        -- double[Nx*Nz]
		 vx          -- velocity field in x [km/s]    -- double[Nx*Nz]
		 vz          -- velocity field in z [km/s]    -- double[Nx*Nz]
		 nH          -- Hydrogen populations [m^-3]   -- double[Nx*Nz*NHydr]
						(see background.c in case of LTE hydrogen populations)


	   Conventions:

		 -- Indexing starts at the TOP of the atmosphere (in the vertical
			direction) and the left (horizontal direction).
		 -- z increases from the BOTTOM to the TOP.
		 -- Positive vz implies upward motion, positive vx implies
			rightward motion.


  See: geometry.c for the geometry of rays used by the code.
	   --                                              -------------- */

#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "background.h"
#include "constant.h"
#include "statistics.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "atmosio.h"

/* ------- begin -------------------------- buildAtmos.c ----------- */

/* --- The atmosphere and the grid of 2-D from what the program parsed
	   (atmosio.h): the checks of the boundary values and of the
	   monotonicity of the grid, the units, the moving test, nHtot and
	   the grid flags. The arrays of the parse are adopted. The
	   routine is named readAtmos in the messages, as it always was --- */

rh_status buildAtmos_2D(RHState *rh, AtmosData *ad, AtmosReader *ctx)
{
	const char   routineName[] = "readAtmos";
	Grid        *grid          = rh->atmos->grid;
	Atmos2DData *d             = &ad->u.d2;
	register int n, k, l;

	int       Nx = d->Nx, Nz = d->Nz, Nspace = Nx * Nz;
	rh_status status;

	/* --- The abundances are model data, read before the atmosphere.
		   The atmosphere is counted now, so that arrays made for an
		   earlier one are never taken for it, also when reading it
		   fails or it is refused (Q-65) --              -------------- */

	rh->atmos->generation++;

	/* --- What an atmosphere read before holds is freed first: its
		   input and the geometry built for it. The rays are the
		   model's (initRays_2D) and stay (Q-68) --          -------------- */

	freeAtmosphere(rh);
	freeGeometry_2D(rh, rh->solver->geometry);
	freeGrid_2D(rh);

	memcpy(rh->atmos->ID, d->ID, sizeof(rh->atmos->ID));
	rh->atmos->NHydr = d->NHydr;

	/* --- Keep duplicates of some of the geometrical dimensions in
		   Atmos structure --                            -------------- */

	rh->atmos->Ndim = 2;
	rh->atmos->N    = (int *) mallocOrAbort(rh->atmos->Ndim * sizeof(int));
	rh->atmos->N[0] = grid->Nx = Nx;
	rh->atmos->N[1] = grid->Nz = Nz;
	rh->atmos->Nspace          = Nspace;

	/* --- Adopt the arrays of the parse --                -------------- */

	grid->dx         = d->dx;
	grid->z          = d->z;
	rh->atmos->T     = d->T;
	rh->atmos->ne    = d->ne;
	rh->atmos->vturb = d->vturb;
	grid->vx         = d->vx;
	grid->vz         = d->vz;
	rh->atmos->nH    = d->nH;
	d->dx = d->z = d->T = d->ne = d->vturb = d->vx = d->vz = NULL;
	d->nH                                                  = NULL;

	/* --- The boundary conditions --                      ------------ */

	grid->hboundary = (enum boundary) d->bc[0];
	for (n = 0; n < 2; n++)
		grid->bvalue[n] = (enum boundval) d->bc[1 + n];

	/* --- Check the validity of boundary conditions and values -- ---- */

	switch (grid->hboundary) {
	case FIXED: break;
	case PERIODIC: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid horizontal boundary condition: %d",
					  grid->hboundary);
		return status;
		break;
	}

	switch (grid->bvalue[TOP]) {
	case IRRADIATED: break;
	case ZERO: break;
	case THERMALIZED: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid boundary value at TOP: %d",
					  grid->bvalue[TOP]);
		return status;
		break;
	}
	switch (grid->bvalue[BOTTOM]) {
	case IRRADIATED: break;
	case ZERO: break;
	case THERMALIZED: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid boundary value at BOTTOM: %d",
					  grid->bvalue[BOTTOM]);
		return status;
		break;
	}

	/* --- What the program reads of the boundary radiation, later:
		   the rest of the file -- ---------------------------------- */

	ctx->plan.top        = (grid->bvalue[TOP] == IRRADIATED);
	ctx->plan.bottom     = (grid->bvalue[BOTTOM] == IRRADIATED);
	ctx->plan.left_right = (grid->hboundary == FIXED);
	ctx->plan.Nhoriz     = Nx;
	ctx->plan.Nvert      = Nz;

	/* --- Increments in x, check for monotonicity -- ------------------ */

	for (l = 0; l < ((grid->hboundary == PERIODIC) ? Nx : Nx - 1); l++) {
		grid->dx[l] *= KM_TO_M;
		if (grid->dx[l] <= 0.0) {
			status = Fail(rh, RH_E_DATA, routineName, "At l = %d: \n  x does not increase "
													  "strictly monotonically towards the right",
						  l);
			return status;
		}
	}
	grid->x    = (double *) mallocOrAbort(Nx * sizeof(double));
	grid->x[0] = 0.0;
	for (l = 0; l < Nx - 1; l++)
		grid->x[l + 1] = grid->x[l] + grid->dx[l];

	/* --- The vertical grid --                          -------------- */

	for (k = 0; k < Nz; k++) grid->z[k] *= KM_TO_M;

	grid->dz = (double *) mallocOrAbort(Nz * sizeof(double));
	for (k = 0; k < Nz - 1; k++) {
		grid->dz[k] = grid->z[k] - grid->z[k + 1];
		if (grid->dz[k] <= 0.0) {
			status = Fail(rh, RH_E_DATA, routineName, "At k = %d:\n z does not decrease "
													  "strictly monotonically towards the bottom",
						  k);
			return status;
		}
	}
	grid->dz[Nz - 1] = 0.0;

	/* --- Convert input velocities from km/s to m/s --    ------------ */

	for (k = 0; k < Nspace; k++) {
		rh->atmos->vturb[k] *= KM_TO_M;
		grid->vx[k] *= KM_TO_M;
		grid->vz[k] *= KM_TO_M;
	}
	/* --- Determine whether line profiles should account for shift due
		   to macroscopic velocities --                    ------------ */

	rh->atmos->moving = FALSE;
	for (k = 0; k < Nspace; k++) {
		if ((fabs(grid->vx[k]) > rh->model->vmacro_tresh) ||
			(fabs(grid->vz[k]) > rh->model->vmacro_tresh)) {
			rh->atmos->moving = TRUE;
			break;
		}
	}
	/* --- The hydrogen densities --                     -------------- */

	rh->atmos->nHtot = (double *) callocOrAbort(Nspace, sizeof(double));
	for (n = 0; n < rh->atmos->NHydr; n++) {
		for (k = 0; k < Nspace; k++) {
			rh->atmos->nHtot[k] += rh->atmos->nH[n][k];
		}
	}
	/* --- The magnetic field, parsed after the atmosphere -- --------- */

	rh->atmos->Stokes = ad->field.present;
	if (ad->field.present) {
		rh->atmos->B       = ad->field.B;
		rh->atmos->gamma_B = ad->field.gamma_B;
		rh->atmos->chi_B   = ad->field.chi_B;
		ad->field.B = ad->field.gamma_B = ad->field.chi_B = NULL;
	}
	return atmosGridFlags(rh);
}
/* ------- end ---------------------------- buildAtmos.c ----------- */

/* ------- begin -------------------------- assignBoundary.c -------- */

/* --- The boundary radiation the program parsed becomes the grid's:
	   Itop and Ibottom if irradiated, Ileft and Iright for FIXED
	   horizontal boundaries. The routine is named getBoundary in
	   the messages, as it always was -- ---------------------------- */

rh_status assignBoundary_2D(RHState *rh, BoundaryData *bd)
{
	Grid *grid = rh->atmos->grid;

	grid->Itop    = bd->Itop;
	grid->Ibottom = bd->Ibottom;
	bd->Itop = bd->Ibottom = NULL;

	switch (grid->hboundary) {
	case FIXED:
		grid->Ileft  = bd->Ileft;
		grid->Iright = bd->Iright;
		bd->Ileft = bd->Iright = NULL;
		break;
	case PERIODIC:
		grid->Ileft = NULL;
		break;
	}
	return RH_OK;
}
/* ------- end ---------------------------- assignBoundary.c -------- */

/* ------- begin -------------------------- freeGeometry.c ---------- */

static void freeVector(double **v)
{
	free(*v);
	*v = NULL;
}

static void freeRows(RHState *rh, double ***m)
{
	if (*m != NULL) freeMatrix(rh, (void **) *m);
	*m = NULL;
}

void freeGeometry_2D(RHState *rh, Geometry *geometry)
{
	register int mu, l;

	(void) rh;

	if (geometry->longchar != NULL) {
		for (mu = 0; mu < geometry->rays->Nrays; mu++) {
			if (geometry->longchar[mu] == NULL) continue;
			for (l = 0; l < 2 * geometry->grid->Nz; l++)
				if (geometry->longchar[mu][l].Nlc > 0) free(geometry->longchar[mu][l].stencil);
			free(geometry->longchar[mu]);
		}
		free(geometry->longchar);
		geometry->longchar = NULL;
	}
	if (geometry->stencil != NULL) {
		for (mu = 0; mu < geometry->rays->Nrays; mu++) free(geometry->stencil[mu]);
		free(geometry->stencil);
		geometry->stencil = NULL;
	}
}

void freeGrid_2D(RHState *rh)
{
	Grid *grid = rh->atmos->grid;

	if (grid == NULL) return;
	RH_ASSERT(rh, rh->solver->geometry == NULL || (rh->solver->geometry->longchar == NULL && rh->solver->geometry->stencil == NULL),
			  "freeGrid", "freeGeometry must run before freeGrid");
	freeVector(&grid->x);
	freeVector(&grid->dx);
	freeVector(&grid->z);
	freeVector(&grid->dz);
	freeVector(&grid->vx);
	freeVector(&grid->vz);
	freeRows(rh, &grid->Itop);
	freeRows(rh, &grid->Ibottom);
	freeRows(rh, &grid->Ileft);
	freeRows(rh, &grid->Iright);
	grid->Nx = grid->Nz = 0;
}
/* ------- end ---------------------------- freeGeometry.c ---------- */
