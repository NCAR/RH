/* ------- file: -------------------------- readatmos_xdr.c ---------

	   Version:       rh2.0, 3-D Cartesian, short characteristics
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri Dec  6 10:10:24 2019 --

	   --------------------------                      ----------RH-- */

/* --- Reads the atmospheric data and fills Atmos structure.
	   XDR (external data representation) version. --  -------------- */

/* --- Required input:

		 Nx, Ny, Nz  -- dimensions of grid             -- 3 4-byte integer
		 NHydr       -- number of Hydrogen levels      -- 4-byte integer
						(this includes the proton number)
		 bvalue      -- vertical boundary values       -- 2 4-byte integers
						IRRADIATED=0, ZERO=1, THERMALIZED=2
						[TOPvalue, BOTTOMvalue]
		 dx          -- horizontal grid dist in x [km] -- double
		 dy          -- horizontal grid dist in y [km] -- double
		 z           -- vertical scale [km]            -- double[Nz]
		 T           -- temperature [K]                -- double[Nx*Ny*Nz]
		 ne          -- electron density [m^-3]        -- double[Nx*Ny*Nz]
		 vturb       -- microturbulence [km/s]         -- double[Nx*Ny*Nz]
		 vx          -- velovity field in x [km/s]     -- double[Nx*Ny*Nz]
		 vy          -- velovity field in y [km/s]     -- double[Nx*Ny*Nz]
		 vz          -- velovity field in z [km/s]     -- double[Nx*Ny*Nz]
		 nH          -- Hydrogen populations [m^-3]    -- double[Nx*Ny*Nz*NHydr]
						(see background.c in case of LTE hydrogen populations)

	   Conventions:

		 -- Indexing starts at the TOP of the atmosphere.
		 -- z increases from the BOTTOM to the TOP.
		 -- Positive vz implies upward motion.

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

/* --- The atmosphere and the grid of 3-D from what the program parsed
	   (atmosio.h): the checks of the boundary values, the units, the
	   moving test, nHtot and the grid flags. The arrays of the parse
	   are adopted. The routine is named readAtmos in the messages, as
	   it always was -- --------------------------------------------- */

rh_status buildAtmos_3D(RHState *rh, AtmosData *ad, AtmosReader *ctx)
{
	const char   routineName[] = "readAtmos";
	Grid        *grid          = rh->atmos->grid;
	Atmos3DData *d             = &ad->u.d3;
	register int n, k;

	int       Nx = d->Nx, Ny = d->Ny, Nplane, Nz = d->Nz, Nspace;
	rh_status status;

	/* --- The abundances are model data, read before the atmosphere.
		   The atmosphere is counted now, so that arrays made for an
		   earlier one are never taken for it, also when reading it
		   fails or it is refused (Q-65) --              -------------- */

	rh->atmos->generation++;

	/* --- What an atmosphere read before holds is freed first: its
		   input and the geometry built for it. The rays are the
		   model's (initRays_3D) and stay (Q-68) --          -------------- */

	freeAtmosphere(rh);
	freeGeometry_3D(rh, rh->solver->geometry);
	freeGrid_3D(rh);

	memcpy(rh->atmos->ID, d->ID, sizeof(rh->atmos->ID));
	rh->atmos->NHydr = d->NHydr;

	/* --- Keep duplicates of some of the geometrical quantities in
		   Atmos structure --                            -------------- */

	rh->atmos->Ndim = 3;
	rh->atmos->N    = (int *) mallocOrAbort(rh->atmos->Ndim * sizeof(int));
	rh->atmos->N[0] = grid->Nx = Nx;
	rh->atmos->N[1] = grid->Ny = Ny;
	rh->atmos->N[2] = grid->Nz = Nz;
	grid->Nplane = Nplane = Nx * Ny;
	rh->atmos->Nspace = Nspace = Nplane * Nz;

	/* --- Adopt the arrays of the parse --                -------------- */

	grid->z          = d->z;
	rh->atmos->T     = d->T;
	rh->atmos->ne    = d->ne;
	rh->atmos->vturb = d->vturb;
	grid->vx         = d->vx;
	grid->vy         = d->vy;
	grid->vz         = d->vz;
	rh->atmos->nH    = d->nH;
	d->z = d->T = d->ne = d->vturb = d->vx = d->vy = d->vz = NULL;
	d->nH                                                  = NULL;

	/* --- The boundary conditions --                      ------------ */

	grid->x_boundary = PERIODIC;
	grid->y_boundary = PERIODIC;

	for (n = 0; n < 2; n++)
		grid->z_boundary_value[n] = (enum boundval) d->bc[n];

	switch (grid->z_boundary_value[TOP]) {
	case IRRADIATED: break;
	case ZERO: break;
	case THERMALIZED: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid boundary condition value at TOP: %d",
					  grid->z_boundary_value[TOP]);
		return status;
		break;
	}
	switch (grid->z_boundary_value[BOTTOM]) {
	case IRRADIATED: break;
	case ZERO: break;
	case THERMALIZED: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid boundary condition at BOTTOM: %d",
					  grid->z_boundary_value[BOTTOM]);
		return status;
		break;
	}

	/* --- What the program reads of the boundary radiation, later:
		   the rest of the file -- ---------------------------------- */

	ctx->plan.top        = (grid->z_boundary_value[TOP] == IRRADIATED);
	ctx->plan.bottom     = (grid->z_boundary_value[BOTTOM] == IRRADIATED);
	ctx->plan.left_right = FALSE;
	ctx->plan.Nhoriz     = Nplane;
	ctx->plan.Nvert      = 0;

	/* --- Horizontal grid spacing and vertical stratification -- ----- */

	grid->dx = d->dx * KM_TO_M;
	grid->dy = d->dy * KM_TO_M;

	for (k = 0; k < Nz; k++) grid->z[k] *= KM_TO_M;

	for (k = 0; k < Nspace; k++) {
		rh->atmos->vturb[k] *= KM_TO_M;
		grid->vx[k] *= KM_TO_M;
		grid->vy[k] *= KM_TO_M;
		grid->vz[k] *= KM_TO_M;
	}
	/* --- Determine whether line profiles should account for shift due
		   to macroscopic velocities --                    ------------ */

	rh->atmos->moving = FALSE;
	for (k = 0; k < Nspace; k++) {
		if ((fabs(grid->vx[k]) > rh->model->vmacro_tresh) ||
			(fabs(grid->vy[k]) > rh->model->vmacro_tresh) ||
			(fabs(grid->vz[k]) > rh->model->vmacro_tresh)) {
			rh->atmos->moving = TRUE;
			break;
		}
	}
	/* --- The hydrogen density --                       -------------- */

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

/* --- The boundary radiation the program parsed (Itop and Ibottom if
	   irradiated) becomes the grid's. The routine is named getBoundary
	   in the messages, as it always was -- ------------------------- */

rh_status assignBoundary_3D(RHState *rh, BoundaryData *bd)
{
	Grid *grid = rh->atmos->grid;

	grid->Itop    = bd->Itop;
	grid->Ibottom = bd->Ibottom;
	bd->Itop = bd->Ibottom = NULL;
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

static void freeStencils(Stencil **st, int Nrays, int Nz)
{
	register int mu, k;

	if (st == NULL) return;
	for (mu = 0; mu < Nrays; mu++) {
		if (st[mu] == NULL) continue;
		for (k = 0; k < Nz; k++) {
			if (st[mu][k].longchar != NULL) {
				free(st[mu][k].longchar->stencil);
				free(st[mu][k].longchar);
			}
		}
		free(st[mu]);
	}
	free(st);
}

void freeGeometry_3D(RHState *rh, Geometry *geometry)
{
	(void) rh;
	freeStencils(geometry->stencil_uw, geometry->rays->Nrays, geometry->grid->Nz);
	freeStencils(geometry->stencil_dw, geometry->rays->Nrays, geometry->grid->Nz);
	geometry->stencil_uw = geometry->stencil_dw = NULL;
	geometry->Nlongchar                         = 0;
}

void freeGrid_3D(RHState *rh)
{
	Grid *grid = rh->atmos->grid;

	if (grid == NULL) return;
	RH_ASSERT(rh, rh->solver->geometry == NULL || (rh->solver->geometry->stencil_uw == NULL && rh->solver->geometry->stencil_dw == NULL),
			  "freeGrid", "freeGeometry must run before freeGrid");
	freeVector(&grid->z);
	freeVector(&grid->vx);
	freeVector(&grid->vy);
	freeVector(&grid->vz);
	freeRows(rh, &grid->Itop);
	freeRows(rh, &grid->Ibottom);
	grid->Nx = grid->Ny = grid->Nz = grid->Nplane = 0;
}
/* ------- end ---------------------------- freeGeometry.c ---------- */
