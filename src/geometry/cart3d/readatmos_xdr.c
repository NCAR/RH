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
#include <time.h>
#include <sys/types.h>
#include <sys/stat.h>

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

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

static XDR xdrs;

/* ------- begin -------------------------- readAtmos.c ------------- */

rh_status readAtmos_3D(RHState *rh)
{
	const char   routineName[] = "readAtmos";
	Grid        *grid          = rh->atmos.grid;
	register int n, k;

	char       *filename;
	int         result, Nx, Ny, Nplane, Nz, Nspace, bc[2];
	struct stat statBuffer;
	rh_status   status;

	getCPU(rh, 2, TIME_START, NULL);

	/* --- The abundances are model data, read before the atmosphere.
		   The atmosphere is counted now, so that arrays made for an
		   earlier one are never taken for it, also when reading it
		   fails or it is refused (Q-65) --              -------------- */

	rh->atmos.generation++;

	/* --- What an atmosphere read before holds is freed first: its
		   input and the geometry built for it. The rays are the
		   model's (initRays_3D) and stay (Q-68) --          -------------- */

	freeAtmosphere(rh);
	freeGeometry_3D(rh, rh->solver.geometry);
	freeGrid_3D(rh);

	/* --- Open input file for atmospheric model --        ------------ */

	if ((rh->atmos.fp_atmos = fopen(rh->model.input.atmos_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->model.input.atmos_input);
	}
	/* --- Construct atmosID from filename and last modification date - */

	stat(rh->model.input.atmos_input, &statBuffer);
	if ((filename = strrchr(rh->model.input.atmos_input, '/')))
		filename++;
	else
		filename = rh->model.input.atmos_input;
	sprintf(rh->atmos.ID, "%s (%.24s)", filename,
			asctime(localtime(&statBuffer.st_mtime)));

	xdrstdio_create(&xdrs, rh->atmos.fp_atmos, XDR_DECODE);

	/* --- Read size of horizontal and vertical grids --   ------------ */

	result = xdr_int(&xdrs, &Nx);
	result &= xdr_int(&xdrs, &Ny);
	result &= xdr_int(&xdrs, &Nz);

	result &= xdr_int(&xdrs, &rh->atmos.NHydr);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read grid size and NHydr from file %s", rh->model.input.atmos_input);
		goto failed;
	}
	if (rh->atmos.NHydr < 2 && !rh->atmos.H_LTE) {
		status = Fail(rh, RH_E_DATA, routineName, "NHydr has to be at least 2, not %d to run with"
												  " NLTE hydrogen populations in background\n",
					  rh->atmos.NHydr);
		goto failed;
	}

	/* --- Keep duplicates of some of the geometrical quantities in
		   Atmos structure --                            -------------- */

	rh->atmos.Ndim = 3;
	rh->atmos.N    = (int *) mallocOrAbort(rh->atmos.Ndim * sizeof(int));
	rh->atmos.N[0] = grid->Nx = Nx;
	rh->atmos.N[1] = grid->Ny = Ny;
	rh->atmos.N[2] = grid->Nz = Nz;
	grid->Nplane = Nplane = Nx * Ny;
	rh->atmos.Nspace = Nspace = Nplane * Nz;

	/* --- Get the boundary conditions --                  ------------ */

	grid->x_boundary = PERIODIC;
	grid->y_boundary = PERIODIC;

	result = xdr_vector(&xdrs, (char *) bc, 2,
						sizeof(int), (xdrproc_t) rh_xdr_int);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read boundary conditions from file %s", rh->model.input.atmos_input);
		goto failed;
	}
	for (n = 0; n < 2; n++)
		grid->z_boundary_value[n] = (enum boundval) bc[n];

	switch (grid->z_boundary_value[TOP]) {
	case IRRADIATED: break;
	case ZERO: break;
	case THERMALIZED: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid boundary condition value at TOP: %d",
					  grid->z_boundary_value[TOP]);
		goto failed;
		break;
	}
	switch (grid->z_boundary_value[BOTTOM]) {
	case IRRADIATED: break;
	case ZERO: break;
	case THERMALIZED: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid boundary condition at BOTTOM: %d",
					  grid->z_boundary_value[BOTTOM]);
		goto failed;
		break;
	}

	/* --- Get horizontal grid spacing and vertical stratification --  */

	result = xdr_double(&xdrs, &grid->dx);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read dx from file %s", rh->model.input.atmos_input);
		goto failed;
	}
	grid->dx *= KM_TO_M;
	result = xdr_double(&xdrs, &grid->dy);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read dy from file %s", rh->model.input.atmos_input);
		goto failed;
	}
	grid->dy *= KM_TO_M;

	grid->z = (double *) mallocOrAbort(Nz * sizeof(double));
	result  = xdr_vector(&xdrs, (char *) grid->z, Nz,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read z grid from file %s", rh->model.input.atmos_input);
		goto failed;
	}
	for (k = 0; k < Nz; k++) grid->z[k] *= KM_TO_M;

	/* --- Allocate space for atmospheric physics --     -------------- */

	rh->atmos.T     = (double *) mallocOrAbort(Nspace * sizeof(double));
	rh->atmos.ne    = (double *) mallocOrAbort(Nspace * sizeof(double));
	rh->atmos.vturb = (double *) mallocOrAbort(Nspace * sizeof(double));

	result = xdr_vector(&xdrs, (char *) rh->atmos.T, Nspace,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) rh->atmos.ne, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) rh->atmos.vturb, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read atmospheric quantities from file %s", rh->model.input.atmos_input);
		goto failed;
	}

	grid->vx = (double *) mallocOrAbort(Nspace * sizeof(double));
	grid->vy = (double *) mallocOrAbort(Nspace * sizeof(double));
	grid->vz = (double *) mallocOrAbort(Nspace * sizeof(double));

	result = xdr_vector(&xdrs, (char *) grid->vx, Nspace,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) grid->vy, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) grid->vz, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read velocities from file %s", rh->model.input.atmos_input);
		goto failed;
	}

	for (k = 0; k < Nspace; k++) {
		rh->atmos.vturb[k] *= KM_TO_M;
		grid->vx[k] *= KM_TO_M;
		grid->vy[k] *= KM_TO_M;
		grid->vz[k] *= KM_TO_M;
	}
	/* --- Determine whether line profiles should account for shift due
		   to macroscopic velocities --                    ------------ */

	rh->atmos.moving = FALSE;
	for (k = 0; k < Nspace; k++) {
		if ((fabs(grid->vx[k]) > rh->model.vmacro_tresh) ||
			(fabs(grid->vy[k]) > rh->model.vmacro_tresh) ||
			(fabs(grid->vz[k]) > rh->model.vmacro_tresh)) {
			rh->atmos.moving = TRUE;
			break;
		}
	}
	/* --- Finally, get the hydrogen density --          -------------- */

	rh->atmos.nH = matrix_double(rh, rh->atmos.NHydr, Nspace);
	result       = xdr_vector(&xdrs, (char *) rh->atmos.nH[0], rh->atmos.NHydr * Nspace,
							  sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read hydrogen density from file %s", rh->model.input.atmos_input);
		goto failed;
	}
	rh->atmos.nHtot = (double *) callocOrAbort(Nspace, sizeof(double));
	for (n = 0; n < rh->atmos.NHydr; n++) {
		for (k = 0; k < Nspace; k++) {
			rh->atmos.nHtot[k] += rh->atmos.nH[n][k];
		}
	}
	/* --- Magnetic field is read here --                -------------- */

	RH_TRY_GOTO(status, failed, readB(rh, &rh->atmos.Stokes));
	RH_TRY_GOTO(status, failed, atmosGridFlags(rh));

	getCPU(rh, 2, TIME_POLL, "Read Atmosphere");
	return RH_OK;

	/* --- A failure destroys the XDR stream and closes the file (on
		   success getBoundary_3D reads on and closes it); the arrays
		   already made belong to the run (phase 4) --  -------------- */

failed:
	xdr_destroy(&xdrs);
	fclose(rh->atmos.fp_atmos);
	rh->atmos.fp_atmos = NULL;
	return status;
}
/* ------- end ---------------------------- readAtmos.c ------------- */

/* ------- begin -------------------------- getBoundary.c ----------- */

rh_status getBoundary_3D(RHState *rh)
{
	const char routineName[] = "getBoundary";
	Grid      *grid          = rh->atmos.grid;
	bool_t     result        = TRUE;
	int        Nplane = grid->Nplane, Nspect = rh->model.spectrum.Nspect;

	/* --- Read boundary conditions and irradiation. First VERTICAL
		   boundary conditions --                        -------------- */

	switch (grid->z_boundary_value[TOP]) {
	case IRRADIATED:
		grid->Itop = matrix_double(rh, Nspect, Nplane);
		result &= xdr_vector(&xdrs, (char *) grid->Itop[0],
							 Nspect * Nplane, sizeof(double),
							 (xdrproc_t) rh_xdr_double);
		break;
	default:
		grid->Itop = NULL;
	}

	switch (grid->z_boundary_value[BOTTOM]) {
	case IRRADIATED:
		grid->Ibottom = matrix_double(rh, Nspect, Nplane);
		result &= xdr_vector(&xdrs, (char *) grid->Ibottom[0],
							 Nspect * Nplane, sizeof(double),
							 (xdrproc_t) rh_xdr_double);
		break;
	default:
		grid->Ibottom = NULL;
	}
	if (!result) {
		xdr_destroy(&xdrs);
		fclose(rh->atmos.fp_atmos);
		rh->atmos.fp_atmos = NULL;
		return Fail(rh, RH_E_DATA, routineName, "Unable to read boundary irradiation from file %s",
					rh->model.input.atmos_input);
	}

	xdr_destroy(&xdrs);
	fclose(rh->atmos.fp_atmos);
	rh->atmos.fp_atmos = NULL;
	return RH_OK;
}
/* ------- end ---------------------------- getBoundary.c ----------- */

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
	Grid *grid = rh->atmos.grid;

	if (grid == NULL) return;
	RH_ASSERT(rh, rh->solver.geometry == NULL || (rh->solver.geometry->stencil_uw == NULL && rh->solver.geometry->stencil_dw == NULL),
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
