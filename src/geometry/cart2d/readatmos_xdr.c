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

rh_status readAtmos(RHState *rh, Geometry *geometry)
{
	const char   routineName[] = "readAtmos";
	register int n, k, l;

	char       *filename;
	int         result, Nx, Nz, Nspace, bc[3];
	struct stat statBuffer;
	rh_status   status;

	getCPU(rh, 2, TIME_START, NULL);

	/* --- The abundances are model data, read before the atmosphere.
		   The atmosphere is counted now, so that arrays made for an
		   earlier one are never taken for it, also when reading it
		   fails or it is refused (Q-65) --              -------------- */

	rh->atmos.generation++;

	/* --- What an atmosphere read before holds is freed first: its
		   input and the geometry built for it, rays included, which
		   this reader makes again (Q-68) --              -------------- */

	freeAtmosphere(rh);
	freeGeometry(rh, geometry);

	/* --- Open input file for model atmosphere --       -------------- */

	if ((rh->atmos.fp_atmos = fopen(rh->input.atmos_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->input.atmos_input);
	}
	/* --- Construct atmosID from filename and last modification date - */

	stat(rh->input.atmos_input, &statBuffer);
	if ((filename = strrchr(rh->input.atmos_input, '/')) != NULL)
		filename++;
	else
		filename = rh->input.atmos_input;
	sprintf(rh->atmos.ID, "%s (%.24s)", filename,
			asctime(localtime(&statBuffer.st_mtime)));

	xdrstdio_create(&xdrs, rh->atmos.fp_atmos, XDR_DECODE);

	/* --- Read size of horizontal and vertical grids, --  ------------ */

	result = xdr_int(&xdrs, &Nx);
	result &= xdr_int(&xdrs, &Nz);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read grid size from file %s", rh->input.atmos_input);
		goto failed;
	}
	Nspace = Nx * Nz;

	/* --- Number of hydrogen levels to be used in background -- ------ */

	result = xdr_int(&xdrs, &rh->atmos.NHydr);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read NHydr from file %s", rh->input.atmos_input);
		goto failed;
	}
	if (rh->atmos.NHydr < 2 && !rh->atmos.H_LTE) {
		status = Fail(rh, RH_E_DATA, routineName, "NHydr has to be at least 2, not %d to run with\n"
												  " NLTE hydrogen populations in background\n",
					  rh->atmos.NHydr);
		goto failed;
	}

	/* --- Keep duplicates of some of the geometrical dimensions in
		   Atmos structure --                            -------------- */

	rh->atmos.Ndim = 2;
	rh->atmos.N    = (int *) mallocOrAbort(rh->atmos.Ndim * sizeof(int));
	rh->atmos.N[0] = geometry->Nx = Nx;
	rh->atmos.N[1] = geometry->Nz = Nz;
	rh->atmos.Nspace              = Nspace;

	/* --- Get the boundary conditions --                  ------------ */

	result = xdr_vector(&xdrs, (char *) bc, 3,
						sizeof(int), (xdrproc_t) rh_xdr_int);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read boundary conditions from file %s", rh->input.atmos_input);
		goto failed;
	}
	geometry->hboundary = (enum boundary) bc[0];
	for (n = 0; n < 2; n++)
		geometry->bvalue[n] = (enum boundval) bc[1 + n];

	/* --- Check the validity of boundary conditions and values -- ---- */

	switch (geometry->hboundary) {
	case FIXED: break;
	case PERIODIC: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid horizontal boundary condition: %d",
					  geometry->hboundary);
		goto failed;
		break;
	}

	switch (geometry->bvalue[TOP]) {
	case IRRADIATED: break;
	case ZERO: break;
	case THERMALIZED: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid boundary value at TOP: %d",
					  geometry->bvalue[TOP]);
		goto failed;
		break;
	}
	switch (geometry->bvalue[BOTTOM]) {
	case IRRADIATED: break;
	case ZERO: break;
	case THERMALIZED: break;
	default:
		status = Fail(rh, RH_E_DATA, routineName, "Invalid boundary value at BOTTOM: %d",
					  geometry->bvalue[BOTTOM]);
		goto failed;
		break;
	}

	/* --- Get increments in x, store and check for monotonicity -- --- */

	geometry->dx = (double *) mallocOrAbort(Nx * sizeof(double));
	result       = xdr_vector(&xdrs, (char *) geometry->dx, Nx,
							  sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read x grid from file %s", rh->input.atmos_input);
		goto failed;
	}

	for (l = 0; l < ((geometry->hboundary == PERIODIC) ? Nx : Nx - 1); l++) {
		geometry->dx[l] *= KM_TO_M;
		if (geometry->dx[l] <= 0.0) {
			status = Fail(rh, RH_E_DATA, routineName, "At l = %d: \n  x does not increase "
													  "strictly monotonically towards the right",
						  l);
			goto failed;
		}
	}
	geometry->x    = (double *) mallocOrAbort(Nx * sizeof(double));
	geometry->x[0] = 0.0;
	for (l = 0; l < Nx - 1; l++)
		geometry->x[l + 1] = geometry->x[l] + geometry->dx[l];

	/* --- Get vertical grid --                          -------------- */

	geometry->z = (double *) mallocOrAbort(Nz * sizeof(double));
	result      = xdr_vector(&xdrs, (char *) geometry->z, Nz,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read z grid from file %s", rh->input.atmos_input);
		goto failed;
	}
	for (k = 0; k < Nz; k++) geometry->z[k] *= KM_TO_M;

	geometry->dz = (double *) mallocOrAbort(Nz * sizeof(double));
	for (k = 0; k < Nz - 1; k++) {
		geometry->dz[k] = geometry->z[k] - geometry->z[k + 1];
		if (geometry->dz[k] <= 0.0) {
			status = Fail(rh, RH_E_DATA, routineName, "At k = %d:\n z does not decrease "
													  "strictly monotonically towards the bottom",
						  k);
			goto failed;
		}
	}
	geometry->dz[Nz - 1] = 0.0;

	/* --- The atmospheric physics --                      ------------ */

	rh->atmos.T     = (double *) mallocOrAbort(Nspace * sizeof(double));
	rh->atmos.ne    = (double *) mallocOrAbort(Nspace * sizeof(double));
	rh->atmos.vturb = (double *) mallocOrAbort(Nspace * sizeof(double));
	geometry->vx    = (double *) mallocOrAbort(Nspace * sizeof(double));
	geometry->vz    = (double *) mallocOrAbort(Nspace * sizeof(double));

	/* --- Read quantities from atmosFile --               ------------ */

	result = xdr_vector(&xdrs, (char *) rh->atmos.T, Nspace,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) rh->atmos.ne, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) rh->atmos.vturb, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->vx, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) geometry->vz, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read atmospheric quantities from file %s", rh->input.atmos_input);
		goto failed;
	}

	/* --- Convert input velocities from km/s to m/s --    ------------ */

	for (k = 0; k < Nspace; k++) {
		rh->atmos.vturb[k] *= KM_TO_M;
		geometry->vx[k] *= KM_TO_M;
		geometry->vz[k] *= KM_TO_M;
	}
	/* --- Determine whether line profiles should account for shift due
		   to macroscopic velocities --                    ------------ */

	rh->atmos.moving = FALSE;
	for (k = 0; k < Nspace; k++) {
		if ((fabs(geometry->vx[k]) > rh->atmos.vmacro_tresh) ||
			(fabs(geometry->vz[k]) > rh->atmos.vmacro_tresh)) {
			rh->atmos.moving = TRUE;
			break;
		}
	}
	/* --- Finally, the hydrogen densities --            -------------- */

	rh->atmos.nH = matrix_double(rh, rh->atmos.NHydr, Nspace);
	result       = xdr_vector(&xdrs, (char *) rh->atmos.nH[0], rh->atmos.NHydr * Nspace,
							  sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read hydrogen density from file %s", rh->input.atmos_input);
		goto failed;
	}
	rh->atmos.nHtot = (double *) callocOrAbort(Nspace, sizeof(double));
	for (n = 0; n < rh->atmos.NHydr; n++) {
		for (k = 0; k < Nspace; k++) {
			rh->atmos.nHtot[k] += rh->atmos.nH[n][k];
		}
	}
	/* --- Get angle-quadrature and copy geometry independent quantities
		   Nrays and wmu to atmos structure. --          -------------- */

	RH_TRY_GOTO(status, failed, getAngleQuadr(rh, geometry));
	rh->atmos.Nrays = geometry->Nrays;
	rh->atmos.wmu   = geometry->wmu;

	/* --- Magnetic field is read here. --               -------------- */

	RH_TRY_GOTO(status, failed, readB(rh, &rh->atmos.Stokes));
	RH_TRY_GOTO(status, failed, atmosGridFlags(rh));

	getCPU(rh, 2, TIME_POLL, "Read Atmosphere");
	return RH_OK;

	/* --- A failure destroys the XDR stream and closes the file (on
		   success getBoundary reads on and closes it); the arrays
		   already made belong to the run (phase 4) --  -------------- */

failed:
	xdr_destroy(&xdrs);
	fclose(rh->atmos.fp_atmos);
	rh->atmos.fp_atmos = NULL;
	return status;
}
/* ------- end ---------------------------- readAtmos.c ------------- */

/* ------- begin -------------------------- getBoundary.c ----------- */

rh_status getBoundary(RHState *rh, Geometry *geometry)
{
	const char routineName[] = "getBoundary";

	bool_t result = TRUE;
	int    Nx = geometry->Nx, Nz = geometry->Nz, Nspect = rh->spectrum.Nspect;

	/* --- Read boundary conditions and irradiation. First VERTICAL
		   boundary conditions --                        -------------- */

	switch (geometry->bvalue[TOP]) {
	case IRRADIATED:
		geometry->Itop = matrix_double(rh, Nspect, Nx);
		result &= xdr_vector(&xdrs, (char *) geometry->Itop[0], Nspect * Nx,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		break;
	default:
		geometry->Itop = NULL;
	}

	switch (geometry->bvalue[BOTTOM]) {
	case IRRADIATED:
		geometry->Ibottom = matrix_double(rh, Nspect, Nx);
		result &= xdr_vector(&xdrs, (char *) geometry->Ibottom[0], Nspect * Nx,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		break;
	default:
		geometry->Ibottom = NULL;
	}
	/* --- Get the HORIZONTAL boundary conditions --        ----------- */

	switch (geometry->hboundary) {
	case FIXED:
		geometry->Ileft  = matrix_double(rh, Nspect, Nz);
		geometry->Iright = matrix_double(rh, Nspect, Nz);

		result &= xdr_vector(&xdrs, (char *) geometry->Ileft[0], Nspect * Nz,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) geometry->Iright[0], Nspect * Nz,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		break;
	case PERIODIC:
		geometry->Ileft = NULL;
		break;
	}
	if (!result) {
		xdr_destroy(&xdrs);
		fclose(rh->atmos.fp_atmos);
		rh->atmos.fp_atmos = NULL;
		return Fail(rh, RH_E_DATA, routineName, "Unable to read proper amount from input atmosphere");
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

void freeGeometry(RHState *rh, Geometry *geometry)
{
	register int mu, l;

	if (geometry->longchar != NULL) {
		for (mu = 0; mu < geometry->Nrays; mu++) {
			if (geometry->longchar[mu] == NULL) continue;
			for (l = 0; l < 2 * geometry->Nz; l++)
				if (geometry->longchar[mu][l].Nlc > 0) free(geometry->longchar[mu][l].stencil);
			free(geometry->longchar[mu]);
		}
		free(geometry->longchar);
		geometry->longchar = NULL;
	}
	if (geometry->stencil != NULL) {
		for (mu = 0; mu < geometry->Nrays; mu++) free(geometry->stencil[mu]);
		free(geometry->stencil);
		geometry->stencil = NULL;
	}
	freeVector(&geometry->x);
	freeVector(&geometry->dx);
	freeVector(&geometry->z);
	freeVector(&geometry->dz);
	freeVector(&geometry->vx);
	freeVector(&geometry->vz);
	freeVector(&geometry->mux);
	freeVector(&geometry->muy);
	freeVector(&geometry->muz);
	freeVector(&geometry->wmu);
	freeRows(rh, &geometry->Itop);
	freeRows(rh, &geometry->Ibottom);
	freeRows(rh, &geometry->Ileft);
	freeRows(rh, &geometry->Iright);
	geometry->Nrays = 0;
}
/* ------- end ---------------------------- freeGeometry.c ---------- */
