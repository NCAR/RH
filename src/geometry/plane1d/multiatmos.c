/* ------- file: -------------------------- multiatmos.c ------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Sep 22 16:45:38 2025 --

	   --------------------------                      ----------RH-- */

/* --- Reads atmospheric model in MULTI format. --     -------------- */

#include <ctype.h>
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
#include "error.h"
#include "inputs.h"
#include "statistics.h"
#include "xdr.h"
#include "state.h"

#define MULTI_COMMENT_CHAR "*"
#define N_HYDROGEN_MULTI   6

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- MULTIatmos.c ------------ */

rh_status MULTIatmos(RHState *rh)
{
	const char   routineName[] = "MULTIatmos";
	Grid        *grid          = rh->atmos.grid;
	register int k, n;

	char    scaleStr[21], inputLine[MAX_LINE_SIZE], *filename;
	bool_t  enhanced_atmos_ID = FALSE;
	int     Nread, Ndep, Nrequired, checkPoint;
	double *dscale = NULL, turbpress, turbelecpress, nbaryon, meanweight;

	/* --- P/Pe total ionized gas. Edited: BRC --          ------------ */

	double threshold_ion = 1.9082806;
	double gas_pressure, elec_pressure;

	struct stat statBuffer;
	rh_status   result = RH_OK;

	getCPU(rh, 2, TIME_START, NULL);

	/* --- The abundances are model data, read before the atmosphere.
		   The atmosphere is counted now, so that arrays made for an
		   earlier one are never taken for it, also when reading it
		   fails or it is refused (Q-65) --              -------------- */

	rh->atmos.generation++;

	/* --- What an atmosphere read before holds is freed first: its
		   input and the geometry built for it, which this reader makes
		   again; the rays are the model's (initRays_1D) (Q-68) -- ------ */

	freeAtmosphere(rh);
	freeGrid_1D(rh);

	/* --- Open the input file for model atmosphere in MULTI format - - */

	if ((rh->atmos.fp_atmos = fopen(rh->model.input.atmos_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->model.input.atmos_input);
	} else {
		Message(rh, "\n -- reading input file: %s\n\n",
				rh->model.input.atmos_input);
	}

	rh->atmos.NHydr = N_HYDROGEN_MULTI;

	/* --- Boundary condition at TOP of atmosphere --      ------------ */

	if (strcmp(rh->model.input.Itop, "none"))
		grid->vboundary[TOP] = IRRADIATED;
	else
		grid->vboundary[TOP] = ZERO;

	/* --- Boundary condition at BOTTOM of atmosphere --   ------------ */

	grid->vboundary[BOTTOM] = THERMALIZED;

	/* --- Read atmos ID, scale type, gravity, and number of depth
		   points --                                       ------------ */

	RH_TRY_GOTO(result, failed, getLine(rh, rh->atmos.fp_atmos, MULTI_COMMENT_CHAR, inputLine));
	if (enhanced_atmos_ID) {

		/* --- Construct atmosID from filename and last modification date */

		stat(rh->model.input.atmos_input, &statBuffer);
		if ((filename = strrchr(rh->model.input.atmos_input, '/')) != NULL)
			filename++;
		else
			filename = rh->model.input.atmos_input;
		sprintf(rh->atmos.ID, "%s (%.24s)", filename,
				asctime(localtime(&statBuffer.st_mtime)));
		Nread = 1;
	} else
		Nread = sscanf(inputLine, "%s", rh->atmos.ID);

	RH_TRY_GOTO(result, failed, getLine(rh, rh->atmos.fp_atmos, MULTI_COMMENT_CHAR, inputLine));
	Nread += sscanf(inputLine, "%20s", scaleStr);
	RH_TRY_GOTO(result, failed, getLine(rh, rh->atmos.fp_atmos, MULTI_COMMENT_CHAR, inputLine));
	Nread += sscanf(inputLine, "%lf", &rh->atmos.gravity);
	RH_TRY_GOTO(result, failed, getLine(rh, rh->atmos.fp_atmos, MULTI_COMMENT_CHAR, inputLine));
	Nread += sscanf(inputLine, "%d", &grid->Ndep);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 4, routineName, checkPoint = 1));

	/* --- Keep duplicates of some of the geometrical quantities in
		   Atmos structure --                            -------------- */

	rh->atmos.Ndim   = 1;
	rh->atmos.N      = (int *) mallocOrAbort(rh->atmos.Ndim * sizeof(int));
	rh->atmos.Nspace = Ndep = grid->Ndep;
	rh->atmos.N[0]          = Ndep;

	rh->atmos.gravity = POW10(rh->atmos.gravity) * CM_TO_M;

	/* --- Allocate space for arrays that define structure -- --------- */

	grid->tau_ref   = (double *) mallocOrAbort(Ndep * sizeof(double));
	grid->cmass     = (double *) mallocOrAbort(Ndep * sizeof(double));
	grid->height    = (double *) mallocOrAbort(Ndep * sizeof(double));
	rh->atmos.T     = (double *) mallocOrAbort(Ndep * sizeof(double));
	rh->atmos.ne    = (double *) mallocOrAbort(Ndep * sizeof(double));
	rh->atmos.vturb = (double *) mallocOrAbort(Ndep * sizeof(double));
	grid->vel       = (double *) mallocOrAbort(Ndep * sizeof(double));

	dscale = (double *) mallocOrAbort(Ndep * sizeof(double));
	for (k = 0; k < Ndep; k++) {
		RH_TRY_GOTO(result, failed, getLine(rh, rh->atmos.fp_atmos, MULTI_COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine, "%lf %lf %lf %lf %lf",
					   &dscale[k], &rh->atmos.T[k], &rh->atmos.ne[k],
					   &grid->vel[k], &rh->atmos.vturb[k]);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 5, routineName, checkPoint = 2));
	}

	switch (toupper(scaleStr[0])) {
	case 'M':
		grid->scale = COLUMN_MASS;
		for (k = 0; k < Ndep; k++)
			grid->cmass[k] = POW10(dscale[k]) * (G_TO_KG / SQ(CM_TO_M));
		break;
	case 'T':
		grid->scale = TAU500;
		for (k = 0; k < Ndep; k++) grid->tau_ref[k] = POW10(dscale[k]);
		break;
	case 'H':
		grid->scale = GEOMETRIC;
		for (k = 0; k < Ndep; k++) grid->height[k] = dscale[k] * KM_TO_M;
		break;
	default:
		result = Fail(rh, RH_E_DATA, routineName, "Unknown depth scale string in file %s: %s",
					  rh->model.input.atmos_input, scaleStr);
		goto failed;
	}
	free(dscale);
	dscale = NULL;

	for (k = 0; k < Ndep; k++) {
		grid->vel[k] *= KM_TO_M;
		rh->atmos.vturb[k] *= KM_TO_M;
		rh->atmos.ne[k] /= CUBE(CM_TO_M);
	}
	rh->atmos.moving = FALSE;
	for (k = 0; k < Ndep; k++) {
		if (fabs(grid->vel[k]) > rh->model.vmacro_tresh) {
			rh->atmos.moving = TRUE;
			break;
		}
	}
	/* --- Magnetic field is read here. --               -------------- */

	RH_TRY_GOTO(result, failed, readB(rh, &rh->atmos.Stokes));

	/* --- Read Hydrogen populations if present --       -------------- */

	rh->atmos.nH = matrix_double(rh, rh->atmos.NHydr, Ndep);
	for (k = 0; k < Ndep; k++) {
		if (getLineOrEOF(rh->atmos.fp_atmos, MULTI_COMMENT_CHAR, inputLine) == EOF) break;
		Nread = sscanf(inputLine, "%lf %lf %lf %lf %lf %lf",
					   &rh->atmos.nH[0][k], &rh->atmos.nH[1][k], &rh->atmos.nH[2][k],
					   &rh->atmos.nH[3][k], &rh->atmos.nH[4][k], &rh->atmos.nH[5][k]);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 6, routineName, checkPoint = 3));
	}
	if (k > 0 && k < Ndep) {
		result = Fail(rh, RH_E_DATA, routineName, "Reached end of input file %s before all data was read",
					  rh->model.input.atmos_input);
		goto failed;
	} else if (k == 0) {

		/* --- No hydrogen populations supplied: use LTE populations
			   like MULTI does --                          -------------- */

		if (grid->scale != COLUMN_MASS) {
			result = Fail(rh, RH_E_DATA, routineName, "Height scale should be COLUMNMASS when nH not supplied: "
													  "File %s",
						  rh->model.input.atmos_input);
			goto failed;
		}
		rh->atmos.nHtot = (double *) callocOrAbort(Ndep, sizeof(double));

		rh->atmos.H_LTE = TRUE;
		meanweight      = rh->model.avgMolWght * AMU;
		for (k = 0; k < Ndep; k++) {
			turbpress     = 0.5 * meanweight * SQ(rh->atmos.vturb[k]);
			turbelecpress = 0.5 * M_ELECTRON * SQ(rh->atmos.vturb[k]);

			/* --- Edits to prevent negative pressures --    -------------- */

			gas_pressure  = rh->atmos.gravity * grid->cmass[k];            /* BRC */
			elec_pressure = rh->atmos.ne[k] * KBOLTZMANN * rh->atmos.T[k]; /* BRC */
			if (gas_pressure < threshold_ion * elec_pressure) {
				gas_pressure = threshold_ion * elec_pressure; /* BRC */
			}
			nbaryon = (gas_pressure -
					   rh->atmos.ne[k] * (KBOLTZMANN * rh->atmos.T[k] + turbelecpress)); /* BRC */

			rh->atmos.nHtot[k] = nbaryon /
								 (rh->model.totalAbund * (KBOLTZMANN * rh->atmos.T[k] + turbpress));
		}
	} else if (k == Ndep) {
		rh->atmos.nHtot = (double *) callocOrAbort(Ndep, sizeof(double));
		for (n = 0; n < rh->atmos.NHydr; n++) {
			for (k = 0; k < Ndep; k++) {
				rh->atmos.nH[n][k] /= CUBE(CM_TO_M);
				rh->atmos.nHtot[k] += rh->atmos.nH[n][k];
			}
		}
	}

	RH_TRY_GOTO(result, failed, atmosGridFlags(rh));

	getCPU(rh, 2, TIME_POLL, "Read Atmosphere");
	return RH_OK;

	/* --- A failure closes the atmosphere file (on success it stays
		   open, as before) and frees the depth scale; the arrays
		   already made belong to the run (phase 4) --  -------------- */

failed:
	free(dscale);
	fclose(rh->atmos.fp_atmos);
	rh->atmos.fp_atmos = NULL;
	return result;
}
/* ------- end ---------------------------- MULTIatmos.c ------------ */

/* ------- begin -------------------------- convertScales.c --------- */

rh_status convertScales(RHState *rh, Geometry *geometry)
{
	register int k;

	int            ref_index, Ndep = geometry->grid->Ndep;
	double        *rho, *height, *cmass, *tau_ref, h_zero;
	ActiveBuffers *ab;
	rh_status      status;

	/* --- Convert between different depth scales --       ------------ */

	height  = geometry->grid->height;
	cmass   = geometry->grid->cmass;
	tau_ref = geometry->grid->tau_ref;

	rho = (double *) mallocOrAbort(Ndep * sizeof(double));
	for (k = 0; k < Ndep; k++)
		rho[k] = (AMU * rh->model.wght_per_H) * rh->atmos.nHtot[k];

	/* --- Get opacity of reference wavelength --          ------------ */

	Locate(rh->model.spectrum.Nspect, rh->model.spectrum.lambda, rh->model.lambda_ref, &ref_index);

	alloc_as(rh, ref_index, FALSE);
	ab     = &rh->solver.opacity.buf[ref_index];
	status = readBackground(rh, ref_index, 0, 0);
	if (status != RH_OK) {
		free_as(rh, ref_index, FALSE);
		free(rho);
		return status;
	}

	/* --- Convert to missing depth scales --              ------------ */

	switch (geometry->grid->scale) {
	case COLUMN_MASS:
		height[0]  = 0.0;
		tau_ref[0] = ab->chi_c[0] / rho[0] * cmass[0];
		for (k = 1; k < Ndep; k++) {
			height[k] = height[k - 1] - 2.0 * (cmass[k] - cmass[k - 1]) /
											(rho[k - 1] + rho[k]);
			tau_ref[k] = tau_ref[k - 1] + 0.5 * (ab->chi_c[k - 1] + ab->chi_c[k]) *
											  (height[k - 1] - height[k]);
		}
		break;
	case TAU500:
		height[0] = 0.0;
		cmass[0]  = (tau_ref[0] / ab->chi_c[0]) * rho[0];
		for (k = 1; k < Ndep; k++) {
			height[k] = height[k - 1] - 2.0 * (tau_ref[k] - tau_ref[k - 1]) /
											(ab->chi_c[k - 1] + ab->chi_c[k]);
			cmass[k] = cmass[k - 1] + 0.5 * (rho[k - 1] + rho[k]) *
										  (height[k - 1] - height[k]);
		}
		break;
	case GEOMETRIC:
		cmass[0] = (rh->atmos.nHtot[0] * rh->model.totalAbund + rh->atmos.ne[0]) *
				   (KBOLTZMANN * rh->atmos.T[0] / rh->atmos.gravity);
		tau_ref[0] = 0.5 * ab->chi_c[0] * (height[0] - height[1]);
		if (tau_ref[0] > 1.0) tau_ref[0] = 0.0;
		for (k = 1; k < Ndep; k++) {
			cmass[k] = cmass[k - 1] + 0.5 * (rho[k - 1] + rho[k]) *
										  (height[k - 1] - height[k]);
			tau_ref[k] = tau_ref[k - 1] + 0.5 * (ab->chi_c[k - 1] + ab->chi_c[k]) *
											  (height[k - 1] - height[k]);
		}
		break;
	}
	free_as(rh, ref_index, FALSE);

	if ((geometry->grid->scale == COLUMN_MASS) || (geometry->grid->scale == TAU500)) {
		status = zeroPointAtUnityTau(rh, "convertScales", rh->atmos.ID, Ndep, tau_ref,
									 height, &h_zero);
		if (status != RH_OK) {
			free(rho);
			return status;
		}
		for (k = 0; k < Ndep; k++) height[k] = height[k] - h_zero;
	}

	free(rho);
	return RH_OK;
}
/* ------- end ---------------------------- convertScales.c --------- */

/* ------- begin -------------------------- getBoundary.c ----------- */

rh_status getBoundary_1D(RHState *rh)
{
	const char routineName[] = "getBoundary";
	Grid      *grid          = rh->atmos.grid;

	bool_t result = TRUE;
	FILE  *fp_Itop;
	XDR    xdrs;

	switch (grid->vboundary[TOP]) {
	case ZERO: break;
	case THERMALIZED: break;
	case IRRADIATED:

		Message(rh, "\n -- reading irradiance input file: %s\n\n",
				rh->model.input.Itop);

		grid->Itop = matrix_double(rh, rh->model.spectrum.Nspect, rh->model.rays.Nrays);

		/* --- Open input file for irradiation at TOP --     -------------- */

		if ((fp_Itop = fopen(rh->model.input.Itop, "r")) == NULL) {
			return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->model.input.Itop);
		}
		xdrstdio_create(&xdrs, fp_Itop, XDR_DECODE);

		result &= xdr_vector(&xdrs, (char *) grid->Itop[0],
							 rh->model.spectrum.Nspect * rh->model.rays.Nrays,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		if (!result) {
			xdr_destroy(&xdrs);
			fclose(fp_Itop);
			return Fail(rh, RH_E_DATA, routineName, "Unable to read irradiation data at TOP of atmosphere");
		}
		xdr_destroy(&xdrs);
		fclose(fp_Itop);
		break;
	case REFLECTIVE:
		break;
	default:
		RH_ASSERT(rh, FALSE, routineName,
				  "Invalid boundary condition at the TOP of atmosphere");
	}

	switch (grid->vboundary[BOTTOM]) {
	case ZERO: break;
	case THERMALIZED: break;
	case IRRADIATED:
		grid->Ibottom = matrix_double(rh, rh->model.spectrum.Nspect, rh->model.rays.Nrays);

		/* --- Infalling intensities at BOTTOM should be read here -- --- */

		RH_ASSERT(rh, FALSE, routineName,
				  "Boundary condition IRRADIATED at BOTTOM not yet implemented");
		break;
	case REFLECTIVE:
		break;
	default:
		RH_ASSERT(rh, FALSE, routineName,
				  "Invalid boundary condition at the BOTTOM of atmosphere");
	}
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

void freeGeometry_1D(RHState *rh, Geometry *geometry)
{
	/* --- The 1-D geometry owns nothing: the grid and the boundary
		   radiation are the atmosphere's (freeGrid_1D) --  -------------- */

	(void) rh;
	(void) geometry;
}

void freeGrid_1D(RHState *rh)
{
	Grid *grid = rh->atmos.grid;

	if (grid == NULL) return;
	freeVector(&grid->height);
	freeVector(&grid->cmass);
	freeVector(&grid->tau_ref);
	freeVector(&grid->vel);
	freeRows(rh, &grid->Itop);
	freeRows(rh, &grid->Ibottom);
	grid->Ndep = 0;
}
/* ------- end ---------------------------- freeGeometry.c ---------- */
