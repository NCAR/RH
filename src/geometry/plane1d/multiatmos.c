/* ------- file: -------------------------- multiatmos.c ------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Sep 22 16:45:38 2025 --

	   --------------------------                      ----------RH-- */

/* --- Builds the atmosphere of 1-D from the model in MULTI format, as
	   the program parsed it (atmosio.c). --           -------------- */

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
#include "atmosio.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- buildAtmos.c ----------- */

/* --- The atmosphere of 1-D from what the program parsed (MULTI
	   format, atmosio.h): the depth scale, the units, the moving
	   test, nHtot (from nH, or the LTE hydrogen of MULTI from the gas
	   pressure with the abundances) and the grid flags. The arrays of
	   the parse are adopted. The routine is named MULTIatmos in the
	   messages, as it always was -- ------------------------------ */

rh_status buildAtmos_1D(RHState *rh, AtmosData *ad, AtmosReader *ctx)
{
	const char   routineName[] = "MULTIatmos";
	Grid        *grid          = rh->atmos->grid;
	Atmos1DData *d             = &ad->u.d1;
	register int k, n;

	int     Ndep;
	double *dscale, turbpress, turbelecpress, nbaryon, meanweight;

	/* --- P/Pe total ionized gas. Edited: BRC --          ------------ */

	double threshold_ion = 1.9082806;
	double gas_pressure, elec_pressure;

	/* --- The abundances are model data, read before the atmosphere.
		   The atmosphere is counted now, so that arrays made for an
		   earlier one are never taken for it, also when reading it
		   fails or it is refused (Q-65) --              -------------- */

	rh->atmos->generation++;

	/* --- What an atmosphere read before holds is freed first: its
		   input and the geometry built for it, which this reader makes
		   again; the rays are the model's (initRays_1D) (Q-68) -- ------ */

	freeAtmosphere(rh);
	freeGrid_1D(rh);

	rh->atmos->NHydr = N_HYDROGEN_MULTI;

	/* --- Boundary condition at TOP of atmosphere --      ------------ */

	if (ad->boundaryGiven ? ad->topIrradiated : strcmp(rh->options->input.Itop, "none") != 0)
		grid->vboundary[TOP] = IRRADIATED;
	else
		grid->vboundary[TOP] = ZERO;

	/* --- Boundary condition at BOTTOM of atmosphere --   ------------ */

	grid->vboundary[BOTTOM] = THERMALIZED;

	/* --- What the program reads of the boundary radiation, later -- - */

	ctx->plan.top    = (grid->vboundary[TOP] == IRRADIATED);
	ctx->plan.bottom = FALSE;

	memcpy(rh->atmos->ID, d->ID, sizeof(rh->atmos->ID));
	grid->Ndep = d->Ndep;

	/* --- Keep duplicates of some of the geometrical quantities in
		   Atmos structure --                            -------------- */

	rh->atmos->Ndim   = 1;
	rh->atmos->N      = (int *) mallocOrAbort(rh->atmos->Ndim * sizeof(int));
	rh->atmos->Nspace = Ndep = grid->Ndep;
	rh->atmos->N[0]          = Ndep;

	rh->atmos->gravity = POW10(d->gravity) * CM_TO_M;

	/* --- Allocate space for arrays that define structure, and adopt
		   the columns of the parse -- ------------------------------ */

	grid->tau_ref    = (double *) mallocOrAbort(Ndep * sizeof(double));
	grid->cmass      = (double *) mallocOrAbort(Ndep * sizeof(double));
	grid->height     = (double *) mallocOrAbort(Ndep * sizeof(double));
	rh->atmos->T     = d->T;
	rh->atmos->ne    = d->ne;
	rh->atmos->vturb = d->vturb;
	grid->vel        = d->vel;
	rh->atmos->nH    = d->nH;
	dscale           = d->dscale;
	d->T = d->ne = d->vturb = d->vel = d->dscale = NULL;
	d->nH                                        = NULL;

	switch (toupper(d->scaleStr[0])) {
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
		free(dscale);
		return Fail(rh, RH_E_DATA, routineName, "Unknown depth scale string in file %s: %s",
					rh->options->input.atmos_input, d->scaleStr);
	}
	free(dscale);

	for (k = 0; k < Ndep; k++) {
		grid->vel[k] *= KM_TO_M;
		rh->atmos->vturb[k] *= KM_TO_M;
		rh->atmos->ne[k] /= CUBE(CM_TO_M);
	}
	rh->atmos->moving = FALSE;
	for (k = 0; k < Ndep; k++) {
		if (velocityMoves(grid->vel[k], rh->model->vmacro_tresh)) {
			rh->atmos->moving = TRUE;
			break;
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

	/* --- The hydrogen populations if the file has them -- ----------- */

	if (d->NnH == 0) {

		/* --- No hydrogen populations supplied: use LTE populations
			   like MULTI does --                          -------------- */

		if (grid->scale != COLUMN_MASS) {
			return Fail(rh, RH_E_DATA, routineName, "Height scale should be COLUMNMASS when nH not supplied: "
													"File %s",
						rh->options->input.atmos_input);
		}
		rh->atmos->nHtot = (double *) callocOrAbort(Ndep, sizeof(double));

		rh->atmos->H_LTE = TRUE;
		meanweight       = rh->model->avgMolWght * AMU;
		for (k = 0; k < Ndep; k++) {
			turbpress     = 0.5 * meanweight * SQ(rh->atmos->vturb[k]);
			turbelecpress = 0.5 * M_ELECTRON * SQ(rh->atmos->vturb[k]);

			/* --- Edits to prevent negative pressures --    -------------- */

			gas_pressure  = rh->atmos->gravity * grid->cmass[k];             /* BRC */
			elec_pressure = rh->atmos->ne[k] * KBOLTZMANN * rh->atmos->T[k]; /* BRC */
			if (gas_pressure < threshold_ion * elec_pressure) {
				gas_pressure = threshold_ion * elec_pressure; /* BRC */
			}
			nbaryon = (gas_pressure -
					   rh->atmos->ne[k] * (KBOLTZMANN * rh->atmos->T[k] + turbelecpress)); /* BRC */

			rh->atmos->nHtot[k] = nbaryon /
								  (rh->model->totalAbund * (KBOLTZMANN * rh->atmos->T[k] + turbpress));
		}
	} else {
		rh->atmos->nHtot = (double *) callocOrAbort(Ndep, sizeof(double));
		for (n = 0; n < rh->atmos->NHydr; n++) {
			for (k = 0; k < Ndep; k++) {
				rh->atmos->nH[n][k] /= CUBE(CM_TO_M);
				rh->atmos->nHtot[k] += rh->atmos->nH[n][k];
			}
		}
	}

	return atmosGridFlags(rh);
}
/* ------- end ---------------------------- buildAtmos.c ----------- */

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
		rho[k] = (AMU * rh->model->wght_per_H) * rh->atmos->nHtot[k];

	/* --- Get opacity of reference wavelength --          ------------ */

	Locate(rh->model->spectrum.Nspect, rh->model->spectrum.lambda, rh->model->lambda_ref, &ref_index);

	if ((status = alloc_as(rh, ref_index, FALSE)) != RH_OK) {
		free(rho);
		return status;
	}
	ab     = &rh->solver->opacity.buf[ref_index];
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
		cmass[0] = (rh->atmos->nHtot[0] * rh->model->totalAbund + rh->atmos->ne[0]) *
				   (KBOLTZMANN * rh->atmos->T[0] / rh->atmos->gravity);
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
		status = zeroPointAtUnityTau(rh, "convertScales", rh->atmos->ID, Ndep, tau_ref,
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

/* ------- begin -------------------------- assignBoundary.c -------- */

/* --- The boundary radiation the program parsed (the irradiation at
	   the top, Nspect x Nrays) becomes the grid's. The routine is
	   named getBoundary in the messages, as it always was -- ------- */

rh_status assignBoundary_1D(RHState *rh, BoundaryData *bd)
{
	const char routineName[] = "getBoundary";
	Grid      *grid          = rh->atmos->grid;

	switch (grid->vboundary[TOP]) {
	case ZERO: break;
	case THERMALIZED: break;
	case IRRADIATED:
		grid->Itop = bd->Itop;
		bd->Itop   = NULL;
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
		RH_TRY(allocMatrixDouble(rh, rh->model->spectrum.Nspect, rh->model->rays.Nrays, &grid->Ibottom));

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

void freeGeometry_1D(RHState *rh, Geometry *geometry)
{
	/* --- The 1-D geometry owns nothing: the grid and the boundary
		   radiation are the atmosphere's (freeGrid_1D) --  -------------- */

	(void) rh;
	(void) geometry;
}

void freeGrid_1D(RHState *rh)
{
	Grid *grid = rh->atmos->grid;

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
