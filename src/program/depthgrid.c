/* ------- file: -------------------------- depthgrid.c ----------------

	   The depth cut of a descriptor (depthgrid.h, Q-171).

	   --------------------------                      ----------RH-- */

#include <string.h>

#include "rh.h"
#include "atmos.h"
#include "error.h"
#include "state.h"
#include "setatmos.h"
#include "depthgrid.h"

#define MIN_DEPTH_POINTS 3 /* what the solver needs of an atmosphere (the API's lower limit) */

/* ------- begin -------------------------- rhDepthCut -------------- */

static void moveDown(double *a, int k0, int n)
{
	if (a != NULL) memmove(a, a + k0, (size_t) n * sizeof(double));
}

/* the first point (from the top) with T <= tmax, -1 when there is none; the T range of the column in *lo and *hi */

static int firstCool(const double *T, int N, double tmax, double *lo, double *hi)
{
	int k, first = -1;

	*lo = *hi = T[0];
	for (k = 0; k < N; k++) {
		if (T[k] < *lo) *lo = T[k];
		if (T[k] > *hi) *hi = T[k];
		if (first < 0 && T[k] <= tmax) first = k;
	}
	return first;
}

rh_status rhDepthCut(RHState *rh, RHAtmosInput *in, double tmax, DepthCut *cut)
{
	const char   routineName[] = "rhDepthCut";
	Atmos1DData *d             = &in->atmos;
	int          N             = d->Ndep, k0, n, left;
	double       lo, hi;

	cut->first        = 0;
	cut->ndepOriginal = N;
	if (N < 1 || d->T == NULL) return Fail(rh, RH_E_DATA, routineName, "atmosphere.depth_cut.t_max = %g K: the atmosphere has no depth points", tmax);
	k0 = firstCool(d->T, N, tmax, &lo, &hi);
	if (k0 < 0)
		return Fail(rh, RH_E_DATA, routineName,
					"atmosphere.depth_cut.t_max = %g K: no depth point of the atmosphere has T <= t_max (T is %.6g to %.6g K over its %d points)", tmax, lo, hi, N);
	left = N - k0;
	if (left < MIN_DEPTH_POINTS)
		return Fail(rh, RH_E_DATA, routineName,
					"atmosphere.depth_cut.t_max = %g K: only %d of the %d depth points would be left (the first with T <= t_max is point %d, T = %.6g K; T is %.6g to %.6g K); at least %d are needed",
					tmax, left, N, k0, d->T[k0], lo, hi, MIN_DEPTH_POINTS);
	cut->first = k0;
	if (k0 == 0) return RH_OK;

	moveDown(d->dscale, k0, left);
	moveDown(d->T, k0, left);
	moveDown(d->ne, k0, left);
	moveDown(d->vel, k0, left);
	moveDown(d->vturb, k0, left);
	if (d->nH != NULL)
		for (n = 0; n < N_HYDROGEN_MULTI; n++) moveDown(d->nH[n], k0, left);
	if (in->field.present) {
		moveDown(in->field.B, k0, left);
		moveDown(in->field.gamma_B, k0, left);
		moveDown(in->field.chi_B, k0, left);
	}
	d->Ndep = left;
	if (d->NnH > 0) d->NnH = left;
	return RH_OK;
}
/* ------- end ---------------------------- rhDepthCut -------------- */

/* ------- end ---------------------------- depthgrid.c ------------- */
