/* ------- file: -------------------------- depthgrid.c ----------------

	   The depth cut of a descriptor (depthgrid.h, Q-171).

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <time.h>
#include <string.h>

#include "rh.h"
#include "atmos.h"
#include "error.h"
#include "state.h"
#include "geometryprogram.h"
#include "inputs.h"
#include "setatmos.h"
#include "atmosio.h"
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

/* ------- begin -------------------------- rhDepthRefine ----------- */

#define REFINE_TOL_T   1.1 /* the measure: a step of 10 % in T or in nH, or of 0.1 dex in tau, is one unit */
#define REFINE_TOL_TAU 0.1
#define REFINE_FLOOR   1e-6

/* the first point with tau >= tauMax (from the top), the last point when there is none */

static int refineEnd(const double *tau, int N, double tauMax)
{
	for (int k = 0; k < N; k++)
		if (tau[k] >= tauMax) return k;
	return N - 1;
}

/* the change of one quantity over an interval in units of its tolerance (0 when either end is not positive: no
   information), |Delta log10 x| / tol */

static double logStep(double x0, double x1, double tol)
{
	return (x0 > 0.0 && x1 > 0.0) ? fabs(log10(x1 / x0)) / tol : 0.0;
}

/* a[0..k1]: the cumulative measure of the points 0..k1 (strictly increasing), scaled to run from 0 to M - 1 */

static void refineMeasure(const double *T, const double *nHtot, const double *tau, int k1, int M, double tWeight, double *a)
{
	double dmax = 0.0, total = 0.0;

	a[0] = 0.0;
	for (int k = 1; k <= k1; k++) {
		double dT = logStep(T[k - 1], T[k], log10(REFINE_TOL_T));
		double d;

		if (tWeight != 1.0) dT *= tWeight; /* (atmosphere.depth_refine.t_weight; 1: the measure of RH 1.5D, untouched) */
		d = fmax(dT, logStep(nHtot[k - 1], nHtot[k], log10(REFINE_TOL_T)));

		d    = fmax(d, logStep(tau[k - 1], tau[k], REFINE_TOL_TAU));
		a[k] = d; /* (the step, for the moment) */
		if (d > dmax) dmax = d;
	}
	for (int k = 1; k <= k1; k++) {
		if (dmax == 0.0)
			a[k] = 1.0;
		else if (a[k] < REFINE_FLOOR * dmax)
			a[k] = REFINE_FLOOR * dmax;
		total += a[k];
		a[k] = total;
	}
	for (int k = 1; k <= k1; k++) a[k] *= (double) (M - 1) / total;
	a[k1] = (double) (M - 1);
}

/* the values of y(x) at the new points xNew (M of them) by PCHIP through the k1 + 1 nodes x, y; scale as pchipTableInit */

static rh_status resample(RHState *rh, int k1, const double *x, const double *y, int scale, int M, const double *xNew, double *out)
{
	PchipTable pt;

	RH_TRY(pchipTableInit(rh, &pt, k1 + 1, x, y, scale));
	pchipTableEval(&pt, M, xNew, out);
	pchipTableFree(&pt);
	return RH_OK;
}

/* the new depth scale: the file's depth variable at the points a = 0 .. M - 1 of the measure; the ends are the old ones */

static rh_status refineScale(RHState *rh, const double *a, const double *dscale, int k1, int M, double *out)
{
	double *j;

	RH_TRY(RH_MALLOC(rh, j, M));
	for (int n = 0; n < M; n++) j[n] = (double) n;
	{
		rh_status status = resample(rh, k1, a, dscale, PCHIP_LINEAR, M, j, out);

		free(j);
		RH_TRY(status);
	}
	out[0]     = dscale[0];
	out[M - 1] = dscale[k1];
	return RH_OK;
}

/* the field on the new points: B, gamma and chi as Cartesian components, PCHIP of each, back to the angles (radians; the
   convention of columns.c: gamma from z, chi = atan2(By, Bx), 0 where the magnitude is 0) */

static void fieldToCartesian(const FieldData *f, int n, double *c)
{
	for (int k = 0; k < n; k++) {
		c[k]         = f->B[k] * sin(f->gamma_B[k]) * cos(f->chi_B[k]);
		c[n + k]     = f->B[k] * sin(f->gamma_B[k]) * sin(f->chi_B[k]);
		c[2 * n + k] = f->B[k] * cos(f->gamma_B[k]);
	}
}

static void fieldFromCartesian(const double *c, int M, FieldData *f)
{
	for (int k = 0; k < M; k++) {
		double h = hypot(c[k], c[M + k]), B = hypot(h, c[2 * M + k]);

		f->B[k]       = B;
		f->gamma_B[k] = (B > 0.0) ? acos(fmax(-1.0, fmin(1.0, c[2 * M + k] / B))) : 0.0;
		f->chi_B[k]   = (h > 0.0) ? atan2(c[M + k], c[k]) : 0.0;
	}
}

static rh_status refineField(RHState *rh, const double *x, int k1, const FieldData *in, int M, const double *xNew, FieldData *out)
{
	double   *c = NULL, *n = NULL;
	rh_status status = RH_OK;

	if (!in->present) return RH_OK;
	RH_TRY(RH_MALLOC(rh, c, 3 * (k1 + 1)));
	if ((status = RH_MALLOC(rh, n, 3 * M)) != RH_OK) {
		free(c);
		return status;
	}
	fieldToCartesian(in, k1 + 1, c);
	for (int q = 0; q < 3 && status == RH_OK; q++) status = resample(rh, k1, x, c + q * (k1 + 1), PCHIP_LINEAR, M, xNew, n + q * M);
	if (status == RH_OK) {
		fieldFromCartesian(n, M, out);
		out->present = TRUE;
	}
	free(c);
	free(n);
	return status;
}

/* the atmosphere on the new scale: T, ne and the rows of nH in the logarithm, v and vturb as they are */

static rh_status refineColumns(RHState *rh, const Atmos1DData *in, int k1, int M, const double *xNew, Atmos1DData *out)
{
	const double *x = in->dscale;

	RH_TRY(resample(rh, k1, x, in->T, PCHIP_LOGY, M, xNew, out->T));
	RH_TRY(resample(rh, k1, x, in->ne, PCHIP_LOGY, M, xNew, out->ne));
	RH_TRY(resample(rh, k1, x, in->vel, PCHIP_LINEAR, M, xNew, out->vel));
	RH_TRY(resample(rh, k1, x, in->vturb, PCHIP_LINEAR, M, xNew, out->vturb));
	if (in->NnH > 0)
		for (int n = 0; n < N_HYDROGEN_MULTI; n++) RH_TRY(resample(rh, k1, x, in->nH[n], PCHIP_LOGY, M, xNew, out->nH[n]));
	return RH_OK;
}

/* the new scale runs the way of the old one without standing still, and what the set-up takes logs of is finite and > 0 */

static rh_status refineCheck(RHState *rh, const Atmos1DData *in, int k1, const Atmos1DData *out, int M)
{
	const char routineName[] = "rhDepthRefine";
	double     sign          = (in->dscale[k1] > in->dscale[0]) ? 1.0 : -1.0;

	for (int k = 1; k < M; k++)
		if (!(sign * (out->dscale[k] - out->dscale[k - 1]) > 0.0))
			return Fail(rh, RH_E_DATA, routineName, "atmosphere.depth_refine: the new depth scale is not strictly monotone at point %d of %d", k, M);
	for (int k = 0; k < M; k++) {
		double nH = 0.0;

		if (out->NnH > 0)
			for (int n = 0; n < N_HYDROGEN_MULTI; n++) nH += out->nH[n][k];
		if (!(isfinite(out->T[k]) && out->T[k] > 0.0 && isfinite(out->ne[k]) && out->ne[k] > 0.0 && isfinite(out->vel[k]) && isfinite(out->vturb[k]) &&
			  (out->NnH == 0 || (isfinite(nH) && nH > 0.0))))
			return Fail(rh, RH_E_DATA, routineName, "atmosphere.depth_refine: the refined atmosphere has a value that is not finite or not positive at point %d of %d (T = %g K, ne = %g, total nH = %g)",
						k, M, out->T[k], out->ne[k], nH);
	}
	return RH_OK;
}

rh_status rhDepthRefine(RHState *rh, const RHAtmosInput *in, int M, double tauMax, double tWeight, const double *tau, const double *nHtot, RHAtmosInput *out)
{
	const char   routineName[] = "rhDepthRefine";
	const int    N             = in->atmos.Ndep;
	int          k1;
	double      *a = NULL, *xNew = NULL;
	Atmos1DData *o = &out->atmos;
	rh_status    status;

	if (N < 2 || M < 3) return Fail(rh, RH_E_DATA, routineName, "atmosphere.depth_refine: %d depth points to refine into %d", N, M);
	k1 = refineEnd(tau, N, tauMax);
	if (k1 < 1)
		return Fail(rh, RH_E_DATA, routineName, "atmosphere.depth_refine.tau_max = %g: the top point of the atmosphere already has tau500 = %g, there is no grid above it", tauMax, tau[0]);
	memcpy(o->ID, in->atmos.ID, sizeof o->ID);
	memcpy(o->scaleStr, in->atmos.scaleStr, sizeof o->scaleStr);
	o->gravity      = in->atmos.gravity;
	o->Ndep         = M;
	o->NnH          = (in->atmos.NnH > 0) ? M : 0;
	out->Itop       = in->Itop;
	out->NspectItop = in->NspectItop;
	out->NraysItop  = in->NraysItop;
	if ((status = RH_MALLOC(rh, a, k1 + 1)) != RH_OK) return status;
	if ((status = RH_MALLOC(rh, xNew, M)) != RH_OK) goto done;
	refineMeasure(in->atmos.T, nHtot, tau, k1, M, tWeight, a);
	if ((status = refineScale(rh, a, in->atmos.dscale, k1, M, xNew)) != RH_OK) goto done;
	memcpy(o->dscale, xNew, (size_t) M * sizeof(double));
	if ((status = refineColumns(rh, &in->atmos, k1, M, xNew, o)) != RH_OK) goto done;
	if ((status = refineField(rh, in->atmos.dscale, k1, &in->field, M, xNew, &out->field)) != RH_OK) goto done;
	status = refineCheck(rh, &in->atmos, k1, o, M);
done:
	free(a);
	free(xNew);
	return status;
}
/* ------- end ---------------------------- rhDepthRefine ----------- */

/* ------- begin -------------------------- rhDepthRefineReplace ---- */

/* M-sized arrays for a descriptor (1-D: what the parser's are freed by, free and freeMatrix) */

static rh_status allocRefined(RHState *rh, int M, bool_t field, RHAtmosInput *out)
{
	Atmos1DData *d = &out->atmos;

	memset(out, 0, sizeof *out);
	RH_TRY(RH_MALLOC(rh, d->dscale, M));
	RH_TRY(RH_MALLOC(rh, d->T, M));
	RH_TRY(RH_MALLOC(rh, d->ne, M));
	RH_TRY(RH_MALLOC(rh, d->vel, M));
	RH_TRY(RH_MALLOC(rh, d->vturb, M));
	RH_TRY(allocMatrixDouble(rh, N_HYDROGEN_MULTI, M, &d->nH));
	if (field) {
		RH_TRY(RH_MALLOC(rh, out->field.B, M));
		RH_TRY(RH_MALLOC(rh, out->field.gamma_B, M));
		RH_TRY(RH_MALLOC(rh, out->field.chi_B, M));
	}
	return RH_OK;
}

rh_status rhDepthRefineReplace(RHState *rh, RHAtmosInput *in, int M, double tauMax, double tWeight, const double *tau, const double *nHtot)
{
	RHAtmosInput out;
	AtmosData    old;
	rh_status    status;

	status = allocRefined(rh, M, in->field.present, &out);
	if (status == RH_OK) status = rhDepthRefine(rh, in, M, tauMax, tWeight, tau, nHtot, &out);
	memset(&old, 0, sizeof old);
	old.topology = ONE_D_PLANE;
	if (status != RH_OK) {
		old.u.d1  = out.atmos; /* what was made is freed */
		old.field = out.field;
		freeAtmosData(rh, &old);
		return status;
	}
	old.u.d1  = in->atmos; /* the parser's arrays are freed, the boundary radiation is kept */
	old.field = in->field;
	freeAtmosData(rh, &old);
	in->atmos = out.atmos;
	in->field = out.field;
	return RH_OK;
}
/* ------- end ---------------------------- rhDepthRefineReplace ---- */

/* ------- begin -------------------------- rhDepthRefinePrepare ---- */

static double wallSeconds(void)
{
	struct timespec t;

	clock_gettime(CLOCK_MONOTONIC, &t);
	return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec;
}

int rhDepthRefinePoints(const InputData *in, int N)
{
	return (in->depthRefinePoints > 0) ? in->depthRefinePoints : N;
}

rh_status rhDepthRefinePrepare(RHState *rh, const RHAtmosInput *in, bool_t keepForWarm, double *tau, double *nHtot, double *seconds)
{
	const char             routineName[] = "rhDepthRefinePrepare";
	RHSetAtmosParams       params;
	const double          *height, *tauRef;
	const GeometryProgram *gp = rh->solver->gprog;
	double                 t0 = wallSeconds();
	int                    N  = in->atmos.Ndep;

	/* (no hooks: what they do, the populations and the NON_ICE file of an earlier run, is for the grid that is made here, not
	   for this one; and no analysis output, which the set-up that follows writes) */
	memset(&params, 0, sizeof params);
	params.keepForWarm = keepForWarm;
	RH_TRY(rhSetAtmos(rh, in, &params));
	if (gp->depth_scales == NULL || gp->depth_scales(rh, &height, &tauRef) != N)
		return Fail(rh, RH_E_STATE, routineName, "The atmosphere that was set has no depth scales of %d points", N);
	memcpy(tau, tauRef, (size_t) N * sizeof(double));
	memcpy(nHtot, rh->atmos->nHtot, (size_t) N * sizeof(double));
	*seconds = wallSeconds() - t0;
	return RH_OK;
}
/* ------- end ---------------------------- rhDepthRefinePrepare ---- */

/* ------- end ---------------------------- depthgrid.c ------------- */
