/* ------- file: -------------------------- atmos.c -----------------

	   rh_atmos (Q-87 b): a validated copy of a descriptor in SI
	   units, and its conversion into the descriptor of the core
	   (RHAtmosInput, in the units of the MULTI file) that rhSetAtmos
	   takes. The conversions are the inverse of those of the build
	   (buildAtmos_1D), with the same constants.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "api.h"
#include "constant.h"
#include "setatmos.h"
#include "atmosio.h"

#define NDEP_MAX 100000
#define NHYDR    6 /* N_HYDROGEN_MULTI */

/* ------- begin -------------------------- rh_atmos_create.c ----- */

static const char *where = "rh_atmos_create";

/* --- Every value of a column finite and at least lo (strict: above) -- */

static rh_status checkColumn(rh_error *err, const char *name, const double *v, size_t n, double lo, int strict)
{
	size_t i;

	if (v == NULL) return apiFail(err, RH_E_INPUT, where, "%s is NULL", name);
	for (i = 0; i < n; i++) {
		if (!isfinite(v[i])) return apiFail(err, RH_E_INPUT, where, "%s[%zu] = %g is not finite", name, i, v[i]);
		if (strict ? !(v[i] > lo) : !(v[i] >= lo))
			return apiFail(err, RH_E_INPUT, where, "%s[%zu] = %g is not %s %g", name, i, v[i], strict ? "above" : "at least", lo);
	}
	return RH_OK;
}

static rh_status checkDepth(rh_error *err, const rh_atmos_desc *d)
{
	const char *name = (d->scale == RH_SCALE_COLUMN_MASS) ? "depth (column mass)" : (d->scale == RH_SCALE_TAU500) ? "depth (tau500)"
																												  : "depth (height)";
	size_t      n    = (size_t) d->ndep, k;
	rh_status   st   = checkColumn(err, name, d->depth, n, -INFINITY, 1);

	if (st != RH_OK) return st;
	if (d->scale != RH_SCALE_HEIGHT && !(d->depth[0] > 0.0)) return apiFail(err, RH_E_INPUT, where, "%s[0] = %g is not positive", name, d->depth[0]);
	for (k = 1; k < n; k++) {
		if (d->scale == RH_SCALE_HEIGHT ? !(d->depth[k] < d->depth[k - 1]) : !(d->depth[k] > d->depth[k - 1]))
			return apiFail(err, RH_E_INPUT, where, "%s is not strictly %s at point %zu (%g after %g)", name,
						   (d->scale == RH_SCALE_HEIGHT) ? "decreasing" : "increasing", k, d->depth[k], d->depth[k - 1]);
	}
	return RH_OK;
}

static double *dup(const double *v, size_t n)
{
	double *p = (double *) malloc((n > 0 ? n : 1) * sizeof(double));

	if (p != NULL && n > 0) memcpy(p, v, n * sizeof(double));
	return p;
}

rh_status rh_atmos_create(const rh_atmos_desc *d, rh_atmos **out, rh_error *err)
{
	size_t    n, nitop = 0;
	rh_status st;
	rh_atmos *a;

	if (d == NULL || out == NULL) return apiFail(err, RH_E_INPUT, where, "desc and atmos must not be NULL");
	*out = NULL;
	if (d->size < sizeof(rh_atmos_desc)) return apiFail(err, RH_E_INPUT, where, "size %zu is less than sizeof(rh_atmos_desc) = %zu", d->size, sizeof(rh_atmos_desc));
	if (d->ndep < 3 || d->ndep > NDEP_MAX) return apiFail(err, RH_E_INPUT, where, "ndep = %d, not in 3 to %d (the Bezier formal solution needs a point on each side)", d->ndep, NDEP_MAX);
	n = (size_t) d->ndep;
	if (memchr(d->id, '\0', RH_ID_SIZE) == NULL) return apiFail(err, RH_E_INPUT, where, "the id is not NUL-terminated within %d characters", RH_ID_SIZE);
	if (d->scale != RH_SCALE_COLUMN_MASS && d->scale != RH_SCALE_TAU500 && d->scale != RH_SCALE_HEIGHT)
		return apiFail(err, RH_E_INPUT, where, "scale = %d is not one of RH_SCALE_*", d->scale);
	if ((st = checkDepth(err, d)) != RH_OK) return st;
	if (!isfinite(d->gravity) || !(d->gravity > 0.0)) return apiFail(err, RH_E_INPUT, where, "gravity = %g is not positive and finite", d->gravity);
	if ((st = checkColumn(err, "T", d->T, n, 0.0, 1)) != RH_OK) return st;
	if ((st = checkColumn(err, "ne", d->ne, n, 0.0, 1)) != RH_OK) return st;
	if ((st = checkColumn(err, "vel", d->vel, n, -INFINITY, 0)) != RH_OK) return st;
	if ((st = checkColumn(err, "vturb", d->vturb, n, 0.0, 0)) != RH_OK) return st;
	if (d->nH != NULL) {
		if ((st = checkColumn(err, "nH", d->nH, NHYDR * n, 0.0, 0)) != RH_OK) return st;
	} else if (d->scale != RH_SCALE_COLUMN_MASS) {
		return apiFail(err, RH_E_INPUT, where, "nH is NULL: without it the depth scale must be RH_SCALE_COLUMN_MASS (the hydrogen is then taken in LTE)");
	}
	if (d->B != NULL || d->gamma != NULL || d->chi != NULL) {
		if (d->B == NULL || d->gamma == NULL || d->chi == NULL) return apiFail(err, RH_E_INPUT, where, "the field is B, gamma and chi together: one or two of them are NULL");
		if ((st = checkColumn(err, "B", d->B, n, 0.0, 0)) != RH_OK) return st;
		if ((st = checkColumn(err, "gamma", d->gamma, n, -INFINITY, 0)) != RH_OK) return st;
		if ((st = checkColumn(err, "chi", d->chi, n, -INFINITY, 0)) != RH_OK) return st;
	}
	if (d->itop != NULL) {
		if (d->itop_nspect < 1 || d->itop_nrays < 1) return apiFail(err, RH_E_INPUT, where, "itop has %d x %d values", d->itop_nspect, d->itop_nrays);
		if (d->itop_nspect > 1000000 || d->itop_nrays > 1000)
			return apiFail(err, RH_E_INPUT, where, "itop has %d x %d values: more than 1000000 wavelengths or 1000 rays", d->itop_nspect, d->itop_nrays);
		nitop = (size_t) d->itop_nspect * (size_t) d->itop_nrays;
		if ((st = checkColumn(err, "itop", d->itop, nitop, 0.0, 0)) != RH_OK) return st;
	} else if (d->itop_nspect != 0 || d->itop_nrays != 0) {
		return apiFail(err, RH_E_INPUT, where, "itop is NULL but itop_nspect = %d and itop_nrays = %d", d->itop_nspect, d->itop_nrays);
	}

	if ((a = (rh_atmos *) calloc(1, sizeof(rh_atmos))) == NULL) return apiFail(err, RH_E_NOMEM, where, "no memory");
	a->d     = *d;
	a->depth = dup(d->depth, n);
	a->T     = dup(d->T, n);
	a->ne    = dup(d->ne, n);
	a->vel   = dup(d->vel, n);
	a->vturb = dup(d->vturb, n);
	if (d->nH != NULL) a->nH = dup(d->nH, NHYDR * n);
	if (d->B != NULL) {
		a->B     = dup(d->B, n);
		a->gamma = dup(d->gamma, n);
		a->chi   = dup(d->chi, n);
	}
	if (d->itop != NULL) a->itop = dup(d->itop, nitop);
	a->d.depth = a->depth;
	a->d.T     = a->T;
	a->d.ne    = a->ne;
	a->d.vel   = a->vel;
	a->d.vturb = a->vturb;
	a->d.nH    = a->nH;
	a->d.B     = a->B;
	a->d.gamma = a->gamma;
	a->d.chi   = a->chi;
	a->d.itop  = a->itop;
	if (!a->depth || !a->T || !a->ne || !a->vel || !a->vturb || (d->nH && !a->nH) || (d->B && !(a->B && a->gamma && a->chi)) ||
		(d->itop && !a->itop)) {
		rh_atmos_destroy(a);
		return apiFail(err, RH_E_NOMEM, where, "no memory");
	}
	*out = a;
	return apiOk(err);
}

void rh_atmos_destroy(rh_atmos *a)
{
	if (a == NULL) return;
	free(a->depth);
	free(a->T);
	free(a->ne);
	free(a->vel);
	free(a->vturb);
	free(a->nH);
	free(a->B);
	free(a->gamma);
	free(a->chi);
	free(a->itop);
	free(a);
}
/* ------- end ---------------------------- rh_atmos_create.c ----- */

/* ------- begin -------------------------- apiAtmosInput.c ------- */

/* --- The descriptor of the core, in the units of the MULTI file, on
	   memory that *scratch holds (free it after rhSetAtmos, which
	   copies what it keeps). The velocities, the density and the
	   others are divided by the factors that the build multiplies them
	   by; the log10 of a column mass and of a gravity is the file's -- */

rh_status apiAtmosInput(const rh_atmos *a, RHAtmosInput *in, AtmosScratch *sc)
{
	const rh_atmos_desc *d     = &a->d;
	size_t               n     = (size_t) d->ndep, k, j;
	size_t               nitop = (d->itop != NULL) ? (size_t) d->itop_nspect * (size_t) d->itop_nrays : 0;
	double              *mem, *p;
	Atmos1DData         *f = &in->atmos;

	memset(in, 0, sizeof(*in));
	memset(sc, 0, sizeof(*sc));
	mem = (double *) malloc((5 * n + NHYDR * n + nitop + 1) * sizeof(double));
	if (mem == NULL) return RH_E_NOMEM;
	sc->mem = mem;
	p       = mem;

	memcpy(f->ID, d->id, sizeof(f->ID));
	strcpy(f->scaleStr, (d->scale == RH_SCALE_COLUMN_MASS) ? "MASS" : (d->scale == RH_SCALE_TAU500) ? "TAU500"
																									: "HEIGHT");
	f->gravity = log10(d->gravity / CM_TO_M);
	f->Ndep    = d->ndep;
	f->NnH     = (d->nH != NULL) ? d->ndep : 0;
	f->dscale  = p;
	for (k = 0; k < n; k++)
		f->dscale[k] = (d->scale == RH_SCALE_COLUMN_MASS) ? log10(d->depth[k] / (G_TO_KG / (CM_TO_M * CM_TO_M)))
					   : (d->scale == RH_SCALE_TAU500)    ? log10(d->depth[k])
														  : d->depth[k] / KM_TO_M;
	p += n;
	f->T  = (double *) d->T; /* the core copies what it keeps and writes nothing of the caller's */
	f->ne = p;
	for (k = 0; k < n; k++) f->ne[k] = d->ne[k] * (CM_TO_M * CM_TO_M * CM_TO_M);
	p += n;
	f->vel = p;
	for (k = 0; k < n; k++) f->vel[k] = d->vel[k] / KM_TO_M;
	p += n;
	f->vturb = p;
	for (k = 0; k < n; k++) f->vturb[k] = d->vturb[k] / KM_TO_M;
	p += n;
	if (d->nH != NULL) {
		double **r = (double **) malloc(NHYDR * sizeof(double *));

		if (r == NULL) return RH_E_NOMEM;
		sc->nH = r;
		for (j = 0; j < NHYDR; j++) {
			r[j] = p + j * n;
			for (k = 0; k < n; k++) r[j][k] = d->nH[j * n + k] * (CM_TO_M * CM_TO_M * CM_TO_M);
		}
		f->nH = r;
		p += NHYDR * n;
	}
	if (d->B != NULL) {
		in->field.present = TRUE;
		in->field.B       = (double *) d->B;
		in->field.gamma_B = (double *) d->gamma;
		in->field.chi_B   = (double *) d->chi;
	}
	if (d->itop != NULL) {
		double **r = (double **) malloc((size_t) d->itop_nspect * sizeof(double *));

		if (r == NULL) return RH_E_NOMEM;
		memcpy(p, d->itop, nitop * sizeof(double));
		for (j = 0; j < (size_t) d->itop_nspect; j++) r[j] = p + j * (size_t) d->itop_nrays;
		sc->itop       = r;
		in->Itop       = r;
		in->NspectItop = d->itop_nspect;
		in->NraysItop  = d->itop_nrays;
	}
	return RH_OK;
}
void apiAtmosScratchFree(AtmosScratch *sc)
{
	free(sc->mem);
	free(sc->nH);
	free(sc->itop);
	memset(sc, 0, sizeof(*sc));
}
/* ------- end ---------------------------- apiAtmosInput.c ------- */
