/* ------- file: -------------------------- bgscatter.c -------------

	   Background scattering at one wavelength, with the populations
	   fixed (N-51).

	   --------------------------                      ----------RH-- */

/* --- The background source function holds sca_c J, scattering by
	   electrons, Rayleigh scattering and, with RLK_SCATTER, the
	   scattering part (1 - eps) of every Kurucz line. Formal() used
	   the J of the previous formal solution for it: a plain lambda
	   iteration, which needs of order 1/eps sweeps where a line with
	   eps = 1e-4 .. 1e-6 is optically thick. Nothing else converges
	   it: the operator of the active atoms leaves it out, and the
	   outer solver sees only one lambda step per iteration.

	   With the populations fixed, J at one wavelength solves the
	   linear problem J = Lambda[(eta + sca_c J) / chi]. From a formal
	   solution J_fs from u, the Jacobi step with the diagonal operator

		 L_k = sum over rays of w Psi_k sca_c,k / chi_k   (dJ_k / du_k)

	   is g(u) = u + (J_fs(u) - u) / (1 - L) (or the step with the
	   tridiagonal of dJ/du). Its fixed point is that of the lambda
	   iteration. bgScatterIterate repeats it, with the caller's sweep
	   function for the formal solutions, accelerated by Anderson
	   (anderson.c, depth BACKGROUND_ANDERSON_DEPTH, 0 for plain
	   Jacobi), until the error of J estimated from the step is below
	   BACKGROUND_ITER_LIMIT (N-66, below) or after
	   BACKGROUND_N_MAX_ITER sweeps.

	   The iteration runs before the main sweep of a wavelength
	   (bgScatterBefore), from the J of the previous sweep, and the
	   main sweep starts from the iterated J*. J, the rates of the
	   active atoms, Jgas of hybrid PRD and the emergent intensity then
	   all come from that one formal solution, J = Lambda[S(J*)], which
	   is within about BACKGROUND_ITER_LIMIT of the solution. Every
	   wavelength is iterated first in the first sweep, and after that
	   while the iteration still does something: after a main sweep from
	   the plain J (bgScatterAfter), where the error estimated from the
	   Jacobi step exceeds BACKGROUND_ITER_LIMIT, the next sweep
	   iterates first; where the iteration from J needed no step, the
	   next sweep does not. The cost is one more formal
	   solution per wavelength iterated. BACKGROUND_N_MAX_ITER = 0
	   gives the plain lambda iteration of before.

	   L is clamped to [0, L_MAX], and a point where the Jacobi step or
	   the extrapolation would make J negative takes the plain lambda
	   value J_fs, or g, instead.

	   Memory: per wavelength being iterated (and per thread), about
	   3 m + 9 + 4 KAPPA_PAIRS vectors of Nspace doubles, freed at the
	   end --                                          -------------- */

/* --- The stopping test (N-66). A small step is not a small error:
	   with M the Jacobian of the step map g(u), the error of g is
	   M (I - M)^-1 (g - u), of order rho / (1 - rho) times the step,
	   rho the spectral radius of M. In the core of a strong scattering
	   line rho is up to 0.999, and a test on the step alone left
	   errors of 170-400 times the limit. The iteration therefore stops
	   where F max |g - u| / g <= BACKGROUND_ITER_LIMIT, with

		 F = min(max(kappa, 1), a / (1 - a)):

	   kappa, the secant estimate of ||(I - M)^-1||, from the last
	   KAPPA_PAIRS evaluated pairs (u_i, g_i). At fixed populations the
	   map is affine, so the differences du_i = u_i - u_new and df_i =
	   (g_i - u_i) - (g_new - u_new) obey df_i = (M - I) du_i, and
	   1 / kappa is the smallest singular value of M - I on the span of
	   the du_i, in the weights of the iteration (1 / J at its start).
	   It underestimates the norm where that span misses the slowest
	   mode; Anderson's own history (m + 1 pairs) is too short for it.
	   a, the largest albedo: the iteration solves with the linear
	   short characteristics in 1-D (also with S_BEZIER3, N-52),
	   where Lambda sigma >= 0 and
	   the step is a regular splitting of I - Lambda sigma, so that
	   rho <= ||Lambda sigma||_inf <= a.
	   kappa is computed only once the step is below the limit, and is
	   kept per wavelength as the largest so far: a warm start takes a
	   few steps only, whose span misses the slowest mode. The first
	   check of bgScatterIterate and bgScatterAfter use it, or a / (1 -
	   a) where there is none yet. MURaM column of N-65 with the populations frozen: the
	   largest error of J is then 0.4-0.6 times the limit for limits
	   from 1e-3 to 1e-8 (the step alone: 170-400 times), for 12 %
	   more formal solutions in the first sweep (N-66 evidence) -- */

/* --- The operator of S_BEZIER3 is not positive (N-52): where the
	   Steffen limiter takes the downwind slope, I_k has a negative
	   weight on S_k+1, and with the velocity field the up- and
	   downgoing rays no longer cancel it in J. Its spectral radius at
	   strongly scattering wavelengths exceeds 1 and the iteration
	   diverges there. With S_BEZIER3, and with the G2 step of
	   "bezier2_path" in 1-D (N-93, the same Steffen derivative in its
	   control point), a wavelength is therefore solved
	   with the linear solver, for the whole formal solution, where its
	   largest albedo below vertical optical depth BACKGROUND_LINEAR_TAU
	   exceeds BACKGROUND_LINEAR_ALBEDO (bgScatterLinear; the geometry
	   decides). The choice is made afresh in every sweep that updates
	   J, as the opacities of the active atoms change; a sweep that does
	   not keeps the last one. Only those wavelengths iterate the
	   background scattering; the others keep the cubic Bezier solver
	   and the lambda iteration, which converges where the albedo is
	   small. In a MURaM column the switches back to Bezier die out
	   within the first 20 or so iterations, and a restart picks the
	   same wavelengths (N-52 evidence) -- --       -------------- */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <pthread.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "spectrum.h"
#include "anderson.h"
#include "error.h"
#include "bgscatter.h"
#include "geometryops.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

#define L_MAX       0.9999
#define COND_MAX    1.0E+08 /* as ANDERSON_COND_MAX */
#define KAPPA_PAIRS 10      /* evaluated pairs for kappa (N-66) */

/* ------- begin -------------------------- bgScatterActive.c ------- */

int bgScatterActive(RHState *rh)
{
	return rh->options->input.bg_NmaxIter > 0 && !rh->solver->bgscatter.unsupported;
}
/* ------- end ---------------------------- bgScatterActive.c ------- */

/* ------- begin -------------------------- bgScatterSetup.c -------- */

rh_status bgScatterSetup(RHState *rh)
{
	const char  routineName[] = "bgScatterSetup";
	const char *why;

	/* --- Once, before the first sweep (initScatter): the iteration
		   runs only where the geometry implements it; elsewhere the
		   background scattering keeps the lambda iteration, with a
		   warning if BACKGROUND_N_MAX_ITER was set -- -------------- */

	if (rh->options->input.bg_NmaxIter == 0) return RH_OK;
	rh->solver->bgscatter.unsupported = FALSE;
	if ((why = rh->ops->bg_supported(rh)) != NULL) {
		if (rh->options->input.bg_NmaxIter_set) {
			Warning(rh, routineName, "background.scattering.n_max_iter = %d is ignored: %s.\n"
									 " The background scattering is lambda iterated.",
					rh->options->input.bg_NmaxIter, why);
		}
		rh->solver->bgscatter.unsupported = TRUE;
		return RH_OK;
	}
	Message(rh, " Background scattering iterated at each wavelength (N-51):"
				" background.scattering.operator = \"%s\",\n  background.scattering.anderson_depth = %d,"
				" background.scattering.iter_limit = %.2E, background.scattering.n_max_iter = %d\n",
			(rh->options->input.bg_operator == BG_OPERATOR_TRIDIAGONAL) ? "tridiagonal"
																		: "diagonal",
			rh->options->input.bg_depth, rh->options->input.bg_iterLimit, rh->options->input.bg_NmaxIter);

	/* --- The first sweep iterates every wavelength first -- ------ */

	if (rh->solver->bgscatter.pending == NULL) {
		unsigned char *pending = NULL;
		float         *kappa   = NULL;
		rh_status      status;

		/* --- Both or neither: pending is the "made" flag -- ------- */

		RH_TRY(RH_MALLOC(rh, pending, rh->model->spectrum.Nspect));
		if ((status = RH_CALLOC(rh, kappa, rh->model->spectrum.Nspect)) != RH_OK) {
			free(pending);
			return status;
		}
		memset(pending, 1, rh->model->spectrum.Nspect);
		rh->solver->bgscatter.pending = pending;
		rh->solver->bgscatter.kappa   = kappa;
	}

	if (rh->ops->bg_linear_fallback(rh) && rh->solver->bgscatter.linear == NULL) {
		RH_TRY(RH_CALLOC(rh, rh->solver->bgscatter.linear, rh->model->spectrum.Nspect));
		Message(rh, "  with %s: wavelengths whose albedo"
					" exceeds background.scattering.linear_albedo = %.2f\n  below vertical"
					" optical depth background.scattering.linear_tau = %.2f use source = \"linear\""
					" (N-52)\n",
				(rh->options->input.S_interpolation == S_BEZIER2_PATH) ? "source = \"bezier2_path\""
																	   : "source = \"bezier3\"",
				rh->options->input.bg_linearAlbedo, rh->options->input.bg_linearTau);
	}
	return RH_OK;
}
/* ------- end ---------------------------- bgScatterSetup.c -------- */

/* ------- begin -------------------------- tridiagSolve.c ---------- */

static rh_status tridiagSolve(RHState *rh, int N, double *lo, double *d, double *up,
							  double *x, bool_t *ok)
{
	register int k;

	double *up2, f, t;

	/* --- Solve the tridiagonal system (lo[k] x_k-1 + d[k] x_k + up[k]
		   x_k+1 = b_k, b in x on entry) by Gaussian elimination with
		   partial pivoting (as LAPACK dgtsv). Overwrites lo, d, up.
		   *ok is FALSE when singular or not finite -- ------------ */

	*ok = FALSE;
	RH_TRY(RH_CALLOC(rh, up2, N));
	for (k = 0; k < N - 1; k++) {
		if (fabs(d[k]) >= fabs(lo[k + 1])) {
			if (d[k] == 0.0) {
				free(up2);
				return RH_OK;
			}
			f = lo[k + 1] / d[k];
			d[k + 1] -= f * up[k];
			x[k + 1] -= f * x[k];
			up2[k] = 0.0;
		} else {
			/* --- Swap rows k and k + 1 --           -------------- */

			f        = d[k] / lo[k + 1];
			d[k]     = lo[k + 1];
			t        = d[k + 1];
			d[k + 1] = up[k] - f * t;
			up[k]    = t;
			up2[k]   = (k < N - 2) ? up[k + 1] : 0.0;
			if (k < N - 2) up[k + 1] = -f * up2[k];
			t        = x[k];
			x[k]     = x[k + 1];
			x[k + 1] = t - f * x[k + 1];
		}
	}
	if (d[N - 1] == 0.0) {
		free(up2);
		return RH_OK;
	}
	x[N - 1] /= d[N - 1];
	if (N > 1) x[N - 2] = (x[N - 2] - up[N - 2] * x[N - 1]) / d[N - 2];
	for (k = N - 3; k >= 0; k--)
		x[k] = (x[k] - up[k] * x[k + 1] - up2[k] * x[k + 2]) / d[k];
	free(up2);
	for (k = 0; k < N; k++)
		if (!isfinite(x[k])) return RH_OK;
	*ok = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- tridiagSolve.c ---------- */

/* ------- begin -------------------------- precondStep.c ----------- */

static RH_NODISCARD rh_status precondStep(RHState *rh, int N, const double *u, const double *Jfs,
										  const double *A, double *g, double *work)
{
	register int k;

	bool_t ok;
	double l, *lo = work, *d = work + N, *up = work + 2 * N, *x = work + 3 * N;

	/* --- g = u + M^-1 (Jfs - u): M = I - A with A the tridiagonal of
		   dJ/du (BACKGROUND_OPERATOR = TRIDIAGONAL), or its diagonal
		   (DIAGONAL: Jacobi, A clamped to [0, L_MAX]). Where the
		   tridiagonal system is singular, the Jacobi step. A point that
		   would get J < 0 takes the lambda value Jfs -- ---------- */

	if (rh->options->input.bg_operator == BG_OPERATOR_TRIDIAGONAL) {
		for (k = 0; k < N; k++) {
			lo[k] = (k > 0) ? -A[3 * k] : 0.0;
			d[k]  = 1.0 - A[3 * k + 1];
			up[k] = (k < N - 1) ? -A[3 * k + 2] : 0.0;
			x[k]  = Jfs[k] - u[k];
		}
		RH_TRY(tridiagSolve(rh, N, lo, d, up, x, &ok));
		if (ok) {
			for (k = 0; k < N; k++) {
				g[k] = u[k] + x[k];
				if (!(g[k] >= 0.0)) g[k] = Jfs[k];
			}
			return RH_OK;
		}
	}
	for (k = 0; k < N; k++) {
		l = A[3 * k + 1];
		if (!(l > 0.0)) l = 0.0;
		if (l > L_MAX) l = L_MAX;
		g[k] = u[k] + (Jfs[k] - u[k]) / (1.0 - l);
		if (!(g[k] >= 0.0)) g[k] = Jfs[k];
	}
	return RH_OK;
}
/* ------- end ---------------------------- precondStep.c ----------- */

/* ------- begin -------------------------- relChange.c ------------- */

static double relChange(int N, const double *u, const double *g)
{
	register int k;

	double r = 0.0, d;

	/* --- Largest |g - u| / g. g = 0 where
		   every emissivity underflowed (far EUV) counts as no change,
		   as in Formal -- ---                          -------------- */

	for (k = 0; k < N; k++) {
		if (g[k] != 0.0)
			d = fabs(1.0 - u[k] / g[k]);
		else
			d = (u[k] != 0.0) ? 1.0 : 0.0;
		if (d > r) r = d;
	}
	return r;
}
/* ------- end ---------------------------- relChange.c ------------- */

/* ------- begin -------------------------- maxAlbedo.c ------------- */

static double maxAlbedo(int N, const double *albedo)
{
	register int k;

	double a = 0.0;

	for (k = 0; k < N; k++)
		if (albedo[k] > a) a = albedo[k];
	return a;
}
/* ------- end ---------------------------- maxAlbedo.c ------------- */

/* ------- begin -------------------------- errFactor.c ------------- */

static double errFactor(double kap, double amax)
{
	double bound = amax / fmax(1.0 - amax, DBL_MIN); /* no select (SIGFPE, N-37) */

	/* --- F of the stopping test: the error of J is about F times the
		   relative step. kap <= 0: no estimate yet -- -------------- */

	if (!(kap > 0.0)) return bound;
	return fmin(fmax(kap, 1.0), bound);
}
/* ------- end ---------------------------- errFactor.c ------------- */

/* ------- begin -------------------------- secantKappa.c ----------- */

static double secantKappa(int N, int Npairs, int inew, const double *hu,
						  const double *hf, const double *w, double *work)
{
	register int k;

	int    i, j, l, q = 0, it;
	double C[KAPPA_PAIRS * KAPPA_PAIRS], L[KAPPA_PAIRS * KAPPA_PAIRS],
		x[KAPPA_PAIRS], y[KAPPA_PAIRS], c, n0, nrm, lam = 0.0, *Q = work,
													*B = work + KAPPA_PAIRS * N, *d, *e;

	/* --- The estimate kappa of ||(I - M)^-1|| from the pairs held,
		   hu[i N ...] the iterate u_i and hf[i N ...] its step g_i -
		   u_i, i = inew the newest (see the stopping test above).
		   Gram-Schmidt on the weighted du_i (Q), with the same column
		   operations on the df_i (B = (M - I) Q), dropping a du_i
		   that is (nearly) in the span of the earlier ones; then the
		   smallest eigenvalue of B^T B by inverse iteration. Returns
		   0 without differences, and a huge kappa where B^T B is not
		   positive definite in floating point. work: 2 KAPPA_PAIRS N
		   doubles --                                   -------------- */

	for (i = 0; i < Npairs; i++) {
		if (i == inew) continue;
		d  = Q + (long) q * N;
		e  = B + (long) q * N;
		n0 = 0.0;
		for (k = 0; k < N; k++) {
			d[k] = (hu[(long) i * N + k] - hu[(long) inew * N + k]) * w[k];
			e[k] = (hf[(long) i * N + k] - hf[(long) inew * N + k]) * w[k];
			n0 += d[k] * d[k];
		}
		if (!(n0 > 0.0)) continue;
		for (l = 0; l < q; l++) {
			c = 0.0;
			for (k = 0; k < N; k++) c += Q[(long) l * N + k] * d[k];
			for (k = 0; k < N; k++) {
				d[k] -= c * Q[(long) l * N + k];
				e[k] -= c * B[(long) l * N + k];
			}
		}
		nrm = 0.0;
		for (k = 0; k < N; k++) nrm += d[k] * d[k];
		if (!(nrm > 1.0E-16 * n0)) continue;
		nrm = sqrt(nrm);
		for (k = 0; k < N; k++) {
			d[k] /= nrm;
			e[k] /= nrm;
		}
		q++;
	}
	if (q == 0) return 0.0;

	for (i = 0; i < q; i++) {
		for (j = 0; j <= i; j++) {
			c = 0.0;
			for (k = 0; k < N; k++) c += B[(long) i * N + k] * B[(long) j * N + k];
			C[i * q + j] = C[j * q + i] = c;
		}
	}
	for (j = 0; j < q; j++) {
		c = C[j * q + j];
		for (l = 0; l < j; l++) c -= L[j * q + l] * L[j * q + l];
		if (!(c > 0.0)) return 1.0E+30;
		L[j * q + j] = sqrt(c);
		for (i = j + 1; i < q; i++) {
			c = C[i * q + j];
			for (l = 0; l < j; l++) c -= L[i * q + l] * L[j * q + l];
			L[i * q + j] = c / L[j * q + j];
		}
	}
	for (i = 0; i < q; i++) x[i] = 1.0;
	for (it = 0; it < 50; it++) {
		for (i = 0; i < q; i++) {
			c = x[i];
			for (l = 0; l < i; l++) c -= L[i * q + l] * y[l];
			y[i] = c / L[i * q + i];
		}
		for (i = q - 1; i >= 0; i--) {
			c = y[i];
			for (l = i + 1; l < q; l++) c -= L[l * q + i] * x[l];
			x[i] = c / L[i * q + i];
		}
		nrm = 0.0;
		for (i = 0; i < q; i++) nrm += x[i] * x[i];
		nrm = sqrt(nrm);
		for (i = 0; i < q; i++) x[i] /= nrm;
		lam = 1.0 / nrm;
	}
	return 1.0 / sqrt(fmax(lam, 1.0E-60));
}
/* ------- end ---------------------------- secantKappa.c ----------- */

/* ------- begin -------------------------- pushPair.c -------------- */

static void pushPair(int N, int *Npairs, int *inew, const double *u,
					 const double *g, double *hu, double *hf)
{
	register int k;

	/* --- A ring of the last KAPPA_PAIRS evaluated pairs -- ------- */

	*inew = (*Npairs == 0) ? 0 : (*inew + 1) % KAPPA_PAIRS;
	if (*Npairs < KAPPA_PAIRS) (*Npairs)++;
	for (k = 0; k < N; k++) {
		hu[(long) *inew * N + k] = u[k];
		hf[(long) *inew * N + k] = g[k] - u[k];
	}
}
/* ------- end ---------------------------- pushPair.c -------------- */

/* ------- begin -------------------------- bgScatterIterate.c ------ */

rh_status bgScatterIterate(RHState *rh, int Nspace, const double *Jdag, const double *Jfs,
						   const double *A, const double *albedo, double *J,
						   double *kap, BgSweep sweep, void *ctx, int *Niter)
{
	register int k;

	int m = rh->options->input.bg_depth, niter = 0, converged = FALSE,
		Npairs = 0, inew = 0, fresh = FALSE;
	long    start[2] = {0, Nspace};
	double *u = NULL, *g, *un = NULL, *Jn, *An, *w, *gamma = NULL, *work, *hu, *hf, r,
		   amax, kn = 0.0;
	enum AndersonAction action;
	AndersonOptions     opt;
	AndersonSolve       info;
	Anderson           *a = NULL;
	rh_status           status;

	/* --- Jdag: the J the main sweep started from; Jfs: its formal
		   solution; A: the tridiagonal of dJ/du, A[3k + i] = dJ_k/
		   du_k-1+i; albedo: the angle average of sca_c / chi. J (may
		   be Jfs) gets the result. kap: in, the last kappa of this
		   wavelength (<= 0: none); out, the new one (N-66). *Niter:
		   the formal solutions it took (sweep). A failure of sweep is
		   returned at once --                          ---- */

	RH_TRY(RH_MALLOC(rh, u, 6 * Nspace));
	g    = u + Nspace;
	work = g + Nspace;
	memcpy(u, Jdag, Nspace * sizeof(double));
	RH_TRY_GOTO(status, failed, precondStep(rh, Nspace, u, Jfs, A, g, work));
	amax = maxAlbedo(Nspace, albedo);
	r    = relChange(Nspace, u, g);

	/* --- Nothing to iterate where the error estimated from the step,
		   with the last kappa, is below the limit -- -------------- */

	if (errFactor(*kap, amax) * r <= rh->options->input.bg_iterLimit) {
		memcpy(J, g, Nspace * sizeof(double));
		free(u);
		*Niter = 0;
		return RH_OK;
	}
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, un, (6 + 4 * KAPPA_PAIRS) * Nspace));
	Jn    = un + Nspace;
	An    = Jn + Nspace;
	w     = An + 3 * Nspace;
	hu    = w + Nspace;
	hf    = hu + KAPPA_PAIRS * Nspace;
	gamma = (double *) callocOrAbort((m > 0) ? m : 1, sizeof(double));
	for (k = 0; k < Nspace; k++) w[k] = (g[k] > 0.0) ? 1.0 / g[k] : 0.0;
	if (m > 0) {
		a = andersonInit(Nspace, m);
		if (a == NULL) { /* a failed allocation (Q-103): errno = ENOMEM */
			free(u);
			free(un);
			free(gamma);
			return Fail(rh, RH_E_NOMEM, "bgScatterIterate", "Anderson history of %d values, depth %d: about %zu bytes", Nspace, m,
						(size_t) Nspace * (17 * (size_t) (m + 1) + 8 * (size_t) m + 9));
		}
		opt.Nblock    = 1;
		opt.start     = start;
		opt.per_block = FALSE;
		opt.cond_max  = COND_MAX;
		opt.safeguard = 1.0;
		opt.window    = 1; /* the newest accepted pair, as before S-12 */
	}
	pushPair(Nspace, &Npairs, &inew, u, g, hu, hf);
	for (;;) {

		/* --- Converged where the step is below the limit and the
			   error estimated from it too (kappa only then: work in
			   hf + KAPPA_PAIRS Nspace onwards). kappa never falls
			   below the last one of this wavelength: from a J close
			   to the solution the iteration takes a few steps only,
			   and the span of so few differences misses the slowest
			   mode -- --                                -------------- */

		if (r <= rh->options->input.bg_iterLimit) {
			kn    = fmax(secantKappa(Nspace, Npairs, inew, hu, hf, w,
									 hf + KAPPA_PAIRS * Nspace),
						 *kap);
			fresh = TRUE;
			if (errFactor(kn, amax) * r <= rh->options->input.bg_iterLimit) {
				converged = TRUE;
				break;
			}
		}
		if (niter >= rh->options->input.bg_NmaxIter) break;

		/* --- The next point: Anderson, or the Jacobi step. An
			   extrapolated J that is not positive takes g -- ----- */

		if (a) {
			action = andersonStep(a, &opt, u, g, NULL, w, TRUE, un, gamma, &info);
			if (action == ANDERSON_EXTRAPOLATED) {
				for (k = 0; k < Nspace; k++)
					if (!(un[k] > 0.0)) un[k] = g[k];
			}
		} else
			memcpy(un, g, Nspace * sizeof(double));
		memcpy(u, un, Nspace * sizeof(double));

		RH_TRY_GOTO(status, failed, sweep(rh, ctx, u, Jn, An, NULL));
		RH_TRY_GOTO(status, failed, precondStep(rh, Nspace, u, Jn, An, g, work));
		niter++;
		r = relChange(Nspace, u, g);
		pushPair(Nspace, &Npairs, &inew, u, g, hu, hf);
		fresh = FALSE;
	}
	if (!fresh)
		kn = fmax(secantKappa(Nspace, Npairs, inew, hu, hf, w,
							  hf + KAPPA_PAIRS * Nspace),
				  *kap);
	if (kn > 0.0) *kap = kn;
	memcpy(J, g, Nspace * sizeof(double));

	pthread_mutex_lock(&rh->solver->bgscatter.lock);
	rh->solver->bgscatter.stats.Niterated++;
	rh->solver->bgscatter.stats.Nsweeps += niter;
	if (!converged) {
		rh->solver->bgscatter.stats.Nunconverged++;
		r *= errFactor(kn, amax);
		if (r > rh->solver->bgscatter.stats.rmax) rh->solver->bgscatter.stats.rmax = r;
	}
	pthread_mutex_unlock(&rh->solver->bgscatter.lock);

	andersonFree(a);
	free(gamma);
	free(un);
	free(u);
	*Niter = niter;
	return RH_OK;

failed:
	andersonFree(a);
	free(gamma);
	free(un);
	free(u);
	return status;
}
/* ------- end ---------------------------- bgScatterIterate.c ------ */

/* ------- begin -------------------------- bgScatterPending.c ------ */

bool_t bgScatterPending(RHState *rh, int nspect)
{
	return rh->solver->bgscatter.pending != NULL && rh->solver->bgscatter.pending[nspect];
}
/* ------- end ---------------------------- bgScatterPending.c ------ */

/* ------- begin -------------------------- bgScatterBefore.c ------- */

rh_status bgScatterBefore(RHState *rh, int nspect, int Nspace, const double *Jdag,
						  double *Jstar, BgSweep sweep, void *ctx)
{
	register int k;

	int       niter;
	rh_status status;
	double   *Jfs, *A, *albedo, kap = rh->solver->bgscatter.kappa[nspect];

	/* --- One formal solution from Jdag, the iteration from there to
		   J*, the source of the main sweep. A wavelength the scattering
		   no longer changes by more than the limit is not iterated
		   first in the next sweep (J* is then the Jacobi step g). A
		   wavelength is solved by one thread at a time, so its flag
		   and kappa need no lock --                     -------------- */

	RH_TRY(RH_MALLOC(rh, Jfs, 5 * Nspace));
	A      = Jfs + Nspace;
	albedo = A + 3 * Nspace;
	RH_TRY_GOTO(status, failed, sweep(rh, ctx, Jdag, Jfs, A, albedo));
	RH_TRY_GOTO(status, failed,
				bgScatterIterate(rh, Nspace, Jdag, Jfs, A, albedo, Jstar, &kap, sweep, ctx, &niter));
	rh->solver->bgscatter.kappa[nspect] = (float) kap;
	if (niter == 0) rh->solver->bgscatter.pending[nspect] = 0;

	/* --- Opacities negative enough to overflow are caught by the main
		   sweep (N-40); keep the source finite until then -- ------- */

	for (k = 0; k < Nspace; k++) {
		if (!isfinite(Jstar[k])) {
			memcpy(Jstar, Jdag, Nspace * sizeof(double));
			break;
		}
	}
	pthread_mutex_lock(&rh->solver->bgscatter.lock);
	rh->solver->bgscatter.stats.Nsweeps++;
	pthread_mutex_unlock(&rh->solver->bgscatter.lock);
	free(Jfs);
	return RH_OK;

failed:
	free(Jfs);
	return status;
}
/* ------- end ---------------------------- bgScatterBefore.c ------- */

/* ------- begin -------------------------- bgScatterAfter.c -------- */

rh_status bgScatterAfter(RHState *rh, int nspect, int Nspace, const double *u,
						 const double *Jfs, const double *A, const double *albedo)
{
	double   *g;
	rh_status status;

	if (rh->solver->bgscatter.pending == NULL) return RH_OK;
	RH_TRY(RH_MALLOC(rh, g, 5 * Nspace)); /* g, work */
	status = precondStep(rh, Nspace, u, Jfs, A, g, g + Nspace);
	if (status != RH_OK) {
		free(g);
		return status;
	}
	if (errFactor(rh->solver->bgscatter.kappa[nspect], maxAlbedo(Nspace, albedo)) *
			relChange(Nspace, u, g) >
		rh->options->input.bg_iterLimit)
		rh->solver->bgscatter.pending[nspect] = 1;
	free(g);
	return RH_OK;
}
/* ------- end ---------------------------- bgScatterAfter.c -------- */

/* ------- begin -------------------------- bgScatterStats.c -------- */

void bgScatterStats(RHState *rh, BgScatterStats *s, int reset)
{
	pthread_mutex_lock(&rh->solver->bgscatter.lock);
	*s         = rh->solver->bgscatter.stats;
	s->Nlinear = rh->solver->bgscatter.Nlinear;
	if (reset) memset(&rh->solver->bgscatter.stats, 0, sizeof(rh->solver->bgscatter.stats));
	pthread_mutex_unlock(&rh->solver->bgscatter.lock);
}
/* ------- end ---------------------------- bgScatterStats.c -------- */

/* ------- begin -------------------------- bgScatterLinear.c ------- */

bool_t bgScatterLinear(RHState *rh, int nspect, double albedo)
{
	bool_t lin;

	/* --- A wavelength is solved by one thread at a time, so its flag
		   needs no lock; the counts do -- --            -------------- */

	if (rh->solver->bgscatter.linear == NULL) return FALSE;
	if (albedo < 0.0) return rh->solver->bgscatter.linear[nspect];
	lin = (albedo > rh->options->input.bg_linearAlbedo);
	if (lin != rh->solver->bgscatter.linear[nspect]) {
		pthread_mutex_lock(&rh->solver->bgscatter.lock);
		if (lin) {
			rh->solver->bgscatter.Nlinear++;
			rh->solver->bgscatter.stats.Nto++;
		} else {
			rh->solver->bgscatter.Nlinear--;
			rh->solver->bgscatter.stats.Nback++;
		}
		pthread_mutex_unlock(&rh->solver->bgscatter.lock);
		rh->solver->bgscatter.linear[nspect] = lin;
	}
	return lin;
}
/* ------- end ---------------------------- bgScatterLinear.c ------- */

/* ------- end ---------------------------- bgscatter.c ------------- */
