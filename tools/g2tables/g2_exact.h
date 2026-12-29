/* tools/g2tables/g2_exact.h (N-91): used by the table generator and by tests/unit/test_g2moments.c.
   Not part of the library. Call gx_init() once before any threads call g2_exact.

   g2_exact: reference for the three moments M_k = int_0^h b_k(t(tau)) e^-(h-tau) dtau,
   b_k the degree-2 Bernstein polynomials, tau(t) = h expm1(L t)/expm1(L).
   Substituting tau -> t (no singularity: analytic integrand)
	 M_k = int_0^1 b_k(t) w(t) dt,  w = h L e^{L t}/expm1(L) exp(-h e^{L t} expm1(L s)/expm1(L)),
   s = 1 - t; L = 0: w = h exp(-h s).
   Long double, adaptive Gauss-Legendre (16 nodes, nodes by Newton in long double) with
   bisection error control. The interval is cut at 2^-j from both ends and each half is integrated
   in the variable measured from its own end (t in [0,1/2], s in [0,1/2]), so that t and s
   are both accurate near both ends. */
#ifndef G2_EXACT_H
#define G2_EXACT_H
#include <math.h>
#include <stdlib.h>

#define G2X_PI 3.14159265358979323846264338327950288L

#define GX_N 16
static long double gx_x[GX_N / 2], gx_w[GX_N / 2];
static int         gx_ready = 0;

static void gx_init(void)
{
	int i, it, j, n = GX_N;
	if (gx_ready) return;
	for (i = 0; i < n / 2; i++) {
		long double z = cosl(G2X_PI * (i + 0.75L) / (n + 0.5L)), pp = 0;
		for (it = 0; it < 100; it++) {
			long double p1 = 1, p2 = 0, p3;
			for (j = 0; j < n; j++) {
				p3 = p2;
				p2 = p1;
				p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1);
			}
			pp = n * (z * p1 - p2) / (z * z - 1);
			{
				long double dz = p1 / pp;
				z -= dz;
				if (fabsl(dz) < 1e-21L) break;
			}
		}
		/* recompute pp at converged z */
		{
			long double p1 = 1, p2 = 0, p3;
			for (j = 0; j < n; j++) {
				p3 = p2;
				p2 = p1;
				p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1);
			}
			pp = n * (z * p1 - p2) / (z * z - 1);
		}
		gx_x[i] = z; /* positive root, descending in i */
		gx_w[i] = 2 / ((1 - z * z) * pp * pp);
	}
	gx_ready = 1;
}

typedef struct {
	long double h, L, em1L;
} gx_par;

/* integrand pieces at (t, s), t + s = 1; out[3] = b_k w */
static void gx_f(const gx_par *p, long double t, long double s, long double out[3])
{
	long double w, ex;
	if (p->L == 0.0L) {
		w = p->h * expl(-p->h * s);
	} else {
		ex = expl(p->L * t);
		w  = p->h * p->L * ex / p->em1L * expl(-p->h * ex * expm1l(p->L * s) / p->em1L);
	}
	out[0] = s * s * w;
	out[1] = 2 * t * s * w;
	out[2] = t * t * w;
}

/* integral over [a,b] of the variable x, from_t = 1: x is t (s = 1-x); else x is s (t = 1-x) */
static void gx_rule(const gx_par *p, int from_t, long double a, long double b, long double I[3])
{
	long double c = 0.5L * (a + b), hw = 0.5L * (b - a);
	int         i, k;
	I[0] = I[1] = I[2] = 0;
	for (i = 0; i < GX_N; i++) {
		long double xg = (i < GX_N / 2) ? gx_x[i] : -gx_x[i - GX_N / 2], wg = gx_w[i % (GX_N / 2)];
		long double x = c + hw * xg, f[3];
		if (from_t)
			gx_f(p, x, 1 - x, f);
		else
			gx_f(p, 1 - x, x, f);
		for (k = 0; k < 3; k++) I[k] += hw * wg * f[k];
	}
}

static void gx_adapt(const gx_par *p, int from_t, long double a, long double b, long double I[3],
					 const long double tol[3], int depth, long double *errsum)
{
	long double c = 0.5L * (a + b), L1[3], R1[3], W[3];
	int         k, ok = 1;
	gx_rule(p, from_t, a, b, W);
	gx_rule(p, from_t, a, c, L1);
	gx_rule(p, from_t, c, b, R1);
	for (k = 0; k < 3; k++)
		if (fabsl(L1[k] + R1[k] - W[k]) > tol[k] && fabsl(L1[k] + R1[k] - W[k]) > 2e-18L * fabsl(L1[k] + R1[k])) ok = 0;
	if (ok || depth >= 60) {
		for (k = 0; k < 3; k++) {
			I[k] += L1[k] + R1[k];
			*errsum += fabsl(L1[k] + R1[k] - W[k]);
		}
		return;
	}
	gx_adapt(p, from_t, a, c, I, tol, depth + 1, errsum);
	gx_adapt(p, from_t, c, b, I, tol, depth + 1, errsum);
}

/* one pass; tolfac relative to rough totals T[k] (if T == NULL uses 1e-300 -> rough pass uses fixed tol) */
static void gx_pass(const gx_par *p, int kmax, const long double tol[3], long double M[3], long double *errsum)
{
	int half, j;
	M[0] = M[1] = M[2] = 0;
	*errsum            = 0;
	for (half = 0; half < 2; half++) {
		long double a = 0.5L;
		for (j = 1; j <= kmax; j++) {
			long double b = ldexpl(1.0L, -j - 1);
			/* panel [b, a] in the variable from this end */
			gx_adapt(p, half == 0, b, a, M, tol, 0, errsum);
			a = b;
		}
		gx_adapt(p, half == 0, 0.0L, a, M, tol, 0, errsum);
	}
}

/* M[3] to ~1e-17 relative; *errest (optional) = estimated absolute error sum over k */
static void g2_exact(double h, double L, long double M[3], long double *errest)
{
	gx_par      p;
	long double tol[3], rough[3], err;
	int         kmax, k;
	gx_init();
	p.h    = h;
	p.L    = L;
	p.em1L = (L == 0) ? 1.0L : expm1l((long double) L);
	kmax   = (int) ceil(log2((double) (h + 1.0) * (fabs(L) + 1.0) * 4.0)) + 3;
	if (kmax < 4) kmax = 4;
	if (kmax > 60) kmax = 60;
	for (k = 0; k < 3; k++) tol[k] = 1e-12L * 1e-30L; /* rough pass: effectively loose via scale below */
	/* rough pass with a tolerance tied to the known sum 1 - e^-h */
	{
		long double S = -expm1l(-(long double) h);
		for (k = 0; k < 3; k++) tol[k] = 1e-9L * S;
	}
	gx_pass(&p, kmax, tol, rough, &err);
	for (k = 0; k < 3; k++) {
		long double T = rough[k] > 1e-4900L ? rough[k] : 1e-4900L;
		tol[k]        = 1e-17L * T; /* per panel; the diff estimates the error of the coarse rule, the fine one is far better */
		if (tol[k] < 1e-4930L) tol[k] = 1e-4930L;
	}
	gx_pass(&p, kmax, tol, M, &err);
	if (errest) *errest = err;
}
#endif
