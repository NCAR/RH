/* ------- file: -------------------------- test_g2moments.c ---------

	   The moments of the G2 step, bezier3_g2_moments (bezier_g2.c, N-91),
	   and the step bezier3_g2_step.

	   -- against the long-double reference g2_exact (tools/g2tables), at
		  fixed points: log h from 1e-10 to 1e12 times L from -700 to 700
		  (with L = 0 and tiny L), and the edges of the branches and of the
		  cells of the tables. Relative error of c1 = M0 + M1/2 and c2 = M0 by
		  branch: closed form for a thick interval, near table, far table,
		  quadrature (the last: its own level, about 1e-7 where the
		  intervals are optically moderate);
	   -- sum M_k = 1 - e^-h to 1e-14 (relative) in the closed form and the
		  tables, M_k >= -1e-12 (1 - e^-h) everywhere;
	   -- continuity across the cell and the branch edges: the jump of c1 and
		  c2 over a relative step of 1e-13;
	   -- the step: L = 0 with S linear in the path length against its closed
		  form; constant S gives I = S (1 - e^-h) + I_uw e^-h; Psi; chi <= 0,
		  ds <= 0, non-finite input and |L| > 700 return 0 and leave the
		  outputs alone.

	   -v prints the measured values.
	   --                                              -------------- */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "bezier.h"
#include "bezier_g2_tables.h"
#include "check.h"
#include "g2_exact.h"

/* --- Tolerances, with headroom over the measured values (-v): relative
	   error of c1 and c2 -- ----------------------------------------- */

#define TOL_THICK 1.0e-9 /* measured below */
#define TOL_NEAR  1.0e-9
#define TOL_FAR   1.0e-8
#define TOL_QUAD  1.0e-6
#define TOL_WIDE  1.0e-8  /* |L| > 15 outside the closed form: see the comment at WIDE */
#define TOL_SUM   1.0e-14 /* sum of the moments against 1 - e^-h */
#define TOL_JUMP  1.0e-9  /* across an edge inside the near table and the closed form */
#define TOL_JFAR  2.0e-8  /* across an edge of the far table */
#define TOL_JQUAD 5.0e-7  /* across an edge with the quadrature */

/* --- WIDE: |L| > 15 outside the closed form, served by the quadrature in its
	   form for large |L| (bezier_g2.c; the prototype's was nan for L < -36.7 and
	   off by 5e-2 for L > 100 at h < 1e-5): checked like the others, h from 1e-10
	   to 1e12 and L to +-700 -- ------------------------------------- */

enum { THICK,
	   NEAR,
	   FAR,
	   QUAD,
	   WIDE,
	   NREGION };

static const char  *region_name[NREGION] = {"thick", "near", "far", "quadrature", "wide"};
static const double region_tol[NREGION]  = {TOL_THICK, TOL_NEAR, TOL_FAR, TOL_QUAD, TOL_WIDE};

/* --- The branch bezier3_g2_moments takes -- ------------------------- */

static int region(double h, double L)
{
	double q = -expm1(-L);

	if (h >= 40.0 && h >= 40.0 * fabs(q)) return THICK;
	if (fabs(L) <= 2.0 && h < 260.0) return NEAR;
	if (fabs(L) > 2.0 && fabs(L) <= 15.0 && h < 60.0) return FAR;
	return fabs(L) > 15.0 ? WIDE : QUAD;
}

typedef struct {
	double h, L;
} point_t;

static point_t pts[4000];
static int     npts;

static void add_point(double h, double L)
{
	if (npts < (int) (sizeof pts / sizeof pts[0])) {
		pts[npts].h = h;
		pts[npts].L = L;
		npts++;
	}
}

static const double L_edges[] = {-14.9, -5.0, -2.5, -1.9, -0.7, 0.0, 0.7, 1.9, 2.5, 5.0, 14.9};
#define NL_EDGES ((int) (sizeof L_edges / sizeof L_edges[0]))

/* --- The edges in h of the z cells of a table (G2_NEAR_*, G2_FAR_*) -- */

static double z_edge(int iz, int nz, double H0, double hmax)
{
	double zhi = hmax / (H0 + hmax), z = iz * (zhi / nz);

	return H0 * z / (1.0 - z);
}

static void build_points(void)
{
	static const double Lpos[] = {1.0e-12, 1.0e-7, 3.0e-3, 0.3, 1.3, 1.999, 2.5, 7.3, 14.9, 15.5, 18.0, 25.0, 36.5, 37.5, 50.0, 100.0, 300.0, 700.0};
	int                 i, j, k;

	npts = 0;
	for (i = 0; i <= 60; i++) {
		double h = pow(10.0, -10.0 + 22.0 * i / 60.0);

		add_point(h, 0.0);
		for (j = 0; j < (int) (sizeof Lpos / sizeof Lpos[0]); j++) {
			add_point(h, Lpos[j]);
			add_point(h, -Lpos[j]);
		}
	}
	/* --- the edges: 40, 60, 260, the z cells of both tables, at several L -- */
	for (k = 0; k < NL_EDGES; k++) {
		double L = L_edges[k];

		add_point(39.9999, L);
		add_point(40.0, L);
		add_point(59.9999, L);
		add_point(60.0, L);
		add_point(259.99, L);
		add_point(260.0, L);
		for (i = 1; i < G2_NEAR_NZ; i += 2) add_point(z_edge(i, G2_NEAR_NZ, G2_NEAR_H0, G2_NEAR_HMAX), L);
		for (i = 1; i < G2_FAR_NZ; i += 3) add_point(z_edge(i, G2_FAR_NZ, G2_FAR_H0, G2_FAR_HMAX), L);
	}
	/* --- the quadrature for L < -2: from h = 60 to the closed form at 40 |q| -- */
	for (k = 0; k < 10; k++) {
		static const double Lq[10] = {-2.2, -2.5, -3.0, -4.0, -5.5, -7.0, -9.0, -11.0, -13.0, -15.0};
		double              hmax   = 40.0 * expm1(-Lq[k]);

		for (i = 0; i < 8; i++) add_point(60.0 * pow(hmax / 60.0 * 0.999, i / 7.0), Lq[k]);
	}
	for (k = 0; k <= 8; k++) {
		double L = -2.0 + 0.5 * k;

		add_point(0.37, L);
		add_point(5.5, L);
		add_point(23.0, L);
	}
}

/* --- c1 and c2 from the moments: M0 = c2, M1 = 2 c1 - 2 c2 -- ------- */

static void c_of_M(const double M[3], double *c1, double *c2)
{
	*c2 = M[0];
	*c1 = M[0] + 0.5 * M[1];
}

static void check_against_exact(bool_t verbose)
{
	double worst[NREGION] = {0.0}, worst_h[NREGION] = {0.0}, worst_L[NREGION] = {0.0}, worst_sum = 0.0, worst_neg = 0.0;
	int    count[NREGION] = {0}, i, r;

	for (i = 0; i < npts; i++) {
		double      h = pts[i].h, L = pts[i].L, M[3], c1, c2, omE, e1, e2, e;
		long double X[3], c1x, c2x;

		r = region(h, L);
		bezier3_g2_moments(h, L, M);
		g2_exact(h, L, X, NULL);
		c1x = X[0] + 0.5L * X[1];
		c2x = X[0];
		c_of_M(M, &c1, &c2);
		e1 = (double) (fabsl(c1 - c1x) / c1x);
		e2 = (double) (fabsl(c2 - c2x) / c2x);
		e  = e1 > e2 ? e1 : e2;
		count[r]++;
		if (e > worst[r]) {
			worst[r]   = e;
			worst_h[r] = h;
			worst_L[r] = L;
		}
		CHECK(e <= region_tol[r], "%s: h %.6g L %.6g: rel. error of c1 %.3g, c2 %.3g", region_name[r], h, L, e1, e2);
		omE = -expm1(-h);
		if (r != QUAD && r != WIDE) {
			double s = fabs(M[0] + M[1] + M[2] - omE) / omE;

			if (s > worst_sum) worst_sum = s;
			CHECK(s <= TOL_SUM, "%s: h %.6g L %.6g: sum of the moments differs from 1 - e^-h by %.3g (relative)", region_name[r], h, L, s);
		}
		for (r = 0; r < 3; r++) {
			double neg = -M[r] / omE;

			if (neg > worst_neg) worst_neg = neg;
			CHECK(M[r] >= -1.0e-12 * omE, "h %.6g L %.6g: M%d = %.3g", h, L, r, M[r]);
		}
	}
	if (verbose) {
		printf("%d points\n", npts);
		for (r = 0; r < NREGION; r++)
			printf("  %-10s %4d points, worst rel. error of c1, c2 %.2e (h %.4g, L %.4g), tolerance %.0e\n", region_name[r], count[r], worst[r], worst_h[r], worst_L[r], region_tol[r]);
		printf("  worst |sum M - (1 - e^-h)| / (1 - e^-h) outside the quadrature %.2e (tolerance %.0e); most negative M_k / (1 - e^-h) %.2e\n", worst_sum, TOL_SUM, -worst_neg);
	}
	for (r = 0; r < NREGION; r++) CHECK(count[r] > 100, "%s: only %d points", region_name[r], count[r]);
}

/* --- Continuity: the jump of c1 and c2 over a relative step of 1e-13 in h
	   or in L, with the tolerance of the branches on the two sides -- --- */

static double       worst_jump[3], worst_jump_h[3], worst_jump_L[3];
static const double jump_tol[3]  = {TOL_JUMP, TOL_JFAR, TOL_JQUAD};
static const char  *jump_name[3] = {"near table and closed form", "far table", "quadrature"};

static void jump_at(double h0, double L0, int dir)
{
	double d = 1.0e-13, ha = h0, hb = h0, La = L0, Lb = L0, Ma[3], Mb[3], a1, a2, b1, b2, j;
	int    ra, rb, q;

	if (dir == 0) {
		ha = h0 * (1.0 - d);
		hb = h0 * (1.0 + d);
	} else {
		La = L0 - d * fmax(1.0, fabs(L0));
		Lb = L0 + d * fmax(1.0, fabs(L0));
	}
	bezier3_g2_moments(ha, La, Ma);
	bezier3_g2_moments(hb, Lb, Mb);
	c_of_M(Ma, &a1, &a2);
	c_of_M(Mb, &b1, &b2);
	j  = fmax(fabs(a1 - b1) / fabs(a1), fabs(a2 - b2) / fabs(a2));
	ra = region(ha, La);
	rb = region(hb, Lb);
	q  = (ra == QUAD || rb == QUAD || ra == WIDE || rb == WIDE) ? 2 : (ra == FAR || rb == FAR) ? 1
																							   : 0;
	if (j > worst_jump[q]) {
		worst_jump[q]   = j;
		worst_jump_h[q] = h0;
		worst_jump_L[q] = L0;
	}
	CHECK(j <= jump_tol[q], "jump at h %.8g L %.8g (%s, %s): %.3g", h0, L0, region_name[ra], region_name[rb], j);
}

static void check_continuity(bool_t verbose)
{
	int    i, k;
	double Lc[] = {-14.9, -9.0, -5.0, -2.4, -1.7, -0.9, -0.3, -1.0e-3, 0.0, 1.0e-3, 0.3, 0.9, 1.7, 2.4, 5.0, 9.0, 14.9};
	double Hc[] = {0.02, 0.37, 1.0, 5.5, 17.0, 23.0, 39.0, 55.0, 150.0, 240.0};

	worst_jump[0] = worst_jump[1] = worst_jump[2] = 0.0;
	/* --- in h: the z cells and the branch edges at several L -- */
	for (k = 0; k < (int) (sizeof Lc / sizeof Lc[0]); k++) {
		double L = Lc[k], q = -expm1(-L);

		for (i = 1; i < G2_NEAR_NZ; i++) jump_at(z_edge(i, G2_NEAR_NZ, G2_NEAR_H0, G2_NEAR_HMAX), L, 0);
		for (i = 1; i < G2_FAR_NZ; i++) jump_at(z_edge(i, G2_FAR_NZ, G2_FAR_H0, G2_FAR_HMAX), L, 0);
		jump_at(40.0, L, 0);
		jump_at(60.0, L, 0);
		jump_at(260.0, L, 0);
		if (fabs(q) >= 1.0) jump_at(40.0 * fabs(q), L, 0); /* the thick edge h = 40 |q| */
	}
	/* --- in L: the cells of the tables, the edges |L| = 2 and 15 -- */
	for (k = 0; k < (int) (sizeof Hc / sizeof Hc[0]); k++) {
		double h = Hc[k];

		for (i = -G2_NEAR_NL + 1; i < G2_NEAR_NL; i++) jump_at(h, i * (G2_NEAR_LMAX / G2_NEAR_NL), 1);
		for (i = -G2_FAR_NL + 1; i < G2_FAR_NL; i++) jump_at(h, i * (G2_FAR_LMAX / G2_FAR_NL), 1);
		jump_at(h, 2.0, 1);
		jump_at(h, -2.0, 1);
		jump_at(h, 15.0, 1);
		jump_at(h, -15.0, 1);
	}
	if (verbose) {
		printf("continuity: worst jump of c1, c2 over a relative step of 2e-13\n");
		for (k = 0; k < 3; k++) printf("  %-28s %.2e (h %.6g, L %.6g), tolerance %.0e\n", jump_name[k], worst_jump[k], worst_jump_h[k], worst_jump_L[k], jump_tol[k]);
	}
}

/* --- The step -- ---------------------------------------------------- */

static void check_step(bool_t verbose)
{
	static const double hs[]      = {1.0e-6, 0.01, 0.3, 1.0, 5.0, 30.0, 200.0};
	double              worst_lin = 0.0, worst_const = 0.0, worst_const_q = 0.0;
	int                 i, j;

	/* --- chi constant (L = 0), S linear in the path length: S(s) = S_uw + b (s + ds_uw), s from -ds_uw to 0 (the
		   central point at 0). With tau = chi (s + ds_uw): I_0 = e^-h I_uw + S_uw (1 - e^-h) + (b/chi) (h - 1 + e^-h) -- */

	for (i = 0; i < (int) (sizeof hs / sizeof hs[0]); i++) {
		double chi = 2.5, ds_uw = hs[i] / chi, ds_dw = 0.7 * ds_uw + 0.01 / chi, b = 1.7, S_uw = 3.0, I_uw = 0.4;
		double S_0 = S_uw + b * ds_uw, S_dw = S_0 + b * ds_dw, h = hs[i], I0 = 0.0, Psi = 0.0, want, err;

		CHECK(bezier3_g2_step(ds_uw, ds_dw, chi, chi, S_uw, S_0, S_dw, I_uw, &I0, &Psi) == 1, "step refused at h = %g", h);
		want = exp(-h) * I_uw + S_uw * -expm1(-h) + (b / chi) * (h + expm1(-h));
		err  = fabs(I0 - want) / (fabs(want) + 1.0e-300);
		if (err > worst_lin) worst_lin = err;
		CHECK(err <= 1.0e-12, "linear S, h = %g: I_0 = %.17g, closed form %.17g (rel. diff %.3g)", h, I0, want, err);
	}

	/* --- S constant: I_0 = S (1 - e^-h) + e^-h I_uw, for all L; Psi = M2 + M1 -- */

	for (i = 0; i < (int) (sizeof hs / sizeof hs[0]); i++)
		for (j = 0; j < NL_EDGES; j++) {
			double chi_uw = 1.3, L = L_edges[j], chi_0 = chi_uw * exp(L), phi = (fabs(L) < 1.0e-6) ? 1.0 : expm1(L) / L;
			double ds_uw = hs[i] / (chi_uw * phi), ds_dw = 1.4 * ds_uw, S = 2.2, I_uw = 0.9, I0 = 0.0, Psi = 0.0, h = hs[i], want, err, M[3];

			if (!bezier3_g2_step(ds_uw, ds_dw, chi_uw, chi_0, S, S, S, I_uw, &I0, &Psi)) {
				CHECK(0, "step refused at h = %g, L = %g", h, L);
				continue;
			}
			want = S * -expm1(-h) + exp(-h) * I_uw;
			err  = fabs(I0 - want) / fabs(want);
			if (region(h, L) == QUAD) {
				if (err > worst_const_q) worst_const_q = err;
				CHECK(err <= TOL_QUAD, "constant S, h = %g, L = %g: I_0 = %.17g, want %.17g (rel. diff %.3g)", h, L, I0, want, err);
			} else {
				if (err > worst_const) worst_const = err;
				CHECK(err <= 1.0e-13, "constant S, h = %g, L = %g: I_0 = %.17g, want %.17g (rel. diff %.3g)", h, L, I0, want, err);
			}
			bezier3_g2_moments(h * (1.0 + 0.0), L, M);                                                /* h as the step computes it differs at 1e-16 */
			CHECK_CLOSE(Psi, M[1] + M[2], 1.0e-8, 1.0e-14, "constant S Psi at h = %g, L = %g", h, L); /* L = -5 is an edge of the far table: its jump */
		}

	/* --- S constant, large |L| (the quadrature for |L| > 15): the sum of the moments is 1 - e^-h to the level of the quadrature -- */

	{
		static const double Lw[] = {-690.0, -50.0, -20.0, 16.0, 40.0, 690.0};
		static const double hw[] = {1.0e-10, 1.0e-4, 0.5, 8.0, 30.0};
		int                 a, b;

		for (a = 0; a < (int) (sizeof Lw / sizeof Lw[0]); a++)
			for (b = 0; b < (int) (sizeof hw / sizeof hw[0]); b++) {
				double chi_uw = 1.0, L = Lw[a], phi = expm1(L) / L, ds = hw[b] / phi, S = 2.2, I0 = 0.0, Psi = 0.0, want = S * -expm1(-hw[b]) + exp(-hw[b]) * 0.9;

				CHECK(bezier3_g2_step(ds, ds, chi_uw, exp(L), S, S, S, 0.9, &I0, &Psi) == 1, "step refused at h = %g, L = %g", hw[b], L);
				CHECK_CLOSE(I0, want, TOL_WIDE, 0.0, "constant S, h = %g, L = %g", hw[b], L);
				CHECK(isfinite(Psi), "Psi = %g at h = %g, L = %g", Psi, hw[b], L);
			}
	}

	/* --- Psi: M2 + M1 max(Q, 0)/S_0 for S_0 > 0, Q < S_0; M2 + M1 otherwise -- */

	{
		double chi = 1.0, ds_uw = 0.8, ds_dw = 1.1, h = 0.8, M[3], I0, Psi, Q, d;

		bezier3_g2_moments(h, 0.0, M);
		/* S rising: Q below S_0 and positive */
		d = cent_deriv(ds_uw, ds_dw, 1.0, 1.4, 1.9);
		Q = 1.4 - 0.5 * ds_uw * d;
		CHECK(Q > 0.0 && Q < 1.4, "test setup: Q = %g", Q);
		CHECK(bezier3_g2_step(ds_uw, ds_dw, chi, chi, 1.0, 1.4, 1.9, 0.5, &I0, &Psi) == 1, "step refused");
		CHECK_CLOSE(Psi, M[2] + M[1] * Q / 1.4, 1.0e-13, 0.0, "Psi, S rising, %s", "Q > 0");
		CHECK_CLOSE(I0, exp(-h) * 0.5 + M[0] * 1.0 + M[1] * Q + M[2] * 1.4, 1.0e-13, 0.0, "I_0, S rising, %s", "Q > 0");
		/* Q < 0: S_uw = 0.01, S_0 = 0.1, S_dw = 5 gives a steep derivative, Q below zero */
		d = cent_deriv(ds_uw, ds_dw, 0.01, 0.1, 5.0);
		Q = 0.1 - 0.5 * ds_uw * d;
		if (Q < 0.0) {
			CHECK(bezier3_g2_step(ds_uw, ds_dw, chi, chi, 0.01, 0.1, 5.0, 0.5, &I0, &Psi) == 1, "step refused");
			CHECK_CLOSE(Psi, M[2], 1.0e-13, 0.0, "Psi, %s", "Q < 0");
		}
		/* S_0 <= 0: M2 + M1 */
		CHECK(bezier3_g2_step(ds_uw, ds_dw, chi, chi, -1.0, -0.5, 0.2, 0.5, &I0, &Psi) == 1, "step refused");
		CHECK_CLOSE(Psi, M[2] + M[1], 1.0e-13, 0.0, "Psi, %s", "S_0 < 0");
		/* Psi may be NULL */
		CHECK(bezier3_g2_step(ds_uw, ds_dw, chi, chi, 1.0, 1.4, 1.9, 0.5, &I0, NULL) == 1, "step with Psi = NULL refused");
	}

	/* --- no step: chi <= 0, ds <= 0, not finite, |L| > 700 -- the outputs are left alone -- */

	{
		static const double nan = NAN, inf = INFINITY;
		struct {
			double      ds_uw, ds_dw, chi_uw, chi_0, S_uw, S_0, S_dw, I_uw;
			const char *what;
		} bad[] = {
			{1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, "chi_uw = 0"},
			{1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, "chi_0 = 0"},
			{1.0, 1.0, -1.0, 1.0, 1.0, 1.0, 1.0, 1.0, "chi_uw < 0"},
			{1.0, 1.0, 1.0, -2.0, 1.0, 1.0, 1.0, 1.0, "chi_0 < 0"},
			{0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, "ds_uw = 0"},
			{1.0, -1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, "ds_dw < 0"},
			{1.0, 1.0, nan, 1.0, 1.0, 1.0, 1.0, 1.0, "chi_uw = nan"},
			{1.0, 1.0, 1.0, inf, 1.0, 1.0, 1.0, 1.0, "chi_0 = inf"},
			{inf, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, "ds_uw = inf"},
			{1.0, nan, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, "ds_dw = nan"},
			{1.0, 1.0, 1.0, 1.0, nan, 1.0, 1.0, 1.0, "S_uw = nan"},
			{1.0, 1.0, 1.0, 1.0, 1.0, inf, 1.0, 1.0, "S_0 = inf"},
			{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, nan, 1.0, "S_dw = nan"},
			{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, nan, "I_uw = nan"},
			{1.0, 1.0, 1.0e-200, 1.0e200, 1.0, 1.0, 1.0, 1.0, "L = 921"},
			{1.0, 1.0, 1.0, 1.0e305, 1.0, 1.0, 1.0, 1.0, "L = 702"},
			{1.0, 1.0, 1.0e305, 1.0, 1.0, 1.0, 1.0, 1.0, "L = -702"},
			{1.0e300, 1.0, 1.0e300, 1.0e300, 1.0, 1.0, 1.0, 1.0, "h = inf"},
		};

		for (i = 0; i < (int) (sizeof bad / sizeof bad[0]); i++) {
			double I0 = -77.0, Psi = -88.0;

			CHECK(bezier3_g2_step(bad[i].ds_uw, bad[i].ds_dw, bad[i].chi_uw, bad[i].chi_0, bad[i].S_uw, bad[i].S_0, bad[i].S_dw, bad[i].I_uw, &I0, &Psi) == 0, "%s: step taken", bad[i].what);
			CHECK(I0 == -77.0 && Psi == -88.0, "%s: outputs written", bad[i].what);
		}
		{
			double I0 = 0.0, Psi = 0.0;

			/* the limit: |L| = 690 and h = 1e5 are taken */
			CHECK(bezier3_g2_step(1.0, 1.0, 1.0, exp(690.0), 1.0, 1.0, 1.0, 1.0, &I0, &Psi) == 1, "%s", "L = 690 refused");
			CHECK(isfinite(I0) && isfinite(Psi), "L = 690: I_0 %g Psi %g", I0, Psi);
			CHECK(bezier3_g2_step(1.0e5, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &I0, &Psi) == 1, "%s", "h = 1e5 refused");
			CHECK_CLOSE(I0, 1.0, 1.0e-14, 0.0, "thick constant S: %s", "I_0 = S");
		}
	}
	if (verbose)
		printf("step: S linear, L = 0: worst rel. diff %.2e (tolerance 1e-12); S constant: %.2e outside the quadrature (1e-13), %.2e with it (%.0e)\n", worst_lin, worst_const, worst_const_q, TOL_QUAD);
}

int main(int argc, char *argv[])
{
	bool_t verbose = (argc > 1 && !strcmp(argv[1], "-v"));

	gx_init();
	build_points();
	check_against_exact(verbose);
	check_continuity(verbose);
	check_step(verbose);
	return check_summary("test_g2moments");
}
