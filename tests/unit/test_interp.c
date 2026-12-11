/* ------- file: -------------------------- test_interp.c -----------

	   Table look-up and interpolation: hunt.c (Hunt, Locate), linear.c
	   (Linear), cubeconvol.c (cubic convolution) and pchip.c (pchip).

	   -- Hunt, Locate: the bracketing index i with table[i] <= value <
		  table[i+1] for all values at, between, below and above the
		  nodes, for ascending and descending tables, tables of 1, 2, 3
		  and many elements, and every possible starting guess of Hunt;
	   -- Linear: exact for linear data, the end
		  values outside the table, error of at most h^2 max|f''|/8 and
		  order 2 for a smooth function;
	   -- cc_kernel, cubeconvol: the kernel's partition of unity and
		  reproduction of quadratics, exact for biquadratic data
		  everywhere (also in the boundary cells where the data are
		  extrapolated), the end values outside the table and order 3 for
		  a smooth function;
	   -- pchipTableInit/pchipTableEval (pchip.c, N-32, N-49): SciPy's
		  PchipInterpolator on a fixed table, in y and in log x, log y;
		  the nodes and linear data (log-log: power laws) reproduced; on
		  random tables with spikes every interval stays between its two
		  node values, so positive data stay positive; a node changes
		  the interpolant only within two nodes of it; a table with a
		  zero stays non-negative and keeps log y on the intervals
		  between positive nodes (power laws reproduced); descending
		  tables,
		  the end values outside the table, and tables of 1 and 2 points.

	   Run with --table to print the measured errors.
	   --                                              -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "check.h"
#include "kernels_reference.h"

static bool_t table;

/* --- Hunt and Locate -- ------------------------------------------- */

/* --- The index the bracketing must give: for an ascending table the
	   last i with a[i] <= v, for a descending table the last i with
	   a[i] >= v, and 0 when there is none -- ------------------- */

static int expected_index(int n, const double *a, double v, bool_t ascend)
{
	int i = 0;

	for (int k = 0; k < n; k++)
		if (ascend ? (a[k] <= v) : (a[k] >= v)) i = k;
	return i;
}

/* --- A uniform deviate in [0, 1) from a linear congruential generator
	   (Knuth's MMIX constants, top 53 bits), so that the test is the same
	   everywhere -- ----------------------------------------------------- */

static double rand_unit(unsigned long long *state)
{
	unsigned long long s = *state;

	s      = s * 6364136223846793005ULL + 1442695040888963407ULL;
	*state = s;
	return (double) (s >> 11) / 9007199254740992.0;
}

static void check_bracketing(int n, const double *a)
{
	bool_t ascend = (n > 1 && a[n - 1] > a[0]);
	double lo     = (a[0] < a[n - 1]) ? a[0] : a[n - 1];
	double hi     = (a[0] < a[n - 1]) ? a[n - 1] : a[0];
	double values[3 * 64 + 4];
	int    nv = 0;

	values[nv++] = lo - 1.0;
	values[nv++] = lo - 1e-9;
	values[nv++] = hi + 1e-9;
	values[nv++] = hi + 7.0;
	for (int k = 0; k < n; k++) {
		values[nv++] = a[k];
		if (k > 0) values[nv++] = 0.5 * (a[k - 1] + a[k]);
		if (k > 0) values[nv++] = a[k - 1] + 0.999 * (a[k] - a[k - 1]);
	}
	for (int iv = 0; iv < nv; iv++) {
		int want = expected_index(n, a, values[iv], ascend), ilow;

		Locate(n, (double *) a, values[iv], &ilow);
		CHECK(ilow == want, "Locate: n = %d, value %.17g: got %d, want %d",
			  n, values[iv], ilow, want);

		/* --- Every starting guess, in and out of range -- ------- */

		for (int guess = -2; guess <= n + 2; guess++) {
			ilow = guess;
			Hunt(n, (double *) a, values[iv], &ilow);

			/* --- Hunt must agree with Locate and with the bracketing
				   convention, also when value equals a node exactly -- */

			CHECK(ilow == want, "Hunt: n = %d, value %.17g, guess %d: got %d, want %d",
				  n, values[iv], guess, ilow, want);
		}
	}
}

/* --- Random monotonic tables with repeated nodes, ascending and
	   descending, against the brute-force index; values at and between
	   nodes, outside, and every starting guess -- -------------------- */

static void test_hunt_random(void)
{
	unsigned long long state = 12345ULL;

	for (int trial = 0; trial < 300; trial++) {
		double a[40] = {0.0}; /* gcc 15 -O3 cannot see that a[0..n-1] is set before use */
		int    n     = 1 + (int) (rand_unit(&state) * 39.0);
		double x     = rand_unit(&state);

		for (int k = 0; k < n; k++) {

			/* --- A third of the steps are zero: runs of equal nodes -- */

			if (rand_unit(&state) > 0.33) x += 0.1 + rand_unit(&state);
			a[k] = x;
		}
		if (trial % 2) {
			for (int k = 0; k < n / 2; k++) {
				double t     = a[k];
				a[k]         = a[n - 1 - k];
				a[n - 1 - k] = t;
			}
		}
		{
			bool_t ascend = (n > 1 && a[n - 1] > a[0]);

			for (int iv = 0; iv < 3 * n + 4; iv++) {
				double v    = (iv < n)       ? a[iv]
							  : (iv < 2 * n) ? a[iv - n] + 0.05
											 : a[0] + (rand_unit(&state) * 1.4 - 0.2) * (a[n - 1] - a[0] + 1.0);
				int    want = expected_index(n, a, v, ascend), ilow;

				Locate(n, a, v, &ilow);
				CHECK(ilow == want, "random Locate: trial %d, n = %d, value %.17g: got %d, want %d",
					  trial, n, v, ilow, want);
				for (int guess = -1; guess <= n + 1; guess++) {
					ilow = guess;
					Hunt(n, a, v, &ilow);
					CHECK(ilow == want,
						  "random Hunt: trial %d, n = %d, value %.17g, guess %d: got %d, want %d",
						  trial, n, v, guess, ilow, want);
				}
			}
		}
	}
}

static void test_hunt_locate(void)
{
	static const int sizes[] = {1, 2, 3, 4, 7, 16, 37, 64};

	for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); s++) {
		int    n = sizes[s];
		double up[64], down[64];

		/* --- Irregular spacing, so that midpoint and bisection
			   differ -- ---------------------------------------- */

		for (int k = 0; k < n; k++) up[k] = -3.0 + 0.5 * k + 0.37 * k * k / n;
		for (int k = 0; k < n; k++) down[k] = up[n - 1 - k];
		check_bracketing(n, up);
		check_bracketing(n, down);
	}

	/* --- Repeated hunting with the previous result as the guess,
		   as the callers do (random access, then monotonic) -- --- */

	{
		double a[50];
		int    ilow = 0;

		for (int k = 0; k < 50; k++) a[k] = k * k * 0.1;
		for (int k = 0; k < 400; k++) {
			double v    = 0.1 * ((k * 7919) % 2600) - 5.0;
			int    want = expected_index(50, a, v, TRUE);

			Hunt(50, a, v, &ilow);
			CHECK(ilow == want, "hunt sequence, value %g: got %d, want %d", v, ilow, want);
		}
		for (int k = 0; k < 600; k++) {
			double v    = 0.0043 * k * k / 6.0;
			int    want = expected_index(50, a, v, TRUE);

			Hunt(50, a, v, &ilow);
			CHECK(ilow == want, "monotonic hunt, value %g: got %d, want %d", v, ilow, want);
		}
	}
}

/* --- Linear -- --------------------------------------- */

static void test_linear(void)
{
	enum { N = 9,
		   M = 25 };
	double xt[N], yt[N], xd[N], yd[N], x[M], y[M], f;

	for (int k = 0; k < N; k++) {
		xt[k]         = 1.0 + k * k * 0.25 + 0.3 * k;
		yt[k]         = 3.0 * xt[k] - 2.0;
		xd[N - 1 - k] = xt[k];
		yd[N - 1 - k] = yt[k];
	}
	for (int k = 0; k < M; k++) x[k] = xt[0] - 1.0 + (xt[N - 1] - xt[0] + 2.0) * k / (M - 1.0);

	for (int hunt = 0; hunt < 2; hunt++) {
		for (int desc = 0; desc < 2; desc++) {
			Linear(N, desc ? xd : xt, desc ? yd : yt, M, x, y, hunt);
			for (int k = 0; k < M; k++) {
				/* --- linear data in the table, constant outside -- */

				f = 3.0 * MIN(MAX(x[k], xt[0]), xt[N - 1]) - 2.0;
				CHECK_CLOSE(y[k], f, 1e-14, 1e-14,
							"linear data, hunt = %d, desc = %d, x = %g", hunt, desc, x[k]);
			}
		}
	}

	/* --- Order 2: |error| <= h^2 max|f''| / 8 for f = sin(x) on [0, 3],
		   and the error shrinks by 4 when h is halved (measured
		   ratios 3.99 ..4.00) -- --------------------------------- */

	{
		double prev = 0.0;

		for (int n = 9; n <= 129; n = 2 * n - 1) {
			double xs[129], ys[129], xe[400], ye[400], err = 0.0,
													   h = 3.0 / (n - 1);

			for (int k = 0; k < n; k++) {
				xs[k] = 3.0 * k / (n - 1.0);
				ys[k] = sin(xs[k]);
			}
			for (int k = 0; k < 400; k++) xe[k] = 3.0 * (k + 0.5) / 400.0;
			Linear(n, xs, ys, 400, xe, ye, TRUE);
			for (int k = 0; k < 400; k++) err = MAX(err, fabs(ye[k] - sin(xe[k])));
			CHECK(err <= 1.0001 * h * h / 8.0, "n = %d: error %.3g exceeds h^2/8 = %.3g", n, err, h * h / 8.0);
			if (prev > 0.0)
				CHECK(prev / err > 3.8 && prev / err < 4.2,
					  "n = %d: error ratio %.3g, want ~4", n, prev / err);
			if (table) printf("Linear n = %3d: max error %.3e\n", n, err);
			prev = err;
		}
	}
}

/* --- heightAtUnityTau (N-54): z at tau_ref = 1, linear in ln tau --- */

static void test_unity_tau(void)
{
	/* z = a + b ln tau is reproduced exactly (a table that is linear in
	   tau would be off by up to a few percent of the step) */

	double tau[6] = {1e-3, 1e-2, 0.1, 0.5, 3.0, 40.0}, z[6], z1;
	int    k, st;

	for (k = 0; k < 6; k++) z[k] = 7.0 - 2.5 * log(tau[k]);
	st = heightAtUnityTau(6, tau, z, &z1);
	CHECK(st == TAU_UNITY_OK, "log-linear table: status %d", st);
	CHECK_CLOSE(z1, 7.0, 1e-13, 1e-13, "log-linear table: z1 = %.15g", z1);

	/* a node at exactly 1, first and last */

	tau[3] = 1.0;
	for (k = 0; k < 6; k++) z[k] = k;
	st = heightAtUnityTau(6, tau, z, &z1);
	CHECK(st == TAU_UNITY_OK && z1 == 3.0, "node at 1: status %d, z1 = %g", st, z1);
	st = heightAtUnityTau(4, tau, z, &z1);
	CHECK(st == TAU_UNITY_OK && z1 == 3.0, "last node at 1: status %d, z1 = %g", st, z1);
	tau[0] = 1.0;
	tau[1] = 2.0;
	st     = heightAtUnityTau(2, tau, z, &z1);
	CHECK(st == TAU_UNITY_OK && z1 == 0.0, "first node at 1: status %d, z1 = %g", st, z1);

	/* a zero at the top is skipped; 1 between the first two positive
	   points; ln 0 never enters */

	{
		double t0[4] = {0.0, 0.25, 4.0, 9.0}, z0[4] = {10.0, 6.0, 2.0, 0.0};

		st = heightAtUnityTau(4, t0, z0, &z1);
		CHECK(st == TAU_UNITY_OK && fabs(z1 - 4.0) < 1e-13, "zero at top: status %d, z1 = %g", st, z1);
	}

	/* zeroPointAtUnityTau: the same height, or an error of the data
	   (Q-51) */

	{
		double ta[3] = {0.1, 1.0, 4.0}, tn[3] = {0.1, 4.0, 2.0}, tb[3] = {2.0, 3.0, 4.0},
			   zz[3] = {2, 1, 0}, z0 = -1.0;

		CHECK(zeroPointAtUnityTau(rh, "test", "A", 3, ta, zz, &z0) == RH_OK && z0 == 1.0,
			  "zero point: %g", z0);
		CHECK(zeroPointAtUnityTau(rh, "test", "A", 3, tn, zz, &z0) == RH_E_DATA &&
				  strstr(rh->error.message, "not strictly increasing") != NULL,
			  "not increasing: %s", rh->error.message ? rh->error.message : "NULL");
		ClearError(rh);
		CHECK(zeroPointAtUnityTau(rh, "test", "A", 3, tb, zz, &z0) == RH_E_DATA &&
				  strstr(rh->error.message, "lies outside the atmosphere") != NULL,
			  "not bracketed: %s", rh->error.message ? rh->error.message : "NULL");
		ClearError(rh);
	}

	/* not bracketed: 1 below or above the table, and between a zero and
	   the first positive point */

	{
		double ta[3] = {2.0, 3.0, 4.0}, tb[3] = {0.1, 0.2, 0.5}, tc[3] = {0.0, 2.0, 3.0}, zz[3] = {2, 1, 0};

		CHECK(heightAtUnityTau(3, ta, zz, &z1) == TAU_NOT_BRACKETED, "tau > 1 everywhere");
		CHECK(heightAtUnityTau(3, tb, zz, &z1) == TAU_NOT_BRACKETED, "tau < 1 everywhere");
		CHECK(heightAtUnityTau(3, tc, zz, &z1) == TAU_NOT_BRACKETED, "zero, then tau > 1");
	}

	/* not strictly increasing: a repeat, a decrease */

	{
		double td[3] = {0.5, 0.5, 2.0}, te[4] = {0.1, 0.5, 0.4, 2.0}, zz[4] = {3, 2, 1, 0};

		CHECK(heightAtUnityTau(3, td, zz, &z1) == TAU_NOT_INCREASING, "repeated tau");
		CHECK(heightAtUnityTau(4, te, zz, &z1) == TAU_NOT_INCREASING, "decreasing tau");
	}
}

/* --- Cubic convolution -- ----------------------------------------- */

static void test_cc_kernel(void)
{
	double u[4];

	/* --- Partition of unity and reproduction of 1, s, s^2 at the
		   positions -1, 0, 1, 2 of the four points -- ----------- */

	for (int k = 0; k <= 20; k++) {
		double s = k / 20.0, s0 = 0.0, s1 = 0.0, s2 = 0.0;

		cc_kernel(s, u);
		for (int m = 0; m < 4; m++) {
			s0 += u[m];
			s1 += u[m] * (m - 1.0);
			s2 += u[m] * (m - 1.0) * (m - 1.0);
		}
		CHECK_CLOSE(s0, 1.0, 1e-15, 0.0, "sum, s = %g", s);
		CHECK_CLOSE(s1, s, 1e-15, 1e-15, "first moment, s = %g", s);
		CHECK_CLOSE(s2, s * s, 1e-15, 1e-15, "second moment, s = %g", s);
	}
	cc_kernel(0.0, u);
	CHECK(u[0] == 0.0 && u[1] == 1.0 && u[2] == 0.0 && u[3] == 0.0, "kernel at 0: %g %g %g %g", u[0], u[1], u[2], u[3]);
	cc_kernel(1.0, u);
	CHECK(u[0] == 0.0 && u[1] == 0.0 && u[2] == 1.0 && u[3] == 0.0, "kernel at 1: %g %g %g %g", u[0], u[1], u[2], u[3]);
	cc_kernel(0.5, u);
	CHECK_CLOSE(u[0], -1.0 / 16.0, 1e-15, 0.0, "kernel at 1/2, m = %d", 0);
	CHECK_CLOSE(u[1], 9.0 / 16.0, 1e-15, 0.0, "kernel at 1/2, m = %d", 1);
	CHECK_CLOSE(u[2], 9.0 / 16.0, 1e-15, 0.0, "kernel at 1/2, m = %d", 2);
	CHECK_CLOSE(u[3], -1.0 / 16.0, 1e-15, 0.0, "kernel at 1/2, m = %d", 3);
}

/* --- f[j * Nx + i] with x along i, y along j --------------------- */

static double biquad(double x, double y)
{
	return 1.5 + 0.8 * x - 0.3 * y + 0.25 * x * x + 0.4 * y * y - 0.7 * x * y +
		   0.15 * x * x * y - 0.2 * x * y * y + 0.05 * x * x * y * y;
}

static void test_cubeconvol_exact(void)
{
	enum { NX = 7,
		   NY = 5 };
	double f[NX * NY], maxerr = 0.0, scale = 0.0;

	for (int j = 0; j < NY; j++)
		for (int i = 0; i < NX; i++) f[j * NX + i] = biquad(i, j);

	/* --- the nodes: in the interior, at edges and corners -- ---- */

	for (int j = 0; j < NY; j++)
		for (int i = 0; i < NX; i++) {
			double v = cubeconvol(NX, NY, f, i, j);

			CHECK_CLOSE(v, f[j * NX + i], 1e-14, 1e-14, "node %d %d", i, j);
		}

	/* --- biquadratic data at 0.1 spacing, including the boundary
		   cells where the missing points are extrapolated -- ------ */

	for (int jj = 0; jj <= 10 * (NY - 1); jj++)
		for (int ii = 0; ii <= 10 * (NX - 1); ii++) {
			double x = 0.1 * ii, y = 0.1 * jj, want = biquad(x, y);
			double v = cubeconvol(NX, NY, f, x, y);

			maxerr = MAX(maxerr, fabs(v - want));
			scale  = MAX(scale, fabs(want));
		}
	CHECK(maxerr < 1e-15 * scale, "biquadratic data: max error %.3g (scale %.3g)", maxerr, scale);
	if (table) printf("cubeconvol biquadratic data: max error %.2e (scale %.1f)\n", maxerr, scale);

	/* --- outside the table the value at the nearest edge -- ----- */

	CHECK_CLOSE(cubeconvol(NX, NY, f, -2.0, 1.5), cubeconvol(NX, NY, f, 0.0, 1.5), 1e-14, 0.0, "x below, code %d", 0);
	CHECK_CLOSE(cubeconvol(NX, NY, f, NX + 3.0, 1.5), cubeconvol(NX, NY, f, NX - 1.0, 1.5), 1e-14, 0.0, "x above, code %d", 1);
	CHECK_CLOSE(cubeconvol(NX, NY, f, 2.5, -0.1), cubeconvol(NX, NY, f, 2.5, 0.0), 1e-14, 0.0, "y below, code %d", 2);
	CHECK_CLOSE(cubeconvol(NX, NY, f, 2.5, NY + 0.1), cubeconvol(NX, NY, f, 2.5, NY - 1.0), 1e-14, 0.0, "y above, code %d", 3);
	CHECK_CLOSE(cubeconvol(NX, NY, f, -1.0, 1e3), f[(NY - 1) * NX + 0], 1e-14, 1e-14, "corner, code %d", 4);
}

static double smooth(double x, double y)
{
	return sin(1.3 * x + 0.4) * cos(0.9 * y - 0.2) + 0.1 * x * y;
}

/* --- Grid points at x = i h on [0, 2] x [0, 2]; order 3 (ratio of
	   the maximum error 8; measured 7.7, 8.3, 9.5) --                                      - */

static void test_cubeconvol_order(void)
{
	double prev = 0.0;

	for (int n = 11; n <= 81; n = 2 * n - 1) {
		double h = 2.0 / (n - 1), err = 0.0, *f = malloc((size_t) n * n * sizeof(double));

		for (int j = 0; j < n; j++)
			for (int i = 0; i < n; i++) f[j * n + i] = smooth(i * h, j * h);
		/* --- points at all phases within the cells (golden ratio
			   sequences), so that the maximum does not depend on n -- */

		for (int jj = 1; jj <= 60; jj++)
			for (int ii = 1; ii <= 60; ii++) {
				double xi = (n - 1) * fmod(ii * 0.6180339887498949, 1.0),
					   yi = (n - 1) * fmod(jj * 0.7548776662466927, 1.0);

				err = MAX(err, fabs(cubeconvol(n, n, f, xi, yi) - smooth(xi * h, yi * h)));
			}
		if (table) printf("cubeconvol n = %3d: max error %.3e\n", n, err);
		if (prev > 0.0)
			CHECK(prev / err > 6.5 && prev / err < 10.5, "n = %d: error ratio %.3g, want ~8", n, prev / err);
		prev = err;
		free(f);
	}
}

/* --- PCHIP (pchip.c) -- ------------------------------------------- */

/* --- Reference values: SciPy 1.7.1 PchipInterpolator on the table
	   below, in (x, y) and in (log x, log y) --          -------------- */

static void test_pchip_reference(void)
{
	static const double x[7]       = {1.0, 2.0, 3.5, 4.0, 6.0, 7.5, 9.0},
						y[7]       = {2.0, 2.5, 7.0, 7.2, 3.0, 3.0, 1.0},
						xe[6]      = {1.3, 2.7, 3.75, 5.0, 6.8, 8.2};
	static const double ref_lin[6] = {2.0564545454545455, 4.5791641633728597,
									  7.1391304347826088, 5.0999999999999996,
									  3.0, 2.4482962962962973},
						ref_log[6] = {2.0754323981868197, 4.4771650009070001,
									  7.1416718598315665, 4.3512525591482785,
									  3.0000000000000004, 2.1415293959235338};
	PchipTable pt;
	double     ye[6];

	CHECK_OK(pchipTableInit(rh, &pt, 7, x, y, PCHIP_LINEAR));
	pchipTableEval(&pt, 6, xe, ye);
	for (int n = 0; n < 6; n++)
		CHECK_CLOSE(ye[n], ref_lin[n], 1e-14, 0.0, "pchip vs SciPy at x = %g", xe[n]);
	pchipTableFree(&pt);

	CHECK_OK(pchipTableInit(rh, &pt, 7, x, y, PCHIP_LOGLOG));
	pchipTableEval(&pt, 6, xe, ye);
	for (int n = 0; n < 6; n++)
		CHECK_CLOSE(ye[n], ref_log[n], 1e-14, 0.0, "log-log pchip vs SciPy at x = %g",
					xe[n]);
	pchipTableFree(&pt);
}

/* --- Nodes, linear data and power laws -- ------------------------- */

static void test_pchip_exact(void)
{
	double     x[9], y[9], yl[9], xe[200], ye[200], err = 0.0;
	PchipTable pt;

	for (int k = 0; k < 9; k++) {
		x[k]  = 1000.0 * pow(1.6, k) * (1.0 + 0.1 * sin(k));
		y[k]  = 3.0 * pow(x[k], -2.5);
		yl[k] = 1.5 - 0.25 * x[k] / 1000.0;
	}
	for (int n = 0; n < 200; n++) xe[n] = x[0] + (x[8] - x[0]) * n / 199.0;

	CHECK_OK(pchipTableInit(rh, &pt, 9, x, y, PCHIP_LOGLOG));
	pchipTableEval(&pt, 9, x, ye);
	for (int k = 0; k < 9; k++)
		CHECK_CLOSE(ye[k], y[k], 5e-15, 0.0, "log-log node %d", k); /* exp(log y) */
	pchipTableEval(&pt, 200, xe, ye);
	for (int n = 0; n < 200; n++)
		err = MAX(err, fabs(ye[n] / (3.0 * pow(xe[n], -2.5)) - 1.0));
	CHECK(err < 1e-13, "power law in log-log: max relative error %.2e", err);
	if (table) printf("pchip power law in log-log: max relative error %.2e\n", err);
	pchipTableFree(&pt);

	err = 0.0;
	CHECK_OK(pchipTableInit(rh, &pt, 9, x, yl, PCHIP_LINEAR));
	pchipTableEval(&pt, 200, xe, ye);
	for (int n = 0; n < 200; n++) err = MAX(err, fabs(ye[n] - (1.5 - 0.25 * xe[n] / 1000.0)));
	CHECK(err < 1e-14, "linear data: max error %.2e", err);
	pchipTableEval(&pt, 9, x, ye);
	for (int k = 0; k < 9; k++) CHECK(ye[k] == yl[k], "node %d: %.17g", k, ye[k]);
	pchipTableFree(&pt);
}

/* --- Every interval between its two node values; locality -- ----- */

static unsigned long long pchip_rng = 88172645463325252ULL;

static double pchip_uniform(void)
{
	pchip_rng ^= pchip_rng << 13;
	pchip_rng ^= pchip_rng >> 7;
	pchip_rng ^= pchip_rng << 17;
	return (double) (pchip_rng >> 11) / 9007199254740992.0;
}

static void test_pchip_bounded(void)
{
	enum { N = 20,
		   M = 40 };
	double     x[N], y[N], y2[N], xe[M], ye[M], ye2[M];
	int        nout = 0, nloc = 0;
	PchipTable pt, pt2;

	for (int trial = 0; trial < 200; trial++) {
		int scale = (trial % 2) ? PCHIP_LOGLOG : PCHIP_LINEAR;

		x[0] = 1.0 + pchip_uniform();
		for (int k = 1; k < N; k++) x[k] = x[k - 1] * (1.05 + pchip_uniform());
		for (int k = 0; k < N; k++) {
			y[k] = pow(10.0, 4.0 * pchip_uniform() - 2.0);
			if (pchip_uniform() < 0.15) y[k] *= 1.0e4; /* spikes */
		}
		CHECK_OK(pchipTableInit(rh, &pt, N, x, y, scale));
		for (int k = 0; k < N - 1; k++) {
			double lo = MIN(y[k], y[k + 1]), hi = MAX(y[k], y[k + 1]);

			for (int n = 0; n < M; n++)
				xe[n] = x[k] + (x[k + 1] - x[k]) * (n + 0.5) / M;
			pchipTableEval(&pt, M, xe, ye);
			for (int n = 0; n < M; n++)
				if (!(ye[n] >= lo * (1.0 - 1e-14) && ye[n] <= hi * (1.0 + 1e-14))) nout++;
		}
		/* --- Change node 10: nothing changes outside x[8] .. x[12] -- */

		memcpy(y2, y, sizeof(y));
		y2[10] *= 50.0;
		CHECK_OK(pchipTableInit(rh, &pt2, N, x, y2, scale));
		for (int n = 0; n < M; n++) {
			xe[n] = x[0] + (x[N - 1] - x[0]) * n / (M - 1.0);
		}
		pchipTableEval(&pt, M, xe, ye);
		pchipTableEval(&pt2, M, xe, ye2);
		for (int n = 0; n < M; n++)
			if ((xe[n] <= x[8] || xe[n] >= x[12]) && ye[n] != ye2[n]) nloc++;
		pchipTableFree(&pt);
		pchipTableFree(&pt2);
	}
	CHECK(nout == 0, "%d values outside their interval's node values", nout);
	CHECK(nloc == 0, "%d values changed by a node more than two nodes away", nloc);
}

/* --- A table that ends in a zero, as five Mg I bound-free tables do
	   (N-49): power-law data elsewhere are reproduced in log-log on
	   every interval between positive nodes (with log y dropped for the
	   whole table, as before N-49, they were not), and the interval
	   that touches the zero is interpolated in y, between its two node
	   values --                                       -------------- */

static void test_pchip_zero_end(void)
{
	double     x[7], y[7], xe[301], ye[301], err = 0.0, lo = HUGE_VAL, hi = 0.0;
	PchipTable pt;

	for (int k = 0; k < 7; k++) {
		x[k] = 100.0 + 20.0 * k;
		y[k] = (k == 0) ? 0.0 : 1.0e-21 * pow(x[k] / 120.0, -3.0);
	}
	CHECK_OK(pchipTableInit(rh, &pt, 7, x, y, PCHIP_LOGLOG));
	for (int n = 0; n < 301; n++) xe[n] = 100.0 + 0.4 * n;
	pchipTableEval(&pt, 301, xe, ye);
	for (int n = 0; n < 301; n++) {
		if (xe[n] >= x[1])
			err = MAX(err, fabs(ye[n] / (1.0e-21 * pow(xe[n] / 120.0, -3.0)) - 1.0));
		else {
			lo = MIN(lo, ye[n]);
			hi = MAX(hi, ye[n]);
		}
	}
	if (table) printf("pchip, table ending in a zero: power law to %.2e\n", err);
	CHECK(err < 1e-13, "zero at the end: power law reproduced to %.3g", err);
	CHECK(lo >= 0.0 && hi <= y[1], "zero at the end: first interval in [%g, %g]", lo, hi);
	pchipTableFree(&pt);
}

/* --- Zeros, descending tables, ends, short tables -- -------------- */

static void test_pchip_special(void)
{
	static const double x[6] = {10.0, 20.0, 30.0, 40.0, 50.0, 60.0},
						y[6] = {4.0, 0.0, 3.0, 5.0, 0.0, 0.0};
	double xd[6], yd[6], xe[51], ye[51], yed[51], v, x2[2] = {1.0, 4.0},
													 y2[2] = {2.0, 32.0};
	int        nneg = 0, ndiff = 0;
	PchipTable pt, ptd;

	CHECK_OK(pchipTableInit(rh, &pt, 6, x, y, PCHIP_LOGLOG));
	CHECK(pt.logy && pt.ylin != NULL, "a table with zeros keeps log y (logy = %d)", pt.logy);
	for (int n = 0; n < 51; n++) xe[n] = 10.0 + n;
	pchipTableEval(&pt, 51, xe, ye);
	for (int n = 0; n < 51; n++)
		if (ye[n] < 0.0) nneg++;
	CHECK(nneg == 0, "zeros: %d negative values", nneg);

	/* --- Between the two positive nodes 3 and 5 (x = 30, 40), a run
		   of its own: the power law through them (N-49) -- -------- */

	v = 35.0;
	pchipTableEval(&pt, 1, &v, &v);
	CHECK_CLOSE(v, 3.0 * pow(35.0 / 30.0, log(5.0 / 3.0) / log(4.0 / 3.0)), 1e-14, 0.0,
				"zeros: power law between the positive nodes, %g", v);

	for (int k = 0; k < 6; k++) {
		xd[k] = x[5 - k];
		yd[k] = y[5 - k];
	}
	CHECK_OK(pchipTableInit(rh, &ptd, 6, xd, yd, PCHIP_LOGLOG));
	pchipTableEval(&ptd, 51, xe, yed);
	for (int n = 0; n < 51; n++)
		if (ye[n] != yed[n]) ndiff++;
	CHECK(ndiff == 0, "descending table differs in %d values", ndiff);

	xe[0] = 1.0;
	xe[1] = 1.0e3;
	pchipTableEval(&pt, 2, xe, ye);
	CHECK(ye[0] == 4.0 && ye[1] == 0.0, "outside the table: %g, %g", ye[0], ye[1]);
	pchipTableFree(&pt);
	pchipTableFree(&ptd);

	CHECK_OK(pchipTableInit(rh, &pt, 1, x, y, PCHIP_LOGLOG));
	pchipTableEval(&pt, 1, &x[3], &v);
	CHECK(v == 4.0, "one point: %g", v);
	pchipTableFree(&pt);

	/* --- Two points in log-log: the power law through them -- ----- */

	v = 2.0;
	CHECK_OK(pchipTableInit(rh, &pt, 2, x2, y2, PCHIP_LOGLOG));
	pchipTableEval(&pt, 1, &v, &v);
	CHECK_CLOSE(v, 8.0, 1e-15, 0.0, "two points, log-log (y = 2 x^2): %g", v);
	pchipTableFree(&pt);

	/* --- Tables from bad data: a status, an empty table, and the
		   process goes on (Q-51) --                       -------------- */

	{
		const double xm[3] = {1.0, 3.0, 2.0}, xz[3] = {0.0, 1.0, 2.0}, yy[3] = {1.0, 2.0, 3.0};
		struct {
			const char   *what;
			int           N, scale;
			const double *x;
		} bad[] = {{"no points", 0, PCHIP_LINEAR, xm},
				   {"not monotonic", 3, PCHIP_LINEAR, xm},
				   {"log x of 0", 3, PCHIP_LOGX, xz}};

		for (size_t b = 0; b < sizeof(bad) / sizeof(bad[0]); b++) {
			rh_status s = pchipTableInit(rh, &pt, bad[b].N, bad[b].x, yy, bad[b].scale);

			CHECK(s == RH_E_DATA && Failed(rh) && pt.x == NULL && pt.N == 0,
				  "%s: status %d, table %p", bad[b].what, s, (void *) pt.x);
			ClearError(rh);
			pchipTableFree(&pt);
		}
	}
}

int main(int argc, char *argv[])
{
	table = (argc > 1 && strcmp(argv[1], "--table") == 0);

	test_hunt_locate();
	test_hunt_random();
	test_linear();
	test_unity_tau();
	test_cc_kernel();
	test_cubeconvol_exact();
	test_cubeconvol_order();
	test_pchip_reference();
	test_pchip_exact();
	test_pchip_bounded();
	test_pchip_special();
	test_pchip_zero_end();

	return check_summary("test_interp");
}
