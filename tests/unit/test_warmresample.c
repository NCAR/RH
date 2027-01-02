/* ------- file: -------------------------- test_warmresample.c -----

	   The resampling of the kept solution of a warm start onto another
	   depth grid (Q-173, warmResampleRows, nlte/warmresample.c):

	   -- the same grid: the rows come back (log values to 1e-13);
	   -- a power law of the column mass (a line in log-log, the shape of
		  a departure coefficient or J in the atmosphere) moved between
		  two grids of other points and other numbers of points: exact to
		  1e-12 inside the old range, in the log and the linear mode (a
		  straight line in log10 of the column mass);
	   -- the new grid reaching beyond the old at either end: the end
		  values, constant, no extrapolation;
	   -- a row with a zero: non-negative, zero where it was;
	   -- a column mass that is not finite, not above 0 or not strictly
		  increasing (either grid): RH_E_DATA and the output untouched;
	   -- a constant row stays constant.
	   --                                              -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "check.h"
#include "warmresample.h"

#define NROW 3

static double *grid(int n, double lo, double hi, double bend)
{
	double *g = malloc((size_t) n * sizeof(double));

	for (int k = 0; k < n; k++) g[k] = pow(10.0, lo + (hi - lo) * pow((double) k / (n - 1), bend));
	return g;
}

/* rows: a power law in the column mass, a line in log10 of it, a constant */

static void fill(int n, const double *cm, double **rows)
{
	for (int k = 0; k < n; k++) {
		rows[0][k] = 3.0e-4 * pow(cm[k], 0.7);
		rows[1][k] = 2.0 + 0.5 * log10(cm[k]);
		rows[2][k] = 1.0;
	}
}

static double **matrix(int n)
{
	double **m = malloc(NROW * sizeof(double *));

	for (int r = 0; r < NROW; r++) m[r] = calloc((size_t) n, sizeof(double));
	return m;
}

static void release(double **m)
{
	for (int r = 0; r < NROW; r++) free(m[r]);
	free(m);
}

static void test_identity(void)
{
	int     n  = 40;
	double *cm = grid(n, -4.0, 2.0, 1.5), **in = matrix(n), **out = matrix(n);

	fill(n, cm, in);
	CHECK_OK(warmResampleRows(rh, NROW, n, cm, in, n, cm, out, TRUE));
	for (int r = 0; r < NROW; r++)
		for (int k = 0; k < n; k++) CHECK_CLOSE(out[r][k], in[r][k], 1e-13, 0.0, "same grid, log: row %d point %d", r, k);
	CHECK_OK(warmResampleRows(rh, NROW, n, cm, in, n, cm, out, FALSE));
	for (int r = 0; r < NROW; r++)
		for (int k = 0; k < n; k++) CHECK_CLOSE(out[r][k], in[r][k], 1e-13, 1e-13, "same grid, linear: row %d point %d", r, k);
	free(cm);
	release(in);
	release(out);
}

static void test_move(void)
{
	int     nold = 30, nnew = 57;
	double *cmOld = grid(nold, -5.0, 1.0, 1.3), *cmNew = grid(nnew, -4.2, 0.6, 0.8), **in = matrix(nold), **out = matrix(nnew), **want = matrix(nnew);

	fill(nold, cmOld, in);
	fill(nnew, cmNew, want);
	CHECK_OK(warmResampleRows(rh, 2, nold, cmOld, in, nnew, cmNew, out, TRUE)); /* a power law and a line in log: in log, the power law is exact */
	for (int k = 0; k < nnew; k++) CHECK_CLOSE(out[0][k], want[0][k], 1e-12, 0.0, "power law moved, point %d", k);
	CHECK_OK(warmResampleRows(rh, NROW, nold, cmOld, in, nnew, cmNew, out, FALSE)); /* the line in log10 cm is exact in the linear mode */
	for (int k = 0; k < nnew; k++) {
		CHECK_CLOSE(out[1][k], want[1][k], 1e-12, 0.0, "line moved, point %d", k);
		CHECK(out[2][k] == 1.0, "a constant row stays 1 (point %d: %.17g)", k, out[2][k]);
	}
	free(cmOld);
	free(cmNew);
	release(in);
	release(out);
	release(want);
}

static void test_constant_outside(void)
{
	int     nold = 20, nnew = 35;
	double *cmOld = grid(nold, -3.0, 0.0, 1.0), *cmNew = grid(nnew, -4.5, 1.5, 1.0), **in = matrix(nold), **out = matrix(nnew);

	fill(nold, cmOld, in);
	CHECK_OK(warmResampleRows(rh, NROW, nold, cmOld, in, nnew, cmNew, out, TRUE));
	for (int r = 0; r < 2; r++)
		for (int k = 0; k < nnew; k++) {
			double want = (cmNew[k] <= cmOld[0]) ? in[r][0] : (cmNew[k] >= cmOld[nold - 1]) ? in[r][nold - 1]
																							: out[r][k];

			CHECK_CLOSE(out[r][k], want, 1e-13, 0.0, "beyond the old range, row %d point %d", r, k);
		}
	CHECK_CLOSE(out[0][0], in[0][0], 1e-13, 0.0, "the first point is the first value of the old grid (%d)", 0);
	CHECK_CLOSE(out[0][nnew - 1], in[0][nold - 1], 1e-13, 0.0, "the last point is the last value of the old grid (%d)", nnew - 1);
	free(cmOld);
	free(cmNew);
	release(in);
	release(out);
}

static void test_zero_node(void)
{
	int     n = 12, nnew = 25;
	double *cmOld = grid(n, -3.0, 0.0, 1.0), *cmNew = grid(nnew, -3.0, 0.0, 1.2), **in = matrix(n), **out = matrix(nnew);

	for (int k = 0; k < n; k++) in[0][k] = (k < 4) ? 0.0 : 1.0e-3 * (double) k;
	CHECK_OK(warmResampleRows(rh, 1, n, cmOld, in, nnew, cmNew, out, TRUE));
	for (int k = 0; k < nnew; k++) {
		CHECK(out[0][k] >= 0.0 && isfinite(out[0][k]), "a row with zero nodes stays finite and non-negative (point %d: %g)", k, out[0][k]);
		if (cmNew[k] <= cmOld[3]) CHECK(out[0][k] == 0.0, "... and zero where it was (point %d: %g)", k, out[0][k]);
	}
	free(cmOld);
	free(cmNew);
	release(in);
	release(out);
}

static void test_refused(void)
{
	int     n    = 10;
	double *good = grid(n, -2.0, 1.0, 1.0), *bad = grid(n, -2.0, 1.0, 1.0), **in = matrix(n), **out = matrix(n);

	fill(n, good, in);
	for (int r = 0; r < NROW; r++)
		for (int k = 0; k < n; k++) out[r][k] = -7.0;

	bad[5] = bad[4]; /* not strictly increasing */
	CHECK(warmResampleRows(rh, NROW, n, bad, in, n, good, out, TRUE) == RH_E_DATA, "a kept column mass that is not strictly increasing is refused");
	ClearError(rh);
	CHECK(warmResampleRows(rh, NROW, n, good, in, n, bad, out, TRUE) == RH_E_DATA, "so is a new one");
	CHECK(rh->error.message != NULL && strstr(rh->error.message, "strictly") != NULL, "the message says why: %s", rh->error.message ? rh->error.message : "(none)");
	ClearError(rh);
	bad[5] = 0.0;
	CHECK(warmResampleRows(rh, NROW, n, good, in, n, bad, out, TRUE) == RH_E_DATA, "a column mass of 0 is refused");
	ClearError(rh);
	bad[5] = NAN;
	CHECK(warmResampleRows(rh, NROW, n, bad, in, n, good, out, TRUE) == RH_E_DATA, "a NaN column mass is refused");
	ClearError(rh);
	for (int r = 0; r < NROW; r++)
		for (int k = 0; k < n; k++) CHECK(out[r][k] == -7.0, "the output is untouched after a refusal (row %d point %d)", r, k);
	free(good);
	free(bad);
	release(in);
	release(out);
}

int main(void)
{
	test_identity();
	test_move();
	test_constant_outside();
	test_zero_node();
	test_refused();
	return check_summary("test_warmresample");
}

/* ------- end ---------------------------- test_warmresample.c ----- */
