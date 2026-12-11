/* ------- file: -------------------------- test_linalg.c -----------

	   Linear solver of ludcmp.c (LU decomposition with partial
	   pivoting) on systems with known solutions:

	   -- systems built as A x_known with random, diagonally dominant A
		  (N = 1 .. 60), where the solution is accurate to a few times
		  the machine precision;
	   -- a matrix with zeros on the diagonal that requires pivoting,
		  with integer entries so that the answer and the determinant
		  (from the sign d and the diagonal of the LU decomposition)
		  are exact;
	   -- the Hilbert matrix scaled to integer entries (lcm(1..2N-1)/
		  (i+j+1)), condition number 1.5e10 at N = 8, with and without
		  the `improve' option (iterative refinement); the error is
		  ~cond * eps either way;
	   -- general random matrices (entries in [-1, 1], not dominant, so
		  that the pivoting matters; N = 1 .. 80), with rows scaled over
		  twelve decades or not: the residual |A x - b| is a few eps
		  |A| |x| (backward stability), also with `improve';
	   -- the factors: P A = L U reproduced from the output of LUdecomp,
		  and the parity d against the determinant of the permutation;
	   -- a matrix that is exactly singular only after the elimination
		  (rows proportional) is reported like a zero row, not solved
		  with a substitute pivot;
	   -- the inverse by LUbacksubst on the columns of the identity,
		  A A^-1 = 1 (one decomposition for several right-hand sides).

	   Run with --table to print the measured errors.
	   --                                              -------------- */

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "check.h"

static bool_t table;

/* --- Deterministic pseudo-random numbers in [-1, 1) -- ------------ */

static unsigned long long rng_state = 88172645463325252ULL;

static double uniform(void)
{
	rng_state ^= rng_state << 13;
	rng_state ^= rng_state >> 7;
	rng_state ^= rng_state << 17;
	return 2.0 * (double) (rng_state >> 11) / 9007199254740992.0 - 1.0;
}

static double max_abs_diff(int N, const double *a, const double *b)
{
	double m = 0.0;

	for (int i = 0; i < N; i++) m = MAX(m, fabs(a[i] - b[i]));
	return m;
}

/* --- Random diagonally dominant systems -- ------------------------ */

/* --- Measured with gcc on x86-64: max |dx| 9e-16 at N = 60 (x is of
	   order 1), less for smaller N; bound 2e-15 --                 - */

static void test_random(void)
{
	static const int sizes[] = {1, 2, 3, 5, 10, 20, 40, 60};

	for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); s++) {
		int      N = sizes[s];
		double **A = matrix_double(rh, N, N), **A0 = matrix_double(rh, N, N);
		double  *x = malloc(N * sizeof(double)), *b = malloc(N * sizeof(double));
		double   err[2];

		for (int improve = 0; improve < 2; improve++) {
			for (int i = 0; i < N; i++) {
				x[i] = uniform();
				for (int j = 0; j < N; j++) A0[i][j] = uniform();
				A0[i][i] += (i % 2) ? N : -N; /* dominant, either sign */
			}
			for (int i = 0; i < N; i++) {
				b[i] = 0.0;
				for (int j = 0; j < N; j++) b[i] += A0[i][j] * x[j];
			}
			memcpy(A[0], A0[0], N * N * sizeof(double));
			CHECK_OK(SolveLinearEq(rh, N, A, b, improve));
			err[improve] = max_abs_diff(N, b, x);
			CHECK(err[improve] < 2e-15, "N = %d, improve = %d: max |dx| = %.3g",
				  N, improve, err[improve]);
		}
		if (table)
			printf("random N = %2d: error %.2e (improve %.2e)\n", N, err[0], err[1]);
		free(x);
		free(b);
		freeMatrix(rh, (void **) A);
		freeMatrix(rh, (void **) A0);
	}
}

/* --- General random matrices: backward stability, with and without
	   badly scaled rows, and the factors themselves -- ------------- */

/* --- Measured with gcc on x86-64: the row-wise relative residual
	   |A x - b|_i / (|A_i| |x| + |b_i|) is below 0.31 N eps for all
	   sizes; the bound is 4. P A = L U to 4 N eps |A|
	   (the sums over N terms of |L||U|, which is at most N times |A| for
	   partial pivoting without much growth, which random matrices
	   show) -- ----------------------------------------------------- */

static void test_general(void)
{
	static const int sizes[]   = {1, 2, 3, 4, 7, 10, 25, 50, 80};
	double           worst_res = 0.0, worst_fac = 0.0;

	for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); s++) {
		int N = sizes[s];

		for (int scaled = 0; scaled < 2; scaled++) {
			for (int improve = 0; improve < 2; improve++) {
				double **A = matrix_double(rh, N, N), **A0 = matrix_double(rh, N, N);
				double  *b = malloc(N * sizeof(double)), *b0 = malloc(N * sizeof(double));
				double   res   = 0.0;
				int     *index = malloc(N * sizeof(int));

				for (int i = 0; i < N; i++) {
					double row_scale = scaled ? pow(10.0, 6.0 * uniform()) : 1.0;

					b0[i] = row_scale * uniform();
					for (int j = 0; j < N; j++) A0[i][j] = row_scale * uniform();
				}
				for (int i = 0; i < N; i++) b[i] = b0[i];
				memcpy(A[0], A0[0], N * N * sizeof(double));
				CHECK_OK(SolveLinearEq(rh, N, A, b, improve));
				for (int i = 0; i < N; i++) {
					double r = b0[i], scale = 0.0;

					for (int j = 0; j < N; j++) {
						r -= A0[i][j] * b[j];
						scale += fabs(A0[i][j]) * fabs(b[j]);
					}

					/* --- Row-wise relative residual: scaling a row
						   scales its residual -- --------------------- */

					res = MAX(res, fabs(r) / (scale + fabs(b0[i])));
				}
				res /= (N * DBL_EPSILON);
				worst_res = MAX(worst_res, res);
				CHECK(res < 4.0, "N = %d, scaled %d, improve %d: relative residual %.3g N eps",
					  N, scaled, improve, res);

				/* --- The factors: P A = L U, where P applies the
					   interchanges index[k] in order -- --------------- */

				if (!improve) {
					double d, **LU = matrix_double(rh, N, N), **PA = matrix_double(rh, N, N);
					int    perm_sign = 1;

					memcpy(LU[0], A0[0], N * N * sizeof(double));
					memcpy(PA[0], A0[0], N * N * sizeof(double));
					CHECK_OK(LUdecomp(rh, N, LU, index, &d));
					for (int k = 0; k < N; k++) {
						CHECK(index[k] >= k && index[k] < N, "N = %d: index[%d] = %d", N, k, index[k]);
						if (index[k] != k) {
							for (int j = 0; j < N; j++) {
								double t = PA[k][j];

								PA[k][j]        = PA[index[k]][j];
								PA[index[k]][j] = t;
							}
							perm_sign = -perm_sign;
						}
					}
					CHECK(d == perm_sign, "N = %d: parity d = %g, interchanges give %d", N, d, perm_sign);
					for (int i = 0; i < N; i++) {
						for (int j = 0; j < N; j++) {
							double lu = 0.0, scale = 0.0;
							int    kmax = MIN(i, j);

							for (int k = 0; k <= kmax; k++) {
								double l = (k == i) ? 1.0 : LU[i][k];

								lu += l * LU[k][j];
								scale += fabs(l * LU[k][j]);
							}
							worst_fac = MAX(worst_fac, fabs(lu - PA[i][j]) / (scale + fabs(PA[i][j]) + 1e-300) / (N * DBL_EPSILON));
						}
					}
					freeMatrix(rh, (void **) LU);
					freeMatrix(rh, (void **) PA);
				}
				free(index);
				free(b);
				free(b0);
				freeMatrix(rh, (void **) A);
				freeMatrix(rh, (void **) A0);
			}
		}
	}
	CHECK(worst_fac < 4.0, "P A = L U: worst relative deviation %.3g N eps", worst_fac);
	if (table) printf("general random: worst residual %.2f, worst P A - L U %.2f (units of N eps)\n", worst_res, worst_fac);
}

/* --- Pivoting: zero diagonal elements, exact integer arithmetic -- - */

static void test_pivot(void)
{
	/* det = 0*(3-0) - 2*(3-0) + 1*(0-2) = -8 */
	static const double Ainit[3][3] = {{0, 2, 1}, {1, 1, 0}, {2, 0, 3}};
	static const double xk[3]       = {3, -2, 5};
	double              b[3]        = {1, 1, 1}; /* A xk, below */
	double              d, det = 1.0, err;
	int                 index[3];
	double            **A = matrix_double(rh, 3, 3);

	for (int i = 0; i < 3; i++) {
		b[i] = 0.0;
		for (int j = 0; j < 3; j++) b[i] += Ainit[i][j] * xk[j];
	}
	CHECK(b[0] == 1.0 && b[1] == 1.0 && b[2] == 21.0, "b = %g %g %g", b[0], b[1], b[2]);

	for (int improve = 0; improve < 2; improve++) {
		double bb[3] = {b[0], b[1], b[2]};

		memcpy(A[0], Ainit, sizeof(Ainit));
		CHECK_OK(SolveLinearEq(rh, 3, A, bb, improve));
		err = max_abs_diff(3, bb, xk);
		CHECK(err < 1e-14, "improve = %d: max |dx| = %.3g", improve, err);
	}

	/* --- The determinant from the decomposition -- ------------- */

	memcpy(A[0], Ainit, sizeof(Ainit));
	CHECK_OK(LUdecomp(rh, 3, A, index, &d));
	for (int i = 0; i < 3; i++) det *= A[i][i];
	CHECK_CLOSE(d * det, -8.0, 1e-14, 0.0, "determinant, sign d = %g", d);

	/* --- A permutation matrix: det = -1, solution is a permutation -- */

	{
		static const double P[3][3] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}};
		double              bb[3]   = {7, 8, 9}; /* x = (8, 9, 7) */

		memcpy(A[0], P, sizeof(P));
		CHECK_OK(SolveLinearEq(rh, 3, A, bb, FALSE));
		CHECK(bb[0] == 8.0 && bb[1] == 9.0 && bb[2] == 7.0,
			  "permutation matrix: x = %g %g %g", bb[0], bb[1], bb[2]);
	}

	/* --- A very badly scaled row: implicit scaling must not be
		   fooled into pivoting on the big row -- ------------------ */

	{
		static const double S[2][2] = {{1e12, 1e12}, {1.0, 2.0}};
		double              bb[2]   = {3e12, 5.0};
		double            **A2      = matrix_double(rh, 2, 2);

		/* 1e12 (x + y) = 3e12 -> x + y = 3; x + 2y = 5 -> y = 2, x = 1 */
		memcpy(A2[0], S, sizeof(S));
		CHECK_OK(SolveLinearEq(rh, 2, A2, bb, FALSE));
		CHECK_CLOSE(bb[0], 1.0, 1e-13, 0.0, "scaled rows: n = %d", 0);
		CHECK_CLOSE(bb[1], 2.0, 1e-13, 0.0, "scaled rows: n = %d", 1);
		freeMatrix(rh, (void **) A2);
	}
	freeMatrix(rh, (void **) A);
}

/* --- Scaled Hilbert matrix and the `improve' flag -- -------------- */

/* --- Measured (gcc, x86-64): max |dx| 1.4e-7 without and 8.9e-7 with
	   the refinement. The error is ~cond * eps and depends on the
	   rounding (FMA), so the bound is 1e-5. The refinement does not
	   help: the residual is evaluated in plain double precision, and
	   for the computed (non-integer) solution it carries an error
	   ~ eps |A| |x| that cond(A) amplifies by as much as the first
	   solution had -- the flag is not an accuracy improvement for
	   ill-conditioned systems --                                   - */

static void test_hilbert(void)
{
	enum { N = 8 };
	const double lcm = 360360.0; /* lcm(1, ..., 2N-1) */
	double       x[N], b[N], bb[N], err[2];
	double     **A = matrix_double(rh, N, N);

	for (int i = 0; i < N; i++) x[i] = (i % 2) ? -(i + 1) : (i + 1);

	for (int improve = 0; improve < 2; improve++) {
		for (int i = 0; i < N; i++) {
			b[i] = 0.0;
			for (int j = 0; j < N; j++) {
				A[i][j] = lcm / (i + j + 1); /* exact integer */
				b[i] += A[i][j] * x[j];      /* exact: integers < 2^53 */
			}
			bb[i] = b[i];
		}
		for (int i = 0; i < N; i++)
			for (int j = 0; j < N; j++)
				CHECK(A[i][j] == floor(A[i][j]), "A[%d][%d] = %g is not an integer", i, j, A[i][j]);
		CHECK_OK(SolveLinearEq(rh, N, A, bb, improve));
		err[improve] = max_abs_diff(N, bb, x);
	}
	CHECK(err[0] < 1e-5, "without refinement: max |dx| = %.3g", err[0]);
	CHECK(err[1] < 1e-5, "with refinement: max |dx| = %.3g", err[1]);
	if (table)
		printf("Hilbert N = %d: error %.2e, improved %.2e\n", N, err[0], err[1]);
	freeMatrix(rh, (void **) A);
}

/* --- Inverse by repeated back substitution -- --------------------- */

/* --- Measured: max |A A^-1 - 1| = 4.4e-16 for N = 12; bound 1e-15 -- */

static void test_inverse(void)
{
	enum { N = 12 };
	double **A = matrix_double(rh, N, N), **A0 = matrix_double(rh, N, N),
		   **Ainv = matrix_double(rh, N, N);
	double d, maxdev = 0.0, col[N];
	int    index[N];

	for (int i = 0; i < N; i++) {
		for (int j = 0; j < N; j++) A0[i][j] = uniform();
		A0[i][i] += (i % 2) ? N : -N;
	}
	memcpy(A[0], A0[0], N * N * sizeof(double));
	CHECK_OK(LUdecomp(rh, N, A, index, &d));
	for (int j = 0; j < N; j++) {
		for (int i = 0; i < N; i++) col[i] = (i == j) ? 1.0 : 0.0;
		LUbacksubst(N, A, index, col);
		for (int i = 0; i < N; i++) Ainv[i][j] = col[i];
	}
	for (int i = 0; i < N; i++)
		for (int j = 0; j < N; j++) {
			double s = 0.0;
			for (int k = 0; k < N; k++) s += A0[i][k] * Ainv[k][j];
			maxdev = MAX(maxdev, fabs(s - ((i == j) ? 1.0 : 0.0)));
		}
	CHECK(maxdev < 1e-15, "max |A A^-1 - 1| = %.3g", maxdev);
	if (table) printf("inverse N = %d: max |A A^-1 - 1| = %.2e\n", N, maxdev);
	freeMatrix(rh, (void **) A);
	freeMatrix(rh, (void **) A0);
	freeMatrix(rh, (void **) Ainv);
}

/* --- A singular matrix (a row of zeros) is reported, and the process
	   goes on (Q-7, Q-51) --                          -------------- */

static void test_singular(void)
{
	double  **A = matrix_double(rh, 3, 3), b[3] = {1.0, 2.0, 3.0};
	rh_status s;

	A[0][0] = 2.0;
	A[0][1] = 1.0;
	A[2][2] = 4.0; /* row 1 stays zero */
	for (int improve = 0; improve <= 1; improve++) {
		s = SolveLinearEq(rh, 3, A, b, improve);
		CHECK(s == RH_E_NUMERIC, "singular, improve %d: status %d", improve, s);
		CHECK(Failed(rh) && rh->error.code == RH_E_NUMERIC &&
				  strcmp(rh->error.routine, "LUdecomp") == 0 &&
				  strcmp(rh->error.message, "Singular matrix") == 0,
			  "recorded: %d %s %s", rh->error.code, rh->error.routine,
			  rh->error.message ? rh->error.message : "NULL");
		ClearError(rh);
	}
	freeMatrix(rh, (void **) A);
}

/* --- Singular only after the elimination: proportional rows. The
	   zero pivot comes out exactly, since the entries are small integers
	   -- -------------------------------------------------------------- */

static void test_singular_late(void)
{
	static const double S[3][3] = {{1, 2, 3}, {2, 4, 6}, {1, 0, 1}};
	double            **A = matrix_double(rh, 3, 3), b[3] = {1.0, 2.0, 3.0};

	for (int improve = 0; improve <= 1; improve++) {
		rh_status s;

		memcpy(A[0], S, sizeof(S));
		s = SolveLinearEq(rh, 3, A, b, improve);
		CHECK(s == RH_E_NUMERIC, "proportional rows, improve %d: status %d", improve, s);
		CHECK(Failed(rh) && strcmp(rh->error.routine, "LUdecomp") == 0, "recorded: %s",
			  rh->error.routine ? rh->error.routine : "NULL");
		ClearError(rh);
	}
	freeMatrix(rh, (void **) A);
}

/* --- A NaN in the pivot column is reported, not eliminated through
	   (the old code failed on it as a zero row) -- ---------------- */

static void test_nan_pivot(void)
{
	double  **A = matrix_double(rh, 2, 2), b[2] = {1.0, 2.0};
	rh_status s;

	A[0][0] = NAN;
	A[0][1] = 1.0;
	A[1][0] = NAN;
	A[1][1] = 1.0;
	s       = SolveLinearEq(rh, 2, A, b, FALSE);
	CHECK(s == RH_E_NUMERIC, "NaN column: status %d", s);
	ClearError(rh);
	freeMatrix(rh, (void **) A);
}

int main(int argc, char *argv[])
{
	table = (argc > 1 && strcmp(argv[1], "--table") == 0);

	test_random();
	test_general();
	test_pivot();
	test_hilbert();
	test_inverse();
	test_singular();
	test_singular_late();
	test_nan_pivot();

	return check_summary("test_linalg");
}
