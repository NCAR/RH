/* ------- file: -------------------------- ludcmp.c ----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Apr 19 15:23:29 2000 --
	   Rewritten:     Dec 2026 (Q-84)

	   Written from Golub and Van Loan, cited below; not derived from
	   Numerical Recipes code (Q-84).

	   --------------------------                      ----------RH-- */

/* --- Solution of linear equations A x = b by LU decomposition with
	   partial (row) pivoting: Gaussian elimination, P A = L U, with L
	   unit lower triangular and U upper triangular, as in Golub and Van
	   Loan, Matrix Computations (Sect. 3.2, "Gaussian elimination with
	   partial pivoting"), here in the row-oriented order.

	   Matrices are stored as A[i][j] = A_ij (row i, column j).

	   LUdecomp overwrites A with L below the diagonal (without its unit
	   diagonal) and U on and above it. index[k] is the row that was
	   interchanged with row k at step k, k = 0 .. N-1 (index[k] >= k);
	   LUbacksubst applies these interchanges to the right-hand side in
	   the same order. *d is +1 or -1, the parity of the interchanges, so
	   that det A = *d * prod_i A[i][i].

	   A matrix that is singular to working precision is not detected: a
	   step fails only when the whole column below the diagonal is zero
	   (an exactly singular matrix), which is reported as RH_E_NUMERIC.
	   A NaN is not an error here: it propagates, and statEquil's check
	   of the populations catches it (test_negpop).
	   --                                              -------------- */

#include <stdlib.h>
#include <math.h>

#include "rh.h"
#include "error.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- SolveLinearEq.c --------- */

rh_status SolveLinearEq(RHState *rh, int N, double **A, double *b, bool_t improve)
{
	/* --- Solve A x = b in place (A becomes its LU decomposition, b the
		   solution). If improve == TRUE one step of iterative refinement
		   is done: the residual r = b - A x is computed with the original
		   A and b, A dx = r is solved with the same decomposition, and
		   x + dx replaces x (Golub and Van Loan, Sect. 3.5, "iterative
		   improvement") -- -------------------------------------- */

	int      *index = NULL;
	double    d, **A_orig = NULL, *b_orig = NULL, *residual = NULL;
	rh_status status;

	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, index, N));

	if (improve) {
		RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, residual, N));
		RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, b_orig, N));
		RH_TRY_GOTO(status, cleanup, allocMatrixDouble(rh, N, N, &A_orig));

		for (int i = 0; i < N; i++) {
			b_orig[i] = b[i];
			for (int j = 0; j < N; j++) A_orig[i][j] = A[i][j];
		}
	}

	status = LUdecomp(rh, N, A, index, &d);
	if (status == RH_OK) {
		LUbacksubst(N, A, index, b);

		if (improve) {
			for (int i = 0; i < N; i++) {
				double r = b_orig[i];

				for (int j = 0; j < N; j++) r -= A_orig[i][j] * b[j];
				residual[i] = r;
			}
			LUbacksubst(N, A, index, residual);
			for (int i = 0; i < N; i++) b[i] += residual[i];
		}
	}

cleanup:
	free(residual);
	free(b_orig);
	freeMatrixClear(rh, (void ***) &A_orig);
	free(index);
	return status;
}

/* ------- end ---------------------------- SolveLinearEq.c --------- */

/* ------- begin -------------------------- LUdecomp.c -------------- */

rh_status LUdecomp(RHState *rh, int N, double **A, int *index, double *d)
{
	*d = 1.0;

	for (int k = 0; k < N; k++) {

		/* --- Pivot: the row at or below k with the largest |A[i][k]| -- */

		int    p     = k;
		double pivot = fabs(A[k][k]);

		for (int i = k + 1; i < N; i++) {
			if (fabs(A[i][k]) > pivot) {
				pivot = fabs(A[i][k]);
				p     = i;
			}
		}
		if (pivot == 0.0) return Fail(rh, RH_E_NUMERIC, "LUdecomp", "Singular matrix");

		index[k] = p;
		if (p != k) {

			/* --- Whole rows, the multipliers of the earlier steps
				   included; the rows stay where they are in memory, since
				   callers own the matrix storage -- ---------------------- */

			for (int j = 0; j < N; j++) {
				double t = A[p][j];

				A[p][j] = A[k][j];
				A[k][j] = t;
			}
			*d = -(*d);
		}

		/* --- Multipliers, and the update of the trailing block -- ---- */

		for (int i = k + 1; i < N; i++) {
			double l = A[i][k] / A[k][k];

			A[i][k] = l;
			for (int j = k + 1; j < N; j++) A[i][j] -= l * A[k][j];
		}
	}
	return RH_OK;
}

/* ------- end ---------------------------- LUdecomp.c -------------- */

/* ------- begin -------------------------- LUbacksubst.c ----------- */

void LUbacksubst(int N, double **A, int *index, double *b)
{
	/* --- Solve A x = b with the decomposition of LUdecomp: b is
		   permuted, then L y = P b is solved forward (unit diagonal)
		   and U x = y backward -- ------------------------------- */

	for (int k = 0; k < N; k++) {
		int p = index[k];

		if (p != k) {
			double t = b[k];

			b[k] = b[p];
			b[p] = t;
		}
	}
	for (int i = 1; i < N; i++) {
		double s = b[i];

		for (int j = 0; j < i; j++) s -= A[i][j] * b[j];
		b[i] = s;
	}
	for (int i = N - 1; i >= 0; i--) {
		double s = b[i];

		for (int j = i + 1; j < N; j++) s -= A[i][j] * b[j];
		b[i] = s / A[i][i];
	}
}
/* ------- end ---------------------------- LUbacksubst.c ----------- */
