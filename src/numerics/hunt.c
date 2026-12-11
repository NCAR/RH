/* ------- file: -------------------------- hunt.c ------------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 16 14:40:59 1999 --
	   Rewritten:     Dec 2026 (Q-84)

	   Written from the contract stated below and Bentley and Yao
	   (1976); not derived from Numerical Recipes code (Q-84).

	   --------------------------                      ----------RH-- */

/* --- Table look-up in a monotonic table: the index of the node at or
	   before a value.

	   For an ascending table (array[n-1] > array[0]) the result is the
	   last i with array[i] <= value, for a descending one the last i
	   with array[i] >= value, and 0 when there is no such node (value
	   outside the table on the side of array[0]); a value beyond the
	   far end gives n-1. A value equal to a node gives that node (the
	   last one, when nodes are equal). A table with array[n-1] ==
	   array[0] counts as descending. The result is the same for any
	   starting guess: the guess only decides how many nodes are
	   examined.

	   Since "node reached" is true for a prefix of the table and false
	   after it, the answer is found by bisection (Locate) or, when a
	   previous answer is at hand, by galloping from the guess: steps of
	   1, 2, 4, ... until the answer is bracketed, then bisection
	   (Hunt; see Bentley and Yao, Inf. Proc. Lett. 5, 82, 1976).
	   --                                              -------------- */

#include "rh.h"

/* --- TRUE when the table has reached node a at value, i.e. value >=
	   a in an ascending and value <= a in a descending table -- ---- */

static inline bool_t reached(bool_t ascend, double value, double a)
{
	return ascend ? (value >= a) : (value <= a);
}

/* --- The last node reached, given that the answer lies in [lo, hi):
	   lo is 0 or a node that is reached, hi is n or a node that is
	   not -- ------------------------------------------------------ */

static int bisect(const double *array, bool_t ascend, double value, int lo, int hi)
{
	while (hi - lo > 1) {
		int mid = lo + (hi - lo) / 2;

		if (reached(ascend, value, array[mid]))
			lo = mid;
		else
			hi = mid;
	}
	return lo;
}

/* ------- begin -------------------------- Locate.c ---------------- */

void Locate(int n, const double *array, double value, int *ilow)
{
	bool_t ascend = (array[n - 1] > array[0]);

	*ilow = bisect(array, ascend, value, 0, n);
}
/* ------- end ---------------------------- Locate.c ---------------- */

/* ------- begin -------------------------- Hunt.c ------------------ */

void Hunt(int n, const double *array, double value, int *ilow)
{
	bool_t ascend = (array[n - 1] > array[0]);
	int    guess  = *ilow;
	int    lo, hi, step = 1;

	if (guess <= 0 || guess >= n) {
		*ilow = bisect(array, ascend, value, 0, n);
		return;
	}

	if (reached(ascend, value, array[guess])) {

		/* --- The answer is at guess or beyond: gallop up -- ------- */

		lo = guess;
		hi = guess + 1;
		while (hi < n && reached(ascend, value, array[hi])) {
			lo = hi;
			step *= 2;
			hi = (step < n - lo) ? lo + step : n;
		}
		if (hi > n) hi = n;
	} else {

		/* --- The answer is before guess: gallop down -- ----------- */

		hi = guess;
		lo = guess - 1;
		while (lo > 0 && !reached(ascend, value, array[lo])) {
			hi = lo;
			step *= 2;
			lo = (step < hi) ? hi - step : 0;
		}
		if (lo < 0) lo = 0;
	}
	*ilow = bisect(array, ascend, value, lo, hi);
}
/* ------- end ---------------------------- Hunt.c ------------------ */
