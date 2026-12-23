/* ------- file: -------------------------- test_prdkeep.c ----------

	   The decision to keep the angle-dependent PRD weights at a profile
	   refresh (prdKeepWeights in profile.c, F-31): they are kept when
	   the damping moved by D <= c r, with c = PRD_REBUILD_FACTOR and r
	   the change measure of the latest iteration, and rebuilt when
	   r is not known, when c is 0 (always rebuild, also with D = 0),
	   or when D is larger or not a number.
	   --                                              -------------- */

#include <math.h>

#include "rh.h"
#include "atom.h"
#include "check.h"

int main(void)
{
	/* --- D <= c r: kept; the limit itself is kept -- ------------- */

	CHECK(prdKeepWeights(1e-5, 1.0, 1e-4, TRUE), "D well below c r is kept");
	CHECK(prdKeepWeights(1e-4, 1.0, 1e-4, TRUE), "D = c r is kept");
	CHECK(!prdKeepWeights(1.1e-4, 1.0, 1e-4, TRUE), "D above c r is rebuilt");

	/* --- c scales the bound -- -------------------------------- */

	CHECK(!prdKeepWeights(5e-5, 0.1, 1e-4, TRUE), "c = 0.1: D = 5e-5 > 1e-5 is rebuilt");
	CHECK(prdKeepWeights(5e-6, 0.1, 1e-4, TRUE), "c = 0.1: D = 5e-6 <= 1e-5 is kept");
	CHECK(prdKeepWeights(5e-5, 10.0, 1e-4, TRUE), "c = 10: D = 5e-5 <= 1e-3 is kept");

	/* --- No completed iteration: rebuilt -- -------------------- */

	CHECK(!prdKeepWeights(0.0, 1.0, 1e-4, FALSE), "r not valid: rebuilt even for D = 0");
	CHECK(!prdKeepWeights(1e-9, 1.0, 1.0, FALSE), "r not valid: rebuilt");

	/* --- c = 0 is today's behaviour: always rebuilt -- ---------- */

	CHECK(!prdKeepWeights(0.0, 0.0, 1e-4, TRUE), "c = 0: rebuilt even for D = 0");
	CHECK(!prdKeepWeights(1e-12, 0.0, 1.0, TRUE), "c = 0: rebuilt");

	/* --- r = 0 keeps only an unchanged damping -- ---------------- */

	CHECK(prdKeepWeights(0.0, 1.0, 0.0, TRUE), "r = 0, D = 0: kept");
	CHECK(!prdKeepWeights(1e-12, 1.0, 0.0, TRUE), "r = 0, D > 0: rebuilt");

	/* --- Not numbers -- -------------------------------------- */

	CHECK(!prdKeepWeights(NAN, 1.0, 1e-4, TRUE), "D = NaN: rebuilt");
	CHECK(!prdKeepWeights(1e-6, 1.0, NAN, TRUE), "r = NaN: rebuilt");
	CHECK(!prdKeepWeights(INFINITY, 1.0, 1e-4, TRUE), "D = inf: rebuilt");

	return check_summary("test_prdkeep");
}
