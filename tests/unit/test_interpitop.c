/* ------- file: -------------------------- test_interpitop.c ----------

	   I_top at a client's mu from the model's rays (Q-125, src/api/
	   interpitop.c): piecewise linear in mu between the nodes per
	   wavelength, the nearest node outside them, the given value exactly
	   at a node, nodes in any order.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdio.h>

#include "../../src/api/interpitop.h"

static int failures;

#define CHECK(cond, ...)                                          \
	do {                                                          \
		if (!(cond)) {                                            \
			failures++;                                           \
			fprintf(stderr, "FAIL: %s:%d: ", __FILE__, __LINE__); \
			fprintf(stderr, __VA_ARGS__);                         \
			fprintf(stderr, "\n");                                \
		}                                                         \
	} while (0)

int main(void)
{
	/* --- Nodes out of order; two wavelengths; a value with a different slope each -- */

	const double node[4]   = {0.7, 0.2, 1.0, 0.45};
	const double src[2][4] = {{7.0, 2.0, 10.0, 4.5}, /* 10 mu: linear in mu */
							  {1.0, 5.0, 2.0, 3.0}}; /* not linear */
	const double mu[9]     = {0.2, 0.7, 1.0, 0.45, 0.325, 0.85, 0.1, 0.2 - 1e-12, 0.9999999};
	double       dst[2][9];
	int          clamped, k;
	double       expect;

	CHECK(apiInterpItop(node, 4, mu, 9, &src[0][0], 2, &dst[0][0], &clamped) == RH_OK, "apiInterpItop failed");
	CHECK(clamped == 2, "outside the nodes: %d, expected 2 (0.1 and 0.2 - 1e-12)", clamped);

	/* --- At a node: exactly the given value -- */

	CHECK(dst[0][0] == 2.0 && dst[0][1] == 7.0 && dst[0][2] == 10.0 && dst[0][3] == 4.5, "node values, wavelength 0: %g %g %g %g", dst[0][0], dst[0][1],
		  dst[0][2], dst[0][3]);
	CHECK(dst[1][0] == 5.0 && dst[1][1] == 1.0 && dst[1][2] == 2.0 && dst[1][3] == 3.0, "node values, wavelength 1");

	/* --- Between the nodes, linear in mu (wavelength 0 is 10 mu) -- */

	for (k = 4; k <= 5; k++) CHECK(fabs(dst[0][k] - 10.0 * mu[k]) < 1e-14, "linear data at mu = %g: %.17g", mu[k], dst[0][k]);
	expect = 5.0 + (3.0 - 5.0) * (0.325 - 0.2) / (0.45 - 0.2);
	CHECK(fabs(dst[1][4] - expect) < 1e-14, "between 0.2 and 0.45: %.17g, expected %.17g", dst[1][4], expect);
	expect = 1.0 + (2.0 - 1.0) * (0.85 - 0.7) / (1.0 - 0.7);
	CHECK(fabs(dst[1][5] - expect) < 1e-14, "between 0.7 and 1: %.17g, expected %.17g", dst[1][5], expect);

	/* --- Outside: constant, the nearest node's value -- */

	CHECK(dst[0][6] == 2.0 && dst[1][6] == 5.0, "below the smallest node: %g %g", dst[0][6], dst[1][6]);
	CHECK(dst[0][7] == 2.0 && dst[1][7] == 5.0, "just below the smallest node: %g %g", dst[0][7], dst[1][7]);
	CHECK(dst[0][8] > 9.9 && dst[0][8] <= 10.0 && dst[1][8] > 1.99 && dst[1][8] <= 2.0, "just below the largest node (inside): %g %g", dst[0][8], dst[1][8]);

	/* --- One node: constant everywhere, nothing outside is "clamped" at the node itself -- */

	{
		const double n1[1] = {0.6}, s1[1] = {3.5}, m1[3] = {0.6, 0.3, 1.0};
		double       d1[3];

		CHECK(apiInterpItop(n1, 1, m1, 3, s1, 1, d1, &clamped) == RH_OK, "apiInterpItop failed");
		CHECK(clamped == 2 && d1[0] == 3.5 && d1[1] == 3.5 && d1[2] == 3.5, "one node: %d, %g %g %g", clamped, d1[0], d1[1], d1[2]);
	}

	/* --- A value above the nodes is not extrapolated: no mu above 1 is possible, but with nodes below 1 -- */

	{
		const double n2[2] = {0.3, 0.6}, s2[2] = {1.0, 2.0}, m2[2] = {0.9, 1.0};
		double       d2[2];

		CHECK(apiInterpItop(n2, 2, m2, 2, s2, 1, d2, &clamped) == RH_OK, "apiInterpItop failed");
		CHECK(clamped == 2 && d2[0] == 2.0 && d2[1] == 2.0, "above the largest node: %d, %g %g", clamped, d2[0], d2[1]);
	}

	if (failures > 0) {
		fprintf(stderr, "test_interpitop: %d checks failed\n", failures);
		return 1;
	}
	fprintf(stderr, "test_interpitop: ok\n");
	return 0;
}
