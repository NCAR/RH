/* ------- file: -------------------------- test_bessel.c ----------

	   Modified Bessel functions I0, I1, K0, K1 (tools/bessel.c, the
	   polynomial approximations of Abramowitz & Stegun 9.8.1-9.8.8)
	   against mpmath (bessel_reference.h, from make_bessel_reference.py):
	   both sides of the switch of each approximation (3.75 for I, 2 for
	   K), small and large arguments, the parity of I0 (even) and I1
	   (odd). The tolerance, 6e-7 relative, is that of the approximations
	   (measured maximum 5.5e-7, I1 at large x).

	   Run with --table to print the measured errors.
	   --                                              -------------- */

#include <string.h>

#include "check.h"
#include "bessel_reference.h"

double Bessel_I0(double x);
double Bessel_I1(double x);
double Bessel_K0(double x);
double Bessel_K1(double x);

#define BESSEL_RTOL 6e-7

static int table;

static double check_table(const char *name, const double (*ref)[2], int n, double (*f)(double),
						  int parity)
{
	double worst = 0.0;

	for (int k = 0; k < n; k++) {
		double x = ref[k][0], want = ref[k][1], got = f(x);
		double err = fabs(got - want) / want;

		if (err > worst) worst = err;
		CHECK_CLOSE(got, want, BESSEL_RTOL, 0.0, "%s(%.17g)", name, x);
		if (parity != 0 && x != 0.0) {
			CHECK(f(-x) == parity * got, "%s(-%.17g) = %.17g, want %.17g", name, x, f(-x),
				  parity * got);
		}
	}
	if (table) printf("%s: max relative error %.3e\n", name, worst);
	return worst;
}

int main(int argc, char *argv[])
{
	table = (argc > 1 && strcmp(argv[1], "--table") == 0);

	check_table("I0", bessel_ref_i0, BESSEL_REF_NI, Bessel_I0, +1);
	check_table("I1", bessel_ref_i1, BESSEL_REF_NI, Bessel_I1, -1);
	check_table("K0", bessel_ref_k0, BESSEL_REF_NK, Bessel_K0, 0);
	check_table("K1", bessel_ref_k1, BESSEL_REF_NK, Bessel_K1, 0);
	return check_summary("test_bessel");
}
