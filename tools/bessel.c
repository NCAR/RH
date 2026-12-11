/* ------- file: -------------------------- bessel.c ----------------

	   Version:       rh1.0, tools
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Oct 8, 1996
	   Rewritten:     Dec 2026 (Q-84)

	   Written from Abramowitz and Stegun, Sect. 9.8, cited below;
	   not derived from Numerical Recipes code (Q-84).

	   --------------------------                      ----------RH-- */

/* --- Modified Bessel functions I0, I1, K0, K1 of real argument, from the
	   polynomial approximations of Abramowitz and Stegun, Handbook of
	   Mathematical Functions (1964), Sect. 9.8:

		 I0: 9.8.1 (|x| <= 3.75), 9.8.2 (x >= 3.75)
		 I1: 9.8.3 (|x| <= 3.75), 9.8.4 (x >= 3.75)
		 K0: 9.8.5 (0 < x <= 2),  9.8.6 (x >= 2)
		 K1: 9.8.7 (0 < x <= 2),  9.8.8 (x >= 2)

	   The approximations are good to about 6e-7 relative (measured
	   against mpmath, tests/unit/test_bessel.c). K0 and K1 are defined for x > 0
	   only; I0 is even and I1 odd in x.
	   --                                              -------------- */

#include <math.h>

/* --- Function prototypes --                          -------------- */

double Bessel_I0(double x);
double Bessel_I1(double x);
double Bessel_K0(double x);
double Bessel_K1(double x);

/* --- Polynomial coefficients, lowest order first, in the variable
	   named in the comment: u = (x/3.75)^2, w = 3.75/x, v = (x/2)^2,
	   z = 2/x -- ---------------------------------------------------- */

#define SPLIT 3.75

/* I0 (9.8.1) in u */
static const double i0_small[] = {1.0, 3.5156229, 3.0899424, 1.2067492,
								  0.2659732, 0.0360768, 0.0045813};
/* exp(-x) sqrt(x) I0 (9.8.2) in w */
static const double i0_large[] = {0.39894228, 0.01328592, 0.00225319,
								  -0.00157565, 0.00916281, -0.02057706,
								  0.02635537, -0.01647633, 0.00392377};
/* I1 / x (9.8.3) in u */
static const double i1_small[] = {0.5, 0.87890594, 0.51498869, 0.15084934,
								  0.02658733, 0.00301532, 0.00032411};
/* exp(-x) sqrt(x) I1 (9.8.4) in w */
static const double i1_large[] = {0.39894228, -0.03988024, -0.00362018,
								  0.00163801, -0.01031555, 0.02282967,
								  -0.02895312, 0.01787654, -0.00420059};
/* K0 + ln(x/2) I0 (9.8.5) in v */
static const double k0_small[] = {-0.57721566, 0.42278420, 0.23069756, 0.03488590,
								  0.00262698, 0.00010750, 0.00000740};
/* exp(x) sqrt(x) K0 (9.8.6) in z */
static const double k0_large[] = {1.25331414, -0.07832358, 0.02189568, -0.01062446,
								  0.00587872, -0.00251540, 0.00053208};
/* x (K1 - ln(x/2) I1) (9.8.7) in v */
static const double k1_small[] = {1.0, 0.15443144, -0.67278579, -0.18156897,
								  -0.01919402, -0.00110404, -0.00004686};
/* exp(x) sqrt(x) K1 (9.8.8) in z */
static const double k1_large[] = {1.25331414, 0.23498619, -0.03655620, 0.01504268,
								  -0.00780353, 0.00325614, -0.00068245};

#define NCOEF(a) ((int) (sizeof(a) / sizeof((a)[0])))

/* --- Value of the polynomial c[0] + c[1] y + ... + c[n-1] y^(n-1) by
	   Horner's rule -- ---------------------------------------------- */

static double horner(const double *c, int n, double y)
{
	double sum = c[n - 1];

	for (int k = n - 2; k >= 0; k--) sum = c[k] + y * sum;
	return sum;
}

/* ------- begin -------------------------- Bessel_I0.c ------------- */

double Bessel_I0(double x)
{
	double ax = fabs(x);

	if (ax < SPLIT) {
		double u = (x * x) / (SPLIT * SPLIT);

		return horner(i0_small, NCOEF(i0_small), u);
	}
	return (exp(ax) / sqrt(ax)) * horner(i0_large, NCOEF(i0_large), SPLIT / ax);
}
/* ------- end ---------------------------- Bessel_I0.c ------------- */

/* ------- begin -------------------------- Bessel_I1.c ------------- */

double Bessel_I1(double x)
{
	double ax = fabs(x), val;

	if (ax < SPLIT) {
		double u = (x * x) / (SPLIT * SPLIT);

		val = ax * horner(i1_small, NCOEF(i1_small), u);
	} else
		val = (exp(ax) / sqrt(ax)) * horner(i1_large, NCOEF(i1_large), SPLIT / ax);

	return (x < 0.0) ? -val : val;
}
/* ------- end ---------------------------- Bessel_I1.c ------------- */

/* ------- begin -------------------------- Bessel_K0.c ------------- */

double Bessel_K0(double x)
{
	if (x <= 2.0) {
		double v = x * x / 4.0;

		return -log(x / 2.0) * Bessel_I0(x) + horner(k0_small, NCOEF(k0_small), v);
	}
	return (exp(-x) / sqrt(x)) * horner(k0_large, NCOEF(k0_large), 2.0 / x);
}
/* ------- end ---------------------------- Bessel_K0.c ------------- */

/* ------- begin -------------------------- Bessel_K1.c ------------- */

double Bessel_K1(double x)
{
	if (x <= 2.0) {
		double v = x * x / 4.0;

		return log(x / 2.0) * Bessel_I1(x) + (1.0 / x) * horner(k1_small, NCOEF(k1_small), v);
	}
	return (exp(-x) / sqrt(x)) * horner(k1_large, NCOEF(k1_large), 2.0 / x);
}
/* ------- end ---------------------------- Bessel_K1.c ------------- */
