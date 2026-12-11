/* ------- file: -------------------------- gaussleg.c --------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Nov  2 10:24:25 2000 --
	   Rewritten:     Dec 2026 (Q-84)

	   Written from the sources cited below (Hildebrand; Abramowitz
	   and Stegun, Sect. 25.4; Szego); not derived from Numerical
	   Recipes code (Q-84).

	   --------------------------                      ----------RH-- */

/* --- Nodes and weights of the n-point Gauss-Legendre quadrature formula
	   on [x1, x2],

		 int_x1^x2 f(x) dx ~ sum_i w_i f(x_i),

	   exact for polynomials of degree <= 2n - 1 (Hildebrand, Introduction
	   to Numerical Analysis; Abramowitz and Stegun, Sect. 25.4).

	   On [-1, 1] the nodes t_i are the zeros of the Legendre polynomial
	   P_n and the weights are 2 / ((1 - t_i^2) P_n'(t_i)^2). The zeros
	   are symmetric about 0, so only those in 0 <= t < 1 are computed,
	   each by Newton's method on P_n from the classical asymptotic
	   location of the zeros (Szego, Orthogonal Polynomials, Ch. 6),
	   t_k ~ cos(pi (k - 1/4) / (n + 1/2)), k = 1 .. n/2 (rounded up).
	   The unit test compares n = 1 to 32, 48, 64 and 100 with zeros
	   computed in high precision, so that Newton has found the intended zero. The interval is
	   then mapped on [x1, x2]; for x2 < x1 the weights are negative
	   (the sign of the integral) and the nodes decrease.

	   The nodes are returned in increasing order for x1 < x2.
	   --                                              -------------- */

#include <math.h>

#include "rh.h"
#include "constant.h"

/* --- Function prototypes --                          -------------- */

static double legendre(int n, double t, double *dPn);

/* --- Global variables --                             -------------- */

#define NEWTON_TOLERANCE 1.0E-14
#define NEWTON_MAX_STEPS 50

/* ------- begin -------------------------- GaussLeg.c -------------- */

void GaussLeg(double x1, double x2, double *x, double *w, int n)
{
	double center = 0.5 * (x2 + x1);
	double half   = 0.5 * (x2 - x1);

	for (int k = 1; 2 * k - 1 <= n; k++) {

		/* --- k-th zero from the top: t > 0, or t = 0 for the middle
			   node of an odd n -- ------------------------------------ */

		double t = cos(PI * (k - 0.25) / (n + 0.5));
		double dPn;

		if (2 * k - 1 == n)
			t = 0.0;
		else {
			for (int step = 0; step < NEWTON_MAX_STEPS; step++) {
				double dt = legendre(n, t, &dPn) / dPn;

				t -= dt;
				if (fabs(dt) < NEWTON_TOLERANCE) break;
			}
		}

		/* --- The derivative at the zero itself, for the weight -- ---- */

		legendre(n, t, &dPn);
		{
			double weight = 2.0 / ((1.0 - t * t) * dPn * dPn);

			x[k - 1] = center - half * t;
			w[k - 1] = half * weight;
			x[n - k] = center + half * t;
			w[n - k] = half * weight;
		}
	}
}
/* ------ end ------------------------------ GaussLeg.c ------------- */

/* ------- begin -------------------------- legendre.c -------------- */

static double legendre(int n, double t, double *dPn)
{
	/* --- P_n(t) from the three-term recurrence
		   k P_k = (2k - 1) t P_{k-1} - (k - 1) P_{k-2}, and in dPn
		   its derivative, P_n' = n (t P_n - P_{n-1}) / (t^2 - 1), for
		   |t| < 1 -- ------------------------------------------------ */

	double p_prev = 0.0, p = 1.0;

	for (int k = 1; k <= n; k++) {
		double p_next = ((2.0 * k - 1.0) * t * p - (k - 1.0) * p_prev) / k;

		p_prev = p;
		p      = p_next;
	}
	*dPn = n * (t * p - p_prev) / (t * t - 1.0);
	return p;
}
/* ------- end ---------------------------- legendre.c -------------- */
