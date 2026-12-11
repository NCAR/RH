/* ------- file: -------------------------- expint.c ----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Dec  8 16:02:51 1999 --
	   E2 rewritten:  Dec 2026 (Q-84)

	   The continued fraction of E2 is written from Abramowitz and
	   Stegun 5.1.22 and Lentz (1976), Thompson and Barnett (1986); not
	   derived from Numerical Recipes code (Q-84).

	   --------------------------                      ----------RH-- */

/* --- Evaluates the exponential integral functions E1(x) and E2(x).

  Ref: Handbook of Mathematical Functions,
	   Applied mathematics series 55 (1964) (ed. Abramovitz and Stegun):
	   5.1.53 and 5.1.56 for E1, 5.1.14 and 5.1.22 for E2.
	   --                                              -------------- */

#include <float.h>
#include <math.h>
#include <stdio.h>

#include "rh.h"
#include "error.h"

/* --- Above this E1 and E2 (~ exp(-x)/x) underflow to 0 -- --------- */

#define X_UNDERFLOW 745.0

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- E1.c -------------------- */

#define N_53 6
#define N_56 4

rh_status E1(RHState *rh, double x, double *e1)
{
	/* --- Use Eq 5.1.53 and 5.1.56 --                   ------------- */

	static const double a53[N_53] = {-0.57721566, 0.99999193, -0.24991055,
									 0.05519968, -0.00976004, 0.00107857};
	static const double a56[N_56] = {8.5733287401, 18.0590169730,
									 8.6347608925, 0.2677737343};
	static const double b56[N_56] = {9.5733223454, 25.6329561486,
									 21.0996530827, 3.9584969228};
	double              e         = 0.0;

	if (x <= 0.0) {
		return Fail(rh, RH_E_NUMERIC, "E1", "Exponential integral E1 of x = %e", x);
	} else if (x <= 1.0) {
		e = -log(x) + a53[0] + x * (a53[1] + x * (a53[2] + x * (a53[3] + x * (a53[4] + x * a53[5]))));
	} else if (x <= X_UNDERFLOW) {
		/* --- 5.1.56 holds for all x >= 1 -- --------------------------- */

		e = a56[3] / x + a56[2] + x * (a56[1] + x * (a56[0] + x));
		e /= b56[3] + x * (b56[2] + x * (b56[1] + x * (b56[0] + x)));
		e *= exp(-x);
	}
	*e1 = e;
	return RH_OK;
}
/* ------- end ---------------------------- E1.c -------------------- */

/* ------- begin -------------------------- E2.c -------------------- */

/* --- E2(x) e^x for x >= 1 from the continued fraction of A&S 5.1.22
	   (n = 2) in its even form, the contraction of 5.1.22 with
	   a_k = -k (k + 1), b_k = x + 2 + 2k:

		 E2(x) e^x = 1 / (b_0 + a_1/(b_1 + a_2/(b_2 + ...))).

	   The denominator g = b_0 + K(a_k/b_k) is accumulated as the ratio
	   N_k/D_k of the convergents, which obey the recurrence

		 N_k = b_k N_{k-1} + a_k N_{k-2},   D_k likewise, with
		 N_{-1} = 1, N_0 = b_0, D_{-1} = 0, D_0 = 1

	   (Wallis; see Lentz 1976, Thompson and Barnett 1986 for the
	   fraction as such). The terms are divided by N_k whenever it grows
	   large, which leaves the ratio alone. The loop stops when
	   successive convergents agree to the double precision. For x >= 1
	   this takes at most a few dozen terms, so the limit is generous -- */

#define E2_MAX_TERMS 500
#define E2_RESCALE   1e100

static double e2_cf_scaled(double x)
{
	double n_prev = 1.0, n_cur = x + 2.0;
	double d_prev = 0.0, d_cur = 1.0;
	double g_old = n_cur / d_cur, g = g_old;

	for (int k = 1; k <= E2_MAX_TERMS; k++) {
		double a = -(double) k * (k + 1.0), b = x + 2.0 + 2.0 * k;
		double n_next = b * n_cur + a * n_prev;
		double d_next = b * d_cur + a * d_prev;

		n_prev = n_cur;
		n_cur  = n_next;
		d_prev = d_cur;
		d_cur  = d_next;
		if (fabs(n_cur) > E2_RESCALE) {
			n_prev /= n_cur;
			d_prev /= n_cur;
			d_cur /= n_cur;
			n_cur = 1.0;
		}
		g = n_cur / d_cur;
		if (fabs(g - g_old) <= 0.5 * DBL_EPSILON * fabs(g)) break;
		g_old = g;
	}
	return 1.0 / g;
}

rh_status E2(RHState *rh, double x, double *e2)
{
	double e = 0.0, e1;

	if (x <= 0.0) {
		return Fail(rh, RH_E_NUMERIC, "E2", "Exponential integral E2 of x = %e", x);
	} else if (x < 1.0) {

		/* --- Use the recurrence relation En+1 = 1/n (exp(-x) - xEn(x))
			   (Eq. 5.1.14) --                           -------------- */

		RH_TRY(E1(rh, x, &e1));
		e = exp(-x) - x * e1;
	} else if (x <= X_UNDERFLOW) {

		/* --- For x >= 1 the recurrence cancels (x E1 -> exp(-x)): use
			   the continued fraction -- ----------------------------- */

		e = e2_cf_scaled(x) * exp(-x);
	}
	*e2 = e;
	return RH_OK;
}
/* ------- end ---------------------------- E2.c -------------------- */
