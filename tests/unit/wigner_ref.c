/* ------- file: -------------------------- wigner_ref.c ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Aug  3 15:52:07 2009   --

	   --------------------------                      ----------RH-- */

/* --- Functions for evaluation of the Wigner 3-J, 6-J symbols -- ---

	   Moved here from src/physics/wigner.c (Q-145): the library does
	   not call them. They are the reference of the unit tests
	   test_functions and test_zeeman, and linked only into those.

	   KEPT ON PURPOSE, DO NOT DELETE AS UNUSED. w3js, w6js and fact are
	   (1) an independent reference for the unit tests, and (2) needed
	   again by F-3 (incomplete Paschen-Back, NCAR/RH#206): upstream's
	   only library caller of the Wigner symbols was the Paschen-Back
	   code that Q-54 removed (8f50ebd). When F-3 is implemented, move
	   them back into src/physics (and their prototypes into atom.h,
	   the CMake source list and the globals allow-list) --       */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <pthread.h>

#include "rh.h"
#include "wigner_ref.h"
#include "error.h"

#define NFACT 171 /* --- 170! is the largest finite factorial -- */

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- w3js.c ------------------ */

rh_status w3js(RHState *rh, double j1, double j2, double j3,
			   double m1, double m2, double m3, double *w)
{
	register int t;

	int    tmin, tmax;
	double value, q1, q2, q3, q4, q5, sumt;

	/* --- See: E. Landi Degl'Innocenti & M. Landolfi, 2004
				"Polarization in Spectral Lines", Kluwer

		   Eqs. 2.19 and 2.22

		   See also: http://mathworld.wolfram.com/Wigner3j-Symbol.html

		   --                                            -------------- */

	*w = 0.0;

	/* --- Check whether j1, ..., m3 are whole or half-integers -- ---- */

	if (fmod(j1, 0.5) || fmod(m1, 0.5) ||
		fmod(j2, 0.5) || fmod(m2, 0.5) ||
		fmod(j3, 0.5) || fmod(m3, 0.5)) return RH_OK;

	/* --- Check whether the m_i are between -j_i and j_i -- ---------- */

	if (fabs(m1) > j1 || fabs(m2) > j2 || fabs(m3) > j3) return RH_OK;

	/* --- Check sum rule for z-components of J --       -------------- */

	if (m1 + m2 + m3 != 0.0) return RH_OK;

	/* --- j_i and m_i both whole or both half-integer, and j1 + j2 + j3
		   whole -- --------------------------------------------- */

	if (fmod(j1 - m1, 1.0) || fmod(j2 - m2, 1.0) || fmod(j3 - m3, 1.0) ||
		fmod(j1 + j2 + j3, 1.0)) return RH_OK;

	/* --- Check maximum value of j3, given j1,2 --      -------------- */

	if (j3 > j1 + j2 || j3 < fabs(j1 - j2)) return RH_OK;

	/* --- The largest factorial below is (j1 + j2 + j3 + 1)! -- ----- */

	if (j1 + j2 + j3 + 1.0 >= NFACT) {
		return Fail(rh, RH_E_NUMERIC, "w3js",
					"3j symbol (%g %g %g; %g %g %g): needs factorials beyond %d!", j1, j2,
					j3, m1, m2, m3, NFACT - 1);
	}
	q1   = j3 - j2 + m1;
	q2   = j3 - j1 - m2;
	tmin = (int) MAX(0, MAX(-q1, -q2));

	q3   = j1 + j2 - j3;
	q4   = j1 - m1;
	q5   = j2 + m2;
	tmax = (int) MIN(q3, MIN(q4, q5));

	sumt = 0.0;
	for (t = tmin; t <= tmax; t++) {
		sumt += ((t % 2) ? -1.0 : 1.0) /
				(fact(rh, t) * fact(rh, q3 - t) * fact(rh, q4 - t) * fact(rh, q5 - t) *
				 fact(rh, q1 + t) * fact(rh, q2 + t));
	}

	value = ((((int) (j1 - j2 - m3)) % 2) ? -1.0 : 1.0) *
			sqrt(triangleCoefficient(rh, j1, j2, j3) *
				 fact(rh, j1 + m1) * fact(rh, j1 - m1) *
				 fact(rh, j2 + m2) * fact(rh, j2 - m2) *
				 fact(rh, j3 + m3) * fact(rh, j3 - m3)) *
			sumt;

	/* --- The products of factorials overflow from j ~ 50 -- -------- */

	if (!isfinite(value)) {
		return Fail(rh, RH_E_NUMERIC, "w3js", "3j symbol (%g %g %g; %g %g %g) overflows",
					j1, j2, j3, m1, m2, m3);
	}
	*w = value;
	return RH_OK;
}
/* ------- end ---------------------------- w3js.c ------------------ */

/* ------- begin -------------------------- w6js.c ------------------ */

rh_status w6js(RHState *rh, double j1, double j2, double j3,
			   double J1, double J2, double J3, double *w)
{
	register int z;

	int    zmin, zmax;
	double value, q1, q2, q3, sum1, sum2, sum3, sum4,
		tc1, tc2, tc3, tc4, sumz;

	/* --- See: E. Landi Degl'Innocenti & M. Landolfi, 2004
				"Polarization in Spectral Lines", Kluwer

		   Eq. 2.35

		   See also: http://mathworld.wolfram.com/Wigner6j-Symbol.html

		   --                                            -------------- */

	*w = 0.0;

	/* --- Check whether j1, ..., m3 are whole or half-integers -- ---- */

	if (fmod(j1, 0.5) || fmod(J1, 0.5) ||
		fmod(j2, 0.5) || fmod(J2, 0.5) ||
		fmod(j3, 0.5) || fmod(J3, 0.5)) return RH_OK;

	if (j3 > j1 + j2 || j3 < fabs(j1 - j2)) return RH_OK;
	if (J3 > j1 + J2 || J3 < fabs(j1 - J2)) return RH_OK;
	if (J3 > J1 + j2 || J3 < fabs(J1 - j2)) return RH_OK;
	if (j3 > J1 + J2 || j3 < fabs(J1 - J2)) return RH_OK;

	if (fmod(sum1 = j1 + j2 + j3, 1.0)) return RH_OK;
	if (fmod(sum2 = j1 + J2 + J3, 1.0)) return RH_OK;
	if (fmod(sum3 = J1 + j2 + J3, 1.0)) return RH_OK;
	if (fmod(sum4 = J1 + J2 + j3, 1.0)) return RH_OK;

	zmin = MAX(MAX(MAX(sum1, sum2), sum3), sum4);

	q1   = j1 + j2 + J1 + J2;
	q2   = j2 + j3 + J2 + J3;
	q3   = j3 + j1 + J3 + J1;
	zmax = MIN(MIN(q1, q2), q3);

	/* --- The largest factorial below is (z + 1)! with z <= zmax, or
		   that of a triangle coefficient, (sum_i + 1)! -- ---------- */

	if (MAX(zmax, MAX(MAX(sum1, sum2), MAX(sum3, sum4))) + 1.0 >= NFACT) {
		return Fail(rh, RH_E_NUMERIC, "w6js",
					"6j symbol {%g %g %g; %g %g %g}: needs factorials beyond %d!", j1, j2,
					j3, J1, J2, J3, NFACT - 1);
	}
	sumz = 0.0;
	for (z = zmin; z <= zmax; z++) {
		sumz += ((z % 2) ? -1.0 : 1.0) * fact(rh, z + 1.0) /
				(fact(rh, z - sum1) * fact(rh, z - sum2) * fact(rh, z - sum3) * fact(rh, z - sum4) *
				 fact(rh, q1 - z) * fact(rh, q2 - z) * fact(rh, q3 - z));
	}

	tc1 = triangleCoefficient(rh, j1, j2, j3);
	tc2 = triangleCoefficient(rh, j1, J2, J3);
	tc3 = triangleCoefficient(rh, J1, j2, J3);
	tc4 = triangleCoefficient(rh, J1, J2, j3);

	value = sqrt(tc1 * tc2 * tc3 * tc4) * sumz;

	if (!isfinite(value)) {
		return Fail(rh, RH_E_NUMERIC, "w6js", "6j symbol {%g %g %g; %g %g %g} overflows",
					j1, j2, j3, J1, J2, J3);
	}
	*w = value;
	return RH_OK;
}
/* ------- begin -------------------------- fact.c ------------------ */

static double         factorial[NFACT];
static pthread_once_t factorial_once = PTHREAD_ONCE_INIT;

static void factorialInit(void)
{
	register int n;

	factorial[0] = 1.0;
	for (n = 1; n < NFACT; n++) factorial[n] = factorial[n - 1] * n;
}

double fact(RHState *rh, double xi)
{
	/* --- Returns the factorial of xi. On first call the factorials
		   for the numbers 0 through 170 are stored in the static
		   variable factorial. w3js and w6js check that their
		   arguments stay in that range (Q-54) --        -------------- */

	/* --- The table is static, filled once per process under
		   pthread_once, so that threads may call this and nothing is
		   left to free (Q-68) --                         -------------- */

	pthread_once(&factorial_once, factorialInit);
	RH_ASSERT(rh, !fmod(xi, 1.0) && xi >= 0.0 && xi < NFACT, "fact",
			  "Factorial of %g: needs an integer from 0 to %d", xi, NFACT - 1);
	return factorial[(int) xi];
}
/* ------- end ---------------------------- fact.c ------------------ */

/* ------- begin -------------------------- triangleCoefficient.c --- */

double triangleCoefficient(RHState *rh, double a, double b, double c)
{
	/* --- Returns the square of the triangular coefficient
		   \Delta(a, b, c). Square root is not applied for efficiency
		   in calling program.

		   See: http://mathworld.wolfram.com/TriangleCoefficient.html

		   --                                            -------------- */

	double tricoeff;

	tricoeff = fact(rh, a + b - c) * fact(rh, a - b + c) * fact(rh, -a + b + c) /
			   fact(rh, a + b + c + 1.0);

	return tricoeff;
}
/* ------- end ---------------------------- triangleCoefficient.c --- */
