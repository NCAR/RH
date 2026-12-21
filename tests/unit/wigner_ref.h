#ifndef RH_TEST_WIGNER_REF_H
#define RH_TEST_WIGNER_REF_H

/* --- Wigner 3-J and 6-J symbols for the unit tests (wigner_ref.c, Q-145):
	   the reference of test_functions and test_zeeman. Not part of
	   librh --                                        -------------- */

#include "rh.h"
#include "error.h"

RH_NODISCARD rh_status w3js(RHState *rh, double j1, double j2, double j3, double m1,
							double m2, double m3, double *w);
RH_NODISCARD rh_status w6js(RHState *rh, double j1, double j2, double j3, double J1,
							double J2, double J3, double *w);
double                 fact(RHState *rh, double xi);
double                 triangleCoefficient(RHState *rh, double a, double b, double c);

#endif /* RH_TEST_WIGNER_REF_H */
