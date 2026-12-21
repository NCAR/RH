/* ------- file: -------------------------- mpe.h -------------------

	   Minimal polynomial extrapolation of a vector sequence, for the
	   error estimate of ERROR_LIMIT (N-3), see mpe.c.

	   --------------------------                      ----------RH-- */

#ifndef RH_MPE_H
#define RH_MPE_H

#include "rh.h"

/* --- Needs rh.h (bool_t) --                      -------------- */

bool_t mpeExtrapolate(int K, long N, double **D);

#endif /* RH_MPE_H */

/* ------- end ---------------------------- mpe.h ------------------- */
