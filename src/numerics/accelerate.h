/* ------- begin -------------------------- Accelerate.h ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Dec 28 14:02:56 1999 --

	   --------------------------                      ----------RH-- */

#ifndef RH_ACCELERATE_H
#define RH_ACCELERATE_H

#include "rh.h"

/* --- Defines structure and prototypes for Ng acceleration -- ------ */

struct Ng {
	int      N, Ndelay, Norder, Nperiod, count;
	double **previous, **A, *b, *theStorage;
	/* --- Values the last extrapolation made non-positive or
		   non-finite; it was rejected if > 0 (N-33) --  ------------ */
	long   rejected;
	bool_t singular_warned; /* the warning for a singular Gram matrix was given */
};

/* --- Associated function prototypes --               -------------- */

RH_NODISCARD rh_status Accelerate(RHState *rh, struct Ng *Ngs, double *solution,
								  bool_t *accelerated);
void                   NgFree(RHState *rh, struct Ng *Ngs);
void                   NgFreeClear(RHState *rh, struct Ng **Ngs); /* NULL-safe, leaves NULL */
RH_NODISCARD rh_status NgInit(RHState *rh, int N, int Ndelay, int Norder, int Nperiod,
							  double *solution, struct Ng **out); /* *out is NULL on a failure (Q-103) */
double                 MaxChange(RHState *rh, struct Ng *Ngs, char *text, bool_t quiet);
const char            *NgStatus(const struct Ng *Ngs, bool_t accel, char *buf, size_t size);

#endif /* RH_ACCELERATE_H */

/* ------- end ---------------------------- Accelerate.h ------------ */
