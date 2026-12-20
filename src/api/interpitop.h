/* ------- file: -------------------------- interpitop.h --------------

	   src[nspect][nn] is I_top at the nodes node[nn] (the model's rays, in
	   any order); dst[nspect][n] is I_top at mu[n]: per wavelength piecewise
	   linear in mu between the nodes, the nearest node's value outside them
	   (mu below the smallest or above the largest), exactly the given value at
	   a node. *clamped is the number of mu outside the nodes. RH_E_NOMEM
	   if the four work arrays cannot be had (nothing is written; the caller
	   reports).

	   --------------------------                      ----------RH-- */

#ifndef __INTERPITOP_H__
#define __INTERPITOP_H__

#include <rh/rh.h>

RH_NODISCARD rh_status apiInterpItop(const double *node, int nn, const double *mu, int n, const double *src, int nspect, double *dst,
									 int *clamped);

#endif /* !__INTERPITOP_H__ */
