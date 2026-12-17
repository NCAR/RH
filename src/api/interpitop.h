/* ------- file: -------------------------- interpitop.h --------------

	   src[nspect][nn] is I_top at the nodes node[nn] (the model's rays, in
	   any order); dst[nspect][n] is I_top at mu[n]: per wavelength piecewise
	   linear in mu between the nodes, the nearest node's value outside them
	   (mu below the smallest or above the largest), exactly the given value at
	   a node. Returns the number of mu outside the nodes.

	   --------------------------                      ----------RH-- */

#ifndef __INTERPITOP_H__
#define __INTERPITOP_H__

int apiInterpItop(const double *node, int nn, const double *mu, int n, const double *src, int nspect, double *dst);

#endif /* !__INTERPITOP_H__ */
