/* ------- file: -------------------------- depthgrid.h ----------------

	   The depth cut of an atmosphere (atmosphere.depth_cut.t_max,
	   Q-171): the points above the first one (counted from the top)
	   with T <= t_max are dropped, before the atmosphere is set.
	   A transform of the descriptor that the parser (1-D) or the cube
	   reader (columns) made, rhSetAtmos then sees the shorter
	   atmosphere. The same function serves both, build.c and columns.c.

	   --------------------------                      ----------RH-- */

#ifndef RH_DEPTHGRID_H
#define RH_DEPTHGRID_H

#include "rh.h"
#include "setatmos.h"

typedef struct {
	int first;        /* k0: the index, in the atmosphere as given, of the new top (0: nothing was dropped) */
	int ndepOriginal; /* the number of depth points as given */
} DepthCut;

/* Keep the points k0 .. Ndep-1 of every depth array of *in (the height scale, T, ne, v, vturb, the rows of nH when the
   descriptor has them, and the magnetic field when it has one), k0 the smallest k (index 0 is the top) with
   T[k] <= tmax, and make Ndep (and NnH) the number kept. The arrays are moved down in place: the descriptor keeps its
   pointers (so what its owner frees, and the rows of nH that a caller made its own, stay valid), and its rows of nH stay
   where they were. Itop does not depend on depth and is untouched. With k0 = 0 nothing changes.

   Failure, RH_E_DATA, *in unchanged: no point has T <= tmax, or fewer than 3 points would be left; the message (in rh)
   names t_max and the T range of the column. *cut says k0 and the original Ndep on success (and the second on failure). */
RH_NODISCARD rh_status rhDepthCut(RHState *rh, RHAtmosInput *in, double tmax, DepthCut *cut);

#endif /* RH_DEPTHGRID_H */

/* ------- end ---------------------------- depthgrid.h ------------- */
