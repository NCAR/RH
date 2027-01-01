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
#include "inputs.h"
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

/* --- The refinement of the depth grid (atmosphere.depth_refine, Q-172). The atmosphere is set once as it is (the
	   preliminary set-up), which gives tau500 and the total hydrogen density at its N points, and is then resampled onto
	   M points that are evenly spaced in a measure of how much the atmosphere changes: the largest of the steps in
	   log10 T and log10 nH (over log10 1.1) and in log10 tau500 (over 0.1), summed from the top. The grid ends at the first
	   point with tau500 >= tauMax, or at the bottom when there is none. The new depth scale is the file's own depth variable
	   (the height, log column mass or log tau500 of its descriptor) by PCHIP of it against the measure, with the ends
	   unchanged; T, ne and the rows of nH are then interpolated by PCHIP in that variable (in the logarithm), v and vturb and the
	   field (as Cartesian components) as they are. PCHIP adds no extrema.

	   rhDepthRefine: tWeight is the factor of the T term of the measure (atmosphere.depth_refine.t_weight, 1: RH 1.5D's); in has N points (the cut descriptor), tau and nHtot the N values of its set-up. *out has arrays of M
	   values made by the caller (dscale, T, ne, vel, vturb, the six rows of nH (zeroed when in has none: NnH 0), and the field
	   when in has one); they are filled, with ID, scaleStr, gravity, Ndep = M, NnH, and the boundary radiation as in's.
	   Failure, RH_E_DATA with the message: the top point is already at tauMax, or the result is not monotone, finite and positive
	   (out is then undefined).

	   rhDepthRefineReplace (1-D): makes the M-sized arrays itself and puts them into *in in place of the parser's, which are
	   freed (the boundary radiation is kept), so that whoever frees the descriptor still can. On failure *in is unchanged. */
RH_NODISCARD rh_status rhDepthRefine(RHState *rh, const RHAtmosInput *in, int M, double tauMax, double tWeight, const double *tau, const double *nHtot, RHAtmosInput *out);
RH_NODISCARD rh_status rhDepthRefineReplace(RHState *rh, RHAtmosInput *in, int M, double tauMax, double tWeight, const double *tau, const double *nHtot);

/* The preliminary set-up of the refinement: rhSetAtmos on *in as it is (no hooks, no analysis output; keepForWarm as the set that
   follows has it), and tau500 (tau_ref) and the total hydrogen density of its N depth points copied into tau and nHtot (N values
   each, the caller's). *seconds: the wall time. The state then holds that atmosphere; the set that follows replaces it. The number of points
   of the grid: atmosphere.depth_refine.points, or N when that is 0. */
RH_NODISCARD rh_status rhDepthRefinePrepare(RHState *rh, const RHAtmosInput *in, bool_t keepForWarm, double *tau, double *nHtot, double *seconds);
int                    rhDepthRefinePoints(const InputData *in, int N);

#endif /* RH_DEPTHGRID_H */

/* ------- end ---------------------------- depthgrid.h ------------- */
