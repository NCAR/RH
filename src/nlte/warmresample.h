/* ------- file: -------------------------- warmresample.h ----------

	   The starting solution of a warm start on another depth grid (Q-173,
	   warmresample.c): what rhInit(RH_INIT_WARM) keeps from the solve
	   before, resampled from its column mass onto that of the atmosphere
	   that is set.

	   --------------------------                      ----------RH-- */

#ifndef RH_WARMRESAMPLE_H
#define RH_WARMRESAMPLE_H

#include "rh.h"

/* Rows of values on the depth grid of column mass cmOld (Nold points) onto that of cmNew (Nnew points): PCHIP in
   log10 of the column mass (pchip.c), in log10 of the values when logValues (nodes <= 0 are interpolated as they are,
   N-49), constant outside the old range. in: Nrows row pointers to Nold values; out: Nrows row pointers to Nnew values
   (the caller's). Both column masses must be finite, above 0 and strictly increasing, else RH_E_DATA with a message
   (nothing is written) */

RH_NODISCARD rh_status warmResampleRows(RHState *rh, int Nrows, int Nold, const double *cmOld, double *const *in, int Nnew, const double *cmNew, double **out,
										bool_t logValues);

/* The same for the state: b of the active atoms and molecules (log), the PRD rho (linear), J (log) and J20 (linear),
   from the grid they were kept on (rh->solver->warm) onto the atmosphere that is set. Nothing to do when the grid is
   the same (same number of points, bit-equal column mass). The column masses are checked first: a failure of that
   leaves the state as it was. The kept grid is then the new one */

RH_NODISCARD rh_status warmResample(RHState *rh);

#endif /* RH_WARMRESAMPLE_H */

/* ------- end ---------------------------- warmresample.h ----------- */
