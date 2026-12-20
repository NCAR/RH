/* ------- file: -------------------------- interpitop.c --------------

	   I_top at a client's mu from that of the model's rays (Q-125). No
	   dependence on the rest of the library (a unit test compiles it
	   alone).

	   --------------------------                      ----------RH-- */

#include <stdlib.h>

#include "alloc.h"
#include "interpitop.h"

/* ------- begin -------------------------- apiInterpItop.c ------ */

rh_status apiInterpItop(const double *node, int nn, const double *mu, int n, const double *src, int nspect, double *dst,
						int *clamped_out)
{
	int    *order = (int *) mallocOrNull((size_t) nn * sizeof(int), "apiInterpItop", "order");
	int    *lo    = (int *) mallocOrNull((size_t) n * sizeof(int), "apiInterpItop", "lo");
	int    *hi    = (int *) mallocOrNull((size_t) n * sizeof(int), "apiInterpItop", "hi");
	double *w     = (double *) mallocOrNull((size_t) n * sizeof(double), "apiInterpItop", "w");
	int     i, j, k, clamped = 0;

	*clamped_out = 0;
	if (order == NULL || lo == NULL || hi == NULL || w == NULL) {
		free(order);
		free(lo);
		free(hi);
		free(w);
		return RH_E_NOMEM;
	}
	for (i = 0; i < nn; i++) {
		for (j = i; j > 0 && node[order[j - 1]] > node[i]; j--) order[j] = order[j - 1];
		order[j] = i;
	}
	for (k = 0; k < n; k++) {
		if (nn == 1) {
			lo[k] = hi[k] = 0;
			clamped += (mu[k] != node[0]);
		} else if (mu[k] <= node[order[0]]) {
			lo[k] = hi[k] = order[0];
			clamped += (mu[k] < node[order[0]]);
		} else if (mu[k] >= node[order[nn - 1]]) {
			lo[k] = hi[k] = order[nn - 1];
			clamped += (mu[k] > node[order[nn - 1]]);
		} else {
			for (i = 1; node[order[i]] < mu[k]; i++) {
			}
			if (node[order[i]] == mu[k]) {
				lo[k] = hi[k] = order[i];
			} else {
				lo[k] = order[i - 1];
				hi[k] = order[i];
				w[k]  = (mu[k] - node[lo[k]]) / (node[hi[k]] - node[lo[k]]);
			}
		}
		if (lo[k] == hi[k]) w[k] = 0.0;
	}
	for (j = 0; j < nspect; j++)
		for (k = 0; k < n; k++) {
			const double *row = src + (size_t) j * (size_t) nn;

			dst[(size_t) j * (size_t) n + k] = (lo[k] == hi[k]) ? row[lo[k]] : (1.0 - w[k]) * row[lo[k]] + w[k] * row[hi[k]];
		}
	free(order);
	free(lo);
	free(hi);
	free(w);
	*clamped_out = clamped;
	return RH_OK;
}
/* ------- end ---------------------------- apiInterpItop.c ------ */
