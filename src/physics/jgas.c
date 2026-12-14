/* ------- file: -------------------------- jgas.c -------------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 17:12:25 2024 --

	   --------------------------                      ----------RH-- */

/* --- The gas-frame mean intensity Jgas of the hybrid PRD
	   approximation: the rows, their locks and the additions of the
	   formal solution. Moved out of readj.c (Q-75 a1), which keeps the
	   files of the radiation field; nothing here touches a file. -- */

#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "constant.h"
#include "inputs.h"
#include "error.h"
#include "prdh.h"
#include "state.h"

/* ------- begin -------------------------- addJgas.c --------------- */

/* --- The gas-frame mean intensity Jgas of the hybrid PRD approximation
	   (PRD_ANGLE_APPROX). The formal solution of one wavelength adds its
	   intensity, shifted to the gas frame, to the rows of neighbouring
	   wavelengths, and with several threads neighbouring wavelengths are
	   solved at the same time. Each row therefore has a lock (T-4).
	   A ray's contributions are first summed in a buffer of the thread
	   (they fall in a narrow band of rows around its own wavelength) and
	   then added row by row: a few lock operations per ray instead of
	   one per point and coefficient. --               -------------- */

#define JGAS_MAXROWS 64 /* widest band that is buffered */

/* --- The buffers belong to the solver, one JgasWork per thread index
	   of the sweep (rh->solver->radiation.Jgas_work, Q-88): a thread
	   only touches its own slot, and the slots are made (jgasWorkReserve)
	   before the threads start --                   -------------- */

void freeJgasLocks(RHState *rh)
{
	int nspect;

	if (rh->solver->radiation.Jgas_lock == NULL) return;
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++)
		pthread_mutex_destroy(&rh->solver->radiation.Jgas_lock[nspect]);
	free(rh->solver->radiation.Jgas_lock);
	rh->solver->radiation.Jgas_lock = NULL;
}

rh_status initJgasLocks(RHState *rh)
{
	int nspect;

	rh->solver->radiation.Jgas_lock = NULL;
	RH_TRY(RH_MALLOC(rh, rh->solver->radiation.Jgas_lock, rh->model->spectrum.Nspect));
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++)
		pthread_mutex_init(&rh->solver->radiation.Jgas_lock[nspect], NULL);
	return RH_OK;
}

rh_status jgasWorkReserve(RHState *rh, int Nthreads)
{
	Radiation *r = &rh->solver->radiation;
	JgasWork  *w;
	int        n;

	if (Nthreads <= r->NJgasWork) return RH_OK;
	w = (JgasWork *) realloc(r->Jgas_work, (size_t) Nthreads * sizeof(JgasWork));
	if (w == NULL) return Fail(rh, RH_E_NOMEM, "jgasWorkReserve", "Out of memory");
	for (n = r->NJgasWork; n < Nthreads; n++) memset(&w[n], 0, sizeof(JgasWork));
	r->Jgas_work = w;
	r->NJgasWork = Nthreads;
	return RH_OK;
}

void freeJgasWork(RHState *rh)
{
	/* --- With the solver (freeSolver, initSolution) -- ------------ */

	Radiation *r = &rh->solver->radiation;
	int        n;

	for (n = 0; n < r->NJgasWork; n++) {
		free(r->Jgas_work[n].buf);
		free(r->Jgas_work[n].used);
		free(r->Jgas_work[n].br);
	}
	free(r->Jgas_work);
	r->Jgas_work = NULL;
	r->NJgasWork = 0;
}

/* --- A PRD sub-iteration re-solves only the wavelengths with a PRD
	   line, but Jgas of those wavelengths also holds the contributions of
	   their neighbours without one (N-27). In a moving atmosphere the
	   contributions of the wavelengths without PRD line to the rows of
	   wavelengths with PRD line therefore go into their own array,
	   Jgas_fixed, which the sub-iterations leave alone: Jgas of a PRD
	   wavelength = Jgas_fixed + the contributions of the wavelengths with
	   PRD line. Jgas_fixed has a row only for the PRD wavelengths that a
	   wavelength without PRD line can reach (spectrum.PRDrow, see
	   initJgasRows). Everything else, and everything without
	   spectrum.Jgas_fixed, goes into Jgas. --            -------------- */

rh_status initJgasRows(RHState *rh, const char *isPRD)
{
	int         nspect, mu, k, Nrows = 0, moving = FALSE;
	long        n;
	double      vmax = 0.0, shift_lo, shift_hi;
	char       *reach;
	PRDhBracket lo, hi;

	/* --- PRDrow: -1 without PRD line; a row for a PRD wavelength that a
		   wavelength without PRD line can reach, -2 for one it cannot.
		   The shift of a ray at a location is 1 +- v_los / c; the points
		   a wavelength gives to run from r[0] to r[2] of its bracket, and
		   both ends do not decrease with the shift, so the range at the
		   smallest shift to the one at the largest holds all of them.
		   v_los is fixed in a run. --                   -------------- */

	free(rh->solver->radiation.PRDrow);
	if (rh->solver->radiation.Jgas_fixed != NULL) freeMatrix(rh, (void **) rh->solver->radiation.Jgas_fixed);
	rh->solver->radiation.Jgas_fixed = NULL;
	rh->solver->radiation.NJgasFixed = 0;
	rh->solver->radiation.PRDrow     = (int *) malloc(rh->model->spectrum.Nspect * sizeof(int));
	if (rh->solver->radiation.PRDrow == NULL) return Fail(rh, RH_E_NOMEM, "initJgasRows", "Out of memory");
	for (mu = 0; mu < rh->model->rays.Nrays; mu++)
		for (k = 0; k < rh->atmos->Nspace; k++)
			vmax = MAX(vmax, fabs(rh->solver->radiation.v_los[mu][k]));
	moving   = (vmax != 0.0);
	shift_lo = 1.0 - vmax / CLIGHT;
	shift_hi = 1.0 + vmax / CLIGHT;

	reach = (char *) calloc(rh->model->spectrum.Nspect, 1);
	if (reach == NULL) return Fail(rh, RH_E_NOMEM, "initJgasRows", "Out of memory");
	if (moving) {
		for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
			if (isPRD[nspect]) continue;
			prdhBracket(rh, nspect, shift_lo, &lo);
			prdhBracket(rh, nspect, shift_hi, &hi);
			for (n = lo.r[0]; n < hi.r[2]; n++) reach[n] = TRUE;
		}
	}
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		if (!isPRD[nspect])
			rh->solver->radiation.PRDrow[nspect] = -1;
		else
			rh->solver->radiation.PRDrow[nspect] = reach[nspect] ? Nrows++ : -2;
	}
	free(reach);
	if (Nrows > 0) RH_TRY(allocMatrixDouble(rh, Nrows, rh->atmos->Nspace, &rh->solver->radiation.Jgas_fixed));
	rh->solver->radiation.NJgasFixed = Nrows;
	return RH_OK;
}

static rh_status jgasRow(RHState *rh, int src, int row, double **jrow)
{
	if (rh->solver->radiation.Jgas_fixed != NULL && rh->solver->radiation.PRDrow[src] == -1 && rh->solver->radiation.PRDrow[row] != -1) {
		if (rh->solver->radiation.PRDrow[row] == -2) {

			/* --- Called by worker threads, never with a lock held.
				   Only a floating-point edge in the shift could reach
				   it (an invariant of low confidence) -- -------- */

			return Fail(rh, RH_E_NUMERIC, "jgasRow",
						"Wavelength %d (%g nm) without PRD line gives to wavelength %d (%g nm) "
						"with PRD line, which the reach computed at the start excludes",
						src, rh->model->spectrum.lambda[src], row, rh->model->spectrum.lambda[row]);
		}
		*jrow = rh->solver->radiation.Jgas_fixed[rh->solver->radiation.PRDrow[row]];
		return RH_OK;
	}
	*jrow = rh->solver->radiation.Jgas[row];
	return RH_OK;
}

void beginJgas(RHState *rh, bool_t redistribute)
{
	int    nspect;
	size_t n = (size_t) rh->model->spectrum.Nspect * rh->atmos->Nspace;

	/* --- Before a formal solution of all wavelengths (redistribute ==
		   FALSE) Jgas and Jgas_fixed start at zero; before one of the PRD
		   wavelengths only, the rows of Jgas of the PRD wavelengths that
		   have one in Jgas_fixed start from it --       -------------- */

	memset(rh->solver->radiation.Jgas[0], 0, n * sizeof(double));
	if (rh->solver->radiation.Jgas_fixed == NULL) return;
	if (!redistribute) {
		memset(rh->solver->radiation.Jgas_fixed[0], 0, (size_t) rh->solver->radiation.NJgasFixed * rh->atmos->Nspace * sizeof(double));
		return;
	}
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++)
		if (rh->solver->radiation.PRDrow[nspect] >= 0)
			memcpy(rh->solver->radiation.Jgas[nspect], rh->solver->radiation.Jgas_fixed[rh->solver->radiation.PRDrow[nspect]],
				   rh->atmos->Nspace * sizeof(double));
}

void endJgas(RHState *rh, bool_t redistribute)
{
	int nspect, k;

	/* --- After a full solution add the part of the wavelengths without
		   PRD line to the rows of the PRD wavelengths --  -------------- */

	if (rh->solver->radiation.Jgas_fixed == NULL || redistribute) return;
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		if (rh->solver->radiation.PRDrow[nspect] < 0) continue;
		for (k = 0; k < rh->atmos->Nspace; k++)
			rh->solver->radiation.Jgas[nspect][k] += rh->solver->radiation.Jgas_fixed[rh->solver->radiation.PRDrow[nspect]][k];
	}
}

static void addJgas(RHState *rh, double *row, int nspect, int k, double value)
{
	pthread_mutex_lock(&rh->solver->radiation.Jgas_lock[nspect]);
	row[k] += value;
	pthread_mutex_unlock(&rh->solver->radiation.Jgas_lock[nspect]);
}

rh_status addJgasRow(RHState *rh, int nspect, double wmu, double *I)
{
	int     k;
	double *row;

	RH_TRY(jgasRow(rh, nspect, nspect, &row));
	pthread_mutex_lock(&rh->solver->radiation.Jgas_lock[nspect]);
	for (k = 0; k < rh->atmos->Nspace; k++) row[k] += wmu * I[k];
	pthread_mutex_unlock(&rh->solver->radiation.Jgas_lock[nspect]);
	return RH_OK;
}
/* ------- end ---------------------------- addJgas.c --------------- */

/* ------- begin -------------------------- prdhIndex.c ------------- */

long prdhIndex(RHState *rh, int nspect, int mu, int to_obs, int k)
{
	/* --- Index of (wavelength, ray, direction, location) in the hybrid
		   PRD table spectrum.nc, in long arithmetic: the table has
		   2 Nrays Nspect Nspace entries (B-32) --         -------------- */

	return (((long) nspect * rh->model->rays.Nrays + mu) * 2 + to_obs) * rh->atmos->Nspace + k;
}
/* ------- end ---------------------------- prdhIndex.c ------------- */

/* ------- begin -------------------------- addJgasRay.c ------------ */

/* --- Grid points (a range per location) and weights of one ray: from
	   the table spectrum.nc, iprdh and cprdh, or, with PRDH_LIMIT_MEM,
	   from prdhBracket and prdhWeight, which the table holds (P-17) -- */

static inline long jgasFirst(RHState *rh, const PRDhBracket *br, long lamuk0, int k)
{
	if (rh->options->input.prdh_limit_mem) return br[k].r[0];
	return (lamuk0 + k == 0) ? 0 : rh->solver->radiation.nc[lamuk0 + k - 1];
}

static inline long jgasLast(RHState *rh, const PRDhBracket *br, long lamuk0, int k)
{
	if (rh->options->input.prdh_limit_mem) return br[k].r[2];
	return rh->solver->radiation.nc[lamuk0 + k];
}

static inline void jgasPoint(RHState *rh, const PRDhBracket *br, int k, long n, int *idx, double *w)
{
	/* --- n runs from jgasFirst to jgasLast: a grid index with
		   PRDH_LIMIT_MEM, a position in the table otherwise -- ---- */

	if (rh->options->input.prdh_limit_mem) {
		*idx = (int) n;
		*w   = prdhWeight(rh, &br[k], n);
	} else {
		*idx = rh->solver->radiation.iprdh[n];
		*w   = rh->solver->radiation.cprdh[n];
	}
}

rh_status addJgasRay(RHState *rh, int nt, int nspect, int mu, int to_obs, double wmu, double *I)
{
	/* --- Add the intensity I of ray (nspect, mu, to_obs) to Jgas.
		   With and without PRDH_LIMIT_MEM the same points get the same
		   weights, added in the same order --           -------------- */

	int          Nspace = rh->atmos->Nspace, k, row, imin, imax, Nrow, idx;
	long int     lamuk0 = 0, n, n0, n1;
	double      *buf, *jrow, w;
	rh_status    status;
	JgasWork    *jw = &rh->solver->radiation.Jgas_work[nt]; /* this thread's slot (jgasWorkReserve) */
	PRDhBracket *br = NULL;

	RH_ASSERT(rh, nt >= 0 && nt < rh->solver->radiation.NJgasWork, "addJgasRay", "no Jgas workspace for the thread");

	if (rh->options->input.prdh_limit_mem) {
		if (jw->brN < Nspace) {
			free(jw->br);
			jw->br = malloc(Nspace * sizeof(PRDhBracket));
			if (jw->br == NULL) {
				jw->brN = 0;
				return Fail(rh, RH_E_NOMEM, "addJgasRay", "Out of memory");
			}
			jw->brN = Nspace;
		}
		br = (PRDhBracket *) jw->br;
		for (k = 0; k < Nspace; k++)
			prdhBracket(rh, nspect, prdhShift(rh, mu, to_obs, k), &br[k]);
	} else
		lamuk0 = prdhIndex(rh, nspect, mu, to_obs, 0);

	imin = INT_MAX;
	imax = -1;
	for (k = 0; k < Nspace; k++) {
		n0 = jgasFirst(rh, br, lamuk0, k);
		n1 = jgasLast(rh, br, lamuk0, k);
		for (n = n0; n < n1; n++) {
			jgasPoint(rh, br, k, n, &idx, &w);
			if (idx < imin) imin = idx;
			if (idx > imax) imax = idx;
		}
	}
	if (imax < 0) return RH_OK;
	Nrow = imax - imin + 1;

	/* --- A band wider than JGAS_MAXROWS (not seen in practice: the
		   widest in the test cases has 34 rows) is added point by
		   point, to bound the buffer --                 -------------- */

	if (Nrow > JGAS_MAXROWS) {

		/* --- The target row of each index is resolved on first use -- */

		double **rowp = (double **) callocOrAbort(Nrow, sizeof(double *));

		for (k = 0; k < Nspace; k++) {
			n1 = jgasLast(rh, br, lamuk0, k);
			for (n = jgasFirst(rh, br, lamuk0, k); n < n1; n++) {
				jgasPoint(rh, br, k, n, &idx, &w);
				if (rowp[idx - imin] == NULL) {
					status = jgasRow(rh, nspect, idx, &rowp[idx - imin]);
					if (status != RH_OK) {
						free(rowp);
						return status;
					}
				}
				addJgas(rh, rowp[idx - imin], idx, k, wmu * w * I[k]);
			}
		}
		free(rowp);
		return RH_OK;
	}

	/* --- The buffer holds Nrow rows of Nspace doubles: it is regrown when
		   either grows, keeping the larger of each. A thread that outlives
		   a solve (one thread) keeps it for a larger atmosphere (B-124) -- */

	if (Nrow > jw->rows || Nspace > jw->space) {
		int rows  = MAX(Nrow, jw->rows);
		int space = MAX(Nspace, jw->space);

		free(jw->buf);
		free(jw->used);
		jw->buf   = NULL;
		jw->used  = NULL;
		jw->rows  = 0;
		jw->space = 0;
		RH_TRY(RH_MALLOC(rh, jw->buf, (size_t) rows * space));
		jw->used = (char *) malloc(rows);
		if (jw->used == NULL) {
			free(jw->buf);
			jw->buf = NULL;
			return Fail(rh, RH_E_NOMEM, "addJgasRay", "Out of memory");
		}
		jw->rows  = rows;
		jw->space = space;
	}
	memset(jw->used, 0, Nrow);

	for (k = 0; k < Nspace; k++) {
		n1 = jgasLast(rh, br, lamuk0, k);
		for (n = jgasFirst(rh, br, lamuk0, k); n < n1; n++) {
			jgasPoint(rh, br, k, n, &idx, &w);
			row = idx - imin;
			if (!jw->used[row]) {

				/* --- Zero a row when the ray first reaches it -- ---- */

				memset(jw->buf + (size_t) row * Nspace, 0, Nspace * sizeof(double));
				jw->used[row] = 1;
			}
			jw->buf[(size_t) row * Nspace + k] += wmu * w * I[k];
		}
	}
	for (row = 0; row < Nrow; row++) {
		if (!jw->used[row]) continue;
		buf = jw->buf + (size_t) row * Nspace;

		RH_TRY(jgasRow(rh, nspect, imin + row, &jrow));
		pthread_mutex_lock(&rh->solver->radiation.Jgas_lock[imin + row]);
		for (k = 0; k < Nspace; k++) jrow[k] += buf[k];
		pthread_mutex_unlock(&rh->solver->radiation.Jgas_lock[imin + row]);
	}
	return RH_OK;
}
/* ------- end ---------------------------- addJgasRay.c ------------ */
