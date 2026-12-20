/* ------- file: -------------------------- gchecks.c ---------------

	   Acceptance checks of the map G (docs/SOLVER.md, S-2), run by
	   the gcheck programs of each geometry.

	   --------------------------                      ----------RH-- */

/* --- After the usual setup a gcheck program iterates x <- G(x)
	   Nsteps times from the starting state x0 (plain G, no Ng), calls
	   the end point x_a, and the state lag steps earlier x_b. Then:

	   twice     G(x_a) twice: the two results must be bit-identical.
	   history   G(x_b), then G(x_a) again: must equal the first G(x_a)
				 bit for bit (state that G keeps from one call to the
				 next shows up here, also if it is consistent along the
				 plain iteration path).
	   ecnoise   (with --ecnoise H) the noise delta of every component
				 of G at x_a, with ECnoise (More & Wild 2011, SIAM J.
				 Sci. Comput. 33, 1292): G at x_a + i H p, i = -M/2..M/2
				 (M = --necn, default 8), p random with |p_k| <= |x_a,k|
				 (a relative step). Reported per block of x, relative to
				 |G_k|: max and RMS over the components where noise was
				 detected, and how many were not (H too small: all
				 values equal; H too large: no consistent level).
	   fd        (with --fd) finite-difference Jacobian products
				 D(eps) = (G(x_a + eps v) - G(x_a)) / eps for eps =
				 F ... F 1e-11 (F = --fdmax, default 0.1), v random
				 with |v_k| <= |x_a,k|. Independent relative steps of
				 the populations can invert closely spaced levels (H_20
				 Rydberg levels), which gives negative line opacity
				 and stops the formal solver: lower --fdmax then.
	   --perturb NAME restricts the ECnoise and FD directions to the
	   blocks of x whose name starts with NAME (e.g. "ne").
				 Reported per block: |D(eps) - D(10 eps)| / |D(eps)|
				 (2-norms). It falls as O(eps) while truncation
				 dominates and rises as O(delta/eps) where noise does.

	   Output lines start with "gcheck:". Nothing is written to the
	   output files of RH.
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "error.h"
#include "statistics.h"
#include "solver.h"
#include "state.h"

/* --- Global variables --                             -------------- */

#define GCHECK_SEED_P 12345u
#define GCHECK_SEED_V 54321u
#define NEPS          12

/* ------- begin -------------------------- randomDirection.c ------- */

static void randomDirection(const double *x, double *p, long N,
							unsigned int seed)
{
	register long k;

	/* --- p_k = r_k |x_k| with r_k uniform in [-1, 1], from a fixed
		   seed (a small LCG, so that it does not depend on the C
		   library) --                                   -------------- */

	for (k = 0; k < N; k++) {
		seed = 1664525u * seed + 1013904223u;
		p[k] = (2.0 * (seed / 4294967296.0) - 1.0) * fabs(x[k]);
	}
}
/* ------- end ---------------------------- randomDirection.c ------- */

/* ------- begin -------------------------- restrictDirection.c ----- */

static void restrictDirection(RHState *rh, double *p, const char *prefix)
{
	register long k;
	register int  n;

	long off;

	/* --- With --perturb NAME: zero the direction outside the blocks
		   whose name starts with NAME (e.g. "ne", "populations",
		   "populations CA", "rho", "J") --              -------------- */

	if (prefix == NULL) return;
	for (n = 0, off = 0; n < stateNblocks(rh); off += stateBlockSize(rh, n), n++) {
		if (strncmp(stateBlockName(rh, n), prefix, strlen(prefix)))
			for (k = off; k < off + stateBlockSize(rh, n); k++) p[k] = 0.0;
	}
}
/* ------- end ---------------------------- restrictDirection.c ----- */

/* ------- begin -------------------------- compare.c --------------- */

static void compare(RHState *rh, const char *what, const double *a, const double *b,
					long N)
{
	register long k;

	long   Ndiff = 0;
	double dmax  = 0.0;

	for (k = 0; k < N; k++) {
		if (memcmp(a + k, b + k, sizeof(double))) {
			Ndiff++;
			if (a[k] != 0.0) dmax = MAX(dmax, fabs((b[k] - a[k]) / a[k]));
		}
	}
	if (Ndiff == 0)
		Message(rh, "gcheck: %-8s bit-identical (%ld values)\n",
				what, N);
	else
		Message(rh, "gcheck: %-8s DIFFERS: %ld of %ld values,"
					" max relative difference %.3E\n",
				what, Ndiff, N, dmax);
}
/* ------- end ---------------------------- compare.c --------------- */

/* ------- begin -------------------------- ecnoise.c --------------- */

static int ecnoise(int nf, double *f, double *fnoise)
{
	register int i, j;

	int    k, dsgn[64];
	double level[64], gamma = 1.0, fmin, fmax, emin, emax, sum;

	/* --- ECnoise of More & Wild (2011) for nf equally spaced values
		   f (overwritten). Returns 1 (noise detected, *fnoise), 2 (no
		   noise: step too small) or 3 (step too large) -- --------- */

	*fnoise = 0.0;
	fmin = fmax = f[0];
	for (i = 1; i < nf; i++) {
		fmin = MIN(fmin, f[i]);
		fmax = MAX(fmax, f[i]);
	}
	if (fmax == fmin) return 2;
	if ((fmax - fmin) / MAX(fabs(fmax), fabs(fmin)) > 0.1) return 3;

	for (j = 1; j < nf; j++) {
		for (i = 0; i < nf - j; i++) f[i] = f[i + 1] - f[i];

		gamma *= 0.5 * ((double) j / (2.0 * j - 1.0));
		emin = emax = f[0];
		sum         = 0.0;
		for (i = 0; i < nf - j; i++) {
			sum += f[i] * f[i];
			emin = MIN(emin, f[i]);
			emax = MAX(emax, f[i]);
		}
		level[j - 1] = sqrt(gamma * sum / (nf - j));
		dsgn[j - 1]  = (emin * emax < 0.0);
	}
	for (k = 0; k < nf - 3; k++) {
		emin = MIN(MIN(level[k], level[k + 1]), level[k + 2]);
		emax = MAX(MAX(level[k], level[k + 1]), level[k + 2]);
		if (emax <= 4.0 * emin && dsgn[k]) {
			*fnoise = level[k];
			return 1;
		}
	}
	return 3;
}
/* ------- end ---------------------------- ecnoise.c --------------- */

/* ------- begin -------------------------- gcheckRun.c ------------- */

rh_status gcheckRun(RHState *rh, const GCheckOptions *opt)
{
	register long k;
	register int  n, i;

	int       Nb, nf, inform, Nnoise, Nsmall, Nlarge, ne;
	long      N, off;
	bool_t    valid;
	double   *x = NULL, *xb = NULL, *y1 = NULL, *y2 = NULL, fn, rel, nmax, nsum, t_start, eps, num, den, dmax;
	double   *p = NULL, **f = NULL, *col = NULL, *D[2] = {NULL, NULL};
	rh_status status = RH_OK;

	N = 0;
	RH_TRY_GOTO(status, freeVectors, stateInit(rh, &N));
	Nb = stateNblocks(rh);
	RH_TRY_GOTO(status, freeVectors, RH_MALLOC(rh, x, N));
	RH_TRY_GOTO(status, freeVectors, RH_MALLOC(rh, xb, N));
	RH_TRY_GOTO(status, freeVectors, RH_MALLOC(rh, y1, N));
	RH_TRY_GOTO(status, freeVectors, RH_MALLOC(rh, y2, N));

	Message(rh, "\ngcheck: state vector of %ld values in %d blocks:",
			N, Nb);
	for (n = 0; n < Nb; n++) {
		Message(rh, " %s (%ld)%s", stateBlockName(rh, n),
				stateBlockSize(rh, n), (n < Nb - 1) ? "," : "\n");
	}
	Message(rh, "gcheck: %d steps of plain G from x0, x_b = %d steps"
				" before the end; PRD sub-iterations per G: %d;"
				" threads: %d\n",
			opt->Nsteps, opt->lag,
			(rh->model->NPRDactive > 0) ? rh->options->input.PRD_NmaxIter : 0, rh->run.Nthreads);

	/* --- Iterate plain G to x_a, keep x_b --          -------------- */

	/* --- G evaluated without Iterate: the rate matrices of a solve -- */

	RH_TRY_GOTO(status, cleanup, solverGammaAlloc(rh));
	stateGather(rh, x);
	t_start = wallClock();
	for (i = 1; i <= opt->Nsteps; i++) {
		if (i == opt->Nsteps - opt->lag + 1) memcpy(xb, x, N * sizeof(double));
		RH_TRY_GOTO(status, cleanup, G_eval(rh, x, x, &valid));
	}

	/* --- Twice and history --                         -------------- */

	RH_TRY_GOTO(status, cleanup, G_eval(rh, x, y1, &valid));
	RH_TRY_GOTO(status, cleanup, G_eval(rh, x, y2, &valid));
	compare(rh, "twice", y1, y2, N);
	RH_TRY_GOTO(status, cleanup, G_eval(rh, xb, y2, &valid));
	RH_TRY_GOTO(status, cleanup, G_eval(rh, x, y2, &valid));
	compare(rh, "history", y1, y2, N);

	for (n = 0, off = 0; n < Nb; off += stateBlockSize(rh, n), n++) {
		dmax = 0.0;
		for (k = off; k < off + stateBlockSize(rh, n); k++)
			if (y1[k]) dmax = MAX(dmax, fabs((y1[k] - x[k]) / y1[k]));
		Message(rh, "gcheck: at x_a, max |G(x_a) - x_a| / |G(x_a)|"
					" of %s = %.3E\n",
				stateBlockName(rh, n), dmax);
	}

	/* --- ECnoise --                                   -------------- */

	if (opt->hEcnoise > 0.0) {
		nf = opt->Necn + 1;
		RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, p, N));
		RH_TRY_GOTO(status, cleanup, allocMatrixDouble(rh, nf, N, &f));
		randomDirection(x, p, N, GCHECK_SEED_P);
		restrictDirection(rh, p, opt->perturb);
		for (i = 0; i < nf; i++) {
			for (k = 0; k < N; k++)
				y2[k] = x[k] + (i - opt->Necn / 2) * opt->hEcnoise * p[k];
			RH_TRY_GOTO(status, cleanup, G_eval(rh, y2, f[i], &valid));
		}
		RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, col, nf));
		Message(rh, "gcheck: ecnoise, %d points, relative step %.1E:"
					" per block max and RMS of delta / |G|, components"
					" with noise / step too small / too large\n",
				nf, opt->hEcnoise);
		for (n = 0, off = 0; n < Nb; off += stateBlockSize(rh, n), n++) {
			Nnoise = Nsmall = Nlarge = 0;
			nmax = nsum = 0.0;
			for (k = off; k < off + stateBlockSize(rh, n); k++) {
				for (i = 0; i < nf; i++) col[i] = f[i][k];
				inform = ecnoise(nf, col, &fn);
				if (inform == 1 && f[opt->Necn / 2][k] != 0.0) {
					rel  = fn / fabs(f[opt->Necn / 2][k]);
					nmax = MAX(nmax, rel);
					nsum += rel * rel;
					Nnoise++;
				} else if (inform == 2)
					Nsmall++;
				else if (inform == 3)
					Nlarge++;
			}
			Message(rh, "gcheck: ecnoise %-24s max %.3E  RMS %.3E"
						"  (%ld / %d / %d)\n",
					stateBlockName(rh, n), nmax,
					(Nnoise) ? sqrt(nsum / Nnoise) : 0.0, (long) Nnoise,
					Nsmall, Nlarge);
		}
		free(col);
		free(p);
		freeMatrix(rh, (void **) f);
		col = NULL;
		p   = NULL;
		f   = NULL;
	}

	/* --- Finite-difference Jacobian products --       -------------- */

	if (opt->fd) {
		RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, p, N));
		RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, D[0], N));
		RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, D[1], N));
		randomDirection(x, p, N, GCHECK_SEED_V);
		restrictDirection(rh, p, opt->perturb);
		Message(rh, "gcheck: fd, |D(eps) - D(10 eps)| / |D(eps)| per block\n");
		Message(rh, "gcheck: fd %8s", "eps");
		for (n = 0; n < Nb; n++) {
			Message(rh, " %16.16s", stateBlockName(rh, n));
		}
		Message(rh, "\n");
		for (ne = 0, eps = opt->fdmax; ne < NEPS; ne++, eps *= 0.1) {
			for (k = 0; k < N; k++) y2[k] = x[k] + eps * p[k];
			RH_TRY_GOTO(status, cleanup, G_eval(rh, y2, D[ne % 2], &valid));
			for (k = 0; k < N; k++) D[ne % 2][k] = (D[ne % 2][k] - y1[k]) / eps;
			if (ne == 0) continue;
			Message(rh, "gcheck: fd %8.1E", eps);
			for (n = 0, off = 0; n < Nb; off += stateBlockSize(rh, n), n++) {
				num = den = 0.0;
				for (k = off; k < off + stateBlockSize(rh, n); k++) {
					num += SQ(D[ne % 2][k] - D[(ne + 1) % 2][k]);
					den += SQ(D[ne % 2][k]);
				}
				Message(rh, " %16.3E", (den > 0.0) ? sqrt(num / den) : 0.0);
			}
			Message(rh, "\n");
		}
		free(p);
		free(D[0]);
		free(D[1]);
		p    = NULL;
		D[0] = NULL;
		D[1] = NULL;
	}
	if (opt->perturb) {
		Message(rh, "gcheck: ecnoise and fd directions restricted to"
					" blocks \"%s...\"\n",
				opt->perturb);
	}
	Message(rh, "gcheck: %ld evaluations of G, %.3f s per evaluation\n",
			G_count(rh), (wallClock() - t_start) / G_count(rh));

cleanup:
	solverGammaFree(rh);
	free(p);
	free(col);
	if (f != NULL) freeMatrix(rh, (void **) f);
	free(D[0]);
	free(D[1]);

freeVectors:
	free(x);
	free(xb);
	free(y1);
	free(y2);
	return status;
}
/* ------- end ---------------------------- gcheckRun.c ------------- */
