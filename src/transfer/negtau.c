/* ------- file: -------------------------- negtau.c ----------------

	   Detector for negative total opacity in the formal solution (N-40),
	   see negtau.h.
	   --                                              -------------- */

#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "negtau.h"
#include "bezier.h"
#include "state.h"

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- negTauRun.c ------------- */

double negTauRun(int Ninterval, const double *dtau, int *kfirst, int *klast)
{
	register int k;

	int    start = 0;
	double run = 0.0, runmin = 0.0;

	/* --- The most negative sum of dtau over a contiguous stretch of
		   intervals (Kadane's minimum-subarray sum), and its first and
		   last interval (-1 if no interval is negative). Interval k lies
		   between points k and k + 1. The intensity along the ray grows
		   by exp(-dtau) per interval, so this sum, not a run of
		   negative intervals only, sets how far it can grow: a zero or
		   slightly positive interval between negative ones does not
		   stop the growth --                            -------------- */

	*kfirst = *klast = -1;
	for (k = 0; k < Ninterval; k++) {
		if (k == 0 || run > 0.0) { /* a positive sum only adds */
			run   = dtau[k];
			start = k;
		} else
			run += dtau[k];
		if (run < runmin) {
			runmin  = run;
			*kfirst = start;
			*klast  = k;
		}
	}
	return runmin;
}
/* ------- end ---------------------------- negTauRun.c ------------- */

/* ------- begin -------------------------- negTauCheck.c ----------- */

bool_t negTauCheck(RHState *rh, int nspect, int mu, int to_obs, int Ninterval,
				   const double *dtau, long column)
{
	int    kfirst, klast;
	double tau = negTauRun(Ninterval, dtau, &kfirst, &klast);

	/* --- dtau[k] is the optical depth of interval k along ray mu;
		   to_obs is the direction (-1: none, for an angle-independent
		   check) and column the column in 2-D and 3-D (-1 in 1-D).
		   Records a stretch below NEG_TAU_LIMIT and
		   returns TRUE for it --                        -------------- */

	if (!(tau < NEG_TAU_LIMIT)) return FALSE;

	pthread_mutex_lock(&rh->solver->negtau.lock);
	if (!rh->solver->negtau.detected.found || tau < rh->solver->negtau.detected.tau) {
		rh->solver->negtau.detected.found  = TRUE;
		rh->solver->negtau.detected.nspect = nspect;
		rh->solver->negtau.detected.mu     = mu;
		rh->solver->negtau.detected.to_obs = to_obs;
		rh->solver->negtau.detected.kfirst = kfirst;
		rh->solver->negtau.detected.klast  = klast;
		rh->solver->negtau.detected.column = column;
		rh->solver->negtau.detected.tau    = tau;
	}
	pthread_mutex_unlock(&rh->solver->negtau.lock);

	return TRUE;
}
/* ------- end ---------------------------- negTauCheck.c ----------- */

/* ------- begin -------------------------- negTauIntervals.c ------- */

/* --- chi, the path length and the derivative of chi along increasing
	   k in column c: the Steffen derivative at the inner points, the
	   secant at the two ends (the 1-D Bezier solvers) -- ---------- */

static double colChi(const double *chi, long Ncol, long c, int k)
{
	return chi[(long) k * Ncol + c];
}

static double colH(const double *z, int k)
{
	return fabs(z[k] - z[k + 1]);
}

static double colDeriv(const double *chi, const double *z, int Nz, long Ncol, long c,
					   int k)
{
	if (k == 0) return (colChi(chi, Ncol, c, 1) - colChi(chi, Ncol, c, 0)) / colH(z, 0);
	if (k == Nz - 1)
		return (colChi(chi, Ncol, c, Nz - 1) - colChi(chi, Ncol, c, Nz - 2)) /
			   colH(z, Nz - 2);
	return cent_deriv(colH(z, k - 1), colH(z, k), colChi(chi, Ncol, c, k - 1),
					  colChi(chi, Ncol, c, k), colChi(chi, Ncol, c, k + 1));
}

void negTauIntervals(enum negtau_quadrature quad, int Nz, long Ncol, long c,
					 const double *chi, const double *z, double muz, double *dtau)
{
	register int k;

	double h, x0, x1, d0, d1, up, down;

	/* --- The optical depths dtau[0 .. Nz - 2] of the intervals of
		   column c, chi[k * Ncol + c] at height z[k], along a ray with
		   cosine muz, integrated as quad says (negtau.h). The cubic
		   does not depend on the direction of the ray; the quadratic
		   does, and is taken both ways. A Steffen derivative is
		   homogeneous in the path lengths, so they are taken along the
		   vertical and the result is scaled by 1 / muz -- ---------- */

	for (k = 0; k < Nz - 1; k++) {
		h  = colH(z, k);
		x0 = colChi(chi, Ncol, c, k);
		x1 = colChi(chi, Ncol, c, k + 1);

		switch (quad) {
		case NEGTAU_BEZIER3_1D:
			d0      = colDeriv(chi, z, Nz, Ncol, c, k);
			d1      = colDeriv(chi, z, Nz, Ncol, c, k + 1);
			dtau[k] = 0.25 * h * (2.0 * (x0 + x1) + h / 3.0 * (d0 - d1));
			break;

		case NEGTAU_BEZIER_SC:
			/* --- Along increasing k the local (downwind) point is
				   k + 1, along decreasing k it is k; at the end of the
				   ray the trapezoid --              -------------- */

			up = down = 0.5 * h * (x0 + x1);
			if (k + 1 < Nz - 1) {
				d1 = colDeriv(chi, z, Nz, Ncol, c, k + 1);
				up = h * (0.5 * (x0 + x1) + (x1 - x0) / 6.0 - h * d1 / 6.0);
			}
			if (k > 0) {
				d0   = colDeriv(chi, z, Nz, Ncol, c, k);
				down = h * (0.5 * (x0 + x1) + (x0 - x1) / 6.0 + h * d0 / 6.0);
			}
			dtau[k] = fmin(up, down);
			break;

		default:
			dtau[k] = 0.5 * h * (x0 + x1);
		}
		dtau[k] /= muz;
	}
}
/* ------- end ---------------------------- negTauIntervals.c ------- */

/* ------- begin -------------------------- negTauColumns.c --------- */

rh_status negTauColumns(RHState *rh, int nspect, int mu, int to_obs, int Nz, long Ncol,
						const double *chi, const double *z, double muz,
						enum negtau_quadrature quad, bool_t *negative)
{
	register long c, n;
	register int  k;

	int     kf, kl;
	long    cmin = -1;
	double *dtau = NULL, tau, taumin = 0.0;

	/* --- *negative is TRUE where a stretch below NEG_TAU_LIMIT was
		   recorded. Plane-parallel geometries: chi[k * Ncol + c] at height z[k]
		   in column c (1-D: Ncol = 1). Each column is
		   checked along the vertical scaled by 1 / muz. A ray in 2-D or
		   3-D crosses columns, but the threshold is more than ten times
		   short of an overflow, and a bound over all columns (each
		   interval in the column where it is most negative) could stop
		   a run that would finish. The intervals are integrated as
		   the caller's formal solver does (quad, B-68). Nothing to do
		   where no total opacity is negative, the common case: one
		   pass over chi (the Bezier curves keep their control points
		   between the values at the ends, so they are not negative
		   either, Q-34) --                              -------------- */

	for (n = 0; n < Nz * Ncol; n++)
		if (chi[n] < 0.0) break;
	*negative = FALSE;
	if (n == Nz * Ncol) return RH_OK;

	RH_TRY(RH_MALLOC(rh, dtau, Nz - 1));
	for (c = 0; c < Ncol; c++) {
		for (k = 0; k < Nz; k++)
			if (chi[k * Ncol + c] < 0.0) break;
		if (k == Nz) continue;

		negTauIntervals(quad, Nz, Ncol, c, chi, z, muz, dtau);
		tau = negTauRun(Nz - 1, dtau, &kf, &kl);
		if (tau < taumin) {
			taumin = tau;
			cmin   = c;
		}
	}
	if (!(taumin < NEG_TAU_LIMIT)) {
		free(dtau);
		return RH_OK;
	}
	negTauIntervals(quad, Nz, Ncol, cmin, chi, z, muz, dtau);
	negTauCheck(rh, nspect, mu, to_obs, Nz - 1, dtau, (Ncol > 1) ? cmin : -1);
	free(dtau);

	*negative = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- negTauColumns.c --------- */

/* ------- begin -------------------------- negTauTrial.c ----------- */

void negTauTrial(RHState *rh, bool_t is_trial)
{
	/* --- Called by the solvers around G_eval at a trial point, from
		   the main thread between sweeps --             -------------- */

	rh->solver->negtau.trial = is_trial;
}
/* ------- end ---------------------------- negTauTrial.c ----------- */

/* ------- begin -------------------------- negTauInTrial.c --------- */

bool_t negTauInTrial(RHState *rh)
{
	return rh->solver->negtau.trial;
}
/* ------- end ---------------------------- negTauInTrial.c --------- */

/* ------- begin -------------------------- negTauInvalid.c --------- */

void negTauInvalid(RHState *rh, const char *message)
{
	/* --- Marks the trial point invalid, like a detection: negTauFound
		   is TRUE until the next negTauReset and negTauMessage gives
		   this message (the first one, unless an opacity detection
		   came first). Only during a trial, from the main thread;
		   the callers check negTauInTrial first --       -------------- */

	RH_ASSERT(rh, rh->solver->negtau.trial, "negTauInvalid",
			  "called outside a trial evaluation of G (programming error)");
	pthread_mutex_lock(&rh->solver->negtau.lock);
	if (!rh->solver->negtau.invalid) {
		rh->solver->negtau.invalid = TRUE;
		snprintf(rh->solver->negtau.invalidMessage, sizeof(rh->solver->negtau.invalidMessage), "%s", message);
	}
	pthread_mutex_unlock(&rh->solver->negtau.lock);
}
/* ------- end ---------------------------- negTauInvalid.c --------- */

/* ------- begin -------------------------- negTauFound.c ----------- */

bool_t negTauFound(RHState *rh)
{
	bool_t found;

	/* --- Also read by the threads of solveSpectrum, to skip the
		   wavelengths left once one has been found --   -------------- */

	pthread_mutex_lock(&rh->solver->negtau.lock);
	found = rh->solver->negtau.detected.found || rh->solver->negtau.invalid;
	pthread_mutex_unlock(&rh->solver->negtau.lock);

	return found;
}
/* ------- end ---------------------------- negTauFound.c ----------- */

/* ------- begin -------------------------- negTauReset.c ----------- */

void negTauReset(RHState *rh)
{
	rh->solver->negtau.detected.found = FALSE;
	rh->solver->negtau.detected.tau   = 0.0;
	rh->solver->negtau.invalid        = FALSE;
}
/* ------- end ---------------------------- negTauReset.c ----------- */

/* ------- begin -------------------------- negTauMessage.c --------- */

void negTauMessage(RHState *rh, char *message, size_t size)
{
	char where[64];

	if (!rh->solver->negtau.detected.found && rh->solver->negtau.invalid) {
		snprintf(message, size, "%s", rh->solver->negtau.invalidMessage);
		return;
	}
	if (rh->solver->negtau.detected.column >= 0)
		snprintf(where, sizeof(where), ", column %ld", rh->solver->negtau.detected.column);
	else
		where[0] = '\0';

	snprintf(message, size,
			 "negative total opacity at lambda = %.6f nm (wavelength %d),"
			 " ray %d%s: optical depth %.4g between depth points %d and %d%s"
			 " (limit %g)",
			 rh->model->spectrum.lambda[rh->solver->negtau.detected.nspect], rh->solver->negtau.detected.nspect, rh->solver->negtau.detected.mu,
			 (rh->solver->negtau.detected.to_obs < 0) ? "" : (rh->solver->negtau.detected.to_obs) ? " upward"
																								  : " downward",
			 rh->solver->negtau.detected.tau,
			 rh->solver->negtau.detected.kfirst, rh->solver->negtau.detected.klast + 1, where, NEG_TAU_LIMIT);
}
/* ------- end ---------------------------- negTauMessage.c --------- */

/* ------- begin -------------------------- negTauStop.c ------------ */

rh_status negTauStop(RHState *rh)
{
	const char routineName[] = "negTauStop";
	char       what[256];

	/* --- Called by solveSpectrum after its threads have joined: fails
		   with RH_E_TRIAL (the iterate is invalid, and no solver can
		   reject it) unless a solver is evaluating a trial point. The
		   detection is reset when it fails --         -------------- */

	if (!rh->solver->negtau.detected.found || rh->solver->negtau.trial) return RH_OK; /* (invalid only in a trial) */

	negTauMessage(rh, what, sizeof(what));
	negTauReset(rh);
	return Fail(rh, RH_E_TRIAL, routineName, "\n  %s.\n  The formal solution would overflow there. A negative"
											 " total opacity\n  comes from a strong inverted line (population"
											 " inversion) in\n  the current populations (SOLVER.md, trap 5)",
				what);
}
/* ------- end ---------------------------- negTauStop.c ------------ */
