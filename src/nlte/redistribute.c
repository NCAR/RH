/* ------- file: -------------------------- redistribute.c ----------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Feb 26 16:40:54 2024 --

	   --------------------------                      ----------RH-- */

/* --- Administers iterations to redistribute intensity in PRD line while
	   keeping the population number fixed. --         -------------- */

#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "accelerate.h"
#include "error.h"
#include "inputs.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- PRDDamp.c --------------- */

/* --- Damped update of rho after PRDScatter or PRDAngleScatter
	   (N-38): rho <- old + PRD_DAMPING (rho - old), with old the N
	   values of rho before the scatter integral. Damped and undamped
	   sub-iterations have the same fixed points. Undamped, a
	   sub-iteration can flip the sign of the change of rho, and an
	   odd number of them carries the flip into the main iteration:
	   plain G on 2d_pert_h6_ca_mg with the Mg II atom of before B-44
	   ends in a period-2 cycle at 4e-6.

	   Returns the largest relative change of the undamped update,
	   max |rho - old| / |rho| over rho != 0 (the residual of the
	   sub-iteration, which the PRD_ITER_LIMIT test and the log use;
	   the damped step is PRD_DAMPING times it), or 0 without old --- */

double PRDDamp(RHState *rh, AtomicLine *line, const double *old, long N)
{
	const double w   = rh->options->input.PRD_damping;
	double      *rho = lineState(rh, line)->rho_prd[0], dmax = 0.0;

	if (!rh->solver->redistribute.dampingNoted) {
		Message(rh, " PRD sub-iterations: PRD_DAMPING = %g\n", w);
		rh->solver->redistribute.dampingNoted = TRUE;
	}
	if (old == NULL) return 0.0;
	for (long k = 0; k < N; k++) {
		if (rho[k]) dmax = MAX(dmax, fabs((rho[k] - old[k]) / rho[k]));
	}
	if (w != 1.0) {
		for (long k = 0; k < N; k++) rho[k] = old[k] + w * (rho[k] - old[k]);
	}
	return dmax;
}
/* ------- end ---------------------------- PRDDamp.c --------------- */

/* ------- begin -------------------------- Redistribute.c ---------- */

rh_status Redistribute(RHState *rh, int NmaxIter, double iterLimit)
{
	const char   routineName[] = "Redistribute";
	register int kr, nact;

	char        label[MAX_MESSAGE_LENGTH], status[MAX_MESSAGE_LENGTH];
	bool_t      quiet, accel, eval_operator, redistribute, valid;
	int         niter, Nlamu;
	long        NlamuL;
	double      drho, dres = 0.0, drhomax, drhomaxa, *old = NULL;
	Atom       *atom;
	AtomicLine *line;
	rh_status   result = RH_OK;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];

		/* --- Initialize structures for Ng acceleration PRD iteration -- */

		for (kr = 0; kr < atom->Nline; kr++) {
			line = &atom->line[kr];
			if (line->PRD && lineState(rh, line)->Ng_prd == NULL) {
				NlamuL = PRDRhoSize(rh, line);
				if (NlamuL > INT_MAX) {
					return Fail(rh, RH_E_INPUT, routineName, "PRD line %d -> %d: %ld values of rho, too many for"
															 " the Ng acceleration of the PRD iteration",
								line->j, line->i, NlamuL);
				}
				Nlamu = (int) NlamuL;

				lineState(rh, line)->Ng_prd = NgInit(rh, Nlamu, rh->options->input.PRD_Ngdelay,
													 rh->options->input.PRD_Ngorder, rh->options->input.PRD_Ngperiod,
													 lineState(rh, line)->rho_prd[0]);
			}
		}
	}
	/* --- Iterate over scattering integral while keeping populations
		   fixed --                                      -------------- */

	niter = 1;
	while (niter <= NmaxIter) {

		drhomaxa = 0.0;
		for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
			atom = rh->model->activeatoms[nact];

			drhomax = 0.0;
			for (kr = 0; kr < atom->Nline; kr++) {
				line = &atom->line[kr];
				if (line->PRD) {
					if (rh->options->input.PRD_damping != 1.0) {
						old = (double *) reallocOrAbort(old, (size_t) lineState(rh, line)->Ng_prd->N * sizeof(double));
						memcpy(old, lineState(rh, line)->rho_prd[0], (size_t) lineState(rh, line)->Ng_prd->N * sizeof(double));
					}
					if (rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
						RH_TRY_GOTO(result, cleanup, PRDAngleScatter(rh, line));
					else
						RH_TRY_GOTO(result, cleanup, PRDScatter(rh, line));
					dres = PRDDamp(rh, line, old, lineState(rh, line)->Ng_prd->N);

					/* --- Damped, the change of rho is PRD_DAMPING times
						   the residual; the log and the PRD_ITER_LIMIT
						   test use the residual (N-38) --  -------------- */

					RH_TRY_GOTO(result, cleanup, Accelerate(rh, lineState(rh, line)->Ng_prd, lineState(rh, line)->rho_prd[0], &accel));

					/* --- Fails if rho <= 0 or not finite (N-4). SOLVER =
						   NG has no trial evaluations, so valid = FALSE
						   would mean a call in a trial --  ------------- */

					RH_TRY_GOTO(result, cleanup, PRDRhoCheck(rh, atom, kr, &valid));
					if (!valid) {
						result = Fail(rh, RH_E_TRIAL, routineName,
									  "rho of a PRD line is invalid in a trial evaluation");
						goto cleanup;
					}
					snprintf(label, sizeof(label),
							 "  PRD: iter #%d, atom %s, line %d,",
							 lineState(rh, line)->Ng_prd->count - 1, atom->ID, kr);
					if (rh->options->input.PRD_damping == 1.0)
						drho = MaxChange(rh, lineState(rh, line)->Ng_prd, label, quiet = FALSE);
					else {
						/* --- After an accepted Ng step, its jump counts
							   too (code review) --          -------------- */

						drho = accel ? MAX(dres, MaxChange(rh, lineState(rh, line)->Ng_prd, label, quiet = TRUE))
									 : dres;
						fprintf(logFile(rh), "%s delta = %6.4E", label, drho);
					}
					Message(rh, "%s", NgStatus(lineState(rh, line)->Ng_prd, accel, status, sizeof(status)));

					drhomax = MAX(drho, drhomax);
				}
				drhomaxa = MAX(drhomax, drhomaxa);
			}
		}
		/* --- Solve transfer equation with fixed populations -- -------- */

		RH_TRY_GOTO(result, cleanup,
					solveSpectrum(rh, eval_operator = FALSE, redistribute = TRUE, NULL));

		if (drhomaxa < iterLimit) break;
		niter++;
	}
cleanup:
	free(old);
	return result;
}
/* ------- end ---------------------------- Redistribute.c ---------- */
