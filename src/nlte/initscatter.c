/* ------- file: -------------------------- initscatter.c -----------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 13:35:29 2024 --

	   --------------------------                      ----------RH-- */

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "accelerate.h"
#include "error.h"
#include "statistics.h"
#include "inputs.h"
#include "bgscatter.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- initScatter.c ----------- */

rh_status initScatter(RHState *rh)
{
	const char   routineName[] = "initScatter";
	register int n, kr, niter;

	double      dJmax;
	Atom       *atom;
	AtomicLine *line;

	/* --- Fill the radiative rates from previous solution if
		   PRD lines are present --                      -------------- */

	if (rh->model->NPRDactive > 0 && rh->options->input.startJ == OLD_J) {
		for (n = 0; n < rh->model->Natom; n++) {
			atom = &rh->model->atoms[n];
			if (atom->active) {
				if (radrateRestartNeeded(rh, atom)) RH_TRY(restoreRadRate(rh, atom)); /* read by the program (Q-77 b) */
				for (kr = 0; kr < atom->Nline; kr++) {
					line = atom->line + kr;
					if (line->PRD) {
						if (rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
							RH_TRY(PRDAngleScatter(rh, line));
						else
							RH_TRY(PRDScatter(rh, line));
					}
				}
			}
		}
	}
	/* --- Whether the background scattering is iterated at each
		   wavelength (N-51) --                         -------------- */

	RH_TRY(bgScatterSetup(rh));

	/* --- Iterate the scattering in the background. Only iterate
		   when we are also planning to do main iterations -- --------- */

	if (rh->solver->radiation.updateJ) {
		Message(rh, " %s: Lambda iterating background scattering...\n\n",
				routineName);

		niter = 0;
		while (rh->options->input.NmaxIter && niter < rh->options->input.NmaxScatter) {
			RH_TRY(solveSpectrum(rh, FALSE, FALSE, &dJmax));
			if (dJmax < rh->options->input.iterLimit) break;
			niter++;
		}
	}
	RH_TRY(stageTimer(rh, 2, STAGE_POLL, "Initial solution"));
	return RH_OK;
}
/* ------- end ---------------------------- initScatter.c ----------- */
