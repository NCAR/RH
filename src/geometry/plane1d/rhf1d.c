/* ------- file: -------------------------- rhf1d.c -----------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri May  1 08:25:50 2020 --

	   --------------------------                      ----------RH-- */

/* --- Main routine of 1D plane-parallel radiative transfer program.
	   MALI scheme formulated according to Rybicki & Hummer

  See: G. B. Rybicki and D. G. Hummer 1991, A&A 245, p. 171-181
	   G. B. Rybicki and D. G. Hummer 1992, A&A 263, p. 209-215

	   Formal solution is performed with Feautrier difference scheme
	   in static atmospheres, and with piecewise quadratic integration
	   in moving atmospheres.

	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "background.h"
#include "statistics.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

static Geometry       geometry_data;
static RHState        rh_state = RH_STATE_INIT(ONE_D_PLANE, &geometry_data);
static RHState *const rh       = &rh_state;

/* ------- begin -------------------------- rhf1d.c ----------------- */

int main(int argc, char *argv[])
{
	bool_t write_analyze_output, equilibria_only;
	int    niter, nact;
	double deltaJ;

	Atom     *atom;
	Molecule *molecule;

	/* --- Read input data and initialize --             -------------- */

	ExitOnError(rh, setOptions(rh, argc, argv, STATUS_RUN));
	getCPU(rh, 0, TIME_START, NULL);
	SetFPEtraps(rh);

	ExitOnError(rh, readInput(rh));
	if (rh->commandline.showkeywords) exit(EXIT_SUCCESS); /* the keyword table is printed */
	rh->spectrum.updateJ = TRUE;

	getCPU(rh, 1, TIME_START, NULL);
	ExitOnError(rh, readAbundance(rh, &rh->atmos));
	ExitOnError(rh, MULTIatmos(rh, &rh->atmos, rh->geometry));
	if (rh->atmos.Stokes) Bproject(rh);

	ExitOnError(rh, readAtomicModels(rh));
	ExitOnError(rh, readMolecularModels(rh));
	ExitOnError(rh, SortLambda(rh));

	ExitOnError(rh, getBoundary(rh, rh->geometry));

	ExitOnError(rh, Background(rh, write_analyze_output = TRUE, equilibria_only = FALSE));
	ExitOnError(rh, convertScales(rh, &rh->atmos, rh->geometry));

	ExitOnError(rh, getProfiles(rh));
	ExitOnError(rh, initSolution(rh));
	ExitOnError(rh, initScatter(rh));

	getCPU(rh, 1, TIME_POLL, "Total Initialize");

	/* --- Solve radiative transfer for active ingredients -- --------- */

	ExitOnError(rh, Iterate(rh, rh->input.NmaxIter, rh->input.iterLimit));

	/* --- If appropriate final solution(s) should be polarized -- ---- */

	ExitOnError(rh, adjustStokesMode(rh));

	niter = 0;
	while (niter < rh->input.NmaxScatter) {
		ExitOnError(rh, solveSpectrum(rh, FALSE, FALSE, &deltaJ));
		if (!rh->input.backgr_pol && deltaJ <= rh->input.iterLimit) break;

		niter++;
	}

	/* --- Write output files --                         -------------- */

	if (rh->atmos.hydrostatic) {
		rh->geometry->scale = COLUMN_MASS;
		ExitOnError(rh, convertScales(rh, &rh->atmos, rh->geometry));
	}
	getCPU(rh, 1, TIME_START, NULL);

	ExitOnError(rh, writeInput(rh));
	ExitOnError(rh, writeAtmos(rh, &rh->atmos));
	ExitOnError(rh, writeGeometry(rh, rh->geometry));
	ExitOnError(rh, writeSpectrum(rh, &rh->spectrum));
	ExitOnError(rh, writeFlux(rh, FLUX_DOT_OUT));

	for (nact = 0; nact < rh->atmos.Nactiveatom; nact++) {
		atom = rh->atmos.activeatoms[nact];

		ExitOnError(rh, writeAtom(rh, atom));
		ExitOnError(rh, writePopulations(rh, atom));
		ExitOnError(rh, writeRadRate(rh, atom));
		ExitOnError(rh, writeCollisionRate(rh, atom));
		ExitOnError(rh, writeDamping(rh, atom));
	}
	for (nact = 0; nact < rh->atmos.Nactivemol; nact++) {
		molecule = rh->atmos.activemols[nact];
		ExitOnError(rh, writeMolPops(rh, molecule));
	}

	ExitOnError(rh, writeOpacity(rh));

	getCPU(rh, 1, TIME_POLL, "Write output");
	printWork(rh);
	printTotalCPU(rh);

	{
		int status = ExitStatus(rh);

		/* --- Everything freed, as a client of the library would (Q-68) */

		freeRun(rh);
		freeGeometry(rh, rh->geometry);
		freeTables();
		return status;
	}
}
/* ------- end ---------------------------- rhf1d.c ----------------- */
