/* ------- file: -------------------------- rhsc3d.c ----------------

	   Version:       rh2.0, 3-D Cartesian, short characteristics
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri May  1 10:07:12 2020 --

	   --------------------------                      ----------RH-- */

/* --- Main routine of 3-D Cartesian radiative transfer program.
	   MALI scheme formulated according to Rybicki & Hummer.

  See: G. B. Rybicki and D. G. Hummer 1991, A&A 245, p. 171-181
	   G. B. Rybicki and D. G. Hummer 1992, A&A 263, p. 209-215

	   Formal solution is performed with the short characteristics
	   method.

  See: P. B. Kunasz and L. H. Auer 1988, JQSRT 39, p. 67

	   Interpolation in the horizontal planes is done with cubic
	   convolution.

  See: R.G. Keys, 1981, in IEEE Trans. Acoustics, Speech,
	   and Signal Processing, Vol. 29, pp. 1153-1160.

	   The horizontal grid should be equidistant and periodic in both
	   x- and y directions, although not necessarily with the same
	   period or separation in x and y.

	   --                                              -------------- */

#include <stdlib.h>
#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "geometryprogram.h"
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

static Grid                   grid_data;
static Geometry               geometry_data;
static RHState                rh_state = RH_STATE_INIT(THREE_D_PLANE, &grid_data, &geometry_data);
static RHState *const         rh       = &rh_state;
static const GeometryProgram *gp; /* of the topology of rh (rhSelectGeometry) */

/* ------- begin -------------------------- main.c ------------------ */

int main(int argc, char *argv[])
{
	bool_t analyze_output, equilibria_only;
	int    niter, nact;
	double deltaJ;

	Atom     *atom;
	Molecule *molecule;

	ExitOnError(rh, rhSelectGeometry(rh, &gp));
	gp->link_geometry(rh);
	ExitOnError(rh, setOptions(rh, argc, argv, STATUS_RUN));
	getCPU(rh, 0, TIME_START, NULL);
	SetFPEtraps(rh);

	/* --- Read input data and initialize --             -------------- */

	ExitOnError(rh, readInput(rh));
	if (rh->commandline.showkeywords) exit(EXIT_SUCCESS); /* the keyword table is printed */
	rh->solver.radiation.updateJ = TRUE;

	getCPU(rh, 1, TIME_START, NULL);
	ExitOnError(rh, gp->init_rays(rh));
	ExitOnError(rh, readAbundance(rh));
	ExitOnError(rh, gp->read_atmos(rh));
	if (rh->atmos.Stokes) gp->Bproject(rh);
	ExitOnError(rh, gp->fill_mesh(rh, rh->solver.geometry));

	ExitOnError(rh, readAtomicModels(rh));
	ExitOnError(rh, readMolecularModels(rh));
	ExitOnError(rh, SortLambda(rh));

	ExitOnError(rh, gp->get_boundary(rh));

	ExitOnError(rh, Background(rh, analyze_output = TRUE, equilibria_only = FALSE));

	ExitOnError(rh, getProfiles(rh));
	ExitOnError(rh, initSolution(rh));
	ExitOnError(rh, initScatter(rh));

	getCPU(rh, 1, TIME_POLL, "Total initialize");

	/* --- Solve radiative transfer for active ingredients -- --------- */

	ExitOnError(rh, Iterate(rh, rh->model.input.NmaxIter, rh->model.input.iterLimit));

	ExitOnError(rh, adjustStokesMode(rh));

	niter = 0;

	while (niter < rh->model.input.NmaxScatter) {
		ExitOnError(rh, solveSpectrum(rh, FALSE, FALSE, &deltaJ));
		if (!rh->model.input.backgr_pol && deltaJ <= rh->model.input.iterLimit) break;

		niter++;
	}

	/* --- Write output files --                     ------------------ */

	getCPU(rh, 1, TIME_START, NULL);

	ExitOnError(rh, writeInput(rh));
	ExitOnError(rh, writeAtmos(rh));
	ExitOnError(rh, gp->write_geometry(rh, rh->solver.geometry));
	ExitOnError(rh, writeSpectrum(rh));
	ExitOnError(rh, gp->write_flux(rh, FLUX_DOT_OUT));

	for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
		atom = rh->model.activeatoms[nact];

		ExitOnError(rh, writeAtom(rh, atom));
		ExitOnError(rh, writePopulations(rh, atom));
		ExitOnError(rh, writeRadRate(rh, atom));
		ExitOnError(rh, writeCollisionRate(rh, atom));
		ExitOnError(rh, writeDamping(rh, atom));
	}
	for (nact = 0; nact < rh->model.Nactivemol; nact++) {
		molecule = rh->model.activemols[nact];
		ExitOnError(rh, writeMolPops(rh, molecule));
	}
	ExitOnError(rh, writeOpacity(rh));

	getCPU(rh, 1, TIME_POLL, "Write output");
	printWork(rh);
	printTotalCPU(rh);

	{
		int status = ExitStatus(rh);

		/* --- Everything freed, as a client of the library would (Q-68) */

		gp->free_geometry(rh, rh->solver.geometry);

		gp->free_grid(rh);
		freeRun(rh);
		freeTables();
		return status;
	}
}
/* ------- end ---------------------------- main.c ------------------ */
