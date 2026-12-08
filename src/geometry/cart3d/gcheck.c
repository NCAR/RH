/* ------- file: -------------------------- gcheck.c ----------------

	   Acceptance checks of the map G (docs/SOLVER.md, S-2) for
	   rhsc3d: sets up as rhsc3d does, then runs gcheckRun() (gchecks.c).

	   usage: gcheck [--steps N] [--lag L] [--ecnoise H] [--necn M] [--fd] [--fdmax F]
					 [--perturb NAME]
					 [rhsc3d options]

	   in a run directory whose keyword.input has SOLVER = FIXED_POINT.
	   Writes no output files.
	   --------------------------                      ----------RH-- */

#include "rh.h"
#include "program.h"

/* --- The program is rhProgramMain (src/program/run.c) with its geometry
	   and its mode (Q-73 b) --                        -------------- */

static const ProgramSpec spec = {.fromInput = FALSE,
								 .topology  = THREE_D_PLANE,
								 .mode      = RUN_MODE_GCHECK,
								 .table     = OPTIONS_GCHECK,
								 .statuses  = STATUS_RUN};

/* ------- begin -------------------------- gcheck.c ---------------- */

int main(int argc, char *argv[])
{
	return rhProgramMain(argc, argv, &spec);
}
/* ------- end ---------------------------- gcheck.c ---------------- */
