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

#include "rh.h"
#include "program.h"

/* --- The program is rhProgramMain (src/program/run.c) with its geometry
	   and its mode (Q-73 b) --                        -------------- */

static const ProgramSpec spec = {.fromInput = FALSE,
								 .topology  = ONE_D_PLANE,
								 .mode      = RUN_MODE_RUN,
								 .table     = OPTIONS_PLAIN,
								 .statuses  = STATUS_RUN};

/* ------- begin -------------------------- rhf1d.c ----------------- */

int main(int argc, char *argv[])
{
	return rhProgramMain(argc, argv, &spec);
}
/* ------- end ---------------------------- rhf1d.c ----------------- */
