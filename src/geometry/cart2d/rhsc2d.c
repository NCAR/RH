/* ------- file: -------------------------- rhsc2d.c ----------------

	   Version:       rh2.0, 2-D Cartesian
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Sep 23 10:57:11 2025 --

	   --------------------------                      ----------RH-- */

/* --- Main routine of 2-D Cartesian radiative transfer program.
	   MALI scheme formulated according to Rybicki & Hummer

  See: G. B. Rybicki and D. G. Hummer 1991, A&A 245, p. 171-181
	   G. B. Rybicki and D. G. Hummer 1992, A&A 263, p. 209-215

	   Formal solution is performed with the method of
	   short characteristics.

  See: P. B. Kunasz and L. H. Auer 1988, JQSRT 39, p. 67

	   --                                              -------------- */

#include "rh.h"
#include "program.h"

/* --- The program is rhProgramMain (src/program/run.c) with its geometry
	   and its mode (Q-73 b) --                        -------------- */

static const ProgramSpec spec = {.fromInput = FALSE,
								 .topology  = TWO_D_PLANE,
								 .mode      = RUN_MODE_RUN,
								 .table     = OPTIONS_PLAIN,
								 .statuses  = STATUS_RUN};

/* ------- begin -------------------------- rhsc2d.c ---------------- */

int main(int argc, char *argv[])
{
	return rhProgramMain(argc, argv, &spec);
}
/* ------- end ---------------------------- rhsc2d.c ---------------- */
