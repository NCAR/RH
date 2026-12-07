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

#include "rh.h"
#include "program.h"

/* --- The program is rhProgramMain (src/program/run.c) with its geometry
	   and its mode (Q-73 b) --                        -------------- */

static const ProgramSpec spec = {.fromInput = FALSE,
								 .topology  = THREE_D_PLANE,
								 .mode      = RUN_MODE_RUN,
								 .table     = OPTIONS_PLAIN,
								 .statuses  = STATUS_RUN};

/* ------- begin -------------------------- main.c ------------------ */

int main(int argc, char *argv[])
{
	return rhProgramMain(argc, argv, &spec);
}
/* ------- end ---------------------------- main.c ------------------ */
