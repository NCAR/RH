/* ------- file: -------------------------- rh.c --------------------

	   The one RH program (Q-73 b): rh [options] [input]. Its geometry
	   (plane_1d, plane_2d, plane_3d) comes from --geometry or from
	   run.geometry of a TOML input (a keyword file needs --geometry),
	   its mode (run, gcheck, ray) from --mode or run.mode (default run).
	   The sequence is rhProgramMain, run.c; it replaced the programs
	   rhf1d, rhsc2d, rhsc3d and their gcheck and solveray (Q-73 c).

	   Exit status as the programs of RH: 0 converged, 1 to 63 completed
	   with problems, 64 usage error, 70 fatal error, 75 stopped with a checkpoint written (Q-114).
	   --------------------------                      ----------RH-- */

#include "rh.h"
#include "program.h"

/* ------- begin -------------------------- rh.c -------------------- */

int main(int argc, char *argv[])
{
	return rhProgramMain(argc, argv);
}
/* ------- end ---------------------------- rh.c -------------------- */
