/* ------- file: -------------------------- rh.c --------------------

	   The one RH program (Q-73 b): rh [options] [input]. Its geometry
	   (plane_1d, plane_2d, plane_3d) comes from --geometry or from
	   run.geometry of a TOML input (a keyword file needs --geometry),
	   its mode (run, gcheck) from --mode or run.mode (default run).
	   The sequence is that of rhf1d, rhsc2d and rhsc3d and their gcheck
	   programs, which are the same code with a geometry and a mode
	   fixed (rhProgramMain, run.c); they go in Q-73 (c).

	   Exit status as the programs of RH: 0 converged, 1 to 63 completed
	   with problems, 64 usage error, 70 fatal error.
	   --------------------------                      ----------RH-- */

#include "rh.h"
#include "program.h"

static const ProgramSpec spec = {.fromInput = TRUE,
								 .topology  = ONE_D_PLANE, /* not used: from the input */
								 .mode      = RUN_MODE_RUN,
								 .table     = OPTIONS_RH,
								 .statuses  = STATUS_RUN};

/* ------- begin -------------------------- rh.c -------------------- */

int main(int argc, char *argv[])
{
	return rhProgramMain(argc, argv, &spec);
}
/* ------- end ---------------------------- rh.c -------------------- */
