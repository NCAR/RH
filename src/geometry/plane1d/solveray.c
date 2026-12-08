/* ------- file: -------------------------- solveray.c --------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri May  1 09:57:08 2020 --

	   --------------------------                      ----------RH-- */

/* --- Solves radiative transfer for given atmosphere and model atom
	   along a ray with arbitrary \mu_z, assuming the atom's population
	   numbers and angle-averaged radiation field is given.


	   Expects input file ``ray.input'' containing two lines of the form

		 muz
		 Nspect  wave_index1  ....   wave_indexNspect
	   --                                              -------------- */

#include "rh.h"
#include "program.h"

/* --- The program is rhProgramMain (src/program/run.c) with its geometry
	   and its mode ray (Q-73 c): the sequence is rhRunRay (ray.c), the
	   ray comes with the input (readray.c) --         -------------- */

static const ProgramSpec spec = {.fromInput = FALSE,
								 .topology  = ONE_D_PLANE,
								 .mode      = RUN_MODE_RAY,
								 .table     = OPTIONS_PLAIN,
								 .statuses  = STATUS_PLAIN};

/* ------- begin -------------------------- solveray.c -------------- */

int main(int argc, char *argv[])
{
	return rhProgramMain(argc, argv, &spec);
}
/* ------- end ---------------------------- solveray.c -------------- */
