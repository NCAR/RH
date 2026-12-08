/* ------- file: -------------------------- solveray.c --------------

	   Version:       rh2.0, 2-D Cartesian
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri May  1 10:20:24 2020 --

	   --------------------------                      ----------RH-- */

/* --- Solves radiative transfer for given atmosphere and model atom
	   along a ray with arbitrary \mu_x and \mu_z, assuming the atom's
	   population numbers and angle-averaged radiation field is given.
	   The equation of transfer is solved with the shortcharacteristics
	   method.

  See: P. B. Kunasz and L. H. Auer 1988, JQSRT 39, p. 67

	   Expects input file ``ray.input'' containing two lines of the form

		 mux  muz
		 Nspect  wave_index1  ....   wave_indexNspect

	   --                                              -------------- */

#include "rh.h"
#include "program.h"

/* --- The program is rhProgramMain (src/program/run.c) with its geometry
	   and its mode ray (Q-73 c): the sequence is rhRunRay (ray.c), the
	   ray comes with the input (readray.c) --         -------------- */

static const ProgramSpec spec = {.fromInput = FALSE,
								 .topology  = TWO_D_PLANE,
								 .mode      = RUN_MODE_RAY,
								 .table     = OPTIONS_PLAIN,
								 .statuses  = STATUS_PLAIN};

/* ------- begin -------------------------- solveray.c -------------- */

int main(int argc, char *argv[])
{
	return rhProgramMain(argc, argv, &spec);
}
/* ------- end ---------------------------- solveray.c -------------- */
