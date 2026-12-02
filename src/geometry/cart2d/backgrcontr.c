/* ------- file: -------------------------- backgrcontr.c -----------

	   Version:       rh2.0, 2-D Cartesian
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Nov 22 15:17:25 2010 --

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "geometry.h"
#include "background.h"
#include "inputs.h"
#include "error.h"
#include "program.h"
#include "statistics.h"
#include "state.h"

#define CONTR_INPUT_FILE "contribute.input"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

static Geometry       geometry_data;
static RHState        rh_state = RH_STATE_INIT(TWO_D_PLANE, &geometry_data);
static RHState *const rh       = &rh_state;

/* ------- begin -------------------------- backgrcontr.c ----------- */

int main(int argc, char *argv[])
{
	register int n;

	int     Nlambda, Nread;
	double *lambda;
	FILE   *fp;

	/* --- Read input data and initialize --             -------------- */

	ExitOnError(rh, setOptions(rh, argc, argv, STATUS_PLAIN));
	SetFPEtraps(rh);

	ExitOnError(rh, readInput(rh));
	if (rh->commandline.showkeywords) exit(EXIT_SUCCESS); /* the keyword table is printed */
	ExitOnError(rh, readAbundance(rh, &rh->atmos));
	ExitOnError(rh, readAtmos(rh, &rh->atmos, rh->geometry));
	ExitOnError(rh, readAtomicModels(rh));
	ExitOnError(rh, readMolecularModels(rh));

	if ((fp = fopen(CONTR_INPUT_FILE, "r")) == NULL) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Unable to open inputfile %s", CONTR_INPUT_FILE);
	}

	Nread = fscanf(fp, "%d", &Nlambda);
	if (Nread != 1) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Unable to read Nlambda from inputfile %s",
			  CONTR_INPUT_FILE);
	}
	lambda = (double *) mallocOrAbort(Nlambda * sizeof(double));
	for (n = 0; n < Nlambda; n++) {
		Nread = fscanf(fp, "%lf", &lambda[n]);
		if (Nread != 1) {
			Error(rh, ERROR_LEVEL_2, argv[0], "Unable to read wavelength %d from inputfile %s",
				  n, CONTR_INPUT_FILE);
		}
	}
	fclose(fp);

	ExitOnError(rh, backgrOpac(rh, Nlambda, lambda));

	free(lambda);

	/* --- Everything freed (Q-68): a model and an atmosphere, no
		   solver --                                     -------------- */

	freeAtmosphere(rh);
	freeModel(rh);
	freeGeometry(rh, rh->geometry);
	freeTables();
}
/* ------- end ---------------------------- backgrcontr.c ----------- */
