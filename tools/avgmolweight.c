/* ------- file: -------------------------- avgmolweight.c ----------

	   Version:       rh1.0, tools
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Apr 24 17:27:26 2007 --

	   --------------------------                      ----------RH-- */

/* --- Reads standard format abundance file and prints average
	   molecular weight --                             -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "fileloader.h"
#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

RHState *rh; /* rhStateCreate, first in main */

/* ------- begin -------------------------- avgmolweight.c ---------- */

int main(int argc, char *argv[])
{
	if (rhStateCreate(ONE_D_PLANE, NULL, NULL, &rh) != RH_OK) {
		fprintf(stderr, "%s: no memory for the state\n", argv[0]);
		return EXIT_FAILURE;
	}
	rhUseFileLoader(rh);
	rh->commandline.quiet   = FALSE;
	rh->commandline.logfile = stderr;

	if (argc < 2) {
		fprintf(stderr, "Usage: %s abund_file Kurucz_pf_file\n", argv[0]);
		exit(0);
	}
	strcpy(rh->options->input.abund_input, argv[1]);
	strcpy(rh->options->input.KuruczData, "none");
	strcpy(rh->options->input.pfData, argv[2]);
	ExitOnError(rh, rhReadData(rh));
	ExitOnError(rh, readAbundance(rh));
	fprintf(stderr, "\n  The average weight per Hydrogen atom for \n"
					"  abundance file %s is %6.4f",
			argv[1], rh->model->wght_per_H);
	fprintf(stderr, "\n  The average molecular weight for \n"
					"  abundance file %s is %6.4f\n\n",
			argv[1], rh->model->avgMolWght);
}
/* ------- end ---------------------------- avgmolweight.c ---------- */
