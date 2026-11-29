/* ------- file: -------------------------- gcheckparse.c -----------

	   The options of the gcheck programs (Q-60: moved from
	   nlte/gchecks.c, which runs the checks; a bad option ends the
	   program here).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "solver.h"
#include "program.h"

/* ------- begin -------------------------- gcheckParse.c ----------- */

void gcheckParse(int *argc, char *argv[], GCheckOptions *opt)
{
	int n, m;

	/* --- Take the gcheck options out of argv, leave the rest for
		   RH's own setOptions() --                      -------------- */

	opt->Nsteps   = 30;
	opt->lag      = 3;
	opt->Necn     = 8;
	opt->hEcnoise = 0.0;
	opt->fd       = FALSE;
	opt->fdmax    = 1.0E-1;
	opt->perturb  = NULL;

	for (n = 1, m = 1; n < *argc; n++) {
		if (!strcmp(argv[n], "--steps") && n + 1 < *argc)
			opt->Nsteps = atoi(argv[++n]);
		else if (!strcmp(argv[n], "--lag") && n + 1 < *argc)
			opt->lag = atoi(argv[++n]);
		else if (!strcmp(argv[n], "--ecnoise") && n + 1 < *argc)
			opt->hEcnoise = atof(argv[++n]);
		else if (!strcmp(argv[n], "--necn") && n + 1 < *argc)
			opt->Necn = atoi(argv[++n]);
		else if (!strcmp(argv[n], "--fd"))
			opt->fd = TRUE;
		else if (!strcmp(argv[n], "--fdmax") && n + 1 < *argc)
			opt->fdmax = atof(argv[++n]);
		else if (!strcmp(argv[n], "--perturb") && n + 1 < *argc)
			opt->perturb = argv[++n];
		else
			argv[m++] = argv[n];
	}
	*argc = m;
	/* --- RH's log is not open yet: report on stderr -- ----------- */

	if (opt->lag < 1 || opt->lag > opt->Nsteps) {
		fprintf(stderr, "gcheck: need 1 <= --lag <= --steps\n");
		exit(RH_EXIT_FATAL);
	}
	if (opt->Necn < 4 || opt->Necn % 2 || opt->Necn > 64) {
		fprintf(stderr, "gcheck: --necn must be even, from 4 to 64\n");
		exit(RH_EXIT_FATAL);
	}
}
/* ------- end ---------------------------- gcheckParse.c ----------- */
