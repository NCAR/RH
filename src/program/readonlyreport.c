/* ------- file: -------------------------- readonlyreport.c -------------

	   The report of the read-only check (Q-85 a3, model/readonlysum.c):
	   when the environment variable RH_READONLY_CHECK is set, the programs
	   print the checksums of the options and of the model to stderr
	   at the two places that tests/e2e/readonly.py compares, after the
	   model is built and after the run's output. Off by default: the
	   check costs a pass over the model (the Kurucz lines).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>

#include "rh.h"
#include "state.h"
#include "program.h"

void rhReadOnlyReport(RHState *rh, const char *when)
{
	if (getenv("RH_READONLY_CHECK") == NULL) return;
	fprintf(stderr, "readonly: %s: options %016llx model %016llx\n", when,
			(unsigned long long) rhOptionsChecksum(rh), (unsigned long long) rhModelChecksum(rh));
}
/* ------- end ---------------------------- readonlyreport.c -------------- */
