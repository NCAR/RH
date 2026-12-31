/* ------- file: -------------------------- test_statequil_par.c ----

	   statEquil with several threads (P-2): the populations, the
	   LU-fallback message of the run log (counts, first location) and
	   the invalid-trial message must not depend on the number of
	   threads. The atom is small (3 levels) but has enough points
	   (Nspace * Nlevel^3 above the threshold of the parallel loop)
	   for the loop to be split. Rates are positive, except a small
	   negative one at three points (GTH falls back to LU, populations
	   stay positive) and, in the second case, a large one at two more
	   (negative LU populations, the trial is invalidated).
	   --                                              -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "check.h"
#include "negtau.h"
#include "state.h"

#define N      3
#define NSPACE 150000

static Atom atom;

static void set_rates(int with_bad)
{
	AtomState *as = atomState(rh, &atom);

	for (int k = 0; k < NSPACE; k++) {
		for (int i = 0; i < N; i++) {
			for (int j = 0; j < N; j++)
				as->Gamma[i * N + j][k] =
					(i == j) ? 0.0 : 0.1 + 1.0e-3 * ((i * 7 + j * 3 + k) % 101);
			as->n[i][k] = 1.0 / N;
		}
		as->ntotal[k] = 1.0 + 1.0e-5 * (k % 17);
	}
	for (int c = 0; c < 3; c++) as->Gamma[1 * N + 0][30000 + 20000 * c] = -1.0e-3;
	if (with_bad) {
		as->Gamma[1 * N + 0][90000]  = -0.5;
		as->Gamma[2 * N + 1][90000]  = 1.0e-3;
		as->Gamma[2 * N + 0][120000] = -0.5;
	}
}

static char *slurp(FILE *f)
{
	long  len;
	char *s;

	fflush(f);
	len = ftell(f);
	rewind(f);
	s = (char *) calloc(len + 1, 1);
	if (fread(s, 1, len, f) != (size_t) len) s[0] = '\0';
	return s;
}

int main(void)
{
	static const int nthreads[] = {1, 2, 5, 8};
	double          *ref        = NULL;
	char            *ref_log = NULL, *ref_trial = NULL;
	AtomState       *as;

	rh->atmos->Nspace = NSPACE;
	memset(&atom, 0, sizeof(atom));
	strcpy(atom.ID, "XX");
	atom.Nlevel = N;
	atom.label  = (char **) malloc(N * sizeof(char *));
	for (int i = 0; i < N; i++) atom.label[i] = strdup("lev");
	as         = atomState(rh, &atom);
	as->Gamma  = matrix_double(rh, N * N, NSPACE);
	as->C      = matrix_double(rh, N * N, NSPACE);
	as->n      = matrix_double(rh, N, NSPACE);
	as->ntotal = (double *) malloc(NSPACE * sizeof(double));

	for (int t = 0; t < 4; t++) {
		FILE *log = tmpfile();
		char *text, msg[1024] = "";

		rh->run.Nthreads        = nthreads[t];
		rh->commandline.logfile = log;

		/* --- LU fallback only: populations and message -- ---------- */

		set_rates(0);
		CHECK(statEquil(rh, &atom, -1) == RH_OK, "%d threads: statEquil failed", nthreads[t]);
		text = slurp(log);
		CHECK(strstr(text, "at 3 of 150000 locations") && strstr(text, "k = 30000"),
			  "%d threads: log: %s", nthreads[t], text);
		if (t == 0) {
			ref     = (double *) malloc(N * NSPACE * sizeof(double));
			ref_log = strdup(text);
			for (int i = 0; i < N; i++) memcpy(ref + i * NSPACE, as->n[i], NSPACE * sizeof(double));
		} else {
			CHECK(strcmp(text, ref_log) == 0, "%d threads: log differs from serial", nthreads[t]);
			for (int i = 0; i < N; i++)
				CHECK(memcmp(ref + i * NSPACE, as->n[i], NSPACE * sizeof(double)) == 0,
					  "%d threads: populations of level %d differ from serial", nthreads[t], i);
		}
		free(text);

		/* --- Negative LU populations in a trial: the message names
			   the first location and the count -- ------------------ */

		set_rates(1);
		negTauReset(rh);
		negTauTrial(rh, TRUE);
		CHECK(statEquil(rh, &atom, -1) == RH_OK, "%d threads: statEquil in a trial failed",
			  nthreads[t]);
		negTauTrial(rh, FALSE);
		CHECK(negTauFound(rh), "%d threads: trial not invalidated", nthreads[t]);
		negTauMessage(rh, msg, sizeof(msg));
		CHECK(strstr(msg, "location 90000") && strstr(msg, "2 of 150000"), "%d threads: %s",
			  nthreads[t], msg);
		if (t == 0)
			ref_trial = strdup(msg);
		else
			CHECK(strcmp(msg, ref_trial) == 0, "%d threads: trial message differs from serial",
				  nthreads[t]);
		negTauReset(rh);
		fclose(log);
	}

	free(ref);
	free(ref_log);
	free(ref_trial);
	for (int i = 0; i < N; i++) free(atom.label[i]);
	free(atom.label);
	freeMatrix(rh, (void **) as->Gamma);
	freeMatrix(rh, (void **) as->C);
	freeMatrix(rh, (void **) as->n);
	free(as->ntotal);
	return check_summary("test_statequil_par");
}
