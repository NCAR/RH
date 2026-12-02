/* ------- file: -------------------------- test_negpop.c -----------

	   The backstop of statEquil for the LU fallback (N-8): populations
	   that come out of LU negative or not finite.

	   A two-level atom with a negative rate 0 -> 1 has the LU
	   population n_1 = -N a / (|a| ... ) < 0 (GTH needs non-negative
	   rates). The test checks

	   -- outside a trial evaluation of G, statEquil fails with
		  RH_E_TRIAL and records the error (Q-55);
	   -- inside one (negTauTrial(TRUE)) it returns, and negTauFound is
		  TRUE with a message that names atom, level and location and
		  says that negative populations come from negative
		  preconditioned rates, until negTauReset;
	   -- the same for a non-finite rate (a NaN, from LU a NaN);
	   -- a negative rate with non-negative LU populations, and plain
		  non-negative rates, give no failure and no invalidation;
	   -- negTauInvalid outside a trial is an assertion (SIGABRT, in a
		  child process).
	   --                                              -------------- */

#include <math.h>
#include <signal.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "check.h"
#include "negtau.h"
#include "state.h"

/* --- LeakSanitizer would report the buffers that the assertion
	   leaves in the child that it ends -- ------------------------ */

static int in_child = 0;

int __lsan_is_turned_off(void);
int __lsan_is_turned_off(void)
{
	return in_child;
}

#define N      2
#define NSPACE 3

static Atom atom;

/* --- Rates (0 -> 1, 1 -> 0) a, b at location 1, 1.0 and 1.0 at the
	   others --                                       -------------- */

static void set_rates(double a, double b)
{
	for (int k = 0; k < NSPACE; k++) {
		atomState(rh, &atom)->Gamma[1 * N + 0][k] = (k == 1) ? a : 1.0; /* 0 -> 1 */
		atomState(rh, &atom)->Gamma[0 * N + 1][k] = (k == 1) ? b : 1.0; /* 1 -> 0 */
		atomState(rh, &atom)->n[0][k]             = 0.5;
		atomState(rh, &atom)->n[1][k]             = 0.5;
		atomState(rh, &atom)->ntotal[k]           = 1.0;
	}
}

static void run_invalid_outside(void)
{
	negTauInvalid(rh, "x");
}

/* --- Run f in a child with its output discarded; TRUE if it
	   aborted (RH_ASSERT) --                          -------------- */

static int aborts(void (*f)(void))
{
	pid_t pid;
	int   status;

	fflush(stdout);
	fflush(stderr);
	if ((pid = fork()) == 0) {
		in_child = 1;
		if (!freopen("/dev/null", "w", stdout) || !freopen("/dev/null", "w", stderr)) _exit(1);
		rh->commandline.logfile = stderr;
		f();
		_exit(0);
	}
	if (pid < 0 || waitpid(pid, &status, 0) != pid) return -1; /* fork failed: not "no abort" */
	return WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
}

static void check_case(const char *name, double a, double b, bool_t bad,
					   const char *level, const char *tail)
{
	char msg[512];

	set_rates(a, b);
	{
		rh_status status = statEquil(rh, &atom, -1);

		CHECK(status == (bad ? RH_E_TRIAL : RH_OK), "%s: outside a trial, status %d, expected %d",
			  name, status, bad ? RH_E_TRIAL : RH_OK);
		CHECK(Failed(rh) == bad && (!bad || rh->error.code == RH_E_TRIAL),
			  "%s: outside a trial, the error is not recorded as it should", name);
		ClearError(rh);
	}

	set_rates(a, b);
	negTauReset(rh);
	negTauTrial(rh, TRUE);
	CHECK(statEquil(rh, &atom, -1) == RH_OK, "%s: in a trial, statEquil failed", name);
	negTauTrial(rh, FALSE);
	CHECK(negTauFound(rh) == bad, "%s: in a trial, invalid: %d, expected %d", name,
		  negTauFound(rh), bad);
	if (bad) {
		negTauMessage(rh, msg, sizeof(msg));
		CHECK(strstr(msg, "XX") && strstr(msg, level) &&
				  strstr(msg, "location 1") &&
				  strstr(msg, "of 3 locations solved") && strstr(msg, tail),
			  "%s: message: %s", name, msg);
		negTauReset(rh);
		CHECK(!negTauFound(rh), "%s: still invalid after negTauReset", name);
	}
}

int main(void)
{
	rh->commandline.logfile  = fopen("/dev/null", "w");
	rh->model.input.Nthreads = 1;
	rh->atmos.Nspace         = NSPACE;
	memset(&atom, 0, sizeof(atom));
	strcpy(atom.ID, "XX");
	atom.Nlevel                  = N;
	atom.label                   = (char **) malloc(N * sizeof(char *));
	atom.label[0]                = strdup("first");
	atom.label[1]                = strdup("second");
	atomState(rh, &atom)->Gamma  = matrix_double(rh, N * N, NSPACE);
	atomState(rh, &atom)->C      = matrix_double(rh, N * N, NSPACE);
	atomState(rh, &atom)->n      = matrix_double(rh, N, NSPACE);
	atomState(rh, &atom)->ntotal = (double *) malloc(NSPACE * sizeof(double));

	/* --- n_1 = a / (a + b) N: -1 for a = -0.5, b = 1 -- ------------ */

	check_case("negative rate, negative population", -0.5, 1.0, TRUE, "level 1 (second)", "negative rates");
	check_case("NaN rate", NAN, 1.0, TRUE, "non-finite population", "non-finite rate");

	/* --- Plain non-negative rates: GTH, nothing to report -- ------ */

	CHECK(aborts(run_invalid_outside) == 1,
		  "negTauInvalid outside a trial does not abort (or fork failed)");
	check_case("non-negative rates", 0.5, 1.0, FALSE, "", "");

	free(atom.label[0]);
	free(atom.label[1]);
	free(atom.label);
	freeMatrix(rh, (void **) atomState(rh, &atom)->Gamma);
	freeMatrix(rh, (void **) atomState(rh, &atom)->C);
	freeMatrix(rh, (void **) atomState(rh, &atom)->n);
	free(atomState(rh, &atom)->ntotal);
	return check_summary("test_negpop");
}
