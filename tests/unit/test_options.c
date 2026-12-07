/* ------- file: -------------------------- test_options.c ----------

	   RH's command line (Q-61): parseCommandLine reads GNU options with
	   getopt_long and says what the command line asks for, without
	   printing the help or exiting, so every case runs in the process:

	   -- the defaults; -i FILE, --input FILE, --input=FILE and an
		  abbreviation (--in); -q, -s, --quiet, --show-keywords and the
		  short options combined (-qs); -l FILE (the log file name is
		  handed back, the file is opened by setOptions);
	   -- -h, --help, -V, --version;
	   -- usage errors: an unknown long or short option, a missing
		  argument, an argument the programs do not take, an --input
		  longer than its field, a gcheck option for another program;
	   -- the old single-hyphen form -input FILE is a short option with
		  its argument attached: the keyword file "nput" (not
		  special-cased);
	   -- the gcheck options: their defaults, their values, and the two
		  checks (--lag, --necn) that give CL_BAD_VALUE.

	   getopt prints its messages for the usage errors on stderr.
	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "inputs.h"
#include "error.h"
#include "solver.h"
#include "program.h"
#include "check.h"
#include "state.h"

#define N(a) ((int) (sizeof(a) / sizeof((a)[0])))

static enum CommandLineAction run(int argc, char **argv, GCheckOptions *opt,
								  const char **logfileName)
{
	const char *ignored;

	return parseCommandLine(rh, argc, argv, opt, logfileName ? logfileName : &ignored);
}

static void testDefaults(void)
{
	char       *argv[] = {"prog", NULL};
	const char *log;

	CHECK(run(1, argv, NULL, &log) == CL_RUN, "no options: not CL_RUN");
	CHECK(!strcmp(rh->commandline.keyword_input, "keyword.input"),
		  "default keyword file \"%s\"", rh->commandline.keyword_input);
	CHECK(!rh->commandline.quiet && !rh->commandline.showkeywords, "default flags set");
	CHECK(log == NULL, "default log file \"%s\"", log);
}

static void testInput(void)
{
	char *a1[] = {"prog", "-i", "my.input", NULL}, *a2[] = {"prog", "--input", "two.input", NULL},
		 *a3[] = {"prog", "--input=three.input", NULL}, *a4[] = {"prog", "--in", "four.input", NULL},
		 *a5[] = {"prog", "-ifive.input", NULL};

	CHECK(run(3, a1, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.keyword_input, "my.input"),
		  "-i my.input: \"%s\"", rh->commandline.keyword_input);
	CHECK(run(3, a2, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.keyword_input, "two.input"),
		  "--input two.input: \"%s\"", rh->commandline.keyword_input);
	CHECK(run(2, a3, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.keyword_input, "three.input"),
		  "--input=three.input: \"%s\"", rh->commandline.keyword_input);
	CHECK(run(3, a4, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.keyword_input, "four.input"),
		  "--in four.input: \"%s\"", rh->commandline.keyword_input);
	CHECK(run(2, a5, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.keyword_input, "five.input"),
		  "-ifive.input: \"%s\"", rh->commandline.keyword_input);
}

static void testFlags(void)
{
	char *a1[] = {"prog", "-q", "-s", NULL}, *a2[] = {"prog", "--quiet", "--show-keywords", NULL},
		 *a3[] = {"prog", "-qs", NULL}, *a4[] = {"prog", "-l", "run.log", NULL},
		 *a5[] = {"prog", "--logfile=other.log", NULL};
	const char *log;

	CHECK(run(3, a1, NULL, NULL) == CL_RUN && rh->commandline.quiet && rh->commandline.showkeywords,
		  "-q -s: quiet %d, showkeywords %d", rh->commandline.quiet, rh->commandline.showkeywords);
	CHECK(run(3, a2, NULL, NULL) == CL_RUN && rh->commandline.quiet && rh->commandline.showkeywords,
		  "--quiet --show-keywords");
	CHECK(run(2, a3, NULL, NULL) == CL_RUN && rh->commandline.quiet && rh->commandline.showkeywords,
		  "-qs");
	{
		char *a6[] = {"prog", "--show-config", NULL};

		CHECK(run(2, a6, NULL, NULL) == CL_RUN && rh->commandline.showconfig &&
				  rh->commandline.showkeywords,
			  "--show-config: showconfig %d, showkeywords %d", rh->commandline.showconfig,
			  rh->commandline.showkeywords);
		CHECK(run(3, a1, NULL, NULL) == CL_RUN && !rh->commandline.showconfig,
			  "-q -s: no showconfig");
	}
	CHECK(run(3, a4, NULL, &log) == CL_RUN && log && !strcmp(log, "run.log"), "-l run.log: \"%s\"",
		  log ? log : "(null)");
	CHECK(run(2, a5, NULL, &log) == CL_RUN && log && !strcmp(log, "other.log"),
		  "--logfile=other.log: \"%s\"", log ? log : "(null)");
}

static void testHelpVersion(void)
{
	char *a1[] = {"prog", "-h", NULL}, *a2[] = {"prog", "--help", NULL}, *a3[] = {"prog", "-V", NULL},
		 *a4[] = {"prog", "--version", NULL}, *a5[] = {"prog", "-i", "x", "--help", NULL};

	CHECK(run(2, a1, NULL, NULL) == CL_HELP, "-h");
	CHECK(run(2, a2, NULL, NULL) == CL_HELP, "--help");
	CHECK(run(2, a3, NULL, NULL) == CL_VERSION, "-V");
	CHECK(run(2, a4, NULL, NULL) == CL_VERSION, "--version");
	CHECK(run(4, a5, NULL, NULL) == CL_HELP, "-i x --help");
}

static void testUsage(void)
{
	char  long_input[MAX_VALUE_LENGTH + 16], arg[MAX_VALUE_LENGTH + 32];
	char *a1[] = {"prog", "--bogus", NULL}, *a2[] = {"prog", "-x", NULL}, *a3[] = {"prog", "-i", NULL},
		 *a4[] = {"prog", "--input", NULL}, *a5[] = {"prog", "extra", NULL},
		 *a6[] = {"prog", "--steps", "10", NULL}, *a7[] = {"prog", arg, NULL};

	memset(long_input, 'x', sizeof(long_input) - 1);
	long_input[sizeof(long_input) - 1] = '\0';
	snprintf(arg, sizeof(arg), "--input=%s", long_input);

	CHECK(run(2, a1, NULL, NULL) == CL_USAGE, "--bogus");
	CHECK(run(2, a2, NULL, NULL) == CL_USAGE, "-x");
	CHECK(run(2, a3, NULL, NULL) == CL_USAGE, "-i without its argument");
	CHECK(run(2, a4, NULL, NULL) == CL_USAGE, "--input without its argument");
	CHECK(run(2, a5, NULL, NULL) == CL_USAGE, "an argument the programs do not take");
	CHECK(run(3, a6, NULL, NULL) == CL_USAGE, "a gcheck option for another program");
	CHECK(run(2, a7, NULL, NULL) == CL_USAGE, "--input longer than its field");
}

static void testOldForm(void)
{
	char *argv[] = {"prog", "-input", "keyword.input", NULL};

	/* --- -input is -i with the argument "nput"; keyword.input is then
		   an argument the programs do not take -- -------------------- */

	CHECK(run(3, argv, NULL, NULL) == CL_USAGE, "-input keyword.input");
	{
		char *one[] = {"prog", "-input", NULL};

		CHECK(run(2, one, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.keyword_input, "nput"),
			  "-input: keyword file \"%s\"", rh->commandline.keyword_input);
	}
}

static void testGCheck(void)
{
	GCheckOptions opt;
	char         *a0[] = {"gcheck", NULL},
		 *a1[]         = {"gcheck", "--steps", "10", "--lag=2", "--ecnoise", "1e-6", "--necn", "6",
						  "--fd", "--fdmax", "0.01", "--perturb", "ne", "-i", "k.input", NULL},
		 *a2[] = {"gcheck", "--lag", "0", NULL}, *a3[] = {"gcheck", "--necn", "3", NULL},
		 *a4[] = {"gcheck", "--steps", NULL}, *a5[] = {"gcheck", "--fdm", "0.5", NULL};

	CHECK(run(1, a0, &opt, NULL) == CL_RUN && opt.Nsteps == 30 && opt.lag == 3 && opt.Necn == 8 &&
			  opt.hEcnoise == 0.0 && !opt.fd && opt.fdmax == 0.1 && opt.perturb == NULL,
		  "gcheck defaults: steps %d lag %d necn %d", opt.Nsteps, opt.lag, opt.Necn);
	CHECK(run(N(a1) - 1, a1, &opt, NULL) == CL_RUN && opt.Nsteps == 10 && opt.lag == 2 &&
			  opt.hEcnoise == 1e-6 && opt.Necn == 6 && opt.fd && opt.fdmax == 0.01 && opt.perturb &&
			  !strcmp(opt.perturb, "ne") && !strcmp(rh->commandline.keyword_input, "k.input"),
		  "gcheck values: steps %d lag %d necn %d", opt.Nsteps, opt.lag, opt.Necn);
	CHECK(run(3, a2, &opt, NULL) == CL_BAD_VALUE, "--lag 0");
	CHECK(run(3, a3, &opt, NULL) == CL_BAD_VALUE, "--necn 3");
	CHECK(run(2, a4, &opt, NULL) == CL_USAGE, "--steps without its argument");
	CHECK(run(3, a5, &opt, NULL) == CL_RUN && opt.fdmax == 0.5, "--fdm 0.5 (abbreviation of --fdmax)");
}

int main(void)
{
	rh->commandline.logfile = stderr;

	testDefaults();
	testInput();
	testFlags();
	testHelpVersion();
	testUsage();
	testOldForm();
	testGCheck();

	return check_summary("test_options");
}
