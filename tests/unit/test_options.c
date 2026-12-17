/* ------- file: -------------------------- test_options.c ----------

	   RH's command line (Q-61): parseCommandLine reads GNU options with
	   getopt_long and says what the command line asks for, without
	   printing the help or exiting, so every case runs in the process:

	   -- the defaults; -i FILE, --input FILE, --input=FILE and an
		  abbreviation (--in); -q, --quiet and the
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

	return parseCommandLine(rh, argc, argv, opt ? OPTIONS_GCHECK : OPTIONS_PLAIN, opt, logfileName ? logfileName : &ignored);
}

static void testDefaults(void)
{
	char       *argv[] = {"prog", NULL};
	const char *log;

	CHECK(run(1, argv, NULL, &log) == CL_RUN, "no options: not CL_RUN");
	CHECK(!strcmp(rh->commandline.inputFile, "run.toml"),
		  "default input file \"%s\"", rh->commandline.inputFile);
	CHECK(!rh->commandline.quiet && !rh->commandline.showkeywords, "default flags set");
	CHECK(log == NULL, "default log file \"%s\"", log);
}

static void testInput(void)
{
	char *a1[] = {"prog", "-i", "my.input", NULL}, *a2[] = {"prog", "--input", "two.input", NULL},
		 *a3[] = {"prog", "--input=three.input", NULL}, *a4[] = {"prog", "--in", "four.input", NULL},
		 *a5[] = {"prog", "-ifive.input", NULL};

	CHECK(run(3, a1, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.inputFile, "my.input"),
		  "-i my.input: \"%s\"", rh->commandline.inputFile);
	CHECK(run(3, a2, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.inputFile, "two.input"),
		  "--input two.input: \"%s\"", rh->commandline.inputFile);
	CHECK(run(2, a3, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.inputFile, "three.input"),
		  "--input=three.input: \"%s\"", rh->commandline.inputFile);
	CHECK(run(3, a4, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.inputFile, "four.input"),
		  "--in four.input: \"%s\"", rh->commandline.inputFile);
	CHECK(run(2, a5, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.inputFile, "five.input"),
		  "-ifive.input: \"%s\"", rh->commandline.inputFile);
}

static void testFlags(void)
{
	char *a1[] = {"prog", "-q", NULL}, *a2[] = {"prog", "--quiet", NULL},
		 *a3[] = {"prog", "-qs", NULL}, *a4[] = {"prog", "-l", "run.log", NULL},
		 *a5[] = {"prog", "--logfile=other.log", NULL};
	const char *log;

	CHECK(run(2, a1, NULL, NULL) == CL_RUN && rh->commandline.quiet && !rh->commandline.showkeywords,
		  "-q: quiet %d, showkeywords %d", rh->commandline.quiet, rh->commandline.showkeywords);
	CHECK(run(2, a2, NULL, NULL) == CL_RUN && rh->commandline.quiet, "--quiet");
	CHECK(run(2, a3, NULL, NULL) == CL_USAGE, "-qs: -s is an option of rh-convert, not of the others (Q-120)");
	{
		char *a6[] = {"prog", "--show-config", NULL};

		CHECK(run(2, a6, NULL, NULL) == CL_RUN && rh->commandline.showconfig && !rh->commandline.showkeywords,
			  "--show-config: showconfig %d, showkeywords %d", rh->commandline.showconfig,
			  rh->commandline.showkeywords);
		CHECK(run(2, a1, NULL, NULL) == CL_RUN && !rh->commandline.showconfig && !rh->commandline.showkeywords,
			  "-q: no showconfig");
	}
	CHECK(run(3, a4, NULL, &log) == CL_RUN && log && !strcmp(log, "run.log"), "-l run.log: \"%s\"",
		  log ? log : "(null)");
	CHECK(run(2, a5, NULL, &log) == CL_RUN && log && !strcmp(log, "other.log"),
		  "--logfile=other.log: \"%s\"", log ? log : "(null)");
}

/* --- rh-convert (Q-120): OPTIONS_CONVERT converts unless -s asks for the keyword table -- ------------ */

static enum CommandLineAction runConvert(int argc, char **argv)
{
	const char *ignored;

	return parseCommandLine(rh, argc, argv, OPTIONS_CONVERT, NULL, &ignored);
}

static void testConvert(void)
{
	char *a0[] = {"prog", NULL}, *a1[] = {"prog", "-q", "-s", NULL}, *a2[] = {"prog", "--show-keywords", NULL},
		 *a3[] = {"prog", "--geometry=plane_2d", "--mode=ray", "-o", "out.toml", "old.input", NULL},
		 *a4[] = {"prog", "--to-state=my.h5", "--force", NULL}, *a5[] = {"prog", "-s", "--to-state", NULL},
		 *a6[] = {"prog", "--geometry=columns", NULL}, *a7[] = {"prog", "--mode=gcheck", NULL},
		 *a8[] = {"prog", "--show-config", NULL}, *a9[] = {"prog", "--convert", NULL},
		 *a10[] = {"prog", "-s", "-o", "x", NULL}, *a11[] = {"prog", "--force", NULL};

	CHECK(runConvert(1, a0) == CL_RUN && rh->commandline.convert && rh->commandline.showkeywords &&
			  !rh->commandline.toState && rh->commandline.outputFile[0] == '\0',
		  "rh-convert: converts by default");
	CHECK(!strcmp(rh->commandline.inputFile, "keyword.input"), "rh-convert: the default input is keyword.input, \"%s\"",
		  rh->commandline.inputFile);
	CHECK(runConvert(3, a1) == CL_RUN && rh->commandline.quiet && rh->commandline.showkeywords && !rh->commandline.convert,
		  "-q -s: quiet %d, showkeywords %d, convert %d", rh->commandline.quiet, rh->commandline.showkeywords,
		  rh->commandline.convert);
	CHECK(runConvert(2, a2) == CL_RUN && rh->commandline.showkeywords && !rh->commandline.convert, "--show-keywords");
	CHECK(runConvert(6, a3) == CL_RUN && rh->commandline.geometryGiven && rh->commandline.geometry == TWO_D_PLANE &&
			  rh->commandline.mode == RUN_MODE_RAY && !strcmp(rh->commandline.outputFile, "out.toml") &&
			  !strcmp(rh->commandline.inputFile, "old.input"),
		  "--geometry, --mode=ray, -o and the input as an argument");
	CHECK(runConvert(3, a4) == CL_RUN && rh->commandline.toState && rh->commandline.toStateForce && rh->commandline.convert &&
			  !strcmp(rh->commandline.toStateFile, "my.h5") && !strcmp(rh->commandline.toResultFile, "converted_result.h5"),
		  "--to-state=my.h5 --force");
	CHECK(runConvert(3, a5) == CL_USAGE, "-s with --to-state");
	CHECK(runConvert(2, a6) == CL_USAGE, "--geometry=columns is not a geometry of a keyword file");
	CHECK(runConvert(2, a7) == CL_USAGE, "--mode=gcheck is not a mode of rh-convert");
	CHECK(runConvert(2, a8) == CL_USAGE && runConvert(2, a9) == CL_USAGE, "--show-config and --convert are not options of rh-convert");
	CHECK(runConvert(4, a10) == CL_USAGE, "-s with -o");
	CHECK(runConvert(2, a11) == CL_USAGE, "--force without --to-state");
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

		CHECK(run(2, one, NULL, NULL) == CL_RUN && !strcmp(rh->commandline.inputFile, "nput"),
			  "-input: keyword file \"%s\"", rh->commandline.inputFile);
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
			  !strcmp(opt.perturb, "ne") && !strcmp(rh->commandline.inputFile, "k.input"),
		  "gcheck values: steps %d lag %d necn %d", opt.Nsteps, opt.lag, opt.Necn);
	CHECK(run(3, a2, &opt, NULL) == CL_BAD_VALUE, "--lag 0");
	CHECK(run(3, a3, &opt, NULL) == CL_BAD_VALUE, "--necn 3");
	CHECK(run(2, a4, &opt, NULL) == CL_USAGE, "--steps without its argument");
	CHECK(run(3, a5, &opt, NULL) == CL_RUN && opt.fdmax == 0.5, "--fdm 0.5 (abbreviation of --fdmax)");
}

static enum CommandLineAction runRh(int argc, char **argv, GCheckOptions *opt)
{
	const char *ignored;

	return parseCommandLine(rh, argc, argv, OPTIONS_RH, opt, &ignored);
}

/* --- The one program (Q-73 b): the input as an argument, --geometry,
	   --mode, and the gcheck options, whose values it does not check (it
	   does once it knows the mode) and which the old programs do not
	   take --                                         -------------- */

static void testRh(void)
{
	GCheckOptions opt;
	char         *a0[] = {"rh", NULL}, *a1[] = {"rh", "run.toml", NULL}, *a2[] = {"rh", "-i", "k.input", NULL},
		 *a3[] = {"rh", "-i", "k.input", "run.toml", NULL}, *a4[] = {"rh", "run.toml", "other.toml", NULL},
		 *a5[] = {"rh", "--geometry=plane_2d", "--mode", "gcheck", "k.input", NULL},
		 *a6[] = {"rh", "--geometry=plane_4d", NULL}, *a7[] = {"rh", "--mode=fast", NULL},
		 *a8[] = {"rh", "--steps", "10", "--fd", "run.toml", NULL}, *a9[] = {"rh", "--lag", "0", NULL},
		 *b0[] = {"rh", "--geometry=plane_3d", "--mode=ray", NULL}, *b1[] = {"rh", "run.toml", "--necn", "3", NULL},
		 *p1[] = {"prog", "--geometry=plane_1d", NULL}, *p2[] = {"prog", "--mode=run", NULL},
		 *p3[] = {"prog", "run.toml", NULL}, *c1[] = {"rh", "--convert", NULL}, *c2[] = {"rh", "--to-state", NULL},
		 *c3[] = {"rh", "--force", NULL}, *c4[] = {"rh", "-s", NULL}, *c5[] = {"rh", "--show-keywords", NULL};

	CHECK(runRh(1, a0, &opt) == CL_RUN && !rh->commandline.geometryGiven && !rh->commandline.modeGiven &&
			  rh->commandline.gcheckOption == NULL && !strcmp(rh->commandline.inputFile, "run.toml"),
		  "rh: defaults (the input is run.toml, Q-123)");
	CHECK(runRh(2, a1, &opt) == CL_RUN && !strcmp(rh->commandline.inputFile, "run.toml"),
		  "rh: the input as an argument");
	CHECK(runRh(3, a2, &opt) == CL_RUN && !strcmp(rh->commandline.inputFile, "k.input"), "rh: -i");
	CHECK(runRh(4, a3, &opt) == CL_USAGE, "rh: -i and an argument");
	CHECK(runRh(3, a4, &opt) == CL_USAGE, "rh: two arguments");
	CHECK(runRh(5, a5, &opt) == CL_RUN && rh->commandline.geometryGiven && rh->commandline.geometry == TWO_D_PLANE &&
			  rh->commandline.modeGiven && rh->commandline.mode == RUN_MODE_GCHECK &&
			  !strcmp(rh->commandline.inputFile, "k.input"),
		  "rh: --geometry=plane_2d --mode gcheck k.input");
	CHECK(runRh(2, a6, &opt) == CL_USAGE, "rh: unknown geometry");
	CHECK(runRh(2, a7, &opt) == CL_USAGE, "rh: unknown mode");
	CHECK(runRh(5, a8, &opt) == CL_RUN && opt.Nsteps == 10 && opt.fd && rh->commandline.gcheckOption &&
			  !strcmp(rh->commandline.gcheckOption, "--steps"),
		  "rh: gcheck options are taken and remembered (first: %s)", rh->commandline.gcheckOption);
	CHECK(runRh(3, a9, &opt) == CL_RUN && opt.lag == 0, "rh: a bad --lag is not checked yet");
	CHECK(checkGCheckOptions(&opt) == CL_BAD_VALUE, "rh: the check of --lag 0");
	CHECK(runRh(3, b0, &opt) == CL_RUN && rh->commandline.mode == RUN_MODE_RAY, "rh: --mode=ray is read (main rejects it)");
	CHECK(runRh(4, b1, &opt) == CL_RUN && !strcmp(rh->commandline.gcheckOption, "--necn"), "rh: --necn after the input");
	CHECK(run(2, p1, NULL, NULL) == CL_USAGE, "plain: --geometry is not an option");
	CHECK(run(2, p2, NULL, NULL) == CL_USAGE, "plain: --mode is not an option");
	CHECK(run(2, p3, NULL, NULL) == CL_USAGE, "plain: an argument is not accepted");
	CHECK(runRh(2, c1, &opt) == CL_USAGE && runRh(2, c2, &opt) == CL_USAGE && runRh(2, c3, &opt) == CL_USAGE &&
			  runRh(2, c4, &opt) == CL_USAGE && runRh(2, c5, &opt) == CL_USAGE,
		  "rh: --convert, --to-state, --force and -s/--show-keywords are options of rh-convert (Q-120, Q-123)");
}

int main(void)
{
	rh->commandline.logfile = stderr;

	testDefaults();
	testInput();
	testFlags();
	testConvert();
	testHelpVersion();
	testUsage();
	testOldForm();
	testGCheck();
	testRh();

	return check_summary("test_options");
}
