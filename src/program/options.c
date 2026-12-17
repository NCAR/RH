/* ------- file: -------------------------- options.c ---------------

	   RH's command line (Q-61): GNU options, read with getopt_long, the
	   same for every program. Replaces RH's own parser (parse.c, with
	   its single-hyphen long options) and the gcheck programs' separate
	   one (gcheckparse.c).

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <getopt.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "solver.h"
#include "program.h"
#include "rh_version.h"

/* --- The options. A short option is its own value; the long-only
	   options of the gcheck programs get values above the characters,
	   and the gcheck table (base + gcheck) is used only by them -- --- */

enum {
	OPT_STEPS = 256,
	OPT_LAG,
	OPT_ECNOISE,
	OPT_NECN,
	OPT_FD,
	OPT_FDMAX,
	OPT_PERTURB,
	OPT_SHOW_CONFIG,
	OPT_CONVERT,
	OPT_GEOMETRY,
	OPT_MODE,
	OPT_TO_STATE,
	OPT_FORCE,
	OPT_RESTART
};

/* (-s/--show-keywords and -o/--output are options of rh-convert only, Q-120) */

#define BASE_OPTIONS                                         \
	{"help", no_argument, NULL, 'h'},                        \
		{"input", required_argument, NULL, 'i'},             \
		{"logfile", required_argument, NULL, 'l'},           \
		{"quiet", no_argument, NULL, 'q'},                   \
		{"show-config", no_argument, NULL, OPT_SHOW_CONFIG}, \
		{"convert", no_argument, NULL, OPT_CONVERT},         \
		{"version", no_argument, NULL, 'V'}

#define GCHECK_OPTIONS                                     \
	{"steps", required_argument, NULL, OPT_STEPS},         \
		{"lag", required_argument, NULL, OPT_LAG},         \
		{"ecnoise", required_argument, NULL, OPT_ECNOISE}, \
		{"necn", required_argument, NULL, OPT_NECN},       \
		{"fd", no_argument, NULL, OPT_FD},                 \
		{"fdmax", required_argument, NULL, OPT_FDMAX},     \
	{                                                      \
		"perturb", required_argument, NULL, OPT_PERTURB    \
	}

static const struct option baseOptions[] = {BASE_OPTIONS, {NULL, 0, NULL, 0}};

static const struct option gcheckOptions[] = {BASE_OPTIONS, GCHECK_OPTIONS, {NULL, 0, NULL, 0}};

/* --- The one program: the gcheck options too (they are an error
	   outside gcheck mode, which main checks), --geometry and --mode -- */

static const struct option rhOptions[] = {
	BASE_OPTIONS,
	{"geometry", required_argument, NULL, OPT_GEOMETRY},
	{"mode", required_argument, NULL, OPT_MODE},
	{"to-state", optional_argument, NULL, OPT_TO_STATE},
	{"force", no_argument, NULL, OPT_FORCE},
	{"restart", optional_argument, NULL, OPT_RESTART},
	GCHECK_OPTIONS,
	{NULL, 0, NULL, 0}};

/* --- rh-convert (Q-120): the keyword file in, TOML out, so --convert is its default and there is no
	   --show-config, --restart or gcheck option; -s/--show-keywords and -o/--output are its own -- ------- */

static const struct option convertOptions[] = {
	{"help", no_argument, NULL, 'h'},
	{"input", required_argument, NULL, 'i'},
	{"output", required_argument, NULL, 'o'},
	{"logfile", required_argument, NULL, 'l'},
	{"quiet", no_argument, NULL, 'q'},
	{"show-keywords", no_argument, NULL, 's'},
	{"version", no_argument, NULL, 'V'},
	{"geometry", required_argument, NULL, OPT_GEOMETRY},
	{"mode", required_argument, NULL, OPT_MODE},
	{"to-state", optional_argument, NULL, OPT_TO_STATE},
	{"force", no_argument, NULL, OPT_FORCE},
	{NULL, 0, NULL, 0}};

static const char shortOptions[]        = "hi:l:qV";
static const char convertShortOptions[] = "hi:l:o:qsV";

/* ------- begin -------------------------- parseCommandLine.c ------ */

static const char *gcheckOptionName(int c)
{
	switch (c) {
	case OPT_STEPS: return "--steps";
	case OPT_LAG: return "--lag";
	case OPT_ECNOISE: return "--ecnoise";
	case OPT_NECN: return "--necn";
	case OPT_FD: return "--fd";
	case OPT_FDMAX: return "--fdmax";
	default: return "--perturb";
	}
}

/* --- The checks of the gcheck options, as before Q-61 -- ---------- */

enum CommandLineAction checkGCheckOptions(const struct GCheckOptions *gcheck)
{
	if (gcheck->lag < 1 || gcheck->lag > gcheck->Nsteps) {
		fprintf(stderr, "gcheck: need 1 <= --lag <= --steps\n");
		return CL_BAD_VALUE;
	}
	if (gcheck->Necn < 4 || gcheck->Necn % 2 || gcheck->Necn > 64) {
		fprintf(stderr, "gcheck: --necn must be even, from 4 to 64\n");
		return CL_BAD_VALUE;
	}
	return CL_RUN;
}

enum CommandLineAction parseCommandLine(RHState *rh, int argc, char *argv[],
										enum OptionTable table, struct GCheckOptions *gcheck,
										const char **logfileName)
{
	const struct option *longOptions = (table == OPTIONS_RH) ? rhOptions : (table == OPTIONS_CONVERT) ? convertOptions
																	   : (table == OPTIONS_GCHECK)    ? gcheckOptions
																									  : baseOptions;
	bool_t               inputGiven  = FALSE;
	int                  c;

	/* --- The defaults --                               -------------- */

	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input),
			 "%s", "keyword.input");
	rh->commandline.quiet          = FALSE;
	rh->commandline.showkeywords   = FALSE;
	rh->commandline.showconfig     = FALSE;
	rh->commandline.convert        = FALSE;
	rh->commandline.geometryGiven  = FALSE;
	rh->commandline.columns        = FALSE;
	rh->commandline.modeGiven      = FALSE;
	rh->commandline.toState        = FALSE;
	rh->commandline.toStateForce   = FALSE;
	rh->commandline.restart        = FALSE;
	rh->commandline.restartFile[0] = '\0';
	rh->commandline.outputFile[0]  = '\0';
	snprintf(rh->commandline.toStateFile, sizeof(rh->commandline.toStateFile), "%s", "converted_state.h5");
	rh->commandline.gcheckOption = NULL;
	*logfileName                 = NULL;

	if (gcheck) {
		gcheck->Nsteps   = 30;
		gcheck->lag      = 3;
		gcheck->Necn     = 8;
		gcheck->hEcnoise = 0.0;
		gcheck->fd       = FALSE;
		gcheck->fdmax    = 1.0E-1;
		gcheck->perturb  = NULL;
	}
	/* --- getopt keeps its state in globals: start it afresh, so that
		   a command line can be read more than once (the unit
		   test) --                                      -------------- */

#if defined(__GLIBC__)
	optind = 0;
#else
	optreset = 1;
	optind   = 1;
#endif
	opterr = 1;

	/* --- getopt_long prints its own message for an unknown option or
		   a missing argument (and returns '?') --       -------------- */

	while ((c = getopt_long(argc, argv, (table == OPTIONS_CONVERT) ? convertShortOptions : shortOptions, longOptions, NULL)) != -1) {
		switch (c) {
		case 'h':
			return CL_HELP;
		case 'V':
			return CL_VERSION;
		case 'i':
			inputGiven = TRUE;
			if (strlen(optarg) >= sizeof(rh->commandline.keyword_input)) {
				fprintf(stderr,
						"%s: argument of option '-i/--input' too long (at most %zu characters)\n",
						argv[0], sizeof(rh->commandline.keyword_input) - 1);
				return CL_USAGE;
			}
			snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input),
					 "%s", optarg);
			break;
		case 'l':
			*logfileName = optarg;
			break;
		case 'o':
			if (optarg[0] == '\0' || strlen(optarg) >= sizeof(rh->commandline.outputFile)) {
				fprintf(stderr, "%s: argument of option '-o/--output' empty or too long (at most %zu characters)\n",
						argv[0], sizeof(rh->commandline.outputFile) - 1);
				return CL_USAGE;
			}
			snprintf(rh->commandline.outputFile, sizeof(rh->commandline.outputFile), "%s", optarg);
			break;
		case 'q':
			rh->commandline.quiet = TRUE;
			break;
		case 's':
			rh->commandline.showkeywords = TRUE;
			break;
		case OPT_SHOW_CONFIG:
			/* --- The programs end after readInput when showkeywords is
				   set; readInput prints the configuration, not the
				   keyword table, when showconfig is set (Q-72 b2) -- - */
			rh->commandline.showconfig   = TRUE;
			rh->commandline.showkeywords = TRUE;
			break;
		case OPT_CONVERT:
			/* --- Likewise: readInput writes the TOML configuration
				   equivalent to the keyword file (Q-72 c) -- --------- */
			rh->commandline.convert      = TRUE;
			rh->commandline.showkeywords = TRUE;
			break;
		case OPT_GEOMETRY:
			if (!strcmp(optarg, "plane_1d"))
				rh->commandline.geometry = ONE_D_PLANE;
			else if (!strcmp(optarg, "plane_2d"))
				rh->commandline.geometry = TWO_D_PLANE;
			else if (!strcmp(optarg, "plane_3d"))
				rh->commandline.geometry = THREE_D_PLANE;
			else if (!strcmp(optarg, "columns") && table != OPTIONS_CONVERT) {
				rh->commandline.geometry = ONE_D_PLANE; /* each column is a plane_1d atmosphere (Q-89) */
				rh->commandline.columns  = TRUE;
			} else {
				fprintf(stderr, "%s: invalid argument '%s' for '--geometry' (plane_1d, plane_2d, plane_3d%s)\n",
						argv[0], optarg, (table == OPTIONS_CONVERT) ? "" : " or columns");
				return CL_USAGE;
			}
			rh->commandline.geometryGiven = TRUE;
			break;
		case OPT_MODE:
			if (!strcmp(optarg, "run"))
				rh->commandline.mode = RUN_MODE_RUN;
			else if (!strcmp(optarg, "gcheck") && table != OPTIONS_CONVERT)
				rh->commandline.mode = RUN_MODE_GCHECK;
			else if (!strcmp(optarg, "ray"))
				rh->commandline.mode = RUN_MODE_RAY;
			else {
				fprintf(stderr, "%s: invalid argument '%s' for '--mode' (run%s or ray)\n", argv[0], optarg,
						(table == OPTIONS_CONVERT) ? "" : ", gcheck");
				return CL_USAGE;
			}
			rh->commandline.modeGiven = TRUE;
			break;
		case OPT_TO_STATE:
			rh->commandline.toState = TRUE;
			if (optarg != NULL) {
				if (optarg[0] == '\0' || strlen(optarg) >= sizeof(rh->commandline.toStateFile)) {
					fprintf(stderr, "%s: argument of option '--to-state' empty or too long (at most %zu characters)\n",
							argv[0], sizeof(rh->commandline.toStateFile) - 1);
					return CL_USAGE;
				}
				snprintf(rh->commandline.toStateFile, sizeof(rh->commandline.toStateFile), "%s", optarg);
			}
			break;
		case OPT_FORCE:
			rh->commandline.toStateForce = TRUE;
			break;
		case OPT_RESTART:
			rh->commandline.restart = TRUE;
			if (optarg != NULL) {
				if (optarg[0] == '\0' || strlen(optarg) >= sizeof(rh->commandline.restartFile)) {
					fprintf(stderr, "%s: argument of option '--restart' empty or too long (at most %zu characters)\n",
							argv[0], sizeof(rh->commandline.restartFile) - 1);
					return CL_USAGE;
				}
				snprintf(rh->commandline.restartFile, sizeof(rh->commandline.restartFile), "%s", optarg);
			}
			break;
		case OPT_STEPS:
			gcheck->Nsteps = atoi(optarg);
			goto gcheckGiven;
		case OPT_LAG:
			gcheck->lag = atoi(optarg);
			goto gcheckGiven;
		case OPT_ECNOISE:
			gcheck->hEcnoise = atof(optarg);
			goto gcheckGiven;
		case OPT_NECN:
			gcheck->Necn = atoi(optarg);
			goto gcheckGiven;
		case OPT_FD:
			gcheck->fd = TRUE;
			goto gcheckGiven;
		case OPT_FDMAX:
			gcheck->fdmax = atof(optarg);
			goto gcheckGiven;
		case OPT_PERTURB:
			gcheck->perturb = optarg;
		gcheckGiven:
			if (rh->commandline.gcheckOption == NULL) rh->commandline.gcheckOption = gcheckOptionName(c);
			break;
		default:
			return CL_USAGE;
		}
	}
	if ((table == OPTIONS_RH || table == OPTIONS_CONVERT) && optind < argc) {
		/* --- The one program (and rh-convert) takes the input file as an argument -- --- */

		if (inputGiven) {
			fprintf(stderr, "%s: the input file is given twice (-i/--input and an argument)\n", argv[0]);
			return CL_USAGE;
		}
		if (optind + 1 < argc) {
			fprintf(stderr, "%s: unexpected argument '%s'\n", argv[0], argv[optind + 1]);
			return CL_USAGE;
		}
		if (strlen(argv[optind]) >= sizeof(rh->commandline.keyword_input)) {
			fprintf(stderr, "%s: input file name too long (at most %zu characters)\n", argv[0],
					sizeof(rh->commandline.keyword_input) - 1);
			return CL_USAGE;
		}
		snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", argv[optind]);
		optind++;
	}
	if (optind < argc) {
		fprintf(stderr, "%s: unexpected argument '%s'\n", argv[0], argv[optind]);
		return CL_USAGE;
	}
	if (table == OPTIONS_CONVERT) {
		/* --- rh-convert converts; -s prints the keyword table instead -- */

		if (rh->commandline.showkeywords && rh->commandline.toState) {
			fprintf(stderr, "%s: --to-state and --show-keywords cannot be used together\n", argv[0]);
			return CL_USAGE;
		}
		if (rh->commandline.showkeywords && rh->commandline.outputFile[0] != '\0') {
			fprintf(stderr, "%s: --output belongs to the conversion, not to --show-keywords\n", argv[0]);
			return CL_USAGE;
		}
		rh->commandline.convert      = !rh->commandline.showkeywords;
		rh->commandline.showkeywords = TRUE; /* as for rh --convert: the program ends after readInput (-s: with the table) */
	}
	if (rh->commandline.convert && rh->commandline.showconfig) {
		fprintf(stderr, "%s: --convert and --show-config cannot be used together\n", argv[0]);
		return CL_USAGE;
	}
	{
		/* --- the result file is in the directory of the state file -- */

		const char *slash = strrchr(rh->commandline.toStateFile, '/');
		int         len   = (slash != NULL) ? (int) (slash - rh->commandline.toStateFile + 1) : 0;

		if (snprintf(rh->commandline.toResultFile, sizeof(rh->commandline.toResultFile), "%.*sconverted_result.h5", len,
					 rh->commandline.toStateFile) >= (int) sizeof(rh->commandline.toResultFile) ||
			snprintf(rh->commandline.toRaysFile, sizeof(rh->commandline.toRaysFile), "%.*sconverted_rays.h5", len,
					 rh->commandline.toStateFile) >= (int) sizeof(rh->commandline.toRaysFile)) {
			fprintf(stderr, "%s: the path of the state file is too long\n", argv[0]);
			return CL_USAGE;
		}
	}
	if (rh->commandline.toState && !rh->commandline.convert) {
		fprintf(stderr, "%s: --to-state belongs to --convert (rh --convert -i keyword.input --to-state[=FILE], or rh-convert)\n", argv[0]);
		return CL_USAGE;
	}
	if (rh->commandline.restart && table != OPTIONS_RH) {
		fprintf(stderr, "%s: --restart is an option of rh\n", argv[0]);
		return CL_USAGE;
	}
	if (rh->commandline.restart && rh->commandline.convert) {
		fprintf(stderr, "%s: --restart and --convert cannot be used together\n", argv[0]);
		return CL_USAGE;
	}
	if (rh->commandline.toStateForce && !rh->commandline.toState) {
		fprintf(stderr, "%s: --force belongs to --to-state\n", argv[0]);
		return CL_USAGE;
	}
	/* --- (the one program checks them once its mode is known) -- ---- */

	if (table == OPTIONS_GCHECK) return checkGCheckOptions(gcheck);
	return CL_RUN;
}
/* ------- end ---------------------------- parseCommandLine.c ------ */

/* ------- begin -------------------------- showUsage.c ------------- */

static void showUsage(const char *programName, enum OptionTable table,
					  enum ProgramStatuses statuses)
{
	bool_t gcheck = (table == OPTIONS_GCHECK || table == OPTIONS_RH), one = (table == OPTIONS_RH);

	if (table == OPTIONS_CONVERT) {
		printf("Usage: %s [OPTION]... [INPUT]\n"
			   "Convert a keyword file (and the list files it names) to a TOML configuration, with the"
			   " files of\nan earlier run of it if asked.\n\n"
			   "  -i, --input=FILE       the keyword file (default keyword.input), or give it as an"
			   " argument\n"
			   "      --geometry=NAME    plane_1d, plane_2d or plane_3d: the geometry of the run"
			   " (required; a keyword\n"
			   "                         file does not say it)\n"
			   "      --mode=NAME        run (default) or ray: the mode of the run (ray reads ray.input)\n"
			   "  -o, --output=FILE      write the TOML configuration to FILE (default standard output)\n"
			   "      --to-state[=FILE]  also read the restart files of the run (J.dat, populations,"
			   " rates, ...)\n"
			   "                         and write them to the state file FILE (default converted_state.h5;"
			   " the TOML\n"
			   "                         says restart.state_file = FILE); the results (spectrum.out, ...) go"
			   " to\n"
			   "                         converted_result.h5 and the ray files of ray mode (spectrum_<mu>)"
			   " to\n"
			   "                         converted_rays.h5 next to it\n"
			   "      --force            with --to-state: go on after a failed check of the files"
			   " against the\n"
			   "                         inputs (the state file records it)\n"
			   "  -s, --show-keywords    print the keywords and their values, then exit (no"
			   " conversion)\n"
			   "  -l, --logfile=FILE     write the log to FILE instead of standard error\n"
			   "  -q, --quiet            leave out the messages (warnings and errors stay)\n"
			   "  -h, --help             display this help and exit\n"
			   "  -V, --version          output version information and exit\n"
			   "\nThe configuration is read back as rh reads it and compared with the keyword"
			   " file's before it\nis written. Exit status: 0 success; 64 usage error; 70 fatal error.\n",
			   programName);
		return;
	}
	if (one)
		printf("Usage: %s [OPTION]... [INPUT]\n"
			   "Run RH in one of its geometries and modes, with the keywords of a keyword"
			   " file or\nthe configuration of a TOML file.\n\n"
			   "  -i, --input=FILE       read the keywords from FILE (default"
			   " keyword.input), or give\n"
			   "                         the file as an argument; a file whose name ends"
			   " in .toml is read\n"
			   "                         as a TOML configuration\n"
			   "      --geometry=NAME    plane_1d, plane_2d, plane_3d or columns (run.geometry of"
			   " a TOML file;\n"
			   "                         required for a keyword file; columns: a cube of columns,"
			   " TOML only)\n"
			   "      --mode=NAME        run (default), gcheck or ray (run.mode of a TOML"
			   " file)\n"
			   "      --to-state[=FILE]  with --convert of a keyword file: also read the restart"
			   " files of\n"
			   "                         the run (J.dat, populations, rates, ...) and write them"
			   " to the state file\n"
			   "                         FILE (default converted_state.h5; the TOML says"
			   " restart.state_file = FILE);\n"
			   "                         the results (spectrum.out, ...) go to converted_result.h5 and the ray files\n"
			   "                         of ray mode (spectrum_<mu>) to converted_rays.h5 next to it\n"
			   "      --force            with --to-state: go on after a failed check of the files"
			   " against the\n"
			   "                         inputs (the state file records it)\n"
			   "      --restart[=FILE]   continue the run from a checkpoint written with"
			   " [checkpoint] (TOML\n"
			   "                         only), with the same configuration: FILE, or"
			   " [checkpoint] file in\n"
			   "                         output.dir\n",
			   programName);
	else
		printf("Usage: %s [OPTION]...\n"
			   "Run RH with the keywords of a keyword file.\n\n"
			   "  -i, --input=FILE       read the keywords from FILE (default"
			   " keyword.input);\n"
			   "                         a file whose name ends in .toml is read as a"
			   " TOML configuration\n",
			   programName);
	printf(
		"  -l, --logfile=FILE     write the log to FILE instead of"
		" standard error\n"
		"  -q, --quiet            leave out the messages (warnings and"
		" errors stay)\n"
		"      --show-config      print the configuration read (the keywords"
		" or the TOML file)\n"
		"                         as TOML, with the default and derived values"
		" as comments, then exit\n"
		"                         (for reading: with the # of the comments removed"
		" the keys\n"
		"                         may not be valid together)\n"
		"      --convert          read a keyword file (and the list files it names) and"
		" write the\n"
		"                         equivalent TOML configuration to standard output,"
		" then exit\n"
		"  -h, --help             display this help and exit\n"
		"  -V, --version          output version information and exit\n");
	if (gcheck)
		printf("\nChecks of the map G (docs/SOLVER.md, S-2%s):\n"
			   "      --steps=N          plain steps of G from the starting"
			   " state (default 30)\n"
			   "      --lag=N            the earlier state, N steps before"
			   " the end (default 3)\n"
			   "      --ecnoise=H        estimate the noise of G with"
			   " ECnoise, relative step H\n"
			   "      --necn=N           ECnoise points: even, 4 to 64"
			   " (default 8)\n"
			   "      --fd               finite-difference Jacobian"
			   " products\n"
			   "      --fdmax=F          the largest finite-difference step"
			   " (default 0.1)\n"
			   "      --perturb=NAME     ECnoise and finite-difference"
			   " directions only in the\n"
			   "                         blocks of x whose name starts"
			   " with NAME\n",
			   (one) ? "; for --mode=gcheck only" : "");
	if (statuses == STATUS_RUN) {
		printf("\nExit status: 0 converged; 1 to 63 completed with problems"
			   " (1: not converged);\n"
			   "64 usage error; 70 fatal error; 75 stopped on request with a checkpoint written"
			   " ([checkpoint]:\nno outputs, continue with --restart).\n");
		if (one) printf("Ray mode exits with 0 (success), 64 or 70.\n");
	} else
		printf("\nExit status: 0 success; 64 usage error; 70 fatal error.\n");
}
/* ------- end ---------------------------- showUsage.c ------------- */

/* ------- begin -------------------------- closeStdout.c ----------- */

/* --- After --help or --version: a write error on stdout (a full
	   disk) shows only when the buffer is flushed. As GNU's close_stdout,
	   report it and fail: status 70, since 1 to 63 are the flags of a
	   run --                                          -------------- */

static void closeStdout(const char *programName)
{
	if (fflush(stdout) != 0 || ferror(stdout) || fclose(stdout) != 0) {
		fprintf(stderr, "%s: write error: %s\n", programName, RH_STRERROR(errno));
		exit(RH_EXIT_FATAL);
	}
}
/* ------- end ---------------------------- closeStdout.c ----------- */

/* ------- begin -------------------------- setOptions.c ------------ */

/* --- What a program does with its command line: print the help or
	   the version and exit, end on a usage error (the part of it that
	   needs no state, exitUnlessRun), set the options and open the log
	   file (openProgram). rhProgramMain does the two apart, with the
	   state made in between; setOptions is for the test drivers, which
	   have the topology fixed -- ------------ */

void exitUnlessRun(enum CommandLineAction action, char *argv[], enum OptionTable table,
				   enum ProgramStatuses statuses)
{
	const char *name;

	switch (action) {
	case CL_HELP:
		showUsage(argv[0], table, statuses);
		closeStdout(argv[0]);
		exit(EXIT_SUCCESS);
	case CL_VERSION:
		name = strrchr(argv[0], '/');
		printf("%s (RH) %s", (name) ? name + 1 : argv[0], RH_VERSION);
		if (RH_GIT_DESCRIBE[0] != '\0') printf(" (git %s)", RH_GIT_DESCRIBE);
		printf("\n");
		closeStdout(argv[0]);
		exit(EXIT_SUCCESS);
	case CL_USAGE:
		fprintf(stderr, "Try '%s --help' for more information.\n", argv[0]);
		exit(RH_EXIT_USAGE);
	case CL_BAD_VALUE:
		exit(RH_EXIT_FATAL);
	case CL_RUN:
		break;
	}
}

rh_status openProgram(RHState *rh, const char *logfileName)
{
	const char routineName[] = "setOptions";
	FILE      *fp;

	/* --- Until the log file is open, messages go to stderr (Log falls
		   back to it while rh->commandline.logfile is NULL) -- ------- */

	rh->commandline.logName = (logfileName != NULL && logfileName[0] != '\0') ? logfileName : NULL;
	if (logfileName != NULL && logfileName[0] != '\0') {
		if ((fp = fopen(logfileName, "w")) == NULL)
			return Fail(rh, RH_E_DATA, routineName, "Unable to open log file %s", logfileName);
		setvbuf(fp, NULL, _IOLBF, BUFSIZ);
		rh->commandline.logfile = fp;
	} else
		rh->commandline.logfile = stderr;

	/* --- A run stops between iterations on a signal or the stop file
		   (rh->options->stopFile, read at each poll) -- ------------- */

	installStop(rh);

	return RH_OK;
}

static rh_status commandLine(RHState *rh, int argc, char *argv[], enum OptionTable table,
							 struct GCheckOptions *gcheck, enum ProgramStatuses statuses)
{
	const char *logfileName;

	exitUnlessRun(parseCommandLine(rh, argc, argv, table, gcheck, &logfileName), argv, table, statuses);
	return openProgram(rh, logfileName);
}

rh_status setOptions(RHState *rh, int argc, char *argv[],
					 enum ProgramStatuses statuses)
{
	return commandLine(rh, argc, argv, OPTIONS_PLAIN, NULL, statuses);
}

/* ------- end ---------------------------- setOptions.c ------------ */
