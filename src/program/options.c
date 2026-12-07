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
	OPT_CONVERT
};

#define BASE_OPTIONS                                         \
	{"help", no_argument, NULL, 'h'},                        \
		{"input", required_argument, NULL, 'i'},             \
		{"logfile", required_argument, NULL, 'l'},           \
		{"quiet", no_argument, NULL, 'q'},                   \
		{"show-keywords", no_argument, NULL, 's'},           \
		{"show-config", no_argument, NULL, OPT_SHOW_CONFIG}, \
		{"convert", no_argument, NULL, OPT_CONVERT},         \
		{"version", no_argument, NULL, 'V'}

static const struct option baseOptions[] = {BASE_OPTIONS, {NULL, 0, NULL, 0}};

static const struct option gcheckOptions[] = {
	BASE_OPTIONS,
	{"steps", required_argument, NULL, OPT_STEPS},
	{"lag", required_argument, NULL, OPT_LAG},
	{"ecnoise", required_argument, NULL, OPT_ECNOISE},
	{"necn", required_argument, NULL, OPT_NECN},
	{"fd", no_argument, NULL, OPT_FD},
	{"fdmax", required_argument, NULL, OPT_FDMAX},
	{"perturb", required_argument, NULL, OPT_PERTURB},
	{NULL, 0, NULL, 0}};

static const char shortOptions[] = "hi:l:qsV";

/* ------- begin -------------------------- parseCommandLine.c ------ */

enum CommandLineAction parseCommandLine(RHState *rh, int argc, char *argv[],
										struct GCheckOptions *gcheck,
										const char          **logfileName)
{
	const struct option *longOptions = (gcheck) ? gcheckOptions : baseOptions;
	int                  c;

	/* --- The defaults --                               -------------- */

	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input),
			 "%s", "keyword.input");
	rh->commandline.quiet        = FALSE;
	rh->commandline.showkeywords = FALSE;
	rh->commandline.showconfig   = FALSE;
	rh->commandline.convert      = FALSE;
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

	while ((c = getopt_long(argc, argv, shortOptions, longOptions, NULL)) != -1) {
		switch (c) {
		case 'h':
			return CL_HELP;
		case 'V':
			return CL_VERSION;
		case 'i':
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
		case OPT_STEPS:
			gcheck->Nsteps = atoi(optarg);
			break;
		case OPT_LAG:
			gcheck->lag = atoi(optarg);
			break;
		case OPT_ECNOISE:
			gcheck->hEcnoise = atof(optarg);
			break;
		case OPT_NECN:
			gcheck->Necn = atoi(optarg);
			break;
		case OPT_FD:
			gcheck->fd = TRUE;
			break;
		case OPT_FDMAX:
			gcheck->fdmax = atof(optarg);
			break;
		case OPT_PERTURB:
			gcheck->perturb = optarg;
			break;
		default:
			return CL_USAGE;
		}
	}
	if (optind < argc) {
		fprintf(stderr, "%s: unexpected argument '%s'\n", argv[0], argv[optind]);
		return CL_USAGE;
	}
	if (rh->commandline.convert && rh->commandline.showconfig) {
		fprintf(stderr, "%s: --convert and --show-config cannot be used together\n", argv[0]);
		return CL_USAGE;
	}
	/* --- The checks of the gcheck options, as before Q-61 -- -------- */

	if (gcheck) {
		if (gcheck->lag < 1 || gcheck->lag > gcheck->Nsteps) {
			fprintf(stderr, "gcheck: need 1 <= --lag <= --steps\n");
			return CL_BAD_VALUE;
		}
		if (gcheck->Necn < 4 || gcheck->Necn % 2 || gcheck->Necn > 64) {
			fprintf(stderr, "gcheck: --necn must be even, from 4 to 64\n");
			return CL_BAD_VALUE;
		}
	}
	return CL_RUN;
}
/* ------- end ---------------------------- parseCommandLine.c ------ */

/* ------- begin -------------------------- showUsage.c ------------- */

static void showUsage(const char *programName, bool_t gcheck,
					  enum ProgramStatuses statuses)
{
	printf("Usage: %s [OPTION]...\n"
		   "Run RH with the keywords of a keyword file.\n\n"
		   "  -i, --input=FILE       read the keywords from FILE (default"
		   " keyword.input);\n"
		   "                         a file whose name ends in .toml is read as a"
		   " TOML configuration\n"
		   "  -l, --logfile=FILE     write the log to FILE instead of"
		   " standard error\n"
		   "  -q, --quiet            leave out the messages (warnings and"
		   " errors stay)\n"
		   "  -s, --show-keywords    print the keywords and their values,"
		   " then exit\n"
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
		   "  -V, --version          output version information and exit\n",
		   programName);
	if (gcheck)
		printf("\nChecks of the map G (docs/SOLVER.md, S-2):\n"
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
			   " with NAME\n");
	if (statuses == STATUS_RUN)
		printf("\nExit status: 0 converged; 1 to 63 completed with problems"
			   " (1: not converged);\n"
			   "64 usage error; 70 fatal error.\n");
	else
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
		fprintf(stderr, "%s: write error: %s\n", programName, strerror(errno));
		exit(RH_EXIT_FATAL);
	}
}
/* ------- end ---------------------------- closeStdout.c ----------- */

/* ------- begin -------------------------- setOptions.c ------------ */

/* --- What a program does with its command line: print the help or
	   the version and exit, end on a usage error, or set the options
	   and open the log file --                        -------------- */

static rh_status commandLine(RHState *rh, int argc, char *argv[],
							 struct GCheckOptions *gcheck,
							 enum ProgramStatuses  statuses)
{
	const char  routineName[] = "setOptions";
	const char *logfileName, *name;
	FILE       *fp;

	switch (parseCommandLine(rh, argc, argv, gcheck, &logfileName)) {
	case CL_HELP:
		showUsage(argv[0], gcheck != NULL, statuses);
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
	/* --- Until the log file is open, messages go to stderr (Log falls
		   back to it while rh->commandline.logfile is NULL) -- ------- */

	if (logfileName != NULL && logfileName[0] != '\0') {
		if ((fp = fopen(logfileName, "w")) == NULL)
			return Fail(rh, RH_E_DATA, routineName, "Unable to open log file %s", logfileName);
		setvbuf(fp, NULL, _IOLBF, BUFSIZ);
		rh->commandline.logfile = fp;
	} else
		rh->commandline.logfile = stderr;

	/* --- A run stops between iterations on the file STOP_RH -- --- */

	installStopFile(rh);

	/* --- With PRD_ANGLE_APPROX a program starts Jgas from a Jgas.dat
		   it finds in the working directory, as RH always did -- ---- */

	rh->commandline.restartJgas = TRUE;
	return RH_OK;
}

rh_status setOptions(RHState *rh, int argc, char *argv[],
					 enum ProgramStatuses statuses)
{
	return commandLine(rh, argc, argv, NULL, statuses);
}

rh_status setOptionsGCheck(RHState *rh, int argc, char *argv[],
						   struct GCheckOptions *opt)
{
	return commandLine(rh, argc, argv, opt, STATUS_RUN);
}
/* ------- end ---------------------------- setOptions.c ------------ */
