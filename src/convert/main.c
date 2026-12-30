/* ------- file: -------------------------- main.c ------------------

	   rh-convert (Q-116, Q-120): the program that reads a keyword file
	   (keyword.input and the list files it names, and ray.input for ray
	   mode) and writes the TOML configuration that is equivalent to it,
	   read back as rh reads TOML and compared before it is written; with
	   --to-state also the files of the earlier run of that keyword file
	   (J.dat, the populations, rates, spectrum.out, the ray files, ...)
	   as state.h5, converted_result.h5 and converted_rays.h5; with
	   --show-keywords the keyword table. It took these over from rh
	   (rh --convert, --to-state and -s); rh reads TOML only (Q-123).

	   The geometry is not in a keyword file: --geometry is required
	   (plane_1d, plane_2d or plane_3d), as for rh. The command line
	   is that of src/program/options.c (OPTIONS_CONVERT).

	   Exit status: 0 success, 64 usage error, 70 fatal error.
	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "statistics.h"
#include "program.h"
#include "build.h"
#include "tostate.h"
#include "readkeywords.h"

/* ------- begin -------------------------- main.c ------------------ */

static const char *outputFile = NULL; /* -o: removed again when the conversion fails */

static void removeOutput(void)
{
	if (outputFile != NULL) unlink(outputFile);
}

static const char *modeName(enum RunMode m)
{
	return (m == RUN_MODE_RAY) ? "ray" : "run";
}

int main(int argc, char *argv[])
{
	RHState               *rh = NULL; /* made below: the topology is settled later */
	const GeometryProgram *gp;
	const char            *logfileName;
	CommandLine            cl;
	rh_status              made;
	LegacyKeywords         keywords; /* the keyword table of the file (F-24, Q-163) */
	const double           startWall = wallClock();

	if (rhStateCreate(ONE_D_PLANE, NULL, NULL, &rh) != RH_OK) {
		fprintf(stderr, "%s: no memory for the state\n", argv[0]);
		exit(RH_EXIT_FATAL);
	}

	/* --- The command line, then the geometry and the mode -- ------- */

	exitUnlessRun(parseCommandLine(rh, argc, argv, OPTIONS_CONVERT, NULL, &logfileName), argv, OPTIONS_CONVERT,
				  STATUS_PLAIN);
	cl = rh->commandline;
	if (!cl.geometryGiven)
		Error(rh, ERROR_LEVEL_2, "rh-convert",
			  "a keyword file does not say its geometry: give --geometry (plane_1d, plane_2d or plane_3d)");
	if (isTomlName(cl.inputFile))
		Error(rh, ERROR_LEVEL_2, "rh-convert",
			  "rh-convert converts a keyword file, but %s is a TOML configuration (its name ends in .toml): rh reads it as it is",
			  cl.inputFile);
	if (cl.toState) {
		if (cl.modeGiven && cl.mode != RUN_MODE_RUN)
			Error(rh, ERROR_LEVEL_2, "rh-convert", "--to-state is a mode of its own: not with --mode=%s", modeName(cl.mode));
		cl.mode = RUN_MODE_TOSTATE;
	} else if (!cl.modeGiven)
		cl.mode = RUN_MODE_RUN;
	cl.program = argv[0];
	rhStateDestroy(rh); /* what the command line made is the command line only */

	/* --- The state of the geometry, the log, the input -- ----------- */

	rh = rhProgramStateMake(cl.geometry, &cl, &gp, &made);
	if (rh == NULL) {
		fprintf(stderr, "%s: no memory for the state\n", argv[0]);
		exit(RH_EXIT_FATAL);
	}
	ExitOnError(rh, made);
	rh->stats.startWall = startWall;
	ExitOnError(rh, openProgram(rh, logfileName));
	ExitOnError(rh, stageTimer(rh, 0, STAGE_START, NULL));
	SetFPEtraps(rh);

	if (cl.outputFile[0] != '\0') {
		if (freopen(cl.outputFile, "w", stdout) == NULL)
			Error(rh, ERROR_LEVEL_2, "rh-convert", "Unable to open output file %s", cl.outputFile);
		outputFile = cl.outputFile;
		atexit(removeOutput);
	}
	ExitOnError(rh, readInputKeywords(rh, &keywords)); /* the keyword file: --show-keywords prints the table, else the TOML document is written */
	outputFile = NULL;                                 /* (the document is complete; a failure of --to-state leaves it) */

	if (!cl.toState) {
		free(rh->solver->geometry);
		free(rh->atmos->grid);
		exit(EXIT_SUCCESS);
	}

	/* --- --to-state: the files of the run, from the model built for its inputs -- */

	ExitOnError(rh, rhConvertToState(rh, gp));
	rhFreeProgramState(rh, gp);
	rhStateDestroy(rh);
	freeTables();
	return EXIT_SUCCESS;
}
/* ------- end ---------------------------- main.c ------------------ */
