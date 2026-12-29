/* ------- file: -------------------------- run.c -------------------

	   The main of rh (Q-73 b, c): rhProgramMain is what rh does
	   in every geometry and mode (it replaced rhf1d, rhsc2d, rhsc3d, their
	   gcheck and solveray programs), and rhRunProgram the sequence from the input to the
	   output, for the mode of the program (run, gcheck, or ray, which
	   is ray.c). The geometry comes in
	   through the GeometryProgram of the topology (geometryprogram.h),
	   which has no entry (NULL) for a step another geometry has
	   (fill_mesh in 1-D, convert_scales and the hydrostatic rescale
	   in 2-D and 3-D).

	   Since Q-86 the sequence is the four steps of setatmos.h, and the
	   order of a 1-D run (2-D and 3-D, whose readers are not converted,
	   read and build the atmosphere first, as before) is:
		 1. the rays and the abundances;
		 2. the atmosphere file and its field parsed into a descriptor
			(rhParseAtmosInput), and the model's grid flags set from it
			(rhSetModelGridFlags: whether the wavelength grid has room
			for velocities and for a field);
		 3. the model: the files of OLD_POPULATIONS, atoms, molecules,
			SortLambda, the lines of the background;
		 4. the irradiation at the top (rhParseBoundaryInput: it needs
			Nspect and Nrays);
		 5. rhSetAtmos: the descriptor copied and built, the NON_ICE file
			decoded, the field angles, the populations restart of a TOML
			run (the hook, which needs the model and the atmosphere), the
			records and arrays of the species, the boundary, the
			background, the depth scales, the profiles;
		 6. the restarts of J and of the radiative rates (the program's
			files, attached to the solver), rhInit, rhSolve, rhSynthesize.
	   The B_STRENGTH_CHAR of the options is a field of the model
	   (model->B_char), not checked against an atmosphere.

	   Before Q-73 b each program had its own copy of this sequence and
	   a static state with the Grid and Geometry of its geometry; they
	   differed by those and by those steps only. The state is now made
	   at run time from the topology, once the command line and, for
	   rh, the geometry and mode are known.
	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "statistics.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "solver.h"
#include "state.h"
#include "geometryprogram.h"
#include "atmosio.h"
#include "geomwriters.h"
#include "h5writers.h"
#include "outputpath.h"
#include "atmosread.h"
#include "species.h"
#include "setatmos.h"
#include "atmosinput.h"
#include "modelbuild.h"
#include "statsio.h"
#include "build.h"

/* ------- begin -------------------------- rhFinishStats.c -------- */

void rhFinishStats(RHState *rh)
{
	char path[OUTPUT_PATH_LENGTH];

	rhPrintTime(rh);
	if (!rh->options->outputStats) return;
	if (rhOutputPath(rh, "rhFinishStats", STATS_DOT_OUT, path, sizeof(path)) != RH_OK) {
		/* --- A run's statistics are not worth its status: a warning -- */

		Warning(rh, "rhFinishStats", "Not writing %s: its path is too long", STATS_DOT_OUT);
		ClearError(rh);
		return;
	}
	rhWriteStats(rh, path);
}
/* ------- end ---------------------------- rhFinishStats.c -------- */

/* ------- begin -------------------------- rhRunProgram.c ---------- */

/* --- What a run checks once its model is built (a hook of rhProgramBuild): the HDF5 files against the other
	   files (Q-99), [[output.rays]] before the work (Q-80 b) -- ---------------------------------------- */

static rh_status checkOutputNames(RHState *rh, const GeometryProgram *gp, void *user)
{
	(void) user;
	RH_TRY(rhCheckH5Names(rh));
	return rhCheckRayNames(rh, gp);
}

static rh_status runProgramBody(RHState *rh, const GeometryProgram *gp, enum RunMode mode,
								const GCheckOptions *opt, AtmosReader *ctx, RHAtmosInput *input)
{
	bool_t fromCheckpoint = (rh->commandline.restart && mode == RUN_MODE_RUN);

	/* --- The directory of the outputs, the working directory if none
		   is named, is checked before anything is read or computed
		   (gcheck writes no output; B-119) -- ---------------------- */

	if (mode != RUN_MODE_GCHECK) {
		RH_TRY(rhCheckOutputDir(rh));
		RH_TRY(rhCheckStorageDir(rh));
	}

	/* --- The physics tables, before anything uses the data: the core
		   opens none of these files (Q-74 a). Every mode, also ray; after the checks of the
		   input (gcheck) -- */

	/* --- Ray mode with [[output.rays]]: the state stays the one of the input,
		   every direction runs in a state of its own (Q-80 b) -- ------ */

	if (mode == RUN_MODE_RAY && rh->options->outputRays.count > 0) {
		rh_status status = rhRunRayList(rh, gp);

		rhFinishStats(rh);
		return status;
	}

	RH_TRY(rhProgramReadData(rh));

	if (mode == RUN_MODE_RAY) return runRayBody(rh, gp, ctx, NULL);

	/* --- The model and the atmosphere (rhProgramBuild, which rh-convert --to-state shares; the order of the four steps
		   is Q-86, see above). The checks of the names of the outputs, which only a run has, come once the model is
		   built, before the work -- ------------------------------------------------------------------------ */

	{
		RHBuildParams params = {.mode = mode, .fromCheckpoint = fromCheckpoint, .afterModel = (mode == RUN_MODE_RUN) ? checkOutputNames : NULL};

		RH_TRY(rhProgramBuild(rh, gp, ctx, input, &params));
	}
	if (!fromCheckpoint) {
		RH_TRY(rhReadRestart(rh));        /* Jgas, J, J20, the Imu in memory: read here, not by the core (Q-77) */
		RH_TRY(rhReadRadrateRestart(rh)); /* the radiative rates of a restart, which initScatter restores */
	}
	rhCheckpointBegin(rh);
	if (fromCheckpoint) {
		RH_TRY(rhCheckpointRestore(rh)); /* the state of a solve that stopped, in place of rhInit (Q-113) */
	} else {
		RH_TRY(rhInit(rh, RH_INIT_COLD));
		if (mode == RUN_MODE_RUN) rhCheckpointFresh(rh);
	}

	RH_TRY(stageTimer(rh, 1, STAGE_POLL, "Total initialize"));

	if (mode == RUN_MODE_GCHECK) return gcheckRun(rh, opt);

	/* --- Solve radiative transfer for active ingredients, and the
		   final solutions, polarized if appropriate -- ------------- */

	{
		RHSolveParams  solve = {.NmaxIter = rh->options->input.NmaxIter, .iterLimit = rh->options->input.iterLimit};
		RHSynthRequest synth = {.stokes_full = TRUE};

		RH_TRY(rhSolveProgram(rh, &solve));
		if (rhCheckpointRun.stopped) {
			/* --- Stopped on request with a checkpoint (Q-114): no final solution, no output file, not even the
				   statistics; the status is 75 (rhProgramMainWith) -- ------------------------------------- */

			rhPrintTime(rh);
			return RH_OK;
		}
		RH_TRY(rhSynthesize(rh, &synth));
	}

	/* --- Write output files: the HDF5 files (state.h5, result.h5, diagnostics.h5), each written to .tmp and
		   renamed when it is complete; a failed diagnostics.h5 is a warning, a failed state.h5 or result.h5 is fatal -- ----------------------- */

	RH_TRY(stageTimer(rh, 1, STAGE_START, NULL));
	RH_TRY(rhWriteOutputsH5(rh));
	RH_TRY(stageTimer(rh, 1, STAGE_POLL, "Write output"));
	printWork(rh);
	rhReadOnlyReport(rh, "solved");

	/* --- The rays of output.rays, each in a state of its own built from
		   this one (Q-80 b). The statistics of the run include them, and
		   are written when a ray fails, too -- ------------------------ */

	rh_status status = (mode == RUN_MODE_RUN) ? rhRunOutputRays(rh, gp) : RH_OK;

	rhFinishStats(rh);
	return status;
}

/* --- The reader context lives as long as the run: the atmosphere file
	   of 2-D and 3-D is open between the atmosphere and the boundary
	   radiation, and is closed on every way out -- ---------------- */

rh_status rhRunProgram(RHState *rh, const GeometryProgram *gp, enum RunMode mode,
					   const GCheckOptions *opt)
{
	AtmosReader  ctx;
	RHAtmosInput input;
	rh_status    status;

	atmosReaderInit(&ctx);
	memset(&input, 0, sizeof(input));
	status = runProgramBody(rh, gp, mode, opt, &ctx, &input);
	rhFreeAtmosInput(rh, &input);
	atmosReaderClose(&ctx);
	return status;
}
/* ------- end ---------------------------- rhRunProgram.c ---------- */

/* ------- begin -------------------------- settleRun.c ------------- */

static const char *topologyName(enum Topology t)
{
	return (t == TWO_D_PLANE) ? "plane_2d" : (t == THREE_D_PLANE) ? "plane_3d"
																  : "plane_1d";
}

static const char *geometryName(enum Topology t, bool_t columns)
{
	return columns ? "columns" : topologyName(t);
}

static const char *modeName(enum RunMode m)
{
	return (m == RUN_MODE_GCHECK) ? "gcheck" : (m == RUN_MODE_RAY) ? "ray"
																   : "run"; /* (--to-state is not a mode of --mode) */
}

/* --- The geometry and the mode of the one program: from the command
	   line or from run.geometry and run.mode of the TOML input, which is
	   read for them once here (readRunTable) and again, in full, by
	   readInput. Both given and different, or neither where it is
	   needed, is an error that names the settings. The input is TOML
	   whatever its name (Q-123): a keyword file is a parse error there,
	   with the hint to convert it -- ------------------------------ */

static void settleRun(RHState *rh, enum Topology *topology, enum RunMode *mode, bool_t *columns)
{
	const CommandLine *cl   = &rh->commandline;
	const char        *file = cl->inputFile;
	RunTable           run;

	memset(&run, 0, sizeof(run));
	ExitOnError(rh, readRunTable(rh, file, &run));

	if (cl->geometryGiven && run.hasGeometry && (cl->geometry != run.geometry || cl->columns != run.columns))
		Error(rh, ERROR_LEVEL_2, "rh", "--geometry=%s, but %s has run.geometry = \"%s\": give one of them",
			  geometryName(cl->geometry, cl->columns), file, geometryName(run.geometry, run.columns));
	*columns = FALSE;
	if (cl->geometryGiven) {
		*topology = cl->geometry;
		*columns  = cl->columns;
	} else if (run.hasGeometry) {
		*topology = run.geometry;
		*columns  = run.columns;
	} else {
		Error(rh, ERROR_LEVEL_2, "rh", "run.geometry is required (or --geometry): %s has none", file);
	}

	if (cl->modeGiven && run.hasMode && cl->mode != run.mode)
		Error(rh, ERROR_LEVEL_2, "rh", "--mode=%s, but %s has run.mode = \"%s\": give one of them",
			  modeName(cl->mode), file, modeName(run.mode));
	*mode = (cl->modeGiven) ? cl->mode : (run.hasMode) ? run.mode
													   : RUN_MODE_RUN;

	/* --- The geometry "columns" (Q-89): run mode only -- ------------ */

	if (*columns && *mode != RUN_MODE_RUN)
		Error(rh, ERROR_LEVEL_2, "rh", "the geometry \"columns\" has run mode \"run\" only: the mode is \"%s\" (gcheck and ray are not"
									   " available for a cube)",
			  modeName(*mode));

	/* --- --restart (Q-113): a normal run -- ------------------------- */

	if (cl->restart && (*columns || *mode != RUN_MODE_RUN))
		Error(rh, ERROR_LEVEL_2, "rh", "--restart is for a normal run (plane_1d, plane_2d or plane_3d, run mode); this run is %s",
			  *columns ? "the geometry \"columns\"" : (*mode == RUN_MODE_GCHECK) ? "gcheck mode"
																				 : "ray mode");

	/* --- The gcheck options belong to gcheck mode -- ---------------- */

	if (cl->gcheckOption != NULL && *mode != RUN_MODE_GCHECK) {
		fprintf(stderr, "rh: option '%s' is for gcheck mode only (--mode=gcheck or run.mode = \"gcheck\")\n",
				cl->gcheckOption);
		fprintf(stderr, "Try 'rh --help' for more information.\n");
		rhStateDestroy(rh); /* (the state of the command line: nothing else points to it here, and the leak check sees it otherwise) */
		exit(RH_EXIT_USAGE);
	}
}
/* ------- end ---------------------------- settleRun.c ------------- */

/* ------- begin -------------------------- rhProgramMain.c --------- */

int rhProgramMain(int argc, char *argv[])
{
	return rhProgramMainWith(argc, argv, NULL, NULL);
}

int rhProgramMainWith(int argc, char                                                              *argv[],
					  rh_status (*after)(RHState *rh, const GeometryProgram *gp, void *arg), void *arg)
{
	RHState               *rh = NULL; /* made below: the topology is settled later */
	const GeometryProgram *gp;
	GCheckOptions          opt;
	enum Topology          topology = ONE_D_PLANE; /* settled below */
	enum RunMode           mode     = RUN_MODE_RUN;
	bool_t                 columns  = FALSE;
	const char            *logfileName;
	const double           startWall = wallClock();
	rh_status              made;

	if (rhStateCreate(ONE_D_PLANE, NULL, NULL, &rh) != RH_OK) {
		fprintf(stderr, "%s: no memory for the state\n", argv[0]);
		exit(RH_EXIT_FATAL);
	}

	/* --- The command line, then the geometry and the mode, then the
		   state --                                      -------------- */

	{
		enum CommandLineAction action = parseCommandLine(rh, argc, argv, OPTIONS_RH, &opt, &logfileName);

		if (action == CL_LIST_KEYS) {
			/* --- The keys as JSON on stdout (Q-136): no input, no state of the run; a write error fails as for --help -- */

			rh_status listed = tomlListKeys(stdout);

			rhStateDestroy(rh);
			if (listed != RH_OK) exit(RH_EXIT_FATAL);
			closeStdout(argv[0]);
			exit(EXIT_SUCCESS);
		}
		exitUnlessRun(action, argv, OPTIONS_RH, STATUS_RUN);
	}
	settleRun(rh, &topology, &mode, &columns);
	if (mode == RUN_MODE_GCHECK && checkGCheckOptions(&opt) != CL_RUN) exit(RH_EXIT_FATAL);
	{
		CommandLine cl = rh->commandline;

		rhStateDestroy(rh); /* what the command line made is the command line only */
		cl.mode    = mode;
		cl.columns = columns;
		cl.program = argv[0];
		rh         = rhProgramStateMake(topology, &cl, &gp, &made);
		if (rh == NULL) {
			fprintf(stderr, "%s: no memory for the state\n", argv[0]);
			exit(RH_EXIT_FATAL);
		}
		ExitOnError(rh, made);
		rh->stats.startWall = startWall;
	}

	ExitOnError(rh, openProgram(rh, logfileName));
	ExitOnError(rh, stageTimer(rh, 0, STAGE_START, NULL));
	SetFPEtraps(rh);

	/* --- Read input data and initialize --             -------------- */

	ExitOnError(rh, readInput(rh));
	if (rh->commandline.showconfig || rh->commandline.dumpOptions) {
		/* the configuration is printed (--show-config, --dump-options): nothing was built, so only what the state holds is freed (as a
		   client of the library would, Q-68: not left to exit, where a state that the compiler no longer holds is a leak
		   to the sanitizer) */
		free(rh->solver->geometry);
		free(rh->atmos->grid);
		rh->solver->geometry = NULL;
		rh->atmos->grid      = NULL;
		rhStateDestroy(rh);
		freeTables();
		return EXIT_SUCCESS;
	}

	/* --- A run stops at the end of the next iteration on SIGINT, SIGTERM
		   or SIGUSR1 (ray mode and gcheck have no iterations: their signals
		   keep the default action) -- ------------------------------- */

	if (mode == RUN_MODE_RUN) {
		rhStopCheckpointMode = (rh->options->checkpoint.present && !columns);
		installSignals();
	}

	if (columns)
		ExitOnError(rh, rhRunColumns(rh, gp)); /* a cube of columns (Q-89): run mode, TOML only (settleRun) */
	else
		ExitOnError(rh, rhRunProgram(rh, gp, mode, &opt));
	if (after != NULL && mode == RUN_MODE_RUN && !rhCheckpointRun.stopped) ExitOnError(rh, after(rh, gp, arg));

	{
		/* the exit status is that of the program: the flags of a run, and in
		   ray mode 0 (solveray, which ray mode replaced, never set a flag) */
		int status = (mode == RUN_MODE_RAY) ? EXIT_SUCCESS : (rhCheckpointRun.stopped && !columns) ? RH_EXIT_TEMPFAIL
																								   : ExitStatus(rh);

		/* --- Everything freed, as a client of the library would (Q-68) */

		rhFreeProgramState(rh, gp);
		rhStateDestroy(rh);
		freeTables();
		return status;
	}
}
/* ------- end ---------------------------- rhProgramMain.c --------- */

/* ------- end ---------------------------- run.c ------------------- */
