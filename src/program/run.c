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
#include "xdr.h"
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
#include "tostate.h"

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

/* --- rhReadStatePopsRestart as a hook of rhSetAtmos (user is not used) -- */

static rh_status readStatePopsHook(RHState *rh, void *user)
{
	(void) user;
	return rhReadStatePopsRestart(rh);
}

/* ------- begin -------------------------- writeOutputs.c --------- */

/* --- The output files of a run: a keyword file run writes the XDR files; a
	   TOML run writes the HDF5 files only (Q-99, Q-100), written to .tmp and
	   listed in h5 -- ---------------------------------------------- */

static rh_status writeXDROutputs(RHState *rh)
{
	int       nact;
	Atom     *atom;
	Molecule *molecule;

	RH_TRY(writeInput(rh));
	RH_TRY(writeAtmos(rh));
	RH_TRY(rhWriteGeometry(rh));
	RH_TRY(writeSpectrum(rh));
	RH_TRY(writeJ(rh));
	RH_TRY(jgasWrite(rh));
	RH_TRY(rhWriteFlux(rh, FLUX_DOT_OUT));

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];

		RH_TRY(writeAtom(rh, atom));
		RH_TRY(writePopulations(rh, atom));
		RH_TRY(writeRadRate(rh, atom));
		RH_TRY(writeCollisionRate(rh, atom));
		RH_TRY(writeDamping(rh, atom));
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];
		RH_TRY(writeMolPops(rh, molecule));
	}
	return RH_OK;
}

static rh_status writeOutputs(RHState *rh, H5Pending *h5)
{
	/* --- A keyword file run writes the XDR files and no HDF5. A TOML run
		   writes no XDR file (Q-100: its restarts read state.h5): the HDF5
		   files, from the final state, the metals and molecules too, once,
		   not by the hook of the background -- --------------------- */

	if (!rh->options->toml) RH_TRY(writeXDROutputs(rh));

	if (rh->options->input.resultFile[0] != '\0') RH_TRY(rhWriteResultH5(rh, h5));
	if (rh->options->input.stateFile[0] != '\0') RH_TRY(rhWriteStateH5(rh, h5));

	if (!rh->options->toml) RH_TRY(writeOpacity(rh)); /* (it recomputes parts of the state: the HDF5 files of the state are written before it) */
	RH_TRY(rhWriteDiagnosticsH5(rh, h5));
	return RH_OK;
}
/* ------- end ---------------------------- writeOutputs.c --------- */

/* ------- begin -------------------------- rhRunProgram.c ---------- */

static rh_status runProgramBody(RHState *rh, const GeometryProgram *gp, enum RunMode mode,
								const GCheckOptions *opt, AtmosReader *ctx, RHAtmosInput *input)
{
	bool_t    oneD           = (gp->topology == ONE_D_PLANE);
	bool_t    fromCheckpoint = (rh->commandline.restart && mode == RUN_MODE_RUN);
	rh_status status;
	ToState   toState;

	if (mode == RUN_MODE_GCHECK && !rh->options->toml && rh->options->input.solver != SOLVER_FIXED_POINT) {
		/* (a TOML file has been checked in its own terms by the reader) */
		Error(rh, ERROR_LEVEL_2, "gcheck",
			  "gcheck checks the map G of SOLVER = FIXED_POINT: set"
			  " SOLVER = FIXED_POINT\n in keyword.input, with the"
			  " keyword settings it requires");
	}
	/* --- The directory of the outputs, the working directory if none
		   is named, is checked before anything is read or computed
		   (gcheck writes no output; B-119) -- ---------------------- */

	if (mode != RUN_MODE_GCHECK && mode != RUN_MODE_TOSTATE) {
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

	RH_TRY(rhReadData(rh));
	RH_TRY(rhAttachStores(rh)); /* the file store of the background, if it is the file (Q-75 b) */

	if (mode == RUN_MODE_RAY) return runRayBody(rh, gp, ctx, NULL);

	RH_TRY(rhAttachAnalysisWriter(rh)); /* metals.out and molecules.out of Background (Q-78 a) */

	rh->solver->radiation.updateJ = TRUE;

	/* --- The order of the four steps (Q-86). A 1-D atmosphere is parsed
		   first, and the model is built with the grid flags of the
		   parsed atmosphere, before the atmosphere is set (rhSetAtmos:
		   the built atmosphere, the arrays of the species, the boundary,
		   the background, the depth scales, the profiles). 2-D and 3-D,
		   whose readers are not converted, still read and build the
		   atmosphere (rhReadAtmosphere) before the model, and
		   rhSetAtmos does the rest -- ---------------------------- */

	stageTimer(rh, 1, STAGE_START, NULL);
	RH_TRY(rhModelBuildBegin(rh)); /* the rays and the abundances */
	if (oneD) {
		RH_TRY(rhParseAtmosInput(rh, ctx, input)); /* the file and the field, in the units of the file */
		rhSetModelGridFlags(rh, input);            /* the model is built for this atmosphere */
	} else {
		RH_TRY(rhReadAtmosphere(rh, gp, ctx)); /* parsed, built, and the NON_ICE file decoded (Q-74 b, c) */
		if (rh->atmos->Stokes) gp->Bproject(rh);
		if (gp->fill_mesh) RH_TRY(gp->fill_mesh(rh, rh->solver->geometry));
	}

	RH_TRY(rhReadPopsRestart(rh)); /* the files of OLD_POPULATIONS, read here, not by the core (Q-77) */
	RH_TRY(rhModelBuildEnd(rh));   /* the atomic and molecular models, SortLambda, the lines of the background */
	rhReadOnlyReport(rh, "built");
	if (mode == RUN_MODE_RUN) RH_TRY(rhCheckH5Names(rh));      /* the HDF5 files against the other files (Q-99) */
	if (mode == RUN_MODE_RUN) RH_TRY(rhCheckRayNames(rh, gp)); /* [[output.rays]], before the work (Q-80 b) */

	if (oneD) RH_TRY(rhParseBoundaryInput(rh, input)); /* the irradiation at the top: it needs Nspect and Nrays */

	{
		/* --- A TOML run's populations from state.h5, checked against the
			   levels of the model and the atmosphere (Q-100), are read by the
			   core's hook once the atmosphere is built, before the arrays of the
			   species consume them -- --------------------------------- */

		/* --- rh --restart: the checkpoint holds the whole state and supersedes restart.* (Q-113): the files of the restart
			   are not read -- ------------------------------------------------------------------------- */

		RHSetAtmosParams params = {.analyze = (mode == RUN_MODE_RUN || mode == RUN_MODE_TOSTATE), .beforeArrays = fromCheckpoint ? NULL : readStatePopsHook, .afterBuild = parseNonIceHook};

		RH_TRY(oneD ? rhSetAtmos(rh, input, &params) : rhSetAtmosReader(rh, gp, ctx, &params));
	}
	if (mode == RUN_MODE_TOSTATE) RH_TRY(rhToStateCheck(rh, &toState)); /* the files of the old run against the inputs (Q-107) */
	if (!rh->commandline.toStateResultsOnly && !fromCheckpoint) {
		RH_TRY(rhReadRestart(rh));        /* Jgas, J, J20, the Imu in memory: read here, not by the core (Q-77) */
		RH_TRY(rhReadRadrateRestart(rh)); /* the radiative rates of a restart, which initScatter restores */
	}
	if (mode == RUN_MODE_TOSTATE) return rhToStateFinish(rh, gp, &toState); /* state.h5, before initScatter rewrites J */
	rhCheckpointBegin(rh);
	if (fromCheckpoint) {
		RH_TRY(rhCheckpointRestore(rh)); /* the state of a solve that stopped, in place of rhInit (Q-113) */
	} else {
		RH_TRY(rhInit(rh, RH_INIT_COLD));
		if (mode == RUN_MODE_RUN) rhCheckpointFresh(rh);
	}

	stageTimer(rh, 1, STAGE_POLL, "Total initialize");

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

	/* --- Write output files --                         -------------- */

	stageTimer(rh, 1, STAGE_START, NULL);

	{
		/* --- The HDF5 files are renamed together when every output is
			   written; a failure leaves none of them (their .tmp are removed) -- */

		H5Pending h5set;

		memset(&h5set, 0, sizeof h5set);
		status = writeOutputs(rh, &h5set);
		if (status == RH_OK)
			status = rhPublishH5(rh, &h5set);
		else
			rhDiscardH5(&h5set);
		RH_TRY(status);
	}

	stageTimer(rh, 1, STAGE_POLL, "Write output");
	printWork(rh);
	rhReadOnlyReport(rh, "solved");

	/* --- The rays of output.rays, each in a state of its own built from
		   this one (Q-80 b). The statistics of the run include them, and
		   are written when a ray fails, too -- ------------------------ */

	status = (mode == RUN_MODE_RUN) ? rhRunOutputRays(rh, gp) : RH_OK;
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
	   line or from run.geometry and run.mode of a TOML input, which is
	   read for them once here (readRunTable) and again, in full, by
	   readInput. Both given and different, or neither where it is
	   needed, is an error that names the settings -- --------------- */

static void settleRun(RHState *rh, enum Topology *topology, enum RunMode *mode, bool_t *columns)
{
	const CommandLine *cl   = &rh->commandline;
	const char        *file = cl->keyword_input;
	bool_t             toml = isTomlName(file);
	RunTable           run;

	memset(&run, 0, sizeof(run));
	if (toml) ExitOnError(rh, readRunTable(rh, file, &run));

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
	} else if (toml) {
		Error(rh, ERROR_LEVEL_2, "rh", "run.geometry is required (or --geometry): %s has none", file);
	} else {
		Error(rh, ERROR_LEVEL_2, "rh",
			  "legacy keyword files need --geometry (plane_1d, plane_2d or plane_3d): %s is a keyword file",
			  file);
	}

	if (cl->modeGiven && run.hasMode && cl->mode != run.mode)
		Error(rh, ERROR_LEVEL_2, "rh", "--mode=%s, but %s has run.mode = \"%s\": give one of them",
			  modeName(cl->mode), file, modeName(run.mode));
	*mode = (cl->modeGiven) ? cl->mode : (run.hasMode) ? run.mode
													   : RUN_MODE_RUN;

	/* --- --to-state (Q-107): the files of a keyword run to state.h5, a mode of its own; not with
		   --mode or a TOML input -- -------------------------------- */

	if (cl->toState) {
		if (toml)
			Error(rh, ERROR_LEVEL_2, "rh", "--to-state converts the files of a keyword run, but %s is a TOML configuration", file);
		if (cl->modeGiven && cl->mode != RUN_MODE_RUN)
			Error(rh, ERROR_LEVEL_2, "rh", "--to-state is a mode of its own: not with --mode=%s", modeName(cl->mode));
		*mode = RUN_MODE_TOSTATE;
	}

	/* --- The geometry "columns" (Q-89): a TOML file, run mode only -- */

	if (*columns && !toml)
		Error(rh, ERROR_LEVEL_2, "rh", "the geometry \"columns\" reads a TOML configuration: %s is a keyword file", file);
	if (*columns && *mode != RUN_MODE_RUN)
		Error(rh, ERROR_LEVEL_2, "rh", "the geometry \"columns\" has run mode \"run\" only: the mode is \"%s\" (gcheck and ray are not"
									   " available for a cube)",
			  modeName(*mode));

	/* --- --restart (Q-113): a normal run of a TOML configuration -- */

	if (cl->restart && !toml)
		Error(rh, ERROR_LEVEL_2, "rh", "--restart reads a TOML configuration: %s is a keyword file (a keyword-file run has no checkpoints)", file);
	if (cl->restart && (*columns || *mode != RUN_MODE_RUN))
		Error(rh, ERROR_LEVEL_2, "rh", "--restart is for a normal run (plane_1d, plane_2d or plane_3d, run mode); this run is %s",
			  *columns ? "the geometry \"columns\"" : (*mode == RUN_MODE_GCHECK) ? "gcheck mode"
												  : (*mode == RUN_MODE_RAY)      ? "ray mode"
																				 : "a conversion");

	/* --- The gcheck options belong to gcheck mode -- ---------------- */

	if (cl->gcheckOption != NULL && *mode != RUN_MODE_GCHECK) {
		fprintf(stderr, "rh: option '%s' is for gcheck mode only (--mode=gcheck or run.mode = \"gcheck\")\n",
				cl->gcheckOption);
		fprintf(stderr, "Try 'rh --help' for more information.\n");
		exit(RH_EXIT_USAGE);
	}
}
/* ------- end ---------------------------- settleRun.c ------------- */

/* ------- begin -------------------------- rhProgramMain.c --------- */

/* ------- begin -------------------------- rhFreeProgramState.c --- */

/* --- Everything of a state made like rhProgramMain's freed, as a client of
	   the library would (Q-68): the geometry, the grid, the run, and
	   the memory the program made for the geometry and the grid. Not the
	   tables of the process (freeTables: the Jgas buffer of the thread),
	   which another state may still use -- --------------------------- */

void rhFreeProgramState(RHState *rh, const GeometryProgram *gp)
{
	if (rh->solver->geometry != NULL) gp->free_geometry(rh, rh->solver->geometry);
	if (rh->atmos->grid != NULL) gp->free_grid(rh);
	freeRun(rh);
	free(rh->solver->geometry);
	free(rh->atmos->grid);
	rh->solver->geometry = NULL;
	rh->atmos->grid      = NULL;
}
/* ------- end ---------------------------- rhFreeProgramState.c --- */

int rhProgramMain(int argc, char *argv[])
{
	return rhProgramMainWith(argc, argv, NULL, NULL);
}

int rhProgramMainWith(int argc, char                                                              *argv[],
					  rh_status (*after)(RHState *rh, const GeometryProgram *gp, void *arg), void *arg)
{
	RHState               *rh = rhStateCreate(ONE_D_PLANE, NULL, NULL); /* the topology is settled below */
	const GeometryProgram *gp;
	GCheckOptions          opt;
	enum Topology          topology = ONE_D_PLANE; /* settled below */
	enum RunMode           mode     = RUN_MODE_RUN;
	bool_t                 columns  = FALSE;
	const char            *logfileName;
	const double           startWall = wallClock();

	/* --- The command line, then the geometry and the mode, then the
		   state --                                      -------------- */

	exitUnlessRun(parseCommandLine(rh, argc, argv, OPTIONS_RH, &opt, &logfileName),
				  argv, OPTIONS_RH, STATUS_RUN);
	settleRun(rh, &topology, &mode, &columns);
	if (mode == RUN_MODE_GCHECK && checkGCheckOptions(&opt) != CL_RUN) exit(RH_EXIT_FATAL);
	{
		CommandLine cl = rh->commandline;

		rhStateDestroy(rh); /* what the command line made is the command line only */
		rh = rhStateCreate(topology, NULL, NULL);
		rhIoWriteInstallHooks(rh);
		rh->commandline         = cl;
		rh->commandline.mode    = mode;
		rh->commandline.columns = columns;
		rh->commandline.program = argv[0];
		rh->stats.startWall     = startWall;
	}
	ExitOnError(rh, rhSelectGeometry(rh, &gp));

	/* --- The Grid and the Geometry of the geometry, zeroed as the
		   statics were --                               -------------- */

	rh->atmos->grid      = (struct Grid *) calloc(1, gp->grid_size);
	rh->solver->geometry = (struct Geometry *) calloc(1, gp->geometry_size);
	if (rh->atmos->grid == NULL || rh->solver->geometry == NULL)
		Error(rh, ERROR_LEVEL_2, "rhProgramMain", "No memory for the grid and the geometry");
	gp->link_geometry(rh);

	ExitOnError(rh, openProgram(rh, logfileName));
	stageTimer(rh, 0, STAGE_START, NULL);
	SetFPEtraps(rh);

	/* --- Read input data and initialize --             -------------- */

	ExitOnError(rh, readInput(rh));
	if (rh->commandline.showkeywords && mode != RUN_MODE_TOSTATE) {
		/* the keyword table, the configuration or the conversion is printed (--to-state goes on: the files) */
		free(rh->solver->geometry);
		free(rh->atmos->grid);
		exit(EXIT_SUCCESS);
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
		int status = (mode == RUN_MODE_RAY || mode == RUN_MODE_TOSTATE) ? EXIT_SUCCESS : (rhCheckpointRun.stopped && !columns) ? RH_EXIT_TEMPFAIL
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
