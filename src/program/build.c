/* ------- file: -------------------------- build.c -----------------

	   The per-geometry setup that rh and rh-convert --to-state share
	   (Q-120, library rh_program_build; build.h). The sequence is the one
	   that run.c (rhRunProgram) had for the model and the atmosphere,
	   moved here so that it exists once (Q-86 order, see run.c).

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "state.h"
#include "store.h"
#include "geometryprogram.h"
#include "species.h"
#include "setatmos.h"
#include "atmosread.h"
#include "atmosinput.h"
#include "modelbuild.h"
#include "build.h"
#include "depthgrid.h"
#include "fileloader.h"

/* ------- begin -------------------------- rhProgramStateMake.c ---- */

RHState *rhProgramStateMake(enum Topology topology, const CommandLine *cl, const GeometryProgram **gp,
							rh_status *status)
{
	RHState *rh;

	if ((*status = rhStateCreate(topology, NULL, NULL, &rh)) != RH_OK) return NULL; /* no state to say it in: the caller reports */
	rhIoWriteInstallHooks(rh);
	rhUseFileLoader(rh);
	rh->commandline = *cl;
	*status         = rhSelectGeometry(rh, gp);
	if (*status != RH_OK) return rh;

	/* --- The Grid and the Geometry of the geometry, zeroed as the
		   statics were --                               -------------- */

	rh->atmos->grid      = (struct Grid *) calloc(1, (*gp)->grid_size);
	rh->solver->geometry = (struct Geometry *) calloc(1, (*gp)->geometry_size);
	if (rh->atmos->grid == NULL || rh->solver->geometry == NULL)
		Error(rh, ERROR_LEVEL_2, "rhProgramMain", "No memory for the grid and the geometry");
	(*gp)->link_geometry(rh);
	return rh;
}
/* ------- end ---------------------------- rhProgramStateMake.c ---- */

/* ------- begin -------------------------- rhFreeProgramState.c --- */

/* --- Everything of a state made like rhProgramStateMake's freed, as a client of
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

/* ------- begin -------------------------- rhProgramReadData.c ----- */

rh_status rhProgramReadData(RHState *rh)
{
	RH_TRY(rhReadData(rh));
	return rhAttachStores(rh); /* the file store of the background, if it is the file (Q-75 b) */
}
/* ------- end ---------------------------- rhProgramReadData.c ----- */

/* ------- begin -------------------------- rhProgramBuild.c -------- */

/* --- atmosphere.depth_cut.t_max (Q-171): the descriptor is cut before the atmosphere is set, after the grid flags
	   of the model were taken from the atmosphere as read (deliberately: the wavelength grid of the model is that of the
	   uncut atmosphere, as in the columns geometry). A failure stops the run with the message -- --------------- */

static bool_t depthCutConfigured(const RHState *rh)
{
	return isfinite(rh->options->input.depthCutTmax);
}

static rh_status cutAtmosInput(RHState *rh, RHAtmosInput *input, DepthCut *cut)
{
	memset(cut, 0, sizeof *cut);
	if (!depthCutConfigured(rh)) return RH_OK;
	return rhDepthCut(rh, input, rh->options->input.depthCutTmax, cut);
}

/* --- atmosphere.depth_refine (Q-172): once the model is built and the boundary radiation is read, the cut descriptor is set as it
	   is (tau500 and the hydrogen density of the atmosphere are what the measure needs), refined, and then set for the run by the
	   set that follows. The time of the preliminary set-up is in the log. A failure stops the run with the message -- --------- */

static rh_status refineAtmosInput(RHState *rh, RHAtmosInput *input)
{
	const InputData *in  = &rh->options->input;
	double          *tau = NULL, *nHtot = NULL, seconds = 0.0;
	int              N = input->atmos.Ndep, M = rhDepthRefinePoints(in, N);
	rh_status        status;

	bool_t nonIce = in->NonICE;

	if (!in->depthRefine) return RH_OK;

	/* --- The preliminary set-up runs the chemical equilibrium, whatever chemistry.non_ice says: the concentrations
		   of the file are on the refined grid, and the grid is made from the atmosphere, not from them (Q-173; the
		   options are this run's own here, and are put back) -- ------------------------------------------ */

	rh->options->input.NonICE = FALSE;
	if ((status = RH_MALLOC(rh, tau, N)) == RH_OK && (status = RH_MALLOC(rh, nHtot, N)) == RH_OK)
		status = rhDepthRefinePrepare(rh, input, FALSE, tau, nHtot, &seconds);
	rh->options->input.NonICE = nonIce;
	if (status == RH_OK) status = rhDepthRefineReplace(rh, input, M, in->depthRefineTauMax, in->depthRefineTWeight, tau, nHtot);
	free(tau);
	free(nHtot);
	if (status == RH_OK)
		Message(rh, " -- depth grid refined: %d points (from %d), tau500 up to %g; the preliminary set-up took %.3f s\n", M, N, in->depthRefineTauMax, seconds);
	return status;
}

/* --- rhReadStatePopsRestart as a hook of rhSetAtmos (user is not used) -- */

static rh_status readStatePopsHook(RHState *rh, void *user)
{
	(void) user;
	return rhReadStatePopsRestart(rh);
}

rh_status rhProgramBuild(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx, RHAtmosInput *input,
						 const RHBuildParams *params)
{
	bool_t   oneD = (gp->topology == ONE_D_PLANE);
	DepthCut cut;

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

	RH_TRY(stageTimer(rh, 1, STAGE_START, NULL));
	RH_TRY(rhModelBuildBegin(rh)); /* the rays and the abundances */
	if (oneD) {
		RH_TRY(rhParseAtmosInput(rh, ctx, input)); /* the file and the field, in the units of the file */
		rhSetModelGridFlags(rh, input);            /* the model is built for this atmosphere */
		RH_TRY(cutAtmosInput(rh, input, &cut));    /* (after the flags: Q-171) */
	} else {
		RH_TRY(rhReadAtmosphere(rh, gp, ctx)); /* parsed, built, and the NON_ICE file decoded (Q-74 b, c) */
		if (rh->atmos->Stokes) RH_TRY(gp->Bproject(rh));
		if (gp->fill_mesh) RH_TRY(gp->fill_mesh(rh, rh->solver->geometry));
	}

	RH_TRY(rhReadPopsRestart(rh)); /* the files of OLD_POPULATIONS, read here, not by the core (Q-77) */
	RH_TRY(rhModelBuildEnd(rh));   /* the atomic and molecular models, SortLambda, the lines of the background */
	rhReadOnlyReport(rh, "built");
	if (params->afterModel != NULL) RH_TRY(params->afterModel(rh, gp, params->user));

	if (oneD) RH_TRY(rhParseBoundaryInput(rh, input)); /* the irradiation at the top: it needs Nspect and Nrays */

	{
		/* --- A TOML run's populations from state.h5, checked against the
			   levels of the model and the atmosphere (Q-100), are read by the
			   core's hook once the atmosphere is built, before the arrays of the
			   species consume them.

			   rh --restart: the checkpoint holds the whole state and supersedes restart.* (Q-113): the files of the restart
			   are not read -- --------------------------------------------------------------------- */

		RHSetAtmosParams sp = {.analyze = (params->mode == RUN_MODE_RUN || params->mode == RUN_MODE_TOSTATE), .beforeArrays = params->fromCheckpoint ? NULL : readStatePopsHook, .afterBuild = parseNonIceHook};

		if (oneD) RH_TRY(refineAtmosInput(rh, input));
		RH_TRY(oneD ? rhSetAtmos(rh, input, &sp) : rhSetAtmosReader(rh, gp, ctx, &sp));
	}
	if (oneD && depthCutConfigured(rh)) {
		rh->atmos->depthCutFirst = cut.first;
		rh->atmos->NdepUncut     = cut.ndepOriginal;
	}
	if (oneD && rh->options->input.depthRefine) rh->atmos->depthRefinePoints = rh->atmos->Nspace;
	if (params->afterSetAtmos != NULL) RH_TRY(params->afterSetAtmos(rh, params->user));
	return RH_OK;
}
/* ------- end ---------------------------- rhProgramBuild.c -------- */

/* ------- end ---------------------------- build.c ----------------- */
