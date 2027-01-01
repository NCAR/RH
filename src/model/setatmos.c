/* ------- file: -------------------------- setatmos.c --------------

	   rhSetAtmos, rhSetAtmosFinish, rhInit, rhSolve and rhSynthesize
	   (setatmos.h, Q-86; in the core since Q-87 a): the recipe that
	   run.c had as a sequence of calls, in four steps. The geometry is
	   called through rh->solver->gprog, the parsers of the program are
	   not called: what a program reads is passed in (the descriptor, the
	   boundary hook, the hooks of RHSetAtmosParams).

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "statistics.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "species.h"
#include "geometryprogram.h"
#include "bgscatter.h"
#include "atmosio.h"
#include "setatmos.h"

/* ------- begin -------------------------- rhSetModelGridFlags.c --- */

void rhSetGridFlags(RHState *rh, bool_t moving, bool_t polarized)
{
	/* --- What atmosGridFlags does for the first atmosphere, before the
		   model is built. A model that has the flags is left as it is -- */

	if (rh->model->grid_set) return;
	rh->model->grid_moving    = moving;
	rh->model->grid_polarized = polarized;
	rh->model->grid_set       = TRUE;
}

void rhSetModelGridFlags(RHState *rh, const RHAtmosInput *in)
{
	/* --- From the descriptor; the moving test is that of the build
		   (velocityMoves, atmosio.h) -- ---------------------------- */

	rhSetGridFlags(rh, atmosMoving1D(in->atmos.vel, in->atmos.Ndep, rh->model->vmacro_tresh), in->field.present);
}
/* ------- end ---------------------------- rhSetModelGridFlags.c --- */

/* ------- begin -------------------------- noAtmosphere.c ---------- */

static rh_status noAtmosphere(RHState *rh, const char *routineName)
{
	return Fail(rh, RH_E_STATE, routineName,
				rh->solver->atmosFailed ? "No atmosphere: the last rhSetAtmos failed"
										: "No atmosphere: rhSetAtmos has not been called");
}
/* ------- end ---------------------------- noAtmosphere.c ---------- */

/* ------- begin -------------------------- rhSetAtmos.c ------------ */

static rh_status dupVector(RHState *rh, const double *v, int N, double **out)
{
	double *d = NULL;

	*out = NULL;
	RH_TRY(RH_MALLOC(rh, d, N));
	memcpy(d, v, (size_t) N * sizeof(double));
	*out = d;
	return RH_OK;
}

static rh_status checkInput(RHState *rh, const RHAtmosInput *in)
{
	const char         routineName[] = "rhSetAtmos";
	const Atmos1DData *d             = &in->atmos;

	if (d->Ndep < 1)
		return Fail(rh, RH_E_INPUT, routineName, "The atmosphere has %d depth points", d->Ndep);
	if (d->dscale == NULL || d->T == NULL || d->ne == NULL || d->vel == NULL || d->vturb == NULL)
		return Fail(rh, RH_E_INPUT, routineName, "The atmosphere lacks a column (depth scale, T, ne, v or vturb)");
	if (d->NnH != 0 && (d->NnH != d->Ndep || d->nH == NULL))
		return Fail(rh, RH_E_INPUT, routineName, "The hydrogen populations have %d rows for %d depth points", d->NnH, d->Ndep);
	if (in->field.present && (in->field.B == NULL || in->field.gamma_B == NULL || in->field.chi_B == NULL))
		return Fail(rh, RH_E_INPUT, routineName, "The magnetic field is present but lacks B, gamma_B or chi_B");
	if (in->Itop != NULL && (in->NspectItop != rh->model->spectrum.Nspect || in->NraysItop != rh->model->rays.Nrays))
		return Fail(rh, RH_E_INPUT, routineName,
					"The boundary radiation has %d wavelengths and %d rays, the model has %d and %d",
					in->NspectItop, in->NraysItop, rh->model->spectrum.Nspect, rh->model->rays.Nrays);

	/* --- The atmosphere against the grid flags of the model (B_char is
		   not checked: it is an option of the model, the atmosphere has
		   none). Every refusal of checkInput comes before rhSetAtmos
		   touches the state: the old atmosphere and its solution stay
		   usable -- ------------------------------------------------- */

	return atmosCheckFlags(rh, d->ID, atmosMoving1D(d->vel, d->Ndep, rh->model->vmacro_tresh), in->field.present);
}

static rh_status copyInput(RHState *rh, const RHAtmosInput *in, AtmosData *ad, BoundaryData *bd)
{
	const Atmos1DData *s = &in->atmos;
	Atmos1DData       *d = &ad->u.d1;
	int                N = s->Ndep;

	/* --- A deep copy of every array, so that the build, which converts
		   in place and adopts, never touches the caller's. A failure
		   leaves ad and bd holding what was copied so far (NULL for the
		   rest): the caller frees them (freeAtmosData, freeBoundaryData) -- */

	memset(ad, 0, sizeof(*ad));
	memset(bd, 0, sizeof(*bd));
	ad->topology = ONE_D_PLANE;
	memcpy(d->ID, s->ID, sizeof(d->ID));
	memcpy(d->scaleStr, s->scaleStr, sizeof(d->scaleStr));
	d->gravity = s->gravity;
	d->Ndep    = N;
	d->NnH     = s->NnH;
	RH_TRY(dupVector(rh, s->dscale, N, &d->dscale));
	RH_TRY(dupVector(rh, s->T, N, &d->T));
	RH_TRY(dupVector(rh, s->ne, N, &d->ne));
	RH_TRY(dupVector(rh, s->vel, N, &d->vel));
	RH_TRY(dupVector(rh, s->vturb, N, &d->vturb));
	RH_TRY(allocMatrixDouble(rh, N_HYDROGEN_MULTI, N, &d->nH));
	if (s->nH != NULL) {
		/* (row by row: the rows of a descriptor are not always one block of N_HYDROGEN_MULTI * N, e.g. after a depth cut, Q-171) */
		for (int n = 0; n < N_HYDROGEN_MULTI; n++) memcpy(d->nH[n], s->nH[n], (size_t) N * sizeof(double));
	}
	if (in->field.present) {
		ad->field.present = TRUE;
		RH_TRY(dupVector(rh, in->field.B, N, &ad->field.B));
		RH_TRY(dupVector(rh, in->field.gamma_B, N, &ad->field.gamma_B));
		RH_TRY(dupVector(rh, in->field.chi_B, N, &ad->field.chi_B));
	}
	ad->boundaryGiven = TRUE;
	ad->topIrradiated = (in->Itop != NULL);
	if (in->Itop != NULL) {
		RH_TRY(allocMatrixDouble(rh, in->NspectItop, in->NraysItop, &bd->Itop));
		memcpy(bd->Itop[0], in->Itop[0], (size_t) in->NspectItop * (size_t) in->NraysItop * sizeof(double));
	}
	return RH_OK;
}

/* --- Everything that depends on the atmosphere is freed and the
	   atmosphere counted, as an atmosphere change does (buildAtmos_1D):
	   a failed rhSetAtmos leaves none -- --------------------------- */

static void dropAtmosphere(RHState *rh)
{
	const GeometryProgram *gp = rh->solver->gprog;

	rh->atmos->generation++;
	freeAtmosphere(rh);
	if (gp->free_geometry != NULL && rh->solver->geometry != NULL) gp->free_geometry(rh, rh->solver->geometry); /* the stencils, before the grid they point into */
	if (gp->free_grid != NULL) gp->free_grid(rh);
}

/* --- The steps from the arrays of the species on, shared by the 1-D
	   descriptor and by the atmospheres that the caller built: the
	   boundary radiation is given by the hook -- ------------------- */

static rh_status setAtmosTail(RHState *rh, const RHSetAtmosParams *params, RHBoundaryHook boundary, void *data)
{
	const GeometryProgram *gp = rh->solver->gprog;

	if (params != NULL && params->beforeArrays != NULL) RH_TRY(params->beforeArrays(rh, params->user));
	RH_TRY(solverSetup(rh)); /* the records of the species: made once, they depend on the model and the threads */
	RH_TRY(atmosArrays(rh));
	RH_TRY(boundary(rh, data));

	RH_TRY(Background(rh, params != NULL && params->analyze, FALSE));
	if (gp->convert_scales) RH_TRY(gp->convert_scales(rh, rh->solver->geometry));
	RH_TRY(getProfiles(rh));
	return RH_OK;
}

/* --- 1-D: the boundary radiation is the descriptor's, a copy that the
	   geometry adopts (what it does not is freed) -- --------------- */

static rh_status descriptorBoundary(RHState *rh, void *data)
{
	BoundaryData *bd     = (BoundaryData *) data;
	rh_status     status = rh->solver->gprog->assign_boundary(rh, bd);

	freeBoundaryData(rh, bd); /* what the geometry did not adopt */
	return status;
}

/* --- 1-D: the descriptor copied and built (it was checked by the
	   caller, before anything was cleared), then the tail -- ------- */

static rh_status setAtmosSteps1D(RHState *rh, const RHAtmosInput *in, const RHSetAtmosParams *params)
{
	const GeometryProgram *gp = rh->solver->gprog;
	AtmosReader            reader; /* the build writes its boundary plan there: nothing reads it in 1-D */
	BoundaryData           bd;
	AtmosData              ad;
	rh_status              status;

	RH_TRY(stageTimer(rh, 2, STAGE_START, NULL));
	memset(&reader, 0, sizeof(reader)); /* atmosReaderInit is rh_io's */
	status = copyInput(rh, in, &ad, &bd);
	if (status == RH_OK) status = gp->build_atmos(rh, &ad, &reader);
	freeAtmosData(rh, &ad);
	if (status != RH_OK) {
		freeBoundaryData(rh, &bd);
		return status;
	}
	if ((status = stageTimer(rh, 2, STAGE_POLL, "Read Atmosphere")) != RH_OK) {
		freeBoundaryData(rh, &bd);
		return status;
	}
	if (params != NULL && params->afterBuild != NULL && (status = params->afterBuild(rh, params->user)) != RH_OK) {
		freeBoundaryData(rh, &bd);
		return status;
	}
	if (rh->atmos->Stokes && (status = gp->Bproject(rh)) != RH_OK) {
		freeBoundaryData(rh, &bd);
		return status;
	}
	if (gp->fill_mesh) {
		if ((status = gp->fill_mesh(rh, rh->solver->geometry)) != RH_OK) {
			freeBoundaryData(rh, &bd);
			return status;
		}
	}

	status = setAtmosTail(rh, params, descriptorBoundary, &bd);
	freeBoundaryData(rh, &bd); /* when the tail stopped before the boundary (idempotent) */
	return status;
}

/* --- What a set needs of the state: a geometry (rhSelectGeometry) and
	   a built model (rhModelBuildEnd sets model->built) -- ------ */

static rh_status checkBuilt(RHState *rh, const char *routineName)
{
	if (rh->solver->gprog == NULL)
		return Fail(rh, RH_E_STATE, routineName, "No geometry is selected for the state (rhSelectGeometry)");
	if (!rh->model->built)
		return Fail(rh, RH_E_STATE, routineName, "The model is not built (rhModelBuildBegin, rhModelBuildEnd)");
	return RH_OK;
}

/* --- Cleared first and set last: whatever fails in between leaves a
	   state that says it has no atmosphere. The departure coefficients
	   of the solve that is being replaced are kept first, before
	   anything is freed, if there was one -- ----------------------- */

static rh_status setAtmosEnter(RHState *rh, const RHSetAtmosParams *params)
{
	rh->solver->outer.info = (SolveInfo) {0}; /* NOT_RUN: rh_solve_info never reports the solve of an earlier atmosphere */
	solverIterRelease(rh);                    /* the state of a solve that stopped is of the earlier atmosphere (Q-111) */
	/* --- b is from the last completed solve: keepForWarm with a
		   completed solve replaces it; keepForWarm without one (a retry
		   after a failed set) keeps the old; no keepForWarm drops it -- */

	rh->solver->atmosReady = FALSE;
	rh->solver->initDone   = FALSE;
	rh->solver->solveDone  = FALSE;
	if (params != NULL && params->keepForWarm) {
		if (rh->solver->solutionValid) {
			rh_status status = warmCapture(rh);

			if (status != RH_OK) {
				rh->solver->solutionValid = FALSE;
				return status;
			}
		}
	} else if (rh->solver->warm.captured && rh->solver->species.atoms != NULL) {
		warmRelease(rh);
	}
	rh->solver->solutionValid = FALSE;
	return RH_OK;
}

static rh_status setAtmosLeave(RHState *rh, rh_status status)
{
	if (status != RH_OK) {
		dropAtmosphere(rh);
		rh->solver->atmosFailed = TRUE;
		return status;
	}
	rh->solver->atmosFailed = FALSE;
	rh->solver->atmosReady  = TRUE;
	return RH_OK;
}

rh_status rhSetAtmos(RHState *rh, const RHAtmosInput *in, const RHSetAtmosParams *params)
{
	rh_status status;

	ClearError(rh); /* every entry point starts without a recorded error (Q-87 a) */
	if (in == NULL) return Fail(rh, RH_E_INPUT, "rhSetAtmos", "No atmosphere descriptor (a 2-D or 3-D atmosphere is set by rhSetAtmosFinish)");
	RH_TRY(checkBuilt(rh, "rhSetAtmos"));
	if (rh->solver->gprog->topology != ONE_D_PLANE || rh->model->topology != ONE_D_PLANE)
		return Fail(rh, RH_E_INPUT, "rhSetAtmos", "The descriptor is of a 1-D atmosphere, the geometry is %s", rh->solver->gprog->name);
	RH_TRY(checkInput(rh, in)); /* a refused descriptor leaves the old atmosphere and its solution as they were */
	if ((status = setAtmosEnter(rh, params)) != RH_OK) return setAtmosLeave(rh, status);
	return setAtmosLeave(rh, setAtmosSteps1D(rh, in, params));
}

rh_status rhSetAtmosFinish(RHState *rh, const RHSetAtmosParams *params, RHBoundaryHook boundary, void *data)
{
	rh_status status;

	ClearError(rh);
	if (boundary == NULL)
		return Fail(rh, RH_E_INPUT, "rhSetAtmosFinish", "No boundary hook (NULL): the boundary radiation of the atmosphere comes from it");
	if (params != NULL && params->keepForWarm)
		return Fail(rh, RH_E_INPUT, "rhSetAtmosFinish",
					"keepForWarm is not available for a 2-D or 3-D atmosphere (a warm start is implemented for 1-D only)");
	RH_TRY(checkBuilt(rh, "rhSetAtmosFinish"));
	if (rh->solver->gprog->topology == ONE_D_PLANE)
		return Fail(rh, RH_E_STATE, "rhSetAtmosFinish", "The geometry %s is 1-D: its atmosphere is set by rhSetAtmos from a descriptor", rh->solver->gprog->name);
	if ((status = setAtmosEnter(rh, params)) != RH_OK) return setAtmosLeave(rh, status);
	return setAtmosLeave(rh, setAtmosTail(rh, params, boundary, data));
}
/* ------- end ---------------------------- rhSetAtmos.c ------------ */

/* ------- begin -------------------------- rhInit.c ---------------- */

rh_status rhInit(RHState *rh, enum RHInitMode mode)
{
	const char routineName[] = "rhInit";

	ClearError(rh);
	if (!rh->solver->atmosReady) return noAtmosphere(rh, routineName);

	/* --- Every precondition first: a refused rhInit leaves the state as
		   it was, a solved state stays solved (Q-87 a review) -- ----- */

	switch (mode) {
	case RH_INIT_COLD:
	case RH_INIT_RESTORE:
		break;
	case RH_INIT_WARM:
		if (!rh->solver->warm.captured)
			return Fail(rh, RH_E_STATE, routineName,
						"A warm start needs the solution of an earlier solve: none was kept (rhSolve, then rhSetAtmos with keepForWarm)");
		if (rh->solver->warm.Nspace != rh->atmos->Nspace)
			return Fail(rh, RH_E_STATE, routineName,
						"A warm start needs the same number of depth points: the kept solution has %d, the atmosphere %d",
						rh->solver->warm.Nspace, rh->atmos->Nspace);
		if (rh->solver->radiation.J == NULL)
			return Fail(rh, RH_E_STATE, routineName, "A warm start needs the mean intensity of an earlier solve: there is none");
		if (rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
			return Fail(rh, RH_E_STATE, routineName,
						"A warm start with prd.angle_dependence = \"full\" is not implemented: the Imu of the earlier solve is not kept");
		break;
	default:
		return Fail(rh, RH_E_INPUT, routineName, "Unknown initialization mode %d", (int) mode);
	}

	/* --- The start begins: what it replaces is gone. initDone is set
		   when it succeeds; the populations are about to be remade, so
		   no b may be taken from them until a solve completes -- ----- */

	rh->solver->initDone      = FALSE;
	rh->solver->solveDone     = FALSE;
	rh->solver->solutionValid = FALSE;
	rh->solver->outer.info    = (SolveInfo) {0};
	if (mode == RH_INIT_COLD) {
		RH_TRY(initSolution(rh));
		RH_TRY(initScatter(rh));
	} else if (mode == RH_INIT_RESTORE) {
		rh_status status;

		rh->solver->restoring = TRUE;
		status                = initSolution(rh);
		rh->solver->restoring = FALSE;
		RH_TRY(status);
		RH_TRY(bgScatterSetup(rh));
	} else {
		RH_TRY(initSolutionWarm(rh));
	}
	rh->solver->initDone = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- rhInit.c ---------------- */

/* ------- begin -------------------------- rhSolve.c --------------- */

rh_status rhSolve(RHState *rh, const RHSolveParams *params)
{
	const char routineName[] = "rhSolve";

	ClearError(rh);
	if (params == NULL) return Fail(rh, RH_E_INPUT, routineName, "No solve parameters (NULL)");
	if (!rh->solver->atmosReady) return noAtmosphere(rh, routineName);
	if (!rh->solver->initDone)
		return Fail(rh, RH_E_STATE, routineName, "The solution is not initialized: rhInit has not succeeded since the last rhSetAtmos");
	if (rh->solver->solveDone)
		return Fail(rh, RH_E_STATE, routineName,
					"A second rhSolve needs rhInit first: a solve cannot be resumed (the iteration frees what it needs to go on)");
	rh->solver->solveDone     = TRUE;
	rh->solver->solutionValid = FALSE; /* TRUE only when the iterations complete */
	RH_TRY(Iterate(rh, params->NmaxIter, params->iterLimit));
	rh->solver->solutionValid = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- rhSolve.c --------------- */

/* ------- begin -------------------------- rhSolveContinue.c ------- */

/* --- Goes on with a solve of a G solver that stopped (outcome
	   STOPPED, a boundary or RH_E_STOPPED), from the iteration state it
	   kept (solver.h SolverIter, Q-111). Internal: the public
	   rh_solver_solve still refuses a second solve; this is what the
	   test of the resumption, and later the restore of a checkpoint,
	   call. Same arguments as rhSolve, the iteration limit is the total -- */

rh_status rhSolveContinue(RHState *rh, const RHSolveParams *params)
{
	const char routineName[] = "rhSolveContinue";

	ClearError(rh);
	if (params == NULL) return Fail(rh, RH_E_INPUT, routineName, "No solve parameters (NULL)");
	if (!rh->solver->atmosReady) return noAtmosphere(rh, routineName);
	if (!rh->solver->initDone)
		return Fail(rh, RH_E_STATE, routineName, "The solution is not initialized: rhInit has not succeeded since the last rhSetAtmos");
	if (!rh->solver->solveDone || !rh->solver->outer.iter.active)
		return Fail(rh, RH_E_STATE, routineName, "There is no stopped solve to continue: the last one ended, or rhInit or rhSetAtmos came after it");
	rh->solver->solutionValid = FALSE;
	RH_TRY(Iterate(rh, params->NmaxIter, params->iterLimit));
	rh->solver->solutionValid = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- rhSolveContinue.c ------- */

/* ------- begin -------------------------- rhSynthesize.c ---------- */

rh_status rhSynthesize(RHState *rh, const RHSynthRequest *req)
{
	const GeometryProgram *gp    = rh->solver->gprog;
	int                    niter = 0;
	double                 deltaJ;

	const char routineName[] = "rhSynthesize";

	ClearError(rh);
	if (req == NULL) return Fail(rh, RH_E_INPUT, routineName, "No synthesis request (NULL)");
	if (!rh->solver->atmosReady) return noAtmosphere(rh, routineName);
	if (!rh->solver->initDone)
		return Fail(rh, RH_E_STATE, routineName, "The solution is not initialized: rhInit has not succeeded since the last rhSetAtmos");

	/* --- If appropriate final solution(s) should be polarized -- ---- */

	if (req->stokes_full) RH_TRY(adjustStokesMode(rh));

	while (niter < rh->options->input.NmaxScatter) {
		RH_TRY(solveSpectrum(rh, FALSE, FALSE, &deltaJ));
		if (!rh->options->input.backgr_pol && deltaJ <= rh->options->input.iterLimit) break;

		niter++;
	}

	/* --- A hydrostatic run's depth scale goes back to the column mass
		   for the output, after the spectra (which used the scales of
		   the iteration) -- ------------------------------------------- */

	if (rh->model->hydrostatic && gp != NULL && gp->rescale_column_mass) RH_TRY(gp->rescale_column_mass(rh));
	return RH_OK;
}
/* ------- end ---------------------------- rhSynthesize.c ---------- */
