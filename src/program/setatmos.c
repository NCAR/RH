/* ------- file: -------------------------- setatmos.c --------------

	   rhSetAtmos, rhInit, rhSolve and rhSynthesize (setatmos.h, Q-86):
	   the recipe that run.c had as a sequence of calls, in four steps.
	   They are in the program library, not in the core, because they go
	   through the GeometryProgram of the geometry and the parsers of
	   rh_io, as rhReadAtmosphere does.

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
#include "atmosio.h"
#include "atmosread.h"
#include "setatmos.h"

/* ------- begin -------------------------- parseInput.c ------------ */

rh_status rhParseAtmosInput(RHState *rh, AtmosReader *ctx, RHAtmosInput *in)
{
	rh_status status;

	/* --- The atmosphere file and then the magnetic field, which needs
		   Ndep (as rhReadAtmosphere) -- -------------------------------- */

	memset(in, 0, sizeof(*in));
	RH_TRY(parseAtmos1D(rh, ctx, &in->atmos));
	status = readB(rh, in->atmos.Ndep, &in->field);
	if (status != RH_OK) {
		rhFreeAtmosInput(rh, in);
		atmosReaderClose(ctx);
		return status;
	}
	Message(rh, "\n -- reading input file: %s\n\n", rh->options->input.atmos_input);
	return RH_OK;
}

rh_status rhParseBoundaryInput(RHState *rh, RHAtmosInput *in)
{
	BoundaryData bd;
	int          Nspect = rh->model->spectrum.Nspect, Nrays = rh->model->rays.Nrays;

	/* --- The irradiation at the top, if the options name a file: the
		   boundary is irradiated then (the file "none" is a top without) -- */

	if (!strcmp(rh->options->input.Itop, "none")) return RH_OK;
	Message(rh, "\n -- reading irradiance input file: %s\n\n", rh->options->input.Itop);
	RH_TRY(parseBoundary1D(rh, Nspect, Nrays, &bd));
	in->Itop       = bd.Itop;
	in->NspectItop = Nspect;
	in->NraysItop  = Nrays;
	return RH_OK;
}

void rhFreeAtmosInput(RHState *rh, RHAtmosInput *in)
{
	AtmosData ad;

	memset(&ad, 0, sizeof(ad));
	ad.topology = ONE_D_PLANE;
	ad.u.d1     = in->atmos;
	ad.field    = in->field;
	freeAtmosData(rh, &ad);
	if (in->Itop != NULL) freeMatrix(rh, (void **) in->Itop);
	memset(in, 0, sizeof(*in));
}
/* ------- end ---------------------------- parseInput.c ------------ */

/* ------- begin -------------------------- rhSetModelGridFlags.c --- */

void rhSetModelGridFlags(RHState *rh, const RHAtmosInput *in)
{
	/* --- What atmosGridFlags does for the first atmosphere, from the
		   descriptor and before the model is built. The moving test is
		   that of the build (velocityMoves, atmosio.h) -- ------------- */

	if (rh->model->grid_set) return;
	rh->model->grid_moving    = atmosMoving1D(in->atmos.vel, in->atmos.Ndep, rh->model->vmacro_tresh);
	rh->model->grid_polarized = in->field.present;
	rh->model->grid_set       = TRUE;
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

static double *dupVector(const double *v, int N)
{
	double *d = (double *) mallocOrAbort((size_t) N * sizeof(double));

	memcpy(d, v, (size_t) N * sizeof(double));
	return d;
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

	/* --- The atmosphere against the grid flags of the model, before
		   anything of the old one is freed (B_char is not checked: it
		   is an option of the model, the atmosphere has none) -- ----- */

	return atmosCheckFlags(rh, d->ID, atmosMoving1D(d->vel, d->Ndep, rh->model->vmacro_tresh), in->field.present);
}

static void copyInput(RHState *rh, const RHAtmosInput *in, AtmosData *ad, BoundaryData *bd)
{
	const Atmos1DData *s = &in->atmos;
	Atmos1DData       *d = &ad->u.d1;
	int                N = s->Ndep;

	/* --- A deep copy of every array, so that the build, which converts
		   in place and adopts, never touches the caller's -- --------- */

	memset(ad, 0, sizeof(*ad));
	memset(bd, 0, sizeof(*bd));
	ad->topology = ONE_D_PLANE;
	memcpy(d->ID, s->ID, sizeof(d->ID));
	memcpy(d->scaleStr, s->scaleStr, sizeof(d->scaleStr));
	d->gravity = s->gravity;
	d->Ndep    = N;
	d->NnH     = s->NnH;
	d->dscale  = dupVector(s->dscale, N);
	d->T       = dupVector(s->T, N);
	d->ne      = dupVector(s->ne, N);
	d->vel     = dupVector(s->vel, N);
	d->vturb   = dupVector(s->vturb, N);
	d->nH      = matrix_double(rh, N_HYDROGEN_MULTI, N);
	if (s->nH != NULL) memcpy(d->nH[0], s->nH[0], (size_t) N_HYDROGEN_MULTI * (size_t) N * sizeof(double));
	if (in->field.present) {
		ad->field.present = TRUE;
		ad->field.B       = dupVector(in->field.B, N);
		ad->field.gamma_B = dupVector(in->field.gamma_B, N);
		ad->field.chi_B   = dupVector(in->field.chi_B, N);
	}
	ad->boundaryGiven = TRUE;
	ad->topIrradiated = (in->Itop != NULL);
	if (in->Itop != NULL) {
		bd->Itop = matrix_double(rh, in->NspectItop, in->NraysItop);
		memcpy(bd->Itop[0], in->Itop[0], (size_t) in->NspectItop * (size_t) in->NraysItop * sizeof(double));
	}
}

/* --- Everything that depends on the atmosphere is freed and the
	   atmosphere counted, as an atmosphere change does (buildAtmos_1D):
	   a failed rhSetAtmos leaves none -- --------------------------- */

static void dropAtmosphere(RHState *rh, const GeometryProgram *gp)
{
	rh->atmos->generation++;
	freeAtmosphere(rh);
	if (gp->free_geometry != NULL && rh->solver->geometry != NULL) gp->free_geometry(rh, rh->solver->geometry); /* the stencils, before the grid they point into */
	if (gp->free_grid != NULL) gp->free_grid(rh);
}

static rh_status setAtmosSteps(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx, const RHAtmosInput *in,
							   const RHSetAtmosParams *params)
{
	BoundaryData bd;

	if (in != NULL) {
		AtmosData ad;
		rh_status status;

		if (gp->topology != ONE_D_PLANE || rh->model->topology != ONE_D_PLANE)
			return Fail(rh, RH_E_INPUT, "rhSetAtmos", "The descriptor is of a 1-D atmosphere, the geometry is %s", gp->name);
		RH_TRY(checkInput(rh, in));

		stageTimer(rh, 2, STAGE_START, NULL);
		copyInput(rh, in, &ad, &bd);
		status = gp->build_atmos(rh, &ad, ctx);
		freeAtmosData(rh, &ad);
		if (status != RH_OK) {
			freeBoundaryData(rh, &bd);
			return status;
		}
		stageTimer(rh, 2, STAGE_POLL, "Read Atmosphere");
		if ((status = parseNonIce(rh)) != RH_OK) {
			freeBoundaryData(rh, &bd);
			return status;
		}
		if (rh->atmos->Stokes) gp->Bproject(rh);
		if (gp->fill_mesh) {
			if ((status = gp->fill_mesh(rh, rh->solver->geometry)) != RH_OK) {
				freeBoundaryData(rh, &bd);
				return status;
			}
		}
	} else {
		memset(&bd, 0, sizeof(bd));
	}

	if (params != NULL && params->beforeArrays != NULL) {
		rh_status status = params->beforeArrays(rh);

		if (status != RH_OK) {
			freeBoundaryData(rh, &bd);
			return status;
		}
	}
	{
		rh_status status = solverSetup(rh); /* the records of the species: made once, they depend on the model and the threads */

		if (status == RH_OK) status = atmosArrays(rh);
		if (status != RH_OK) {
			freeBoundaryData(rh, &bd);
			return status;
		}
	}

	if (in != NULL) {
		rh_status status = gp->assign_boundary(rh, &bd);

		freeBoundaryData(rh, &bd); /* what the geometry did not adopt */
		RH_TRY(status);
	} else {
		RH_TRY(rhReadBoundary(rh, gp, ctx)); /* 2-D and 3-D: the rest of the atmosphere stream */
	}

	RH_TRY(Background(rh, params != NULL && params->analyze, FALSE));
	if (gp->convert_scales) RH_TRY(gp->convert_scales(rh, rh->solver->geometry));
	RH_TRY(getProfiles(rh));
	return RH_OK;
}

rh_status rhSetAtmos(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx, const RHAtmosInput *in,
					 const RHSetAtmosParams *params)
{
	rh_status status;

	/* --- Cleared first and set last: whatever fails in between leaves
		   a state that says it has no atmosphere. The departure
		   coefficients of the solve that is being replaced are kept
		   first, before anything is freed, if there was one -- ------- */

	if (in == NULL && params != NULL && params->keepForWarm)
		return Fail(rh, RH_E_INPUT, "rhSetAtmos",
					"keepForWarm is not available for a 2-D or 3-D atmosphere (a warm start is implemented for 1-D only)");

	/* --- b is from the last completed solve: keepForWarm with a
		   completed solve replaces it; keepForWarm without one (a retry
		   after a failed set) keeps the old; no keepForWarm drops it -- */

	rh->solver->atmosReady = FALSE;
	if (params != NULL && params->keepForWarm) {
		if (rh->solver->solutionValid) warmCapture(rh);
	} else if (rh->solver->warm.captured && rh->solver->species.atoms != NULL) {
		warmRelease(rh);
	}
	rh->solver->solutionValid = FALSE;

	status = setAtmosSteps(rh, gp, ctx, in, params);
	if (status != RH_OK) {
		dropAtmosphere(rh, gp);
		rh->solver->atmosFailed = TRUE;
		return status;
	}
	rh->solver->atmosFailed = FALSE;
	rh->solver->atmosReady  = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- rhSetAtmos.c ------------ */

/* ------- begin -------------------------- rhInit.c ---------------- */

rh_status rhInit(RHState *rh, enum RHInitMode mode)
{
	const char routineName[] = "rhInit";

	if (!rh->solver->atmosReady) return noAtmosphere(rh, routineName);
	rh->solver->solutionValid = FALSE; /* the populations are about to be remade: no b may be taken from them until a solve completes */
	switch (mode) {
	case RH_INIT_COLD:
		RH_TRY(initSolution(rh));
		return initScatter(rh);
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
						"A warm start with PRD_ANGLE_DEP is not implemented: the Imu of the earlier solve is not kept");
		return initSolutionWarm(rh);
	}
	return Fail(rh, RH_E_INPUT, routineName, "Unknown initialization mode %d", (int) mode);
}
/* ------- end ---------------------------- rhInit.c ---------------- */

/* ------- begin -------------------------- rhSolve.c --------------- */

rh_status rhSolve(RHState *rh, const RHSolveParams *params)
{
	if (!rh->solver->atmosReady) return noAtmosphere(rh, "rhSolve");
	rh->solver->solutionValid = FALSE; /* TRUE only when the iterations complete */
	RH_TRY(Iterate(rh, params->NmaxIter, params->iterLimit));
	rh->solver->solutionValid = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- rhSolve.c --------------- */

/* ------- begin -------------------------- rhSynthesize.c ---------- */

rh_status rhSynthesize(RHState *rh, const GeometryProgram *gp, const RHSynthRequest *req)
{
	int    niter = 0;
	double deltaJ;

	if (!rh->solver->atmosReady) return noAtmosphere(rh, "rhSynthesize");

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

	if (rh->model->hydrostatic && gp->rescale_column_mass) RH_TRY(gp->rescale_column_mass(rh));
	return RH_OK;
}
/* ------- end ---------------------------- rhSynthesize.c ---------- */
