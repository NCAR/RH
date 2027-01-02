/* ------- file: -------------------------- h5result.c ----------------

	   result.h5 of a TOML run (rh_io, Q-99): the spectrum, the flux,
	   the geometry, the atmosphere and the run, as the XDR files
	   spectrum.out, flux.out, geometry.out, atmos.out and input.out
	   hold them (docs/OUTPUT.md is the list of the datasets). The
	   geometry's part is written by the writers of rh_io_geom1d, 2d and
	   3d (src/geometry/<geometry>/h5result.c).

	   Every array is written from the memory of the run as it is: the
	   same values as the XDR files, in the same order.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "outputpath.h"
#include "h5out.h"
#include "h5writers.h"

#define RADIANCE "W m^-2 Hz^-1 sr^-1"

const char *h5GeometryName(RHState *rh)
{
	enum Topology t = rh->model->topology;

	return (t == TWO_D_PLANE) ? "plane_2d" : (t == THREE_D_PLANE) ? "plane_3d"
																  : "plane_1d";
}

/* ------- begin -------------------------- h5Lambda ------------- */

void h5Lambda(RHState *rh, H5Out *out)
{
	const Spectrum *sp = &rh->model->spectrum;

	h5outCoord(out, "lambda", (size_t) sp->Nspect, sp->lambda, "nm", "wavelength in vacuum");
}

const char *h5SpaceDims(RHState *rh)
{
	return (rh->model->topology == TWO_D_PLANE) ? "z,x" : (rh->model->topology == THREE_D_PLANE) ? "z,y,x"
																								 : "depth";
}
/* ------- end ---------------------------- h5Lambda ------------- */

/* ------- begin -------------------------- resultSpectrum --------- */

static void resultSpectrum(RHState *rh, H5Out *out)
{
	const Spectrum *sp = &rh->model->spectrum;
	char            dims[64];
	const char     *cols = "";

	/* --- The wavelengths in vacuum; in air as well when the option is
		   on (the XDR file holds only those) -- --------------------- */

	h5Lambda(rh, out);
	if (sp->vacuum_to_air) {
		double *air = (double *) mallocOrAbort((size_t) sp->Nspect * sizeof(double));

		vacuum_to_air(sp->Nspect, sp->lambda, air);
		h5outF64(out, "lambda_air", "lambda", air, "nm", "wavelength in air");
		free(air);
	}

	/* --- The intensity: [lambda][ray][columns], the order of radiation.I -- */

	switch (rh->model->topology) {
	case TWO_D_PLANE:
		cols = ",x";
		break;
	case THREE_D_PLANE:
		cols = ",y,x";
		break;
	default:
		break;
	}
	snprintf(dims, sizeof dims, "lambda,ray%s", cols);
	h5outF64(out, "spectrum/I", dims, rh->solver->radiation.I[0], RADIANCE, "emergent intensity");
	if (rh->atmos->Stokes || rh->options->input.backgr_pol) {
		h5outF64(out, "spectrum/Q", dims, rh->solver->radiation.Stokes_Q[0], RADIANCE, "Stokes Q");
		h5outF64(out, "spectrum/U", dims, rh->solver->radiation.Stokes_U[0], RADIANCE, "Stokes U");
		h5outF64(out, "spectrum/V", dims, rh->solver->radiation.Stokes_V[0], RADIANCE, "Stokes V");
	}
}
/* ------- end ---------------------------- resultSpectrum --------- */

/* ------- begin -------------------------- resultAtmosphere ------- */

static void resultAtmosphere(RHState *rh, H5Out *out)
{
	const RHAtmos *a     = rh->atmos;
	const Atom    *H     = rh->model->H;
	int            Nelem = rh->model->Nelem, n;
	char           space[32];
	char           dims[64];
	const char   **id;
	double        *weight, *abund;

	switch (rh->model->topology) {
	case TWO_D_PLANE:
		snprintf(space, sizeof space, "z,x");
		break;
	case THREE_D_PLANE:
		snprintf(space, sizeof space, "z,y,x");
		break;
	default:
		snprintf(space, sizeof space, "depth");
		break;
	}

	h5outAttrBool(out, "atmosphere", "moving", a->moving);
	h5outAttrString(out, "atmosphere", "id", a->ID);
	if (a->NdepUncut > 0) { /* (a depth cut was configured: Q-171) */
		h5outAttrI32(out, "atmosphere", "depth_cut_index", a->depthCutFirst);
		h5outAttrI32(out, "atmosphere", "depth_cut_ndep_original", a->NdepUncut);
	}
	if (a->depthRefinePoints > 0) { /* (the depth grid was refined: Q-172) */
		h5outAttrI32(out, "atmosphere", "depth_refine_points", a->depthRefinePoints);
		h5outAttrF64(out, "atmosphere", "depth_refine_tau_max", rh->options->input.depthRefineTauMax);
		h5outAttrF64(out, "atmosphere", "depth_refine_t_weight", rh->options->input.depthRefineTWeight);
	}
	h5outF64(out, "atmosphere/T", space, a->T, "K", "temperature");
	h5outF64(out, "atmosphere/ne", space, a->ne, "m^-3", "electron density (final)");
	h5outF64(out, "atmosphere/vturb", space, a->vturb, "m s^-1", "microturbulent velocity");

	h5outDim(out, "level_H", (size_t) H->Nlevel);
	snprintf(dims, sizeof dims, "level_H,%s", space);
	h5outF64(out, "atmosphere/hydrogen_populations", dims, atomState(rh, H)->n[0], "m^-3", "populations of the hydrogen atom model");

	if (a->Stokes) {
		h5outF64(out, "atmosphere/B", space, a->B, "T", "magnetic field strength");
		h5outF64(out, "atmosphere/gamma_B", space, a->gamma_B, "rad", "inclination of the field");
		h5outF64(out, "atmosphere/chi_B", space, a->chi_B, "rad", "azimuth of the field");
	}

	/* --- The elements: ID as written (padded), weight, abundance -- --- */

	h5outDim(out, "element", (size_t) Nelem);
	id     = (const char **) mallocOrAbort((size_t) Nelem * sizeof(char *));
	weight = (double *) mallocOrAbort((size_t) Nelem * sizeof(double));
	abund  = (double *) mallocOrAbort((size_t) Nelem * sizeof(double));
	for (n = 0; n < Nelem; n++) {
		id[n]     = rh->model->elements[n].ID;
		weight[n] = rh->model->elements[n].weight;
		abund[n]  = rh->model->elements[n].abund;
	}
	h5outStrings(out, "atmosphere/element_id", "element", id, (size_t) Nelem, "element ID, as written (padded, not trimmed)");
	h5outF64(out, "atmosphere/weight", "element", weight, "u", "atomic weight");
	h5outF64(out, "atmosphere/abundance", "element", abund, "1", "abundance relative to hydrogen, linear");
	free(id);
	free(weight);
	free(abund);
}
/* ------- end ---------------------------- resultAtmosphere ------- */

/* ------- begin -------------------------- resultRun -------------- */

static void resultRun(RHState *rh, H5Out *out)
{
	static const char *const stokes[]  = {"no_stokes", "field_free", "full_stokes"};
	static const char *const startJ[]  = {"lte_populations", "zero_radiation", "old_populations", "new_j", "old_j"};
	const InputData         *in        = &rh->options->input;
	int                      mode      = (int) stokesMode(rh); /* as used by the final formal solution */
	bool_t                   PRD_angle = in->PRD_angle_dep && rh->model->NPRDactive > 0;
	bool_t                   XRD       = in->XRD && rh->model->NPRDactive > 0;

	h5outGroup(out, "run");
	h5outAttrString(out, "run", "stokes_mode", stokes[mode]);
	h5outAttrBool(out, "run", "prd_angle_dependence", PRD_angle);
	h5outAttrBool(out, "run", "xrd", XRD);
	h5outAttrString(out, "run", "start_j", ((int) in->startJ >= 0 && (int) in->startJ <= 4) ? startJ[in->startJ] : "unknown");
	h5outAttrF64(out, "run", "metallicity", in->metallicity);
	h5outAttrBool(out, "run", "magneto_optical", in->magneto_optical);
	h5outAttrBool(out, "run", "background_polarization", in->backgr_pol);
}
/* ------- end ---------------------------- resultRun -------------- */

/* ------- begin -------------------------- rhWriteResultH5 -------- */

rh_status rhWriteResultH5(RHState *rh, H5Pending *pending)
{
	const char routineName[] = "rhWriteResultH5";
	char       path[OUTPUT_PATH_LENGTH];
	H5Out     *out = NULL;

	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.resultFile, path, sizeof(path)));
	RH_TRY(h5outOpen(rh, routineName, path, "result", h5GeometryName(rh), &out));

	h5Lambda(rh, out);
	rhCoordinatesH5(rh, out);
	rhResultGeometryH5(rh, out); /* the dimension ray, /rays, the velocities */
	resultSpectrum(rh, out);
	rhResultFluxH5(rh, out);
	resultAtmosphere(rh, out);
	resultRun(rh, out);
	h5WriteProvenance(rh, out);
	RH_TRY(h5outClose(rh, routineName, out));
	h5PendingAdd(pending, path);
	return RH_OK;
}
/* ------- end ---------------------------- rhWriteResultH5 -------- */

/* ------- begin -------------------------- H5Pending -------------- */

void h5PendingAdd(H5Pending *p, const char *path)
{
	if (p->N < (int) (sizeof p->path / sizeof p->path[0])) snprintf(p->path[p->N++], sizeof p->path[0], "%s", path);
}

void rhDiscardH5(H5Pending *p)
{
	int n;

	for (n = 0; n < p->N; n++) h5outRemoveTmp(p->path[n]);
	p->N = 0;
}

rh_status rhPublishH5(RHState *rh, H5Pending *p)
{
	int       n;
	rh_status status = RH_OK;

	for (n = 0; n < p->N && status == RH_OK; n++) status = h5outPublish(rh, "rhPublishH5", p->path[n]);
	rhDiscardH5(p); /* (what is left of the set when a rename failed) */
	return status;
}
/* ------- end ---------------------------- H5Pending -------------- */

/* --- The HDF5 files of a run, as rh writes them after the solve: state.h5, result.h5 and diagnostics.h5, those that
	   the output options of the run ask for, each written to .tmp and renamed as soon as it is complete, in that
	   order (B-159), so that a later failure does not take an earlier file down. A failure of state.h5 or result.h5 is
	   the status of the call (no file of its own is left; a result.h5 that fails after state.h5 was published leaves
	   state.h5, and the message says so). A failure of diagnostics.h5 is a warning: the run goes on. A program that
	   is a client of the library, e.g. the test drivers of src/geometry/plane1d, writes its output with this
	   (Q-122) -- ------------------------------------------------------ */

/* removes the file of an earlier run that has the name of the output file, which would be taken for this run's;
   TRUE when there was one */
static bool_t removeStaleH5(RHState *rh, const char *routineName, const char *file)
{
	char        path[OUTPUT_PATH_LENGTH];
	struct stat st;

	if (file[0] == '\0' || rhOutputPath(rh, routineName, file, path, sizeof(path)) != RH_OK) return FALSE;
	if (stat(path, &st) != 0 || !S_ISREG(st.st_mode)) return FALSE;
	return remove(path) == 0;
}

/* one file: written to .tmp by writer and renamed */
static rh_status writeOneH5(RHState *rh, rh_status (*writer)(RHState *, H5Pending *))
{
	H5Pending pending;
	rh_status status;

	memset(&pending, 0, sizeof pending);
	status = writer(rh, &pending);
	if (status == RH_OK)
		status = rhPublishH5(rh, &pending);
	else
		rhDiscardH5(&pending);
	return status;
}

rh_status rhWriteOutputsH5(RHState *rh)
{
	const char       routineName[] = "rhWriteOutputsH5";
	const InputData *in            = &rh->options->input;
	rh_status        status        = RH_OK;
	bool_t           stateKept     = FALSE;

	if (in->stateFile[0] != '\0') {
		RH_TRY(writeOneH5(rh, rhWriteStateH5));
		stateKept = TRUE;
	}
	if (in->resultFile[0] != '\0') {
		status = writeOneH5(rh, rhWriteResultH5);
		if (status != RH_OK) {
			if (stateKept) {
				/* --- state.h5 stays (a restart reads it), a result.h5 of an earlier run does not (it
					   does not match that state): the message of the failure says so -- ------------- */

				char  *text = strdup(rh->error.message != NULL ? rh->error.message : "(no message)");
				bool_t gone = removeStaleH5(rh, routineName, in->resultFile);

				ClearError(rh);
				status = Fail(rh, RH_E_DATA, routineName, "%s (%s was written and is kept: a run can restart from it%s)",
							  (text != NULL) ? text : "(no memory for the message)", in->stateFile,
							  gone ? "; a result file of an earlier run with the name of the one that failed was removed" : "");
				free(text);
			}
			return status;
		}
	}

	status = writeOneH5(rh, rhWriteDiagnosticsH5);
	if (status == RH_E_NOMEM) return status;
	if (status != RH_OK) {
		/* --- The diagnostics are opt-in and no state depends on them: a warning, and the run goes on. The
			   .tmp is removed by the writer, an older file of the name is not left to pass for this one. (A
			   failed allocation, RH_E_NOMEM, is not a failure of the file and stays fatal.) -- --------- */

		char  *text = strdup(rh->error.message != NULL ? rh->error.message : "(no message)");
		bool_t gone;

		ClearError(rh);
		gone = removeStaleH5(rh, routineName, in->diagnosticsFile);
		ClearError(rh);
		Warning(rh, routineName, "The diagnostics file %s was not written, and the run goes on: %s%s", in->diagnosticsFile,
				(text != NULL) ? text : "(no memory for the message)",
				gone ? "; a diagnostics file of an earlier run with that name was removed" : "");
		free(text);
	}
	return RH_OK;
}
