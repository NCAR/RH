/* ------- file: -------------------------- ray.c --------------------

	   Ray mode of the programs (Q-73 c): the sequence of the three
	   solveray programs, now one function. It solves radiative
	   transfer for a converged model along one ray of arbitrary
	   direction, assuming the populations and the angle-averaged
	   radiation field of the earlier run (STARTING_J = OLD_J, which
	   readInput makes of ray mode), and writes the emergent spectrum
	   for that ray. The ray comes from the input, rh->options->ray:
	   ray.input (1-D: muz; 2-D: mux muz; 3-D: mux muy; then a count
	   and the wavelength indices) or the [ray] table of a TOML file.
	   Written are spectrum_<mu...> (the direction, then I, and with
	   a count above 0 chi and S at those wavelengths, and Q, U and V
	   with polarization) and, in 1-D when asked (ray.ascii_table,
	   XDR_ENDIAN = FALSE), the ASCII table spectrum_<muz>.asc.

	   What differs per geometry is in the GeometryProgram: the mesh
	   (fill_mesh: 2-D and 3-D), the depth scales (convert_scales: 1-D),
	   whether the boundary condition is read (ray_reads_boundary: not
	   in 3-D, as the 3-D solveray did not, B-102), and the file names
	   and sizes. Messages, files and statuses are those of the
	   solveray programs, with the inputs checked earlier (readray.c).

	   What ray mode reads from the files of the main run it can take
	   from a state instead (RestartSource, program.h): the ray state
	   of a run in the same process (raystate.c, Q-80 a).

	   --------------------------                      ----------RH-- */

#include <fcntl.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "statistics.h"
#include "inputs.h"
#include "error.h"
#include "program.h"
#include "xdr.h"
#include "state.h"
#include "geometryprogram.h"
#include "atmosio.h"
#include "geomwriters.h"
#include "outputpath.h"
#include "atmosread.h"
#include "h5writers.h"

/* ------- begin -------------------------- checkWavelengths.c ------ */

/* The wavelength indices of the input against the grid, which exists
   now. (solveray stopped at the first index outside it, after it had
   solved and written the spectrum.) -- ---------------------------- */

static rh_status checkWavelengths(RHState *rh, const char *who)
{
	const RayOptions *ray = &rh->options->ray;
	int               n;

	for (n = 0; n < ray->Nspect; n++)
		if (ray->wave_index[n] < 0 || ray->wave_index[n] >= rh->model->spectrum.Nspect)
			return Fail(rh, RH_E_INPUT, who,
						"Illegal value of wave_index[n]: %4d\n"
						"Value has to be between 0 and %4d\n",
						ray->wave_index[n], rh->model->spectrum.Nspect);
	return RH_OK;
}
/* ------- end ---------------------------- checkWavelengths.c ------ */

/* ------- begin -------------------------- writeRay.c -------------- */

/* The emergent spectrum of the ray, and chi and S at the wavelengths
   asked for, to the file of the ray -- ----------------------------- */

static rh_status writeRay(RHState *rh, const GeometryProgram *gp, const char *who)
{
	const RayOptions *ray = &rh->options->ray;
	char              rayName[64], rayFileName[OUTPUT_PATH_LENGTH];
	double            header[2], *S = NULL, *chi = NULL, *J = NULL, *chiAll = NULL, *SAll = NULL;
	bool_t            result, to_obs, initialize, crosscoupling;
	int               n, k, Nheader, Nspect = ray->Nspect, Ncolumn = gp->ray_columns(rh);
	FILE             *fp_out = NULL;
	XDR               xdrs;
	const bool_t      xdrOut = !rh->options->toml; /* a TOML run writes rays.h5, no XDR ray file (Q-100) */
	ActiveBuffers    *ab;
	rh_status         status = RH_OK;
	long              Ndata  = (long) rh->model->spectrum.Nspect * Ncolumn;

	if (ray->name[0] != '\0')
		snprintf(rayName, sizeof(rayName), "%s", ray->name); /* [[output.rays]] (Q-80 b) */
	else
		gp->ray_file_name(ray, rayName, sizeof(rayName));
	RH_TRY(rhOutputPath(rh, who, rayName, rayFileName, sizeof(rayFileName)));
	if (xdrOut) {
		if ((fp_out = fopen(rayFileName, "w")) == NULL)
			return Fail(rh, RH_E_DATA, who, "Unable to open output file %s", rayFileName);
		xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

		Nheader = gp->ray_header(ray, header);
		result  = TRUE;
		for (n = 0; n < Nheader; n++) result &= xdr_double(&xdrs, &header[n]);
		result &= xdr_vector(&xdrs, (char *) rh->solver->radiation.I[0], Ndata, sizeof(double),
							 (xdrproc_t) rh_xdr_double);
		if (!result) {
			status = Fail(rh, RH_E_DATA, who, "Unable to write spectrum to file %s", rayFileName);
			goto done;
		}
	}

	/* --- The ASCII table for special applications (1-D) -- ---------- */

	if (ray->ascii_table) {
		status = rhWriteRayTable(rh, ray);
		if (status != RH_OK) goto done;
	}

	/* --- The wavelengths for which chi and S are also written -- ---- */

	if (Nspect > 0) {
		chi = (double *) mallocOrAbort(rh->atmos->Nspace * sizeof(double));
		if (rh->atmos->Stokes)
			S = (double *) mallocOrAbort(4 * rh->atmos->Nspace * sizeof(double));
		else
			S = (double *) mallocOrAbort(rh->atmos->Nspace * sizeof(double));
		if (rh->options->input.raysFile[0] != '\0') { /* rays.h5 (Q-99) holds the same chi and S */
			chiAll = (double *) mallocOrAbort((size_t) Nspect * rh->atmos->Nspace * sizeof(double));
			SAll   = (double *) mallocOrAbort((size_t) Nspect * rh->atmos->Nspace * sizeof(double));
		}
	}
	if (xdrOut) {
		result = xdr_int(&xdrs, &Nspect);
		if (!result) {
			status = Fail(rh, RH_E_DATA, who, "Unable to write number of wavelengths to file %s", rayFileName);
			goto done;
		}
	}

	/* --- Go through the list of wavelengths --         -------------- */

	for (n = 0; n < Nspect; n++) {
		int la = ray->wave_index[n];

		Message(rh, "Processing n = %4d, lambda = %9.3f [nm]\n", la, rh->model->spectrum.lambda[la]);

		RH_TRY_GOTO(status, done, alloc_as(rh, la, crosscoupling = FALSE));
		ab = &rh->solver->opacity.buf[la];
		RH_TRY_GOTO(status, done, Opacity(rh, la, 0, to_obs = TRUE, initialize = TRUE));
		RH_TRY_GOTO(status, done, readBackground(rh, la, 0, to_obs = TRUE));

		J = rh->solver->radiation.J[la];

		/* --- Add the continuum opacity and emissivity -- -------------- */

		for (k = 0; k < rh->atmos->Nspace; k++) {
			chi[k] = ab->chi[k] + ab->chi_c[k];
			S[k]   = (ab->eta[k] + ab->eta_c[k] + ab->sca_c[k] * J[k]) / chi[k];
		}
		if (chiAll != NULL) {
			memcpy(chiAll + (size_t) n * rh->atmos->Nspace, chi, rh->atmos->Nspace * sizeof(double));
			memcpy(SAll + (size_t) n * rh->atmos->Nspace, S, rh->atmos->Nspace * sizeof(double));
		}
		if (xdrOut) {
			result = xdr_int(&xdrs, &la);
			result &= xdr_vector(&xdrs, (char *) chi, rh->atmos->Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
			result &= xdr_vector(&xdrs, (char *) S, rh->atmos->Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
			if (!result) {
				status = Fail(rh, RH_E_DATA, who, "Unable to write chi and S to file %s", rayFileName);
				goto done;
			}
		}

		free_as(rh, la, crosscoupling = FALSE);
	}

	/* --- If magnetic fields are present or background is polarized -- */

	if (xdrOut && (rh->atmos->Stokes || rh->options->input.backgr_pol)) {
		result = xdr_vector(&xdrs, (char *) rh->solver->radiation.Stokes_Q[0], Ndata, sizeof(double),
							(xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) rh->solver->radiation.Stokes_U[0], Ndata, sizeof(double),
							 (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) rh->solver->radiation.Stokes_V[0], Ndata, sizeof(double),
							 (xdrproc_t) rh_xdr_double);
		if (!result) status = Fail(rh, RH_E_DATA, who, "Unable to write Stokes spectra to file %s", rayFileName);
	}
	if (status == RH_OK) status = rhRaysH5Add(rh, rayName, Nspect, ray->wave_index, chiAll, SAll);

done:
	if (xdrOut) {
		xdr_destroy(&xdrs);
		fclose(fp_out);
	}
	free(S);
	free(chi);
	free(chiAll);
	free(SAll);
	return status;
}
/* ------- end ---------------------------- writeRay.c -------------- */

/* ------- begin -------------------------- rhRunRay.c -------------- */

rh_status runRayBody(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx, const RestartSource *src)
{
	const char       *who = (rh->commandline.program) ? rh->commandline.program : "rhRunRay";
	const RayOptions *ray = &rh->options->ray;
	bool_t            analyze, equilibria_only;
	const bool_t      fromState = (src != NULL && src->kind == RESTART_STATE);
	rh_status         status;

	rh->solver->radiation.updateJ = FALSE;

	/* --- Read input data for atmosphere --             -------------- */

	stageTimer(rh, 1, STAGE_START, NULL);
	RH_TRY(gp->init_rays(rh));
	RH_TRY(readAbundance(rh));
	RH_TRY(rhReadAtmosphere(rh, gp, ctx)); /* parsed, built, and the NON_ICE file decoded (Q-74 b, c) */

	/* --- A ray from the state of a main run has its n_e and n_Htot (and a
		   hydrostatic run's depth scale), before the models take n_Htot -- */

	if (fromState) RH_TRY(rhRestartAtmosphere(rh, src->from, gp));

	if ((rh->atmos->Stokes && rh->solver->StokesMode == FIELD_FREE) || rh->options->input.backgr_pol) {

		/* --- Want formal solution to be polarized in these cases -- --- */

		rh->solver->StokesMode = FULL_STOKES;
	}

	/* --- Redefine geometry for just this one ray (the direction
		   was read and checked with the input) and fill mesh -- ----- */

	rh->model->rays.Nrays  = 1;
	rh->model->rays.mux[0] = ray->mux;
	rh->model->rays.muy[0] = ray->muy;
	rh->model->rays.muz[0] = ray->muz;
	rh->model->rays.wmu[0] = 1.0;

	if (rh->atmos->Stokes) gp->Bproject(rh);
	if (gp->fill_mesh) RH_TRY(gp->fill_mesh(rh, rh->solver->geometry));

	if (fromState)
		RH_TRY(rhRestartPops(rh, src->from));
	else
		RH_TRY(rhReadPopsRestart(rh));
	RH_TRY(readAtomicModels(rh));
	RH_TRY(readMolecularModels(rh));
	if (!fromState) RH_TRY(rhReadStatePopsRestart(rh)); /* a TOML run: the populations from state.h5 (Q-100) */
	RH_TRY(SortLambda(rh));

	/* --- A static, unpolarized atmosphere with the file store reads
		   the background of the main run and computes none (the
		   equilibria below): it needs no Kurucz lines and no tables,
		   and a Kurucz file that is not there must not stop it (as
		   before Q-85 a3: the first Background() read them) -- ------ */

	equilibria_only = !(rh->atmos->moving || rh->atmos->Stokes ||
						rh->options->input.background_store == BG_STORE_MEMORY);
	if (!equilibria_only) RH_TRY(buildBackgroundLines(rh));
	rh->model->built = TRUE; /* the model is built, but for the lines of the background of a reused one */
	rhReadOnlyReport(rh, "built");
	RH_TRY(solverSetup(rh)); /* the state's records and the arrays of its atmosphere (Q-85 a4) */
	RH_TRY(atmosArrays(rh));
	RH_TRY(checkWavelengths(rh, who));

	if (gp->ray_reads_boundary) RH_TRY(rhReadBoundary(rh, gp, ctx));

	/* --- The background opacities. A moving or polarized atmosphere
		   has an angle-dependent background of the one ray, which the
		   ray run computes (into the file store of ray.background_file,
		   or the memory store). A static one reads the main run's
		   background file; with the memory store there is no file of
		   the main run, so it computes the background as well (Q-75 a2:
		   what the TOML front end does) -- --------------------------- */

	if ((rh->atmos->moving || rh->atmos->Stokes) && rh->options->input.old_background)
		return Fail(rh, RH_E_INPUT, who,
					"OLD_BACKGROUND = TRUE (storage.background.reuse) cannot be used in ray mode with a"
					" moving or polarized atmosphere: the background of the ray is angle dependent,"
					" the ray run computes and writes it itself and keeps no brs.out for it (the brs.out of the"
					" main run holds another set of directions). Set OLD_BACKGROUND = FALSE");
	if (!equilibria_only) {
		if (rh->options->input.background_store == BG_STORE_FILE)
			strcpy(rh->solver->background_File, rh->options->input.background_ray_File);
		RH_TRY(Background(rh, analyze = FALSE, equilibria_only));
	} else {
		RH_TRY(Background(rh, analyze = FALSE, equilibria_only));

		/* --- The main run's background, through its store -- ---------- */

		{
			RHStore *st = backgroundEnsureStore(rh);

			if (st == NULL) return backgroundNoStore(rh, who);
			RH_TRY(st->ops->attach_reuse(rh, st, rh->solver->background_File, who, TRUE));
		}
	}
	if (gp->convert_scales) RH_TRY(gp->convert_scales(rh, rh->solver->geometry));

	RH_TRY(getProfiles(rh));
	if (fromState)
		RH_TRY(rhRestartJ(rh, src->from)); /* J, J20 lent, Jgas copied */
	else
		RH_TRY(rhReadRestart(rh)); /* Jgas, J, J20, the Imu in memory: read here, not by the core (Q-77) */
	RH_TRY(initSolution(rh));
	if (fromState)
		RH_TRY(rhRestartRates(rh, src->from));
	else
		RH_TRY(rhReadRadrateRestart(rh));
	RH_TRY(initScatter(rh));

	stageTimer(rh, 1, STAGE_POLL, "Total initialize");

	/* --- Solve radiative transfer equations --         -------------- */

	RH_TRY(solveSpectrum(rh, FALSE, FALSE, NULL));

	/* --- Write emergent spectrum to output file --     -------------- */

	/* --- The ray of ray mode without a list is the only one of its
		   rays.h5 (a ray of a list adds its group to the file of the list) -- */

	if (src == NULL) RH_TRY(rhRaysH5Begin(rh));
	status = writeRay(rh, gp, who);
	if (src == NULL) {
		rh_status ended = rhRaysH5End(rh, status == RH_OK);

		if (status == RH_OK) status = ended;
	}
	RH_TRY(status);
	rhReadOnlyReport(rh, "solved");
	if (src == NULL) rhFinishStats(rh); /* a ray of [[output.rays]] is timed in the stats of its main state (Q-80 b) */
	return RH_OK;
}

rh_status rhRunRay(RHState *rh, const GeometryProgram *gp)
{
	AtmosReader ctx;
	rh_status   status;

	atmosReaderInit(&ctx);
	status = runRayBody(rh, gp, &ctx, NULL);
	atmosReaderClose(&ctx);
	return status;
}
/* ------- end ---------------------------- rhRunRay.c -------------- */

/* ------- end ---------------------------- ray.c ------------------- */
