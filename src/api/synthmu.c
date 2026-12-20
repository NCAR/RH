/* ------- file: -------------------------- synthmu.c ----------------

	   The synthesis at a client's mu (Q-125, layer 2 of Q-109): a ray
	   state on a clone of the model with the client's rays (Q-118) is
	   made from the solver in memory, does one formal solution with
	   the J of the solver and is freed. It is what ray mode and
	   [[output.rays]] do for one direction (Q-80), without the files:
	   the atmosphere is the copy that the solver keeps
	   (rh_solver_set_atmos), the populations, n_e, J and the rates are
	   the solver's (raystaterestart.c), the background and the
	   profiles are made again for the rays of the clone. The solver is
	   read, not changed: its J is lent. 1-D only.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "api.h"
#include "atom.h"
#include "spectrum.h"
#include "raystaterestart.h"
#include "options.h"
#include "interpitop.h"

/* ------- begin -------------------------- apiSynthMuChecks.c ---- */

rh_status apiSynthMuChecks(const rh_solver *s, const MuRequest *m, rh_error *err)
{
	const char    *where = "rh_solver_synthesize";
	const RHState *rh    = s->rh;

	if (rh->model->topology != ONE_D_PLANE)
		return apiFail(err, RH_E_INPUT, where, "n_mu = %d: a synthesis at a client's mu is for 1-D atmospheres only for now", m->n_mu);
	if (!rh->solver->atmosReady || s->atmos == NULL)
		return apiFail(err, RH_E_STATE, where, "a synthesis at a client's mu needs the atmosphere of rh_solver_set_atmos (it has none, or its last set failed)");
	if (!rh->solver->initDone) return apiFail(err, RH_E_STATE, where, "the solution is not initialized: rh_solver_init (or rh_solver_restore) first");
	if (rh->model->hydrostatic)
		return apiFail(err, RH_E_INPUT, where, "n_mu = %d: not for a hydrostatic run (the depth scale of the solver is rescaled after the synthesis; F-23)", m->n_mu);
	return RH_OK;
}
/* ------- end ---------------------------- apiSynthMuChecks.c ---- */

/* ------- begin -------------------------- apiSynthesizeMu.c ---- */

rh_status apiSynthesizeMu(rh_solver *s, const MuRequest *m, int *stokes, rh_error *err)
{
	const char            *where  = "rh_solver_synthesize";
	RHState               *mst    = s->rh, *ray;
	const GeometryProgram *gp     = s->model->gp, *selected;
	const size_t           nspect = (size_t) mst->model->spectrum.Nspect, n = (size_t) m->n_mu;
	RHAtmosInput           in;
	AtmosScratch           sc;
	RHSetAtmosParams       params;
	double                *mux, *itop = NULL, **itopRows = NULL;
	rh_status              status;
	size_t                 k;

	*stokes = 0;
	mux     = (double *) malloc(n * sizeof(double));
	if (mux == NULL) return apiFail(err, RH_E_NOMEM, where, "no memory");
	for (k = 0; k < n; k++) mux[k] = sqrt(fmax(0.0, 1.0 - m->mu[k] * m->mu[k])); /* rayDeriveCosines, 1-D */
	status = rhStateCreateOnRays(mst->model, m->n_mu, mux, NULL, m->mu, NULL, &ray);
	free(mux);
	if (status != RH_OK)
		return apiFail(err, status, where, "no memory for the %d rays of the synthesis (%zu bytes)", m->n_mu,
					   4 * n * sizeof(double));

	/* --- As rh_solver_create makes a solver: the geometry, the options (a copy
		   of the solver's, patched as a ray from a state needs, never the
		   model's own), the threads, the stop; the log is silent -- --- */

	ray->atmos->grid      = (struct Grid *) calloc(1, gp->grid_size);
	ray->solver->geometry = (struct Geometry *) calloc(1, gp->geometry_size);
	if (ray->atmos->grid == NULL || ray->solver->geometry == NULL) {
		status = apiFail(err, RH_E_NOMEM, where, "no memory for the grid and the geometry");
		goto failed;
	}
	if ((status = rhSelectGeometry(ray, &selected)) != RH_OK) goto failedState; /* the solver's: the clone is of its model */
	gp->link_geometry(ray);
	if ((status = rhStateOwnOptions(ray)) != RH_OK) goto failedState;
	if ((status = rhRayOptionsFrom(ray, mst, RESTART_STATE)) != RH_OK) goto failedState;
	if ((status = optionsApplyState(ray)) != RH_OK) goto failedState;
	ray->run.Nthreads              = mst->run.Nthreads;
	ray->solver->radiation.updateJ = FALSE;
	apiSetLog(ray, NULL);
	if (s->env != NULL) {
		SetStopRequest(ray, &s->env->stop_request);
		if (s->env->stop != NULL) SetStopPoll(ray, s->env->stop, s->env->stop_data);
	}
	if ((status = gp->init_rays(ray)) != RH_OK) goto failedState; /* the clone's rays are made: returns at once */

	/* --- The atmosphere: the solver's copy, with I_top at the client's mu -- */

	memset(&sc, 0, sizeof sc);
	if ((status = apiAtmosInput(s->atmos, &in, &sc)) != RH_OK) {
		apiAtmosScratchFree(&sc);
		status = apiFail(err, RH_E_NOMEM, where, "no memory");
		goto failed;
	}
	if (in.Itop != NULL) {
		int clamped;

		itop     = (double *) malloc(nspect * n * sizeof(double));
		itopRows = (double **) malloc(nspect * sizeof(double *));
		if (itop == NULL || itopRows == NULL) {
			free(itop);
			free(itopRows);
			apiAtmosScratchFree(&sc);
			status = apiFail(err, RH_E_NOMEM, where, "no memory");
			goto failed;
		}
		if ((status = apiInterpItop(mst->model->rays.muz, mst->model->rays.Nrays, m->mu, m->n_mu, in.Itop[0], (int) nspect, itop,
									&clamped)) != RH_OK) {
			free(itop);
			free(itopRows);
			apiAtmosScratchFree(&sc);
			status = apiFail(err, RH_E_NOMEM, where, "no memory for the interpolation of I_top to the %d mu (%zu bytes)", m->n_mu,
							 (size_t) (mst->model->rays.Nrays + 3 * m->n_mu) * sizeof(double));
			goto failed;
		}
		for (k = 0; k < nspect; k++) itopRows[k] = itop + k * n;
		in.Itop      = itopRows;
		in.NraysItop = m->n_mu;
		if (clamped > 0)
			Message(mst, "rh_solver_synthesize: %d of %d mu are outside the model's rays: the incident radiation at the top is that of the nearest ray\n", clamped, m->n_mu);
	}
	memset(&params, 0, sizeof params);
	params.beforeArrays = rhRayBeforeArrays;
	params.afterBuild   = rhRayAfterBuild;
	params.user         = mst;
	status              = rhSetAtmos(ray, &in, &params);
	apiAtmosScratchFree(&sc);
	free(itop);
	free(itopRows);
	if (status != RH_OK) goto failedState;

	/* --- The state of the solver: J lent, the populations (above), the rates;
		   then the formal solution, in full Stokes if asked -- -------- */

	if ((status = rhRestartJ(ray, mst)) != RH_OK) goto failedState;
	if ((status = initSolution(ray)) != RH_OK) goto failedState;
	if ((status = rhRestartRates(ray, mst)) != RH_OK) goto failedState;
	if ((status = initScatter(ray)) != RH_OK) goto failedState;
	if (m->stokes_full && (status = adjustStokesMode(ray)) != RH_OK) goto failedState;
	if ((status = solveSpectrum(ray, FALSE, FALSE, NULL)) != RH_OK) goto failedState;

	{
		const Radiation *rad    = &ray->solver->radiation;
		const size_t     count  = nspect * n;
		const int        solved = (rad->Stokes_Q != NULL && stokesMode(ray) == FULL_STOKES);

		memcpy(m->I, rad->I[0], count * sizeof(double));
		if (m->Q != NULL) {
			if (solved) {
				memcpy(m->Q, rad->Stokes_Q[0], count * sizeof(double));
				memcpy(m->U, rad->Stokes_U[0], count * sizeof(double));
				memcpy(m->V, rad->Stokes_V[0], count * sizeof(double));
			} else {
				memset(m->Q, 0, count * sizeof(double));
				memset(m->U, 0, count * sizeof(double));
				memset(m->V, 0, count * sizeof(double));
			}
			*stokes = solved;
		}
	}
	apiFreeProgramState(ray, gp);
	rhStateDestroy(ray);
	return apiOk(err);

failedState:
	status = apiFromState(err, ray, status, where);
failed:
	apiFreeProgramState(ray, gp);
	rhStateDestroy(ray);
	return status;
}
/* ------- end ---------------------------- apiSynthesizeMu.c ---- */
