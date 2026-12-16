/* ------- file: -------------------------- solver.c ----------------

	   rh_solver (Q-87 b): a solver is an RHState made on the model's
	   RHModel, with the geometry of the model, a state of its own for
	   what depends on the atmosphere, and the four steps of the core
	   (rhSetAtmos, rhInit, rhSolve, rhSynthesize) behind the calls.
	   Every call checks its arguments, and copies the core's error
	   record into the caller's.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "api.h"
#include "setatmos.h"
#include "statistics.h"
#include "options.h"
#include "../nlte/solver.h"
#include "../nlte/checkpoint.h"

/* ------- begin -------------------------- rh_solver_create.c --- */

rh_status rh_solver_create(rh_model *model, rh_env *env, rh_solver **out, rh_error *err)
{
	const char            *where = "rh_solver_create";
	rh_solver             *s;
	RHState               *rh;
	const GeometryProgram *gp;
	rh_status              status;

	if (model == NULL || out == NULL) return apiFail(err, RH_E_INPUT, where, "model and solver must not be NULL");
	*out = NULL;
	if ((s = (rh_solver *) calloc(1, sizeof(rh_solver))) == NULL) return apiFail(err, RH_E_NOMEM, where, "no memory");
	rh                   = rhStateCreateOn(model->b->model);
	rh->atmos->grid      = (struct Grid *) calloc(1, model->gp->grid_size);
	rh->solver->geometry = (struct Geometry *) calloc(1, model->gp->geometry_size);
	if (rh->atmos->grid == NULL || rh->solver->geometry == NULL) {
		status = apiFail(err, RH_E_NOMEM, where, "no memory for the grid and the geometry");
		goto failed;
	}
	if ((status = rhSelectGeometry(rh, &gp)) != RH_OK) goto failedState;
	gp->link_geometry(rh);
	if ((status = optionsApplyState(rh)) != RH_OK) goto failedState;
	if (env != NULL && env->nthreads > 0) rh->run.Nthreads = env->nthreads;
	rh->solver->radiation.updateJ = TRUE;
	apiSetLog(rh, env);
	if (env != NULL) {
		SetStopRequest(rh, &env->stop_request);
		if (env->stop != NULL) SetStopPoll(rh, env->stop, env->stop_data);
	}
	if ((status = gp->init_rays(rh)) != RH_OK) goto failedState; /* the rays are the model's: made, returns at once */

	s->rh    = rh;
	s->model = model;
	s->env   = env;
	atomic_fetch_add_explicit(&model->refs, 1, memory_order_relaxed);
	if (env != NULL) atomic_fetch_add_explicit(&env->refs, 1, memory_order_relaxed);
	*out = s;
	return apiOk(err);

failedState:
	status = apiFromState(err, rh, status, where);
failed:
	if (model->gp != NULL) apiFreeProgramState(rh, model->gp);
	rhStateDestroy(rh);
	free(s);
	return status;
}

void rh_solver_destroy(rh_solver *s)
{
	if (s == NULL) return;
	apiSetLog(s->rh, NULL);
	apiFreeProgramState(s->rh, s->model->gp);
	rhStateDestroy(s->rh);
	rh_model_release(s->model);
	rh_env_release(s->env);
	free(s);
}
/* ------- end ---------------------------- rh_solver_create.c --- */

/* ------- begin -------------------------- rh_solver_steps.c ---- */

rh_status rh_solver_set_atmos(rh_solver *s, const rh_atmos *a, unsigned flags, rh_error *err)
{
	const char      *where = "rh_solver_set_atmos";
	RHAtmosInput     in;
	AtmosScratch     sc;
	RHSetAtmosParams params;
	rh_status        status;

	if (s == NULL || a == NULL) return apiFail(err, RH_E_INPUT, where, "solver and atmos must not be NULL");
	if (flags & ~RH_KEEP_FOR_WARM) return apiFail(err, RH_E_INPUT, where, "unknown flags 0x%x", flags);
	if ((status = apiAtmosInput(a, &in, &sc)) != RH_OK) {
		apiAtmosScratchFree(&sc);
		return apiFail(err, status, where, "no memory");
	}
	memset(&params, 0, sizeof params);
	params.keepForWarm = (flags & RH_KEEP_FOR_WARM) != 0;
	status             = rhSetAtmos(s->rh, &in, &params);
	apiAtmosScratchFree(&sc);
	if (status == RH_OK) s->synthesized = 0;
	return apiFromState(err, s->rh, status, where);
}

rh_status rh_solver_init(rh_solver *s, rh_start start, rh_error *err)
{
	const char *where = "rh_solver_init";
	rh_status   status;

	if (s == NULL) return apiFail(err, RH_E_INPUT, where, "solver must not be NULL");
	if (start != RH_START_COLD && start != RH_START_WARM) return apiFail(err, RH_E_INPUT, where, "start = %d is not RH_START_COLD or RH_START_WARM", (int) start);
	status = rhInit(s->rh, (start == RH_START_COLD) ? RH_INIT_COLD : RH_INIT_WARM);
	if (status == RH_OK) s->synthesized = 0;
	return apiFromState(err, s->rh, status, where);
}

rh_status rh_solver_save(rh_solver *s, rh_checkpoint_level level, rh_write_fn write_fn, void *user, rh_error *err)
{
	const char *where = "rh_solver_save";

	if (s == NULL) return apiFail(err, RH_E_INPUT, where, "solver must not be NULL");
	return apiFromState(err, s->rh, rhSolverSave(s->rh, level, write_fn, user), where);
}

rh_status rh_solver_restore(rh_solver *s, rh_read_fn read_fn, void *user, rh_error *err)
{
	const char *where = "rh_solver_restore";
	rh_status   status;

	if (s == NULL) return apiFail(err, RH_E_INPUT, where, "solver must not be NULL");
	status = rhSolverRestore(s->rh, read_fn, user);
	if (status == RH_OK) s->synthesized = 0;
	return apiFromState(err, s->rh, status, where);
}

static void fillInfo(const RHState *rh, rh_solve_info *info)
{
	const SolveInfo    *i = &rh->solver->outer.info;
	const WorkCounters *w = &rh->solver->work;
	int                 p, k;

	info->outcome     = (i->outcome == SOLVE_CONVERGED) ? RH_OUTCOME_CONVERGED
						: (i->outcome == SOLVE_LIMIT)   ? RH_OUTCOME_LIMIT
						: (i->outcome == SOLVE_STOPPED) ? RH_OUTCOME_STOPPED
						: (i->outcome == SOLVE_FAILED)  ? RH_OUTCOME_FAILED
														: RH_OUTCOME_NOT_RUN;
	info->converged   = (i->outcome == SOLVE_CONVERGED);
	info->niter       = i->niter;
	info->last_change = i->lastChange;
	info->seconds     = i->seconds;
	info->n_sweeps = info->n_formal = 0;
	for (p = 0; p < WORK_NPHASE; p++)
		for (k = 0; k < WORK_NKIND; k++) {
			info->n_sweeps += w->sweeps[p][k];
			info->n_formal += w->lambda[p][k];
		}
}

rh_status rh_solver_solve(rh_solver *s, const rh_solve_params *p, rh_solve_info *info, rh_error *err)
{
	const char   *where = "rh_solver_solve";
	RHSolveParams params;
	rh_status     status;

	if (s == NULL || p == NULL) return apiFail(err, RH_E_INPUT, where, "solver and params must not be NULL");
	s->synthesized = 0; /* whatever the solve does, the emergent intensity is not that of the state it leaves */
	if (p->size < sizeof(rh_solve_params)) return apiFail(err, RH_E_INPUT, where, "size %zu is less than sizeof(rh_solve_params) = %zu", p->size, sizeof(rh_solve_params));
	if (info != NULL && info->size < sizeof(rh_solve_info)) return apiFail(err, RH_E_INPUT, where, "info->size %zu is less than sizeof(rh_solve_info) = %zu", info->size, sizeof(rh_solve_info));
	if (p->n_max_iter < 0) return apiFail(err, RH_E_INPUT, where, "n_max_iter = %d is negative", p->n_max_iter);
	if (!isfinite(p->iter_limit) || p->iter_limit < 0.0) return apiFail(err, RH_E_INPUT, where, "iter_limit = %g is negative or not finite", p->iter_limit);
	params.NmaxIter  = (p->n_max_iter > 0) ? p->n_max_iter : s->rh->options->input.NmaxIter;
	params.iterLimit = (p->iter_limit > 0.0) ? p->iter_limit : s->rh->options->input.iterLimit;
	status           = rhSolve(s->rh, &params);
	if (info != NULL) fillInfo(s->rh, info);
	return apiFromState(err, s->rh, status, where);
}

rh_status rh_solver_synthesize(rh_solver *s, const rh_synth_request *req, rh_spectrum *out, rh_error *err)
{
	const char    *where = "rh_solver_synthesize";
	RHSynthRequest r;
	rh_status      status;

	if (s == NULL || req == NULL) return apiFail(err, RH_E_INPUT, where, "solver and req must not be NULL");
	if (req->size < sizeof(rh_synth_request)) return apiFail(err, RH_E_INPUT, where, "size %zu is less than sizeof(rh_synth_request) = %zu", req->size, sizeof(rh_synth_request));
	if (out != NULL && out->size < sizeof(rh_spectrum)) return apiFail(err, RH_E_INPUT, where, "out->size %zu is less than sizeof(rh_spectrum) = %zu", out->size, sizeof(rh_spectrum));
	if (s->rh->solver->outer.info.outcome == SOLVE_FAILED)
		return apiFail(err, RH_E_STATE, where, "the last solve failed: the state is not one to take a spectrum of; rh_solver_init again");
	r.stokes_full = (req->stokes_full != 0);
	status        = rhSynthesize(s->rh, &r);
	if (status != RH_OK) return apiFromState(err, s->rh, status, where);
	s->synthesized = 1;
	if (out != NULL) {
		const Radiation *rad = &s->rh->solver->radiation;
		int              Q   = rad->stokesFull && rad->Stokes_Q != NULL;

		out->nspect = s->rh->model->spectrum.Nspect;
		out->nrays  = s->rh->model->rays.Nrays;
		out->lambda = s->rh->model->spectrum.lambda;
		out->I      = rad->I[0];
		out->Q      = Q ? rad->Stokes_Q[0] : NULL;
		out->U      = Q ? rad->Stokes_U[0] : NULL;
		out->V      = Q ? rad->Stokes_V[0] : NULL;
	}
	return apiOk(err);
}
/* ------- end ---------------------------- rh_solver_steps.c ---- */

/* ------- begin -------------------------- rh_solver_view.c ----- */

static rh_status shape(rh_array *v, const double *data, size_t n0, size_t n1, int ndim)
{
	v->data     = data;
	v->ndim     = ndim;
	v->shape[0] = n0;
	v->shape[1] = n1;
	return RH_OK;
}

rh_status rh_solver_view(const rh_solver *s, rh_quantity q, int index, rh_array *v, rh_error *err)
{
	const char      *where = "rh_solver_view";
	RHState         *rh;
	const RHSolver  *sv;
	const Radiation *rad;
	size_t           nspect, nrays, ndep;

	if (s == NULL || v == NULL) return apiFail(err, RH_E_INPUT, where, "solver and view must not be NULL");
	rh     = s->rh;
	sv     = rh->solver;
	rad    = &sv->radiation;
	nspect = (size_t) rh->model->spectrum.Nspect;
	nrays  = (size_t) rh->model->rays.Nrays;
	memset(v, 0, sizeof *v);
	v->size = sizeof *v;

	switch (q) {
	case RH_Q_WAVELENGTH:
		shape(v, rh->model->spectrum.lambda, nspect, 0, 1);
		break;
	case RH_Q_INTENSITY:
	case RH_Q_STOKES_Q:
	case RH_Q_STOKES_U:
	case RH_Q_STOKES_V: {
		double **m = (q == RH_Q_INTENSITY) ? rad->I : (q == RH_Q_STOKES_Q) ? rad->Stokes_Q
												  : (q == RH_Q_STOKES_U)   ? rad->Stokes_U
																		   : rad->Stokes_V;

		if (!sv->atmosReady || !s->synthesized) return apiFail(err, RH_E_STATE, where, "the emergent intensity is there after rh_solver_synthesize");
		if (q != RH_Q_INTENSITY && !(rad->stokesFull && m != NULL))
			return apiFail(err, RH_E_STATE, where, "Q, U and V are there after rh_solver_synthesize with stokes_full on an atmosphere with a field");
		shape(v, m[0], nspect, nrays, 2);
		break;
	}
	case RH_Q_J:
		if (!sv->atmosReady || !sv->initDone || rad->J == NULL) return apiFail(err, RH_E_STATE, where, "J is there after rh_solver_init");
		shape(v, rad->J[0], nspect, (size_t) rh->atmos->Nspace, 2);
		break;
	case RH_Q_POPULATION:
	case RH_Q_POPULATION_LTE: {
		const Atom      *atom;
		const AtomState *as;

		if (index < 0 || index >= rh->model->Nactiveatom) return apiFail(err, RH_E_INPUT, where, "index = %d: the model has %d active atoms", index, rh->model->Nactiveatom);
		if (!sv->atmosReady || !sv->initDone) return apiFail(err, RH_E_STATE, where, "the populations are there after rh_solver_init");
		atom = rh->model->activeatoms[index];
		ndep = (size_t) rh->atmos->Nspace;
		as   = atomState(rh, atom);
		shape(v, (q == RH_Q_POPULATION) ? as->n[0] : as->nstar[0], (size_t) atom->Nlevel, ndep, 2);
		break;
	}
	case RH_Q_ELECTRON_DENSITY:
		if (!sv->atmosReady) return apiFail(err, RH_E_STATE, where, "the electron density is there after rh_solver_set_atmos");
		shape(v, rh->atmos->ne, (size_t) rh->atmos->Nspace, 0, 1);
		break;
	default:
		return apiFail(err, RH_E_INPUT, where, "q = %d is not one of RH_Q_*", (int) q);
	}
	if (q != RH_Q_WAVELENGTH && index != 0 && q != RH_Q_POPULATION && q != RH_Q_POPULATION_LTE)
		return apiFail(err, RH_E_INPUT, where, "index = %d: only the populations have an index", index);
	return apiOk(err);
}
/* ------- end ---------------------------- rh_solver_view.c ----- */
