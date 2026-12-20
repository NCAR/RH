/* ------- file: -------------------------- solver.c ----------------

	   rh_solver (Q-87 b): a solver is an RHState made on the model's
	   RHModel, with the geometry of the model, a state of its own for
	   what depends on the atmosphere, and the four steps of the core
	   (rhSetAtmos, rhInit, rhSolve, rhSynthesize) behind the calls.
	   Every call checks its arguments, and copies the core's error
	   record into the caller's.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stddef.h>
#include <stdio.h>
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
	if ((status = rhStateCreateOn(model->b->model, &rh)) != RH_OK) {
		free(s);
		return apiFail(err, status, where, "no memory for the state");
	}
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
	rh_atmos_destroy(s->atmos);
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
	rh_atmos        *keep = NULL;
	rh_status        status;

	if (s == NULL || a == NULL) return apiFail(err, RH_E_INPUT, where, "solver and atmos must not be NULL");
	if (flags & ~RH_KEEP_FOR_WARM) return apiFail(err, RH_E_INPUT, where, "unknown flags 0x%x", flags);
	if ((status = apiAtmosInput(a, &in, &sc)) != RH_OK) {
		apiAtmosScratchFree(&sc);
		return apiFail(err, status, where, "no memory");
	}
	if (rh_atmos_create(&a->d, &keep, NULL) != RH_OK) {
		apiAtmosScratchFree(&sc);
		return apiFail(err, RH_E_NOMEM, where, "no memory for the copy of the atmosphere");
	}
	memset(&params, 0, sizeof params);
	params.keepForWarm = (flags & RH_KEEP_FOR_WARM) != 0;
	status             = rhSetAtmos(s->rh, &in, &params);
	apiAtmosScratchFree(&sc);
	if (status == RH_OK) s->synthesized = 0;

	/* --- The copy of the atmosphere that a synthesis at a client's mu builds a ray
		   state from (Q-125): the new one if the set worked, the old one if the
		   descriptor was refused and the old atmosphere is still the solver's,
		   none if the set failed and left no atmosphere -- ------------- */

	if (status == RH_OK || !s->rh->solver->atmosReady) {
		rh_atmos_destroy(s->atmos);
		s->atmos = NULL;
		if (status == RH_OK) {
			s->atmos = keep;
			keep     = NULL;
		}
	}
	rh_atmos_destroy(keep);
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
	params.NmaxIter     = (p->n_max_iter > 0) ? p->n_max_iter : s->rh->options->input.NmaxIter;
	params.iterLimit    = (p->iter_limit > 0.0) ? p->iter_limit : s->rh->options->input.iterLimit;
	s->rh->stats.Nstage = 0; /* the stage times of rh_solver_stats start with this solve (the entries are kept for reuse) */
	status              = rhSolve(s->rh, &params);
	if (info != NULL) fillInfo(s->rh, info);
	return apiFromState(err, s->rh, status, where);
}

/* ------- begin -------------------------- rh_solver_stats.c --- */

rh_status rh_solver_stats(const rh_solver *s, rh_solve_stats *out, rh_error *err)
{
	const char         *where = "rh_solver_stats";
	const RHState      *rh;
	const WorkCounters *w;
	rh_solve_info       info;
	int                 n, level;

	if (s == NULL || out == NULL) return apiFail(err, RH_E_INPUT, where, "solver and stats must not be NULL");
	if (out->size < sizeof(rh_solve_stats))
		return apiFail(err, RH_E_INPUT, where, "stats->size %zu is less than sizeof(rh_solve_stats) = %zu", out->size, sizeof(rh_solve_stats));
	rh = s->rh;
	w  = &rh->solver->work;
	memset(((char *) out) + sizeof(out->size), 0, sizeof(*out) - sizeof(out->size));
	info.size = sizeof(info);
	fillInfo(rh, &info);
	if (info.outcome == RH_OUTCOME_NOT_RUN) return RH_OK; /* no solve since the atmosphere or the init */

	out->niter              = info.niter;
	out->n_sweeps           = info.n_sweeps;
	out->n_formal           = info.n_formal;
	out->n_rates            = w->Nrates;
	out->n_rates_lu         = w->Nrates_lu;
	out->n_background       = w->calls[WORK_BACKGROUND];
	out->background_seconds = w->seconds[WORK_BACKGROUND];
	for (level = 0; level < N_TIME_LEVELS; level++)
		for (n = 0; n < rh->stats.Nstage; n++) {
			const StageEntry *e = &rh->stats.stage[n];
			rh_stage_time    *d;

			if (e->level != level) continue;
			if (out->n_stage == RH_STATS_MAX_STAGES) {
				out->n_stage_dropped++;
				continue;
			}
			d = &out->stage[out->n_stage++];
			snprintf(d->name, sizeof(d->name), "%s", e->label);
			d->level = e->level;
			d->count = e->count;
			d->wall  = e->wall;
			d->cpu   = e->cpu;
		}
	return RH_OK;
}
/* ------- end ---------------------------- rh_solver_stats.c --- */

/* --- The request (Q-125): the first version is the size and stokes_full (the
	   size of a client built against it, 16 on LP64, covers both); each later
	   member is read only if the size covers it. A size beyond what this
	   library knows is accepted if the bytes beyond are zero -- ------- */

#define HAS(req, member) ((req)->size >= offsetof(rh_synth_request, member) + sizeof((req)->member))

static rh_status readRequest(const rh_synth_request *req, MuRequest *m, rh_error *err, const char *where)
{
	size_t k;
	int    j, ng;

	if (!HAS(req, stokes_full))
		return apiFail(err, RH_E_INPUT, where, "size %zu is less than the first version of rh_synth_request (%zu)", req->size,
					   offsetof(rh_synth_request, stokes_full) + sizeof(req->stokes_full));
	for (k = sizeof(rh_synth_request); k < req->size; k++)
		if (((const unsigned char *) req)[k] != 0)
			return apiFail(err, RH_E_INPUT, where, "size %zu is more than sizeof(rh_synth_request) = %zu and byte %zu is not zero: a member of a later version of the library",
						   req->size, sizeof(rh_synth_request), k);
	memset(m, 0, sizeof *m);
	m->stokes_full = (req->stokes_full != 0);
	if (HAS(req, n_mu)) m->n_mu = req->n_mu;
	if (m->n_mu < 0) return apiFail(err, RH_E_INPUT, where, "n_mu = %d is negative", m->n_mu);
	if (m->n_mu == 0) return RH_OK; /* the model's rays: nothing else is read */
	if (!HAS(req, I)) return apiFail(err, RH_E_INPUT, where, "n_mu = %d but size %zu does not cover mu and I", m->n_mu, req->size);
	m->mu = req->mu;
	m->I  = req->I;
	if (HAS(req, V)) {
		m->Q = req->Q;
		m->U = req->U;
		m->V = req->V;
	}
	if (m->mu == NULL) return apiFail(err, RH_E_INPUT, where, "n_mu = %d but mu is NULL", m->n_mu);
	if (m->I == NULL) return apiFail(err, RH_E_INPUT, where, "n_mu = %d but I is NULL", m->n_mu);
	for (j = 0; j < m->n_mu; j++)
		if (!(isfinite(m->mu[j]) && m->mu[j] > 0.0 && m->mu[j] <= 1.0))
			return apiFail(err, RH_E_INPUT, where, "mu[%d] = %g is not in (0, 1]", j, m->mu[j]);
	ng = (m->Q != NULL) + (m->U != NULL) + (m->V != NULL);
	if (ng != 0 && ng != 3)
		return apiFail(err, RH_E_INPUT, where, "Q, U and V are given together or not at all");
	if (m->stokes_full && m->Q == NULL) return apiFail(err, RH_E_INPUT, where, "stokes_full with n_mu > 0 needs the buffers Q, U and V");
	return RH_OK;
}

rh_status rh_solver_synthesize(rh_solver *s, const rh_synth_request *req, rh_spectrum *out, rh_error *err)
{
	const char    *where = "rh_solver_synthesize";
	RHSynthRequest r;
	MuRequest      m;
	rh_status      status;
	int            stokes = 0;

	if (s == NULL || req == NULL) return apiFail(err, RH_E_INPUT, where, "solver and req must not be NULL");
	if ((status = readRequest(req, &m, err, where)) != RH_OK) return status;
	if (out != NULL && out->size < offsetof(rh_spectrum, V) + sizeof(out->V))
		return apiFail(err, RH_E_INPUT, where, "out->size %zu is less than the first version of rh_spectrum (%zu)", out->size,
					   offsetof(rh_spectrum, V) + sizeof(out->V));
	if (s->rh->solver->outer.info.outcome == SOLVE_FAILED)
		return apiFail(err, RH_E_STATE, where, "the last solve failed: the state is not one to take a spectrum of; rh_solver_init again");
	if (m.n_mu > 0 && (status = apiSynthMuChecks(s, &m, err)) != RH_OK) return status; /* all the refusals, before anything changes */

	/* --- The synthesis at the model's rays, when none has run since the last
		   solve, init, restore or set_atmos, or it was of another Stokes mode.
		   Otherwise the one that ran stands: a synthesis iterates the
		   background scattering again from the J it finds, so running it again
		   would move the intensity at the level of iter_limit, and a repeated
		   call would not give the same numbers (B-147) -- ------------ */

	if (!s->synthesized || s->synth_stokes != m.stokes_full) {
		r.stokes_full  = m.stokes_full;
		s->synthesized = 0; /* J is rewritten; a failure leaves it so */
		status         = rhSynthesize(s->rh, &r);
		if (status != RH_OK) return apiFromState(err, s->rh, status, where);
		s->synthesized  = 1;
		s->synth_stokes = m.stokes_full;
	}
	if (m.n_mu > 0 && (status = apiSynthesizeMu(s, &m, &stokes, err)) != RH_OK) return status;
	if (out != NULL) {
		const Radiation *rad = &s->rh->solver->radiation;
		int              Q   = rad->stokesFull && rad->Stokes_Q != NULL;

		out->nspect = s->rh->model->spectrum.Nspect;
		out->lambda = s->rh->model->spectrum.lambda;
		if (m.n_mu > 0) {
			out->nrays = m.n_mu;
			out->I     = m.I;
			out->Q     = stokes ? m.Q : NULL;
			out->U     = stokes ? m.U : NULL;
			out->V     = stokes ? m.V : NULL;
		} else {
			out->nrays = s->rh->model->rays.Nrays;
			out->I     = rad->I[0];
			out->Q     = Q ? rad->Stokes_Q[0] : NULL;
			out->U     = Q ? rad->Stokes_U[0] : NULL;
			out->V     = Q ? rad->Stokes_V[0] : NULL;
			stokes     = Q;
		}
		if (out->size >= offsetof(rh_spectrum, stokes) + sizeof(out->stokes)) out->stokes = stokes;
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
