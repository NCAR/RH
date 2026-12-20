/* ------- file: -------------------------- rhstate.c ---------------

	   The making and the unmaking of an RHState (Q-85, part 1 of
	   phase 6 of the library track, docs/LIBRARY.md 6.3): the state
	   and its parts in the heap, with the initial values the modules
	   need (what RH_STATE_INIT gave the static instances before), and
	   the free path of a run followed by the blocks themselves.
	   The mutexes of the modules are made by pthread_mutex_init and
	   destroyed here, not copied from a static initializer.
	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>
#include <pthread.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "state.h"
#include "options.h"
#include "../nlte/solver.h"
#include "../transfer/negtau.h"
#include "../transfer/bgscatter.h"

/* ------- begin -------------------------- rhStateCreate.c --------- */

/* --- The part of a state that is its own: the atmosphere, the solver
	   with its mutexes, the initial values of the modules -- ------- */

static RHState *newState(void *grid, void *geometry)
{
	RHState *rh = (RHState *) callocOrAbort(1, sizeof(RHState));

	rh->atmos  = (RHAtmos *) callocOrAbort(1, sizeof(RHAtmos));
	rh->solver = (RHSolver *) callocOrAbort(1, sizeof(RHSolver));

	rh->run.Nthreads     = 1; /* a state no reader set up is a serial one (Q-79 b) */
	rh->atmos->grid      = (struct Grid *) grid;
	rh->solver->geometry = (struct Geometry *) geometry;

	rh->solver->outer  = (SolverState) SOLVER_STATE_INIT; /* the others start at zero */
	rh->solver->negtau = (NegTauState) NEGTAU_STATE_INIT;

	/* --- Mutexes are made, not copied from an initializer -- ----- */

	int failed = pthread_mutex_init(&rh->solver->bgscatter.lock, NULL) != 0 ||
				 pthread_mutex_init(&rh->solver->negtau.lock, NULL) != 0 ||
				 pthread_mutex_init(&rh->solver->opacity.as_pool_lock, NULL) != 0;
	RH_ASSERT(rh, !failed, "rhStateCreate", "pthread_mutex_init failed");
	return rh;
}

rh_status rhStateCreate(enum Topology topology, void *grid, void *geometry, RHState **out)
{
	RHState *rh = newState(grid, geometry);

	/* --- The options, the tables and the model, each with the state's
		   reference; the model holds one on the options and one on the
		   tables (Q-85 a4) -- ----------------------------------------- */

	rh->options = (Options *) callocOrAbort(1, sizeof(Options));
	rh->tables  = (RHTables *) callocOrAbort(1, sizeof(RHTables));
	rh->model   = (RHModel *) callocOrAbort(1, sizeof(RHModel));

	rh->options->refs   = 1;
	rh->tables->refs    = 1;
	rh->model->refs     = 1;
	rh->model->options  = optionsRetain(rh->options);
	rh->model->tables   = tablesRetain(rh->tables);
	rh->model->topology = topology;
	*out                = rh;
	return RH_OK;
}
/* ------- end ---------------------------- rhStateCreate.c --------- */

/* ------- begin -------------------------- rhStateCreateOn.c ------- */

rh_status rhStateCreateOn(RHModel *model, RHState **out)
{
	RHState *rh;

	RH_ASSERT(NULL, model != NULL && model->options != NULL && model->tables != NULL, "rhStateCreateOn",
			  "no model, or one that was not made by a state");
	rh          = newState(NULL, NULL);
	rh->model   = modelRetain(model);
	rh->options = optionsRetain(model->options);
	rh->tables  = tablesRetain(model->tables);
	*out        = rh;
	return RH_OK;
}
/* ------- end ---------------------------- rhStateCreateOn.c ------- */

/* ------- begin -------------------------- rhStateCreateOnRays.c --- */

rh_status rhStateCreateOnRays(RHModel *parent, int Nrays, const double *mux, const double *muy, const double *muz,
							  const double *wmu, RHState **out)
{
	RHState *rh;
	RHModel *clone;
	size_t   n = (size_t) Nrays, k;
	double  *rmux, *rmuy, *rmuz, *rwmu;

	RH_ASSERT(NULL, parent != NULL && parent->options != NULL && parent->tables != NULL && Nrays > 0 && muz != NULL,
			  "rhStateCreateOnRays", "no model, or one that was not made by a state, or no rays");

	/* --- The four arrays of the rays are the model-sized part: they come
		   first, before the clone takes references; there is no state yet
		   to record a message in, so the caller reports (RH_E_NOMEM) -- */

	*out = NULL;
	rmux = (double *) callocOrNull(n, sizeof(double), "rhStateCreateOnRays", "mux");
	rmuy = (double *) callocOrNull(n, sizeof(double), "rhStateCreateOnRays", "muy");
	rmuz = (double *) callocOrNull(n, sizeof(double), "rhStateCreateOnRays", "muz");
	rwmu = (double *) callocOrNull(n, sizeof(double), "rhStateCreateOnRays", "wmu");
	if (rmux == NULL || rmuy == NULL || rmuz == NULL || rwmu == NULL) {
		free(rmux);
		free(rmuy);
		free(rmuz);
		free(rwmu);
		return RH_E_NOMEM;
	}

	/* --- The shallow copy: everything is the parent's but the rays and
		   the count; the parent's pointers are borrowed and the clone
		   holds the references that keep them alive. A clone of a clone
		   is a clone of the first parent: the one that owns -- ------- */

	clone = (RHModel *) callocOrAbort(1, sizeof(RHModel));
	memcpy((void *) clone, parent, sizeof(RHModel)); /* refs is atomic: the count is set below */
	if (parent->parent != NULL) parent = parent->parent;
	atomic_init(&clone->refs, 1);
	clone->parent  = modelRetain(parent);
	clone->options = optionsRetain(parent->options);
	clone->tables  = tablesRetain(parent->tables);

	clone->rays.Nrays = Nrays;
	clone->rays.mux   = rmux;
	clone->rays.muy   = rmuy;
	clone->rays.muz   = rmuz;
	clone->rays.wmu   = rwmu;
	for (k = 0; k < n; k++) {
		clone->rays.mux[k] = (mux != NULL) ? mux[k] : 0.0;
		clone->rays.muy[k] = (muy != NULL) ? muy[k] : 0.0;
		clone->rays.muz[k] = muz[k];
		clone->rays.wmu[k] = (wmu != NULL) ? wmu[k] : 1.0;
	}

	rh          = newState(NULL, NULL);
	rh->model   = clone; /* the clone's one reference is the state's */
	rh->options = optionsRetain(clone->options);
	rh->tables  = tablesRetain(clone->tables);
	*out        = rh;
	return RH_OK;
}
/* ------- end ---------------------------- rhStateCreateOnRays.c --- */

/* ------- begin -------------------------- modelRetain.c ----------- */

RHModel *modelRetain(RHModel *model)
{
	if (model != NULL) atomic_fetch_add_explicit(&model->refs, 1, memory_order_relaxed);
	return model;
}

void modelRelease(RHState *rh)
{
	RHModel *m = rh->model;

	if (m == NULL) return;
	rh->model = NULL;
	RH_ASSERT(rh, atomic_load(&m->refs) > 0, "modelRelease", "the model is released more often than retained");
	if (atomic_fetch_sub_explicit(&m->refs, 1, memory_order_release) > 1) return;
	atomic_thread_fence(memory_order_acquire);

	/* --- The last holder frees it, through its own state (freeModel
		   reads rh->model and the state's options) and lets go of
		   what the model borrowed -- ------------------------------- */

	rh->model = m;
	freeModel(rh);
	rh->model = NULL;
	optionsRelease(m->options);
	tablesRelease(rh, m->tables);
	{
		RHModel *parent = m->parent; /* a ray clone (Q-118): its reference on the model it borrowed from */

		free(m);
		if (parent != NULL) {
			rh->model = parent;
			modelRelease(rh); /* the last holder frees the parent too, through this state */
		}
	}
}
/* ------- end ---------------------------- modelRetain.c ----------- */

/* ------- begin -------------------------- rhStateOwnOptions.c ----- */

rh_status rhStateOwnOptions(RHState *rh)
{
	Options  *own;
	rh_status status;

	/* --- A state that wants to change its options (the next column of
		   an inversion reads another atmosphere file) has a copy of
		   its own: the model keeps the options it was built with, and
		   so does every other state that shares them -- ------------ */

	if (rh->options->refs == 1) return RH_OK; /* the state's alone */
	own       = (Options *) callocOrAbort(1, sizeof(Options));
	own->refs = 1;
	if ((status = optionsCopy(rh, own, rh->options)) != RH_OK) {
		optionsFree(own); /* the partial copy; the state keeps its options */
		free(own);
		return status;
	}
	optionsRelease(rh->options);
	rh->options = own;
	return RH_OK;
}
/* ------- end ---------------------------- rhStateOwnOptions.c ----- */

/* ------- begin -------------------------- rhStateUseTables.c ----- */

void rhStateUseTables(RHState *rh, RHTables *tables)
{
	/* --- Before the model is built: the state's own (empty) tables,
		   and the model's reference on them, give way to another's -- */

	RH_ASSERT(rh, rh->model != NULL && rh->model->tables == rh->tables, "rhStateUseTables",
			  "the state's tables are not its own");
	tablesRetain(tables);
	tablesRelease(rh, rh->tables);
	tablesRelease(rh, rh->model->tables);
	rh->tables        = tables;
	rh->model->tables = tablesRetain(tables);
}
/* ------- end ---------------------------- rhStateUseTables.c ----- */

/* ------- begin -------------------------- rhStateDestroy.c -------- */

void rhStateDestroy(RHState *rh)
{
	if (rh == NULL) return;
	freeRun(rh); /* everything the run made, and the state's references on the model, the tables and the options; repeatable */
	pthread_mutex_destroy(&rh->solver->bgscatter.lock);
	pthread_mutex_destroy(&rh->solver->negtau.lock);
	pthread_mutex_destroy(&rh->solver->opacity.as_pool_lock);
	free(rh->atmos);
	free(rh->solver);
	free(rh);
}
/* ------- end ---------------------------- rhStateDestroy.c -------- */

/* ------- end ---------------------------- rhstate.c --------------- */
