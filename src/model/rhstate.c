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
#include "../nlte/solver.h"
#include "../transfer/negtau.h"
#include "../transfer/bgscatter.h"

/* ------- begin -------------------------- rhStateCreate.c --------- */

RHState *rhStateCreate(enum Topology topology, void *grid, void *geometry)
{
	RHState *rh = (RHState *) callocOrAbort(1, sizeof(RHState));

	rh->model   = (RHModel *) callocOrAbort(1, sizeof(RHModel));
	rh->atmos   = (RHAtmos *) callocOrAbort(1, sizeof(RHAtmos));
	rh->solver  = (RHSolver *) callocOrAbort(1, sizeof(RHSolver));
	rh->tables  = (RHTables *) callocOrAbort(1, sizeof(RHTables));
	rh->options = (Options *) callocOrAbort(1, sizeof(Options));

	rh->run.Nthreads     = 1; /* a state no reader set up is a serial one (Q-79 b) */
	rh->model->topology  = topology;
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
/* ------- end ---------------------------- rhStateCreate.c --------- */

/* ------- begin -------------------------- rhStateDestroy.c -------- */

void rhStateDestroy(RHState *rh)
{
	if (rh == NULL) return;
	freeRun(rh); /* everything the run made; NULL-safe and repeatable */
	pthread_mutex_destroy(&rh->solver->bgscatter.lock);
	pthread_mutex_destroy(&rh->solver->negtau.lock);
	pthread_mutex_destroy(&rh->solver->opacity.as_pool_lock);
	free(rh->model);
	free(rh->atmos);
	free(rh->solver);
	free(rh->tables);
	free(rh->options);
	free(rh);
}
/* ------- end ---------------------------- rhStateDestroy.c -------- */

/* ------- end ---------------------------- rhstate.c --------------- */
