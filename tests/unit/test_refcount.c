/* ------- file: -------------------------- test_refcount.c --------

	   The reference counts of the options, the tables and the model are
	   atomic (Q-88): 8 threads each retain and release 10^4 times; the
	   count is where it began. Of the env and the stop request: the
	   public calls from several threads. Run it under TSan to see the
	   races a plain increment would show.
	   --                                              -------------- */

#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>

#include "rh.h"
#include "state.h"
#include "options.h"
#include "check.h"

#define NT    8
#define NPAIR 10000

typedef struct {
	Options  *o;
	RHTables *t;
	RHModel  *m;
	RHState   st; /* modelRelease takes the state: rh->model is dropped */
} Shared;

static void *work(void *arg)
{
	Shared *sh = (Shared *) arg;
	int     n;

	for (n = 0; n < NPAIR; n++) {
		RHState tmp = {0};

		optionsRelease(optionsRetain(sh->o));
		tablesRelease(&tmp, tablesRetain(sh->t));
		tmp.model = modelRetain(sh->m);
		modelRelease(&tmp);
	}
	return NULL;
}

static atomic_int bad;

static void *stopper(void *arg)
{
	rh_env *env = (rh_env *) arg;
	int     n;

	for (n = 0; n < NPAIR; n++) {
		if (rh_env_request_stop(env, (n & 1) ? RH_STOP_NOW : RH_STOP_AT_BOUNDARY) != RH_OK) atomic_fetch_add(&bad, 1);
		if (rh_env_clear_stop(env) != RH_OK) atomic_fetch_add(&bad, 1);
	}
	return NULL;
}

int main(void)
{
	Shared      sh = {0};
	pthread_t   th[NT];
	int         n;
	rh_env     *env;
	rh_env_desc d = {sizeof d, 1, NULL, NULL, NULL, NULL};
	rh_error    e;

	sh.o = (Options *) calloc(1, sizeof(Options));
	sh.t = (RHTables *) calloc(1, sizeof(RHTables));
	sh.m = (RHModel *) calloc(1, sizeof(RHModel));
	atomic_init(&sh.o->refs, 1);
	atomic_init(&sh.t->refs, 1);
	atomic_init(&sh.m->refs, 1);
	for (n = 0; n < NT; n++) pthread_create(&th[n], NULL, work, &sh);
	for (n = 0; n < NT; n++) pthread_join(th[n], NULL);
	CHECK(atomic_load(&sh.o->refs) == 1, "options refs %d", (int) atomic_load(&sh.o->refs));
	CHECK(atomic_load(&sh.t->refs) == 1, "tables refs %d", (int) atomic_load(&sh.t->refs));
	CHECK(atomic_load(&sh.m->refs) == 1, "model refs %d", (int) atomic_load(&sh.m->refs));
	free(sh.o);
	free(sh.t);
	free(sh.m);

	/* --- The env: the public calls from several threads; the last
		   release frees it (ASan sees a double or a missing free) -- */

	CHECK(rh_env_create(&d, &env, &e) == RH_OK, "env");
	CHECK(rh_env_request_stop(NULL, RH_RUN) == RH_E_INPUT && rh_env_request_stop(env, (rh_stop_request) 7) == RH_E_INPUT, "bad arguments");
	for (n = 0; n < NT; n++) pthread_create(&th[n], NULL, stopper, env);
	for (n = 0; n < NT; n++) pthread_join(th[n], NULL);
	CHECK(atomic_load(&bad) == 0, "%d failed calls", (int) atomic_load(&bad));
	rh_env_release(env);
	return check_summary("test_refcount");
}
