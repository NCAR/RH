/* ------- file: -------------------------- api.h -------------------

	   The objects of the public API (include/rh/rh.h, Q-87 b) and the
	   helpers its wrappers share. Private to src/api: the client sees
	   none of it.

	   An rh_solver is an RHState on the model's RHModel; an rh_model
	   keeps the state that built it (its "builder": the model, the
	   options and the tables are its own and are held by the solvers
	   by reference count); an rh_tables the state that read the tables.
	   Calls that have no solver yet (options, tables, model) use a
	   scratch RHState for the errors of the core.

	   --------------------------                      ----------RH-- */

#ifndef __API_H__
#define __API_H__

#include <rh/rh.h>

#include <stdatomic.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "state.h"
#include "error.h"
#include "geometryprogram.h"
#include "setatmos.h"

typedef struct ApiEntry {
	char *key;
	char *literal;
} ApiEntry;

struct rh_options {
	int       n, cap;
	ApiEntry *e;
};

struct rh_env {
	atomic_int    refs;
	atomic_int    stop_request; /* rh_stop_request, set by rh_env_request_stop (Q-88) */
	int           nthreads;
	rh_log_fn     log;
	void         *log_data;
	rh_stop_poll  stop;
	void         *stop_data;
	rh_load_fn    load; /* the loader (Q-146), set by rh_env_set_loader */
	rh_release_fn release;
	void         *load_data;
};

struct rh_tables {
	atomic_int refs;
	RHState   *s; /* made the tables: rh->tables */
};

struct rh_model {
	atomic_int             refs;
	RHState               *b; /* the builder: its model is the model */
	const GeometryProgram *gp;
	unsigned               flags;
};

struct rh_atmos {
	rh_atmos_desc d; /* the pointers are to the arrays below */
	double       *depth, *T, *ne, *vel, *vturb, *nH, *B, *gamma, *chi, *itop;
};

/* --- atmos.c: the descriptor of the core, in the units of the MULTI
	   file, on memory of its own (apiAtmosScratchFree); T and the field
	   point into the rh_atmos -- ----------------------------------- */

typedef struct AtmosScratch {
	double  *mem;
	double **nH, **itop;
} AtmosScratch;

struct rh_solver {
	RHState  *rh;
	rh_model *model;
	rh_env   *env;
	int       synthesized;  /* the emergent radiation is that of this atmosphere and start */
	int       synth_stokes; /* the stokes_full of the synthesis that set it (Q-125) */
	rh_atmos *atmos;        /* a copy of the atmosphere given to rh_solver_set_atmos, the one the solver
							   holds; NULL if there is none or its last set failed (Q-125: the ray state
							   of a synthesis at a client's mu is built from it) */
};

/* --- synthmu.c (Q-125): the request of rh_solver_synthesize with n_mu > 0, read
	   and checked. The buffers are the client's -- ------------------ */

typedef struct MuRequest {
	int           stokes_full, n_mu;
	const double *mu;
	double       *I, *Q, *U, *V;
} MuRequest;

/* The refusals that come before anything is changed (RH_E_INPUT, RH_E_STATE) */
rh_status apiSynthMuChecks(const rh_solver *s, const MuRequest *m, rh_error *err);

/* The ray state on the clone with the m->n_mu rays, one formal solution from the solver's
   state, the result into the client's buffers; *stokes is 1 if Q, U and V were solved */
rh_status apiSynthesizeMu(rh_solver *s, const MuRequest *m, int *stokes, rh_error *err);

rh_status apiAtmosInput(const rh_atmos *a, RHAtmosInput *in, AtmosScratch *sc);
void      apiAtmosScratchFree(AtmosScratch *sc);

/* --- error.c -- ------------------------------------------------ */

/* Fill *err (if not NULL) and return the code: a problem of the API itself */
rh_status apiFail(rh_error *err, rh_status code, const char *where, const char *format, ...)
	__attribute__((format(printf, 4, 5)));

/* The record of the core in rh->error, or the code if the core recorded none */
rh_status apiFromState(rh_error *err, RHState *rh, rh_status status, const char *where);

rh_status apiOk(rh_error *err);

/* The numbers of the options and of the files are formatted and read in the "C" locale,
   whatever the client's: the calling thread's locale is switched (uselocale) around them */
typedef struct ApiLocale {
	void *old, *c;
} ApiLocale;
void apiLocaleEnter(ApiLocale *l);
void apiLocaleLeave(ApiLocale *l);

/* The log hook of an env (the library is silent when there is none) */
void apiSetLog(RHState *rh, const rh_env *env);
void apiSetLoader(RHState *rh, const rh_env *env); /* the env's loader (none for a NULL env) for the length of a create call */

/* --- options.c -- ---------------------------------------------- */

/* The document as text: the entries as dotted-key lines. Caller frees */
char       *apiOptionsText(const rh_options *opt, size_t *length);
const char *apiOptionsFind(const rh_options *opt, const char *key);

/* --- objects.c -- ---------------------------------------------- */

/* A state that has read the options (readConfigTomlText) and been refused if they
   ask for what the library does not do. With files (names) the status is RH_OK */
rh_status apiStateFromOptions(const rh_options *opt, const rh_env *env, RHState **rh, rh_error *err, const char *where);

/* A state on the builder's model, with its geometry (solver.c) */
void apiFreeProgramState(RHState *rh, const GeometryProgram *gp);

#endif /* !__API_H__ */

/* ------- end ---------------------------- api.h ------------------ */
