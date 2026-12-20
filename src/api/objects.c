/* ------- file: -------------------------- objects.c ---------------

	   The shared objects of the public API (Q-87 b): env, tables and
	   model. The options of a call are read into a scratch state with
	   the reader of the TOML file, and the library refuses what it
	   does not do (it writes no file); the tables and the model are
	   made as the programs make them (rhReadTables, rhReadModelFiles,
	   rhReadSpecies, rhModelBuildBegin, rhSetGridFlags, rhModelBuildEnd).

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "api.h"
#include "tables.h"
#include "modelfiles.h"
#include "species.h"
#include "modelbuild.h"
#include "setatmos.h"
#include "options.h"
#include "tomlc17.h"

/* ------- begin -------------------------- rh_env.c -------------- */

rh_status rh_env_create(const rh_env_desc *desc, rh_env **env, rh_error *err)
{
	const char *where = "rh_env_create";

	if (desc == NULL || env == NULL) return apiFail(err, RH_E_INPUT, where, "desc and env must not be NULL");
	if (desc->size < sizeof(rh_env_desc)) return apiFail(err, RH_E_INPUT, where, "size %zu is less than sizeof(rh_env_desc) = %zu", desc->size, sizeof(rh_env_desc));
	if (desc->nthreads < 0 || desc->nthreads > 4096) return apiFail(err, RH_E_INPUT, where, "nthreads = %d, not in 0 to 4096", desc->nthreads);
	*env = (rh_env *) calloc(1, sizeof(rh_env));
	if (*env == NULL) return apiFail(err, RH_E_NOMEM, where, "no memory");
	atomic_init(&(*env)->refs, 1);
	atomic_init(&(*env)->stop_request, RH_RUN);
	(*env)->nthreads  = desc->nthreads;
	(*env)->log       = desc->log;
	(*env)->log_data  = desc->log_data;
	(*env)->stop      = desc->stop;
	(*env)->stop_data = desc->stop_data;
	return apiOk(err);
}

void rh_env_release(rh_env *env)
{
	if (env == NULL) return;
	if (atomic_fetch_sub_explicit(&env->refs, 1, memory_order_release) > 1) return;
	atomic_thread_fence(memory_order_acquire);
	free(env);
}

rh_status rh_env_set_loader(rh_env *env, rh_load_fn load, rh_release_fn release, void *user)
{
	if (env == NULL) return RH_E_INPUT;
	env->load      = load;
	env->release   = (load != NULL) ? release : NULL;
	env->load_data = (load != NULL) ? user : NULL;
	return RH_OK;
}

rh_status rh_env_request_stop(rh_env *env, rh_stop_request req)
{
	/* --- No allocation, no locks, no errno: callable from a signal
		   handler (the atomic is lock-free, checked below) -- ------ */

	if (env == NULL || (int) req < RH_RUN || (int) req > RH_STOP_NOW) return RH_E_INPUT;
	atomic_store_explicit(&env->stop_request, (int) req, memory_order_relaxed);
	return RH_OK;
}

rh_status rh_env_clear_stop(rh_env *env)
{
	return rh_env_request_stop(env, RH_RUN);
}

_Static_assert(ATOMIC_INT_LOCK_FREE == 2, "the stop request must be lock-free (signal-safe)");
/* ------- end ---------------------------- rh_env.c -------------- */

/* ------- begin -------------------------- refuse.c -------------- */

/* --- What the library does not do: write files, restart from them, run
	   a ray or another geometry. The entries of the document that ask
	   for it are refused by name, before the reader sees them -- ---- */

/* --- The value of a literal, compared as TOML reads it: 'memory' and
	   "memory" are the same string, 1e0 is not a boolean -- --------- */

static int valueIs(const char *literal, const char *string, int boolean)
{
	char         *doc = (char *) malloc(strlen(literal) + 8);
	toml_result_t res;
	int           r = 0;

	if (doc == NULL) return 0;
	sprintf(doc, "x = %s\n", literal);
	res = toml_parse(doc, (int) strlen(doc));
	if (res.ok && res.toptab.u.tab.size == 1) {
		const toml_datum_t *v = &res.toptab.u.tab.value[0];

		if (string != NULL)
			r = v->type == TOML_STRING && !strcmp(v->u.s, string);
		else
			r = v->type == TOML_BOOLEAN && (int) v->u.boolean == boolean;
	}
	toml_free(res);
	free(doc);
	return r;
}

#define IS_FALSE(v)  valueIs(v, NULL, 0)
#define IS_STR(v, s) valueIs(v, s, 0)

static int startsWith(const char *s, const char *prefix)
{
	return !strncmp(s, prefix, strlen(prefix));
}

static rh_status refuse(const rh_options *opt, rh_error *err, const char *where)
{
	int i;

	for (i = 0; i < opt->n; i++) {
		const char *k = opt->e[i].key, *v = opt->e[i].literal;
		const char *why = NULL;

		if (!strcmp(k, "atmosphere.file") || !strcmp(k, "atmosphere.itop_file") || !strcmp(k, "polarization.field_file") ||
			!strcmp(k, "run.stop_file") || !strcmp(k, "storage.dir")) {
			why = "names a file that the library does not read (the atmosphere comes as a descriptor)";
		} else if (startsWith(k, "output.") || startsWith(k, "restart.")) {
			if (!(IS_FALSE(v) || IS_STR(v, "none") || IS_STR(v, ""))) why = "asks for a file written or read; the library writes and reads none";
		} else if (startsWith(k, "checkpoint.")) {
			why = "is for the program, which writes the checkpoint files; the library gives the state to the client (rh_solver_save)";
		} else if (!strcmp(k, "storage.background.store") || !strcmp(k, "storage.prd_weights.store") || !strcmp(k, "storage.imu.store")) {
			if (!IS_STR(v, "memory")) why = "must be \"memory\": the library keeps its stores in memory";
		} else if (!strcmp(k, "storage.background.reuse")) {
			if (!IS_FALSE(v)) why = "reuses a background file; the library has none";
		} else if (startsWith(k, "ray.")) {
			why = "is for ray mode, which the library does not have";
		} else if (!strcmp(k, "chemistry.non_ice") || !strcmp(k, "chemistry.non_ice_file")) {
			if (!IS_FALSE(v)) why = "needs the state file of an earlier run; the library reads none";
		} else if (!strcmp(k, "run.geometry")) {
			if (!IS_STR(v, "plane_1d")) why = "must be \"plane_1d\": the library is 1-D only";
		} else if (!strcmp(k, "run.mode")) {
			if (!IS_STR(v, "run")) why = "must be \"run\"";
		}
		if (why != NULL) return apiFail(err, RH_E_INPUT, where, "option %s = %s %s", k, v, why);
	}
	return RH_OK;
}
/* ------- end ---------------------------- refuse.c -------------- */

/* ------- begin -------------------------- apiStateFromOptions.c -- */

rh_status apiStateFromOptions(const rh_options *opt, const rh_env *env, RHState **out, rh_error *err, const char *where)
{
	RHState   *rh;
	rh_status  status;
	size_t     length;
	int        polarized;
	char      *text, *full;
	const char geometry[] = "run.geometry = \"plane_1d\"\n";
	const char atmfile[]  = "atmosphere.file = \"(descriptor)\"\n";         /* the reader requires the key; the library never reads the file */
	const char fldfile[]  = "polarization.field_file = \"(descriptor)\"\n"; /* the same for a polarization mode other than none */

	*out = NULL;
	if ((status = refuse(opt, err, where)) != RH_OK) return status;
	if ((text = apiOptionsText(opt, &length)) == NULL) return apiFail(err, RH_E_NOMEM, where, "no memory");
	{
		const char *mode = apiOptionsFind(opt, "polarization.mode");

		polarized = (mode != NULL && !IS_STR(mode, "none"));
	}
	full = (char *) malloc(length + sizeof geometry + sizeof atmfile + sizeof fldfile);
	if (full == NULL) {
		free(text);
		return apiFail(err, RH_E_NOMEM, where, "no memory");
	}
	memcpy(full, text, length);
	memcpy(full + length, geometry, sizeof geometry); /* (a second run.geometry would be a duplicate key) */
	if (apiOptionsFind(opt, "run.geometry") != NULL) full[length] = '\0';
	memcpy(full + strlen(full), atmfile, sizeof atmfile);
	if (polarized) memcpy(full + strlen(full), fldfile, sizeof fldfile);
	free(text);

	if ((status = rhStateCreate(ONE_D_PLANE, NULL, NULL, &rh)) != RH_OK) {
		free(full);
		return apiFail(err, status, where, "no memory for the state");
	}
	apiSetLog(rh, env);
	apiSetLoader(rh, env);
	status = readConfigTomlText(rh, "the options", full, strlen(full));
	free(full);
	if (status == RH_OK) status = optionsApply(rh);
	if (status == RH_OK) {
		const InputData *in = &rh->options->input;

		/* --- (the entries were refused above: what the reader can still
			   turn on is the default of something that writes) -- ---- */

		if (in->Nthreads > 4096)
			status = Fail(rh, RH_E_INPUT, where, "run.threads = %d is above 4096", in->Nthreads);
		else if (in->Nrays > 1000)
			status = Fail(rh, RH_E_INPUT, where, "angles.n_rays = %d is above 1000", in->Nrays);
		else if (in->background_store != BG_STORE_MEMORY || in->prd_store != PRD_STORE_MEMORY || in->imu_store != IMU_STORE_MEMORY)
			status = Fail(rh, RH_E_INPUT, where, "the options ask for a file store; the library keeps its stores in memory");
	}
	if (status != RH_OK) {
		status = apiFromState(err, rh, status, where);
		rhStateDestroy(rh);
		return status;
	}
	*out = rh;
	return RH_OK;
}
/* ------- end ---------------------------- apiStateFromOptions.c -- */

/* ------- begin -------------------------- rh_tables.c ----------- */

static rh_status tablesCreate(const rh_options *opt, const rh_env *env, rh_tables **tables, rh_error *err)
{
	const char *where = "rh_tables_create_from_files";
	RHState    *rh;
	rh_status   status;

	if (opt == NULL || tables == NULL) return apiFail(err, RH_E_INPUT, where, "opt and tables must not be NULL");
	*tables = NULL;
	if ((status = apiStateFromOptions(opt, env, &rh, err, where)) != RH_OK) return status;
	if ((status = rhReadTables(rh)) != RH_OK) {
		status = apiFromState(err, rh, status, where);
		rhStateDestroy(rh);
		return status;
	}
	apiSetLog(rh, NULL);
	apiSetLoader(rh, NULL);
	*tables = (rh_tables *) calloc(1, sizeof(rh_tables));
	if (*tables == NULL) {
		rhStateDestroy(rh);
		return apiFail(err, RH_E_NOMEM, where, "no memory");
	}
	atomic_init(&(*tables)->refs, 1);
	(*tables)->s = rh;
	return apiOk(err);
}

rh_status rh_tables_create_from_files(const rh_options *opt, const rh_env *env, rh_tables **tables, rh_error *err)
{
	ApiLocale loc;
	rh_status status;

	apiLocaleEnter(&loc);
	status = tablesCreate(opt, env, tables, err);
	apiLocaleLeave(&loc);
	return status;
}

void rh_tables_release(rh_tables *tables)
{
	if (tables == NULL) return;
	if (atomic_fetch_sub_explicit(&tables->refs, 1, memory_order_release) > 1) return;
	atomic_thread_fence(memory_order_acquire);
	rhStateDestroy(tables->s); /* the models built with them hold references of their own */
	free(tables);
}
/* ------- end ---------------------------- rh_tables.c ----------- */

/* ------- begin -------------------------- rh_model.c ------------ */

void apiFreeProgramState(RHState *rh, const GeometryProgram *gp)
{
	if (rh->solver->geometry != NULL) gp->free_geometry(rh, rh->solver->geometry);
	if (rh->atmos->grid != NULL) gp->free_grid(rh);
	freeRun(rh);
	free(rh->solver->geometry);
	free(rh->atmos->grid);
	rh->solver->geometry = NULL;
	rh->atmos->grid      = NULL;
}

static rh_status build(rh_model *m, RHState *b, rh_tables *tables, rh_error *err)
{
	const char *where = "rh_model_create";
	rh_status   status;

	if ((status = rhSelectGeometry(b, &m->gp)) != RH_OK) return apiFromState(err, b, status, where);
	b->atmos->grid      = (struct Grid *) calloc(1, m->gp->grid_size);
	b->solver->geometry = (struct Geometry *) calloc(1, m->gp->geometry_size);
	if (b->atmos->grid == NULL || b->solver->geometry == NULL) return apiFail(err, RH_E_NOMEM, where, "no memory for the grid and the geometry");
	m->gp->link_geometry(b);
	rhStateUseTables(b, tables->s->tables);
	if ((status = rhReadModelFiles(b)) != RH_OK) return apiFromState(err, b, status, where);
	if ((status = rhReadSpecies(b)) != RH_OK) return apiFromState(err, b, status, where);
	if ((status = rhModelBuildBegin(b)) != RH_OK) return apiFromState(err, b, status, where);
	rhSetGridFlags(b, (m->flags & RH_MODEL_MOVING) != 0, (m->flags & RH_MODEL_POLARIZED) != 0);
	if ((status = rhModelBuildEnd(b)) != RH_OK) return apiFromState(err, b, status, where);
	return RH_OK;
}

static rh_status modelCreate(const rh_options *opt, rh_tables *tables, const rh_env *env, unsigned flags, rh_model **model,
							 rh_error *err)
{
	const char *where = "rh_model_create";
	rh_model   *m;
	RHState    *b;
	rh_status   status;

	if (opt == NULL || tables == NULL || model == NULL) return apiFail(err, RH_E_INPUT, where, "opt, tables and model must not be NULL");
	*model = NULL;
	if (flags & ~(RH_MODEL_MOVING | RH_MODEL_POLARIZED)) return apiFail(err, RH_E_INPUT, where, "unknown flags 0x%x", flags);
	if ((status = apiStateFromOptions(opt, env, &b, err, where)) != RH_OK) return status;
	if ((flags & RH_MODEL_POLARIZED) && b->options->input.StokesMode == NO_STOKES) {
		rhStateDestroy(b);
		return apiFail(err, RH_E_INPUT, where, "RH_MODEL_POLARIZED needs polarization.mode = \"field_free\" or \"full_stokes\" (it is \"none\")");
	}
	if ((m = (rh_model *) calloc(1, sizeof(rh_model))) == NULL) {
		rhStateDestroy(b);
		return apiFail(err, RH_E_NOMEM, where, "no memory");
	}
	atomic_init(&m->refs, 1);
	m->b     = b;
	m->flags = flags;
	if ((status = build(m, b, tables, err)) != RH_OK) {
		if (m->gp != NULL) apiFreeProgramState(b, m->gp);
		rhStateDestroy(b);
		free(m);
		return status;
	}
	apiSetLog(b, NULL); /* the env is the caller's for this call only */
	apiSetLoader(b, NULL);
	*model = m;
	return apiOk(err);
}

rh_status rh_model_create(const rh_options *opt, rh_tables *tables, const rh_env *env, unsigned flags, rh_model **model, rh_error *err)
{
	ApiLocale loc;
	rh_status status;

	apiLocaleEnter(&loc);
	status = modelCreate(opt, tables, env, flags, model, err);
	apiLocaleLeave(&loc);
	return status;
}

void rh_model_release(rh_model *model)
{
	if (model == NULL) return;
	if (atomic_fetch_sub_explicit(&model->refs, 1, memory_order_release) > 1) return;
	atomic_thread_fence(memory_order_acquire);
	apiFreeProgramState(model->b, model->gp);
	rhStateDestroy(model->b);
	free(model);
}

rh_status rh_model_info_get(const rh_model *model, rh_model_info *info, rh_error *err)
{
	const char    *where = "rh_model_info_get";
	const RHModel *m;

	if (model == NULL || info == NULL) return apiFail(err, RH_E_INPUT, where, "model and info must not be NULL");
	if (info->size < sizeof(rh_model_info)) return apiFail(err, RH_E_INPUT, where, "size %zu is less than sizeof(rh_model_info) = %zu", info->size, sizeof(rh_model_info));
	m             = model->b->model;
	info->nspect  = m->spectrum.Nspect;
	info->nrays   = m->rays.Nrays;
	info->nactive = m->Nactiveatom;
	info->flags   = model->flags;
	info->mu      = m->rays.muz;
	info->wmu     = m->rays.wmu;
	return apiOk(err);
}
/* ------- end ---------------------------- rh_model.c ------------ */
