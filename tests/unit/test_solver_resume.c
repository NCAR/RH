/* ------- file: -------------------------- test_solver_resume.c ----

	   A solve of the three solvers of G (ANDERSON, NEWTON_KRYLOV,
	   FIXED_POINT) that stops and is continued from the iteration state
	   it kept (solver.h SolverIter, Q-111) gives bit for bit what a
	   solve that did not stop gives (one thread): the FAL-C column with
	   Ca II as the api tests have it, at the limit of the iterations,
	   without convergence.

	   -- stop at an iteration boundary (the poll answers
		  RH_STOP_AT_BOUNDARY at the k-th BOUNDARY), continue with
		  rhSolveContinue, twice: the populations and the mean intensity
		  equal those of the straight run, and so does the count of the
		  iterations;
	   -- stop now (RH_STOP_NOW between two wavelengths of a sweep, the
		  evaluation of G is dropped; ANDERSON and FIXED_POINT: the dropped
		  probes of a Newton step are G evaluations that the count of the
		  budget loses, so its continuation is not that of a straight
		  run): the continuation after the snapshot of the iteration
		  boundary has been put back (what a restore will do: the
		  background-scattering memory, the G count, the error test)
		  equals the straight run as well;
	   -- the public rh_solver_solve still refuses a second solve after
		  a stop (the state is held for the internal continuation
		  only), and rhSolveContinue refuses when no solve stopped.

	   The FAL-C column is read and converted as tests/api/api_test.c
	   does; this test needs the internals of the state, which the
	   api test (a client of <rh/rh.h> only) does not see.
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "rh/fileloader.h"
#include "api.h"
#include "state.h"
#include "setatmos.h"
#include "solver.h"
#include "check.h"

#ifndef RH_SOURCE_DIR
#error "RH_SOURCE_DIR is the source tree (tests/unit/CMakeLists.txt)"
#endif

#define MUST(call_)                                                                          \
	do {                                                                                     \
		rh_error  e_  = {0};                                                                 \
		rh_status st_ = (call_);                                                             \
		if (st_ != RH_OK) {                                                                  \
			fprintf(stderr, "FAIL: %s: %s (%s)\n", #call_, rh_status_name(st_), e_.message); \
			exit(1);                                                                         \
		}                                                                                    \
	} while (0)

/* ------- begin -------------------------- column.c ---------------- */

typedef struct Column {
	int     ndep;
	char    id[RH_ID_SIZE];
	double  gravity;
	double *depth, *T, *ne, *vel, *vturb, *nH;
} Column;

/* --- Atmos/FALC_82.atmos in the units of the file to SI -- ------- */

static void readColumn(Column *c)
{
	char   name[1024], line[512];
	FILE  *f;
	int    state = 0, k = 0, kh = 0;
	double logg = 0.0;

	snprintf(name, sizeof name, "%s/Atmos/FALC_82.atmos", RH_SOURCE_DIR);
	f = fopen(name, "r");
	if (f == NULL) {
		fprintf(stderr, "FAIL: cannot open %s\n", name);
		exit(1);
	}
	memset(c, 0, sizeof *c);
	while (fgets(line, sizeof line, f) != NULL) {
		if (line[0] == '*') continue;
		if (state == 0) {
			sscanf(line, " %199s", c->id);
			state = 1;
		} else if (state == 1) {
			state = 2; /* "Mass scale" */
		} else if (state == 2) {
			logg  = atof(line);
			state = 3;
		} else if (state == 3) {
			c->ndep  = atoi(line);
			c->depth = (double *) calloc((size_t) c->ndep, sizeof(double));
			c->T     = (double *) calloc((size_t) c->ndep, sizeof(double));
			c->ne    = (double *) calloc((size_t) c->ndep, sizeof(double));
			c->vel   = (double *) calloc((size_t) c->ndep, sizeof(double));
			c->vturb = (double *) calloc((size_t) c->ndep, sizeof(double));
			c->nH    = (double *) calloc((size_t) c->ndep * 6, sizeof(double));
			state    = 4;
		} else if (state == 4) {
			double m, T, ne, v, vt;

			sscanf(line, "%lf %lf %lf %lf %lf", &m, &T, &ne, &v, &vt);
			c->depth[k] = pow(10.0, m) * 10.0; /* g cm^-2 to kg m^-2 */
			c->T[k]     = T;
			c->ne[k]    = ne * 1.0e6;
			c->vel[k]   = v * 1.0e3;
			c->vturb[k] = vt * 1.0e3;
			if (++k == c->ndep) state = 5;
		} else {
			double n[6];
			int    j;

			sscanf(line, "%lf %lf %lf %lf %lf %lf", &n[0], &n[1], &n[2], &n[3], &n[4], &n[5]);
			for (j = 0; j < 6; j++) c->nH[(size_t) j * (size_t) c->ndep + (size_t) kh] = n[j] * 1.0e6;
			kh++;
		}
	}
	fclose(f);
	c->gravity = pow(10.0, logg) * 1.0e-2;
	if (k != c->ndep || kh != c->ndep) {
		fprintf(stderr, "FAIL: %d of %d depth points, %d hydrogen rows\n", k, c->ndep, kh);
		exit(1);
	}
}

static void freeColumn(Column *c)
{
	free(c->depth);
	free(c->T);
	free(c->ne);
	free(c->vel);
	free(c->vturb);
	free(c->nH);
}

static rh_atmos *newAtmos(const Column *c)
{
	rh_atmos_desc d;
	rh_atmos     *a;
	rh_error      e = {0};

	memset(&d, 0, sizeof d);
	d.size = sizeof d;
	d.ndep = c->ndep;
	memcpy(d.id, c->id, sizeof d.id);
	d.scale   = RH_SCALE_COLUMN_MASS;
	d.depth   = c->depth;
	d.gravity = c->gravity;
	d.T       = c->T;
	d.ne      = c->ne;
	d.vel     = c->vel;
	d.vturb   = c->vturb;
	d.nH      = c->nH;
	if (rh_atmos_create(&d, &a, &e) != RH_OK) {
		fprintf(stderr, "FAIL: rh_atmos_create: %s\n", e.message);
		exit(1);
	}
	return a;
}
/* ------- end ---------------------------- column.c ---------------- */

/* ------- begin -------------------------- setup.c ----------------- */

/* --- The options of the FAL-C Ca II run of the api tests, in PRD with
	   three sub-iterations, one thread, with the solver given -- ---- */

/* --- The variant: the angle-dependent PRD with the linear formal solution iterates
	   the background scattering at each wavelength (N-51: the memory that the
	   snapshot holds); the default does not touch it -- ------------- */

static const char *optAngle  = "averaged";
static const char *optSource = "bezier3";

static void options(rh_options **opt, const char *method)
{
	static const char *atoms[] = {"H_6", "C", "O", "Si", "Al", "CaII", "Fe", "He", "Mg", "N", "Na", "S"};
	static const char *mols[]  = {"H2", "H2+", "C2", "N2", "O2", "CH", "CO", "CN", "NH", "NO", "OH", "H2O"};
	char              *doc = (char *) malloc(16384), *p = doc;
	size_t             i;
	rh_error           e = {0};

	p += sprintf(p, "[run]\nthreads = 1\n[abundances]\nfile = \"%s/Atoms/abundance.input\"\n[angles]\nn_rays = 3\n", RH_SOURCE_DIR);
	p += sprintf(p, "[data]\ndir = \"%s/Atoms\"\n[lines]\nvmicro_kms = 3.0\nvmacro_threshold_kms = 0.0\n[wavelengths]\nvacuum_to_air = false\n", RH_SOURCE_DIR);
	p += sprintf(p, "[background.scattering]\nn_max_scatter = 2\n[formal_solution]\nsource = \"%s\"\n", optSource);
	p += sprintf(p, "[prd]\nn_max_iter = 3\nangle_dependence = \"%s\"\n[solver]\nn_max_iter = 25\niter_limit = 0.01\ni_sum = -1\nmethod = \"%s\"\n", optAngle, method);
	p += sprintf(p, "[species]\natoms = [\n");
	for (i = 0; i < sizeof atoms / sizeof *atoms; i++) {
		p += sprintf(p, "  { file = \"%s/Atoms/%s.atom\"", RH_SOURCE_DIR, atoms[i]);
		if (!strcmp(atoms[i], "CaII")) p += sprintf(p, ", active = true, initial = \"zero_radiation\"");
		p += sprintf(p, " },\n");
	}
	p += sprintf(p, "]\nmolecules = [\n");
	for (i = 0; i < sizeof mols / sizeof *mols; i++) p += sprintf(p, "  { file = \"%s/Molecules/%s.molecule\" },\n", RH_SOURCE_DIR, mols[i]);
	p += sprintf(p, "]\n");
	MUST(rh_options_create(opt, &e));
	MUST(rh_options_load_toml(*opt, doc, strlen(doc), &e));
	free(doc);
}

/* --- The poll: the k-th BOUNDARY answers RH_STOP_AT_BOUNDARY, the g-th
	   IN_SWEEP (between two wavelengths of a sweep) RH_STOP_NOW; each once, 0: never -- --------------- */

typedef struct Poll {
	int nb, ng; /* polls counted */
	int atB, atG;
} Poll;

static rh_stop_request poll(void *data, rh_stop_point where)
{
	Poll *p = (Poll *) data;

	if (where == RH_STOP_BOUNDARY && ++p->nb == p->atB) return RH_STOP_AT_BOUNDARY;
	if (where == RH_STOP_IN_SWEEP && ++p->ng == p->atG) return RH_STOP_NOW;
	return RH_RUN;
}

typedef struct Case {
	rh_options *opt;
	rh_tables  *tables;
	rh_model   *model;
	rh_env     *env;
	rh_solver  *sv;
	rh_atmos   *atmos;
	Poll        poll;
} Case;

static void caseOpen(Case *c, const Column *col, const char *method)
{
	rh_env_desc d;
	rh_error    e = {0};

	memset(c, 0, sizeof *c);
	options(&c->opt, method);
	memset(&d, 0, sizeof d);
	d.size      = sizeof d;
	d.nthreads  = 1;
	d.stop      = poll;
	d.stop_data = &c->poll;
	MUST(rh_env_create(&d, &c->env, &e));
	MUST(rh_env_set_loader(c->env, rh_file_load, rh_file_release, NULL));
	MUST(rh_tables_create_from_files(c->opt, c->env, &c->tables, &e));
	MUST(rh_model_create(c->opt, c->tables, c->env, 0, &c->model, &e));
	MUST(rh_solver_create(c->model, c->env, &c->sv, &e));
	c->atmos = newAtmos(col);
	MUST(rh_solver_set_atmos(c->sv, c->atmos, 0, &e));
	MUST(rh_solver_init(c->sv, RH_START_COLD, &e));
}

static void caseClose(Case *c)
{
	rh_solver_destroy(c->sv);
	rh_atmos_destroy(c->atmos);
	rh_model_release(c->model);
	rh_tables_release(c->tables);
	rh_env_release(c->env);
	rh_options_destroy(c->opt);
}

/* --- What is compared: the populations of the active atom and the mean
	   intensity, bits and all -- ---------------------------------- */

typedef struct Result {
	size_t  nn, nJ;
	double *n, *J;
	int     niter;
	long    Gcount;
} Result;

static void take(Case *c, Result *r)
{
	rh_error      e = {0};
	rh_array      n;
	RHState      *st = c->sv->rh;
	const double *J  = st->solver->radiation.J[0];

	MUST(rh_solver_view(c->sv, RH_Q_POPULATION, 0, &n, &e));
	r->nn = n.shape[0] * n.shape[1];
	r->n  = (double *) malloc(r->nn * sizeof(double));
	memcpy(r->n, n.data, r->nn * sizeof(double));
	r->nJ = (size_t) st->model->spectrum.Nspect * (size_t) st->atmos->Nspace;
	r->J  = (double *) malloc(r->nJ * sizeof(double));
	memcpy(r->J, J, r->nJ * sizeof(double));
	r->niter  = st->solver->outer.info.niter;
	r->Gcount = st->solver->outer.Gcount;
}

static void freeResult(Result *r)
{
	free(r->n);
	free(r->J);
}

/* --- One solve of N_MAX_ITER = nmax: straight (nstop = 0), or stopped
	   at the boundaries stop[0..nstop-1] and continued after each; with
	   now, the stops are RH_STOP_NOW at the polls stop[] in sweeps, with
	   as a stop at the boundary before it -- ----------------------- */

static void run(const Column *col, const char *method, int nmax, const int *stop, int nstop, int now, Result *r)
{
	Case            c;
	rh_error        e = {0};
	rh_solve_params p;
	rh_solve_info   info;
	RHSolveParams   cp;
	RHState        *st;
	int             k;

	fprintf(stderr, "test_solver_resume: %s, nmax %d, %s\n", method, nmax, nstop == 0 ? "straight" : now ? "stops now"
																										 : "boundary stops");
	caseOpen(&c, col, method);
	st = c.sv->rh;
	memset(&p, 0, sizeof p);
	p.size       = sizeof p;
	p.n_max_iter = nmax;
	p.iter_limit = 1.0e-30; /* never converges: the iteration limit ends it */
	memset(&info, 0, sizeof info);
	info.size    = sizeof info;
	cp.NmaxIter  = nmax;
	cp.iterLimit = 1.0e-30;

	for (k = 0; k < nstop; k++) {
		if (now)
			c.poll.atG = stop[k];
		else
			c.poll.atB = stop[k];
		if (k == 0) {
			rh_status sts = rh_solver_solve(c.sv, &p, &info, &e);

			CHECK(sts == RH_OK || (now && sts == RH_E_STOPPED), "%s: the solve returned %s (%s)", method, rh_status_name(sts), e.message);
			CHECK(info.outcome == RH_OUTCOME_STOPPED, "%s: outcome %d, wanted STOPPED", method, info.outcome);
			/* --- the public solve is still refused after a stop -- ---- */
			{
				rh_error  e2    = {0};
				rh_status again = rh_solver_solve(c.sv, &p, &info, &e2);

				CHECK(again == RH_E_STATE, "%s: a second rh_solver_solve returned %s", method, rh_status_name(again));
			}
		} else {
			rh_status sts = rhSolveContinue(st, &cp);

			CHECK(sts == RH_OK || (now && sts == RH_E_STOPPED), "%s: the continuation returned %s", method, rh_status_name(sts));
			CHECK(st->solver->outer.info.outcome == SOLVE_STOPPED, "%s: outcome %d, wanted STOPPED", method, (int) st->solver->outer.info.outcome);
		}
		CHECK(st->solver->outer.iter.active, "%s: the iteration state was not kept after the stop", method);
	}
	if (nstop > 0) {
		rh_status sts;

		c.poll.atB = c.poll.atG = 0;
		sts                     = rhSolveContinue(st, &cp);
		CHECK(sts == RH_OK, "%s: the last continuation returned %s", method, rh_status_name(sts));
	} else {
		MUST(rh_solver_solve(c.sv, &p, &info, &e));
	}
	CHECK(st->solver->outer.info.outcome == SOLVE_LIMIT, "%s: outcome %d, wanted LIMIT", method, (int) st->solver->outer.info.outcome);
	CHECK(!st->solver->outer.iter.active && st->solver->outer.iter.x == NULL, "%s: the iteration state was not freed at the end", method);
	{
		RHSolveParams again = cp;

		CHECK(rhSolveContinue(st, &again) == RH_E_STATE, "%s: a continuation after the end was not refused", method);
	}
	take(&c, r);
	caseClose(&c);
}

static void compare(const char *method, const char *what, const Result *a, const Result *b)
{
	CHECK(a->nn == b->nn && !memcmp(a->n, b->n, a->nn * sizeof(double)), "%s, %s: the populations differ", method, what);
	CHECK(a->nJ == b->nJ && !memcmp(a->J, b->J, a->nJ * sizeof(double)), "%s, %s: the mean intensity differs", method, what);
	CHECK(a->niter == b->niter, "%s, %s: %d iterations, the straight run %d", method, what, a->niter, b->niter);
	CHECK(a->Gcount == b->Gcount, "%s, %s: %ld evaluations of G, the straight run %ld", method, what, a->Gcount, b->Gcount);
}

int main(int argc, char **argv)
{
	static const struct {
		const char *method;
		int         nmax;
		int         atB[2], atG[2];
	} solver[] = {
		{"anderson", 8, {3, 6}, {300, 1700}},
		{"newton_krylov", 14, {2, 4}, {300, 1100}},
		{"fixed_point", 6, {2, 4}, {300, 1100}},
	};
	Column column;
	int    n, variant, controlDiffers = 0;

	readColumn(&column);
	for (variant = 0; variant < 2; variant++) {
		optAngle  = variant ? "approximate" : "averaged";
		optSource = variant ? "linear" : "bezier3";
		for (n = 0; n < (int) (sizeof solver / sizeof *solver); n++) {
			Result straight, split, dropped;
			char   what[96];

			if (argc > 1 && strcmp(argv[1], solver[n].method)) continue; /* one solver, to debug */

			run(&column, solver[n].method, solver[n].nmax, NULL, 0, 0, &straight);
			run(&column, solver[n].method, solver[n].nmax, solver[n].atB, 2, 0, &split);
			snprintf(what, sizeof what, "boundary stops (%s, %s)", optAngle, optSource);
			compare(solver[n].method, what, &split, &straight);
			freeResult(&split);
			run(&column, solver[n].method, solver[n].nmax, solver[n].atG, 2, 1, &dropped);
			snprintf(what, sizeof what, "stops now (%s, %s)", optAngle, optSource);
			compare(solver[n].method, what, &dropped, &straight);
			freeResult(&dropped);

			/* --- the negative control: without the rollback the stop now leaves the
				   half-updated background-scattering memory, which changes the continuation
				   where that memory is in use (the variant 1) and nowhere else -- ---- */

			solverNoRollback = 1;
			run(&column, solver[n].method, solver[n].nmax, solver[n].atG, 2, 1, &dropped);
			solverNoRollback = 0;
			{
				int differs = !(dropped.nn == straight.nn && !memcmp(dropped.n, straight.n, dropped.nn * sizeof(double))) ||
							  !(dropped.nJ == straight.nJ && !memcmp(dropped.J, straight.J, dropped.nJ * sizeof(double)));

				fprintf(stderr, "test_solver_resume: %s (%s, %s) without the rollback: the continuation %s the straight run (niter %d, %d; Gcount %ld, %ld)\n", solver[n].method,
						optAngle, optSource, differs ? "DIFFERS from" : "equals", dropped.niter, straight.niter, dropped.Gcount, straight.Gcount);
				if (variant == 1) controlDiffers += differs;
				if (variant == 0) CHECK(!differs, "%s: the default variant does not use the memory, yet the stop now differs", solver[n].method);
			}
			freeResult(&dropped);
			freeResult(&straight);
		}
	}
	if (argc <= 1) CHECK(controlDiffers > 0, "the negative control: no solver differs without the rollback in the variant that uses the background-scattering memory");
	freeColumn(&column);
	return check_summary("test_solver_resume");
}
