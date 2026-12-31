/* ------- file: -------------------------- api_test.c ---------------

	   Tests of the public API (Q-87 b), a client of <rh/rh.h> only: it
	   is compiled with -I include and nothing else of the source tree
	   (tests/api/CMakeLists.txt; a src/ header would not be found), and
	   linked with the static library. One program, one test per
	   argument:

		   api_test NAME SRCDIR [ARGS]

	   The FAL-C column that the tests use is read from Atmos/FALC_82.atmos
	   and converted to the SI units of the descriptor here, not by the
	   library. Exit status 0 = pass; every check that fails prints a line
	   "FAIL: ...".

	   --------------------------                      ----------RH-- */

#include <dirent.h>
#include <errno.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <pthread.h>
#include <stdatomic.h>
#include <stddef.h>
#include <time.h>
#include <unistd.h>
#include <locale.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <rh/rh.h>
#include <rh/fileloader.h>

static const char *srcdir;
static int         failures;
static int         optThreads    = 1;                /* run.threads of options() */
static const char *optMode       = NULL;             /* polarization.mode of options(): NULL for the default */
static const char *optAngle      = "averaged";       /* prd.angle_dependence */
static const char *optMethod     = NULL;             /* solver.method: NULL for the default */
static int         optIter       = 25;               /* solver.n_max_iter */
static const char *optKurucz     = NULL;             /* background.kurucz.line_lists: a file of the data folder, or NULL */
static const char *optSource     = "bezier3";        /* formal_solution.source */
static const char *optAnderson   = NULL;             /* lines of [solver.anderson], or NULL */
static const char *optIterLimit  = "0.01";           /* solver.iter_limit */
static const char *optSolveNe    = NULL;             /* chemistry.solve_ne, or NULL */
static const char *optErrLimit   = NULL;             /* solver.error_limit, or NULL */
static int         optScatter    = 2;                /* background.scattering.n_max_scatter */
static const char *optCaInitial  = "zero_radiation"; /* the start of the Ca II populations: "zero_radiation" or "lte" */
static const char *optMolFile    = NULL;             /* the file for the CO molecule instead of Molecules/CO.molecule, or NULL */
static int         optActiveCO   = 0;                /* CO is an active molecule (initial = "lte") */
static const char *optNg         = NULL;             /* lines of [solver.ng], or NULL */
static const char *optBgScatter  = NULL;             /* more lines of [background.scattering], or NULL */
static const char *optFudge      = NULL;             /* background.opacity_fudge_file: a file of the source tree, or NULL */
static const char *optWaveTable  = NULL;             /* wavelengths.table_file: a file of the source tree, or NULL */
static int         optActiveH    = 0;                /* hydrogen (H_6) is an active atom (initial = "lte") */
static const char *optPrdDamping = NULL;             /* prd.damping, or NULL */
static int         optHydro      = 0;                /* atmosphere.hydrostatic */

#define CHECK(cond, ...)                                          \
	do {                                                          \
		if (!(cond)) {                                            \
			failures++;                                           \
			fprintf(stderr, "FAIL: %s:%d: ", __FILE__, __LINE__); \
			fprintf(stderr, __VA_ARGS__);                         \
			fprintf(stderr, "\n");                                \
		}                                                         \
	} while (0)

static void die(const char *what, const rh_error *e)
{
	fprintf(stderr, "FAIL: %s: %s in %s: %s\n", what, rh_status_name(e->code), e->where, e->message);
	exit(1);
}

/* --- A call that must succeed (the record is e_); a failure ends the test -- */

#define MUST_(call_)                        \
	do {                                    \
		rh_error  e_  = {0};                \
		rh_status st_ = (call_);            \
		if (st_ != RH_OK) die(#call_, &e_); \
	} while (0)

/* --- A call that must fail with a given code: the error record has
	   the code, a routine and a message -- ------------------------ */

#define REFUSED(code_, call)                                                                                                                 \
	do {                                                                                                                                     \
		rh_error  e_;                                                                                                                        \
		rh_status st_;                                                                                                                       \
		memset(&e_, 0, sizeof e_);                                                                                                           \
		st_ = (call);                                                                                                                        \
		CHECK(st_ == (code_), "%s: status %s, wanted %s (%s: %s)", #call, rh_status_name(st_), rh_status_name(code_), e_.where, e_.message); \
		CHECK(e_.code == st_ && e_.where[0] != '\0' && e_.message[0] != '\0', "%s: error record code %s where \"%s\" message \"%s\"", #call, \
			  rh_status_name(e_.code), e_.where, e_.message);                                                                                \
	} while (0)

/* ------- begin -------------------------- column.c --------------- */

typedef struct Column {
	int     ndep;
	char    id[RH_ID_SIZE];
	double  gravity;
	double *depth, *T, *ne, *vel, *vturb, *nH;
} Column;

static char *path(const char *rel)
{
	static char buf[8][1024];
	static int  n;
	char       *p = buf[n++ % 8];

	if (rel[0] == '/')
		snprintf(p, 1024, "%s", rel);
	else
		snprintf(p, 1024, "%s/%s", srcdir, rel);
	return p;
}

/* --- Atmos/FALC_82.atmos in the units of the file (cm^-3, km/s,
	   log10 of g cm^-2 and of cm s^-2) to SI -- ------------------- */

static void readColumn(Column *c, const char *rel)
{
	FILE  *f = fopen(path(rel), "r");
	char   line[512];
	int    state = 0, k = 0, kh = 0;
	double logg = 0.0;

	if (f == NULL) {
		fprintf(stderr, "FAIL: cannot open %s\n", path(rel));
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
		fprintf(stderr, "FAIL: %s: %d of %d depth points, %d hydrogen rows\n", rel, k, c->ndep, kh);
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

static void describe(const Column *c, rh_atmos_desc *d)
{
	memset(d, 0, sizeof *d);
	d->size = sizeof *d;
	d->ndep = c->ndep;
	memcpy(d->id, c->id, sizeof d->id);
	d->scale   = RH_SCALE_COLUMN_MASS;
	d->depth   = c->depth;
	d->gravity = c->gravity;
	d->T       = c->T;
	d->ne      = c->ne;
	d->vel     = c->vel;
	d->vturb   = c->vturb;
	d->nH      = c->nH;
}
/* ------- end ---------------------------- column.c --------------- */

/* ------- begin -------------------------- setup.c ---------------- */

/* --- The options of the FAL-C Ca II run of examples/rhf1d, with the
	   PRD iterations (prd) or in CRD (0), as a TOML document. The same
	   as the keyword file of tests/e2e/api_vs_rh.py -- ------------- */

static void options(rh_options **opt, int prd, int nrays)
{
	static const char *atoms[] = {"H_6", "C", "O", "Si", "Al", "CaII", "Fe", "He", "Mg", "N", "Na", "S"};
	static const char *mols[]  = {"H2", "H2+", "C2", "N2", "O2", "CH", "CO", "CN", "NH", "NO", "OH", "H2O"};
	char              *doc = (char *) malloc(16384), *p = doc;
	size_t             i;

	p += sprintf(p, "[run]\nthreads = %d\n[abundances]\nfile = \"%s\"\n[angles]\nn_rays = %d\n", optThreads, path("Atoms/abundance.input"), nrays);
	p += sprintf(p, "[data]\ndir = \"%s\"\n[lines]\nvmicro_kms = 3.0\nvmacro_threshold_kms = 0.0\n[wavelengths]\nvacuum_to_air = false\n", path("Atoms"));
	if (optWaveTable != NULL) p += sprintf(p, "table_file = \"%s\"\n", path(optWaveTable));
	if (optHydro) p += sprintf(p, "[atmosphere]\nhydrostatic = true\n");
	if (optFudge != NULL) p += sprintf(p, "[background]\nopacity_fudge_file = \"%s\"\n", path(optFudge));
	p += sprintf(p, "[background.scattering]\nn_max_scatter = %d\n", optScatter);
	if (optBgScatter != NULL) p += sprintf(p, "%s\n", optBgScatter);
	p += sprintf(p, "[formal_solution]\nsource = \"%s\"\n", optSource);
	p += sprintf(p, "[prd]\nn_max_iter = %d\nangle_dependence = \"%s\"\n", prd, optAngle);
	if (optPrdDamping != NULL) p += sprintf(p, "damping = %s\n", optPrdDamping);
	p += sprintf(p, "[solver]\nn_max_iter = %d\niter_limit = %s\ni_sum = -1\n", optIter, optIterLimit);
	if (optMethod != NULL) p += sprintf(p, "method = \"%s\"\n", optMethod);
	if (optErrLimit != NULL) p += sprintf(p, "error_limit = %s\n", optErrLimit);
	if (optSolveNe != NULL) p += sprintf(p, "[chemistry]\nsolve_ne = \"%s\"\n", optSolveNe);
	if (optAnderson != NULL) p += sprintf(p, "[solver.anderson]\n%s\n", optAnderson);
	if (optNg != NULL) p += sprintf(p, "[solver.ng]\n%s\n", optNg);
	if (optKurucz != NULL) p += sprintf(p, "[background.kurucz]\nline_lists = [\"%s\"]\n", path(optKurucz));
	if (optMode != NULL) p += sprintf(p, "[polarization]\nmode = \"%s\"\nb_char_tesla = 0.05\n", optMode);
	p += sprintf(p, "[species]\natoms = [\n");
	for (i = 0; i < sizeof atoms / sizeof *atoms; i++) {
		p += sprintf(p, "  { file = \"%s/Atoms/%s.atom\"", srcdir, atoms[i]);
		if (optActiveH && !strcmp(atoms[i], "H_6")) p += sprintf(p, ", active = true, initial = \"lte\"");
		if (!strcmp(atoms[i], "CaII")) p += sprintf(p, ", active = true, initial = \"%s\"", optCaInitial);
		p += sprintf(p, " },\n");
	}
	p += sprintf(p, "]\nmolecules = [\n");
	for (i = 0; i < sizeof mols / sizeof *mols; i++) {
		const char *active = optActiveCO && !strcmp(mols[i], "CO") ? ", active = true, initial = \"lte\"" : "";

		if (optMolFile != NULL && !strcmp(mols[i], "CO"))
			p += sprintf(p, "  { file = \"%s\"%s },\n", optMolFile, active);
		else
			p += sprintf(p, "  { file = \"%s/Molecules/%s.molecule\"%s },\n", srcdir, mols[i], active);
	}
	p += sprintf(p, "]\n");
	MUST_(rh_options_create(opt, &e_));
	MUST_(rh_options_load_toml(*opt, doc, strlen(doc), &e_));
	free(doc);
}

typedef struct Setup {
	rh_options   *opt;
	rh_tables    *tables;
	rh_model     *model;
	rh_env       *env;
	rh_model_info info;
} Setup;

/* --- The library opens no file (Q-146): the clients give it a loader. The env that
	   the tests pass when they want none of their own reads files (rh/fileloader.h);
	   made once, kept to the end -- --------------------------------- */

static rh_env *fileEnv(void)
{
	static rh_env *env;
	rh_error       e;
	rh_env_desc    d;

	if (env == NULL) {
		memset(&d, 0, sizeof d);
		d.size = sizeof d;
		memset(&e, 0, sizeof e);
		if (rh_env_create(&d, &env, &e) != RH_OK || rh_env_set_loader(env, rh_file_load, rh_file_release, NULL) != RH_OK) {
			fprintf(stderr, "FAIL: env with the file loader\n");
			exit(1);
		}
	}
	return env;
}

static void setup(Setup *s, int prd, int nrays, unsigned flags, const rh_env_desc *envdesc)
{
	rh_env_desc d;

	memset(s, 0, sizeof *s);
	options(&s->opt, prd, nrays);
	if (envdesc != NULL) {
		d = *envdesc;
		MUST_(rh_env_create(&d, &s->env, &e_));
		MUST_(rh_env_set_loader(s->env, rh_file_load, rh_file_release, NULL));
	}
	MUST_(rh_tables_create_from_files(s->opt, s->env ? s->env : fileEnv(), &s->tables, &e_));
	MUST_(rh_model_create(s->opt, s->tables, s->env ? s->env : fileEnv(), flags, &s->model, &e_));
	s->info.size = sizeof s->info;
	MUST_(rh_model_info_get(s->model, &s->info, &e_));
}

static void teardown(Setup *s)
{
	rh_model_release(s->model);
	rh_tables_release(s->tables);
	rh_env_release(s->env);
	rh_options_destroy(s->opt);
}

static rh_solver *newSolver(Setup *s)
{
	rh_solver *sv;

	MUST_(rh_solver_create(s->model, s->env, &sv, &e_));
	return sv;
}

static rh_atmos *newAtmos(const Column *c, double Tscale)
{
	rh_atmos_desc d;
	rh_atmos     *a;
	double       *T = (double *) malloc((size_t) c->ndep * sizeof(double));
	int           k;

	describe(c, &d);
	for (k = 0; k < c->ndep; k++) T[k] = c->T[k] * Tscale;
	d.T = T;
	MUST_(rh_atmos_create(&d, &a, &e_));
	free(T);
	return a;
}

static rh_solve_params defaults(void)
{
	rh_solve_params p;

	memset(&p, 0, sizeof p);
	p.size = sizeof p;
	return p;
}

static rh_spectrum newSpectrum(void)
{
	rh_spectrum s;

	memset(&s, 0, sizeof s);
	s.size = sizeof s;
	return s;
}

static rh_solve_info newInfo(void)
{
	rh_solve_info i;

	memset(&i, 0, sizeof i);
	i.size = sizeof i;
	return i;
}

static void run(rh_solver *sv, const rh_atmos *a, rh_solve_info *info, unsigned keep, rh_start start)
{
	rh_solve_params  p  = defaults();
	rh_synth_request r  = {.size = sizeof r};
	rh_spectrum      sp = newSpectrum();

	MUST_(rh_solver_set_atmos(sv, a, keep, &e_));
	MUST_(rh_solver_init(sv, start, &e_));
	MUST_(rh_solver_solve(sv, &p, info, &e_));
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
}
/* ------- end ---------------------------- setup.c ---------------- */

/* ------- begin -------------------------- results.c -------------- */

typedef struct Result {
	size_t  nI, nn;
	double *I, *n;
} Result;

static void copy(rh_solver *sv, Result *r)
{
	rh_array I, n;

	MUST_(rh_solver_view(sv, RH_Q_INTENSITY, 0, &I, &e_));
	MUST_(rh_solver_view(sv, RH_Q_POPULATION, 0, &n, &e_));
	r->nI = I.shape[0] * I.shape[1];
	r->nn = n.shape[0] * n.shape[1];
	r->I  = (double *) malloc(r->nI * sizeof(double));
	r->n  = (double *) malloc(r->nn * sizeof(double));
	memcpy(r->I, I.data, r->nI * sizeof(double));
	memcpy(r->n, n.data, r->nn * sizeof(double));
}

static int same(const Result *a, const Result *b)
{
	return a->nI == b->nI && a->nn == b->nn && !memcmp(a->I, b->I, a->nI * sizeof(double)) && !memcmp(a->n, b->n, a->nn * sizeof(double));
}

static void freeResult(Result *r)
{
	free(r->I);
	free(r->n);
}
/* ------- end ---------------------------- results.c -------------- */

/* ------- begin -------------------------- listing.c -------------- */

/* --- The files in the working directory, for the test that the API
	   writes none: names and sizes in one string -- ------------------ */

static char *listing(void)
{
	DIR           *d = opendir(".");
	struct dirent *e;
	char          *s = (char *) calloc(1, 1 << 16);
	size_t         n = 0;

	while ((e = readdir(d)) != NULL) n += (size_t) snprintf(s + n, (size_t) (1 << 16) - n - 1, "%s;", e->d_name);
	closedir(d);
	return s;
}
/* ------- end ---------------------------- listing.c -------------- */

/* ------- begin -------------------------- tests.c ---------------- */

/* --- The FAL-C Ca II column through the API; the intensity, the
	   populations and the wavelengths go to a file (the second argument)
	   for tests/e2e/api_vs_rh.py, which compares them with a run of rh
	   on the same files. No file is written before: the working
	   directory is as it was -- ---------------------------------- */

static void testCompare(const char *outfile)
{
	Setup         s;
	Column        c;
	rh_atmos     *a;
	rh_solver    *sv;
	rh_solve_info info = newInfo();
	rh_array      I, n, lam;
	char         *before = listing(), *after;
	FILE         *f;
	int           hdr[4];

	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 3, 5, 0, NULL);
	a  = newAtmos(&c, 1.0);
	sv = newSolver(&s);
	run(sv, a, &info, 0, RH_START_COLD);
	CHECK(info.outcome == RH_OUTCOME_CONVERGED && info.converged && info.niter > 0, "outcome %d niter %d", info.outcome, info.niter);
	CHECK(info.n_formal > 0 && info.seconds > 0.0 && info.last_change > 0.0, "counters %ld %g %g", info.n_formal, info.seconds, info.last_change);
	MUST_(rh_solver_view(sv, RH_Q_INTENSITY, 0, &I, &e_));
	MUST_(rh_solver_view(sv, RH_Q_POPULATION, 0, &n, &e_));
	MUST_(rh_solver_view(sv, RH_Q_WAVELENGTH, 0, &lam, &e_));
	after = listing();
	CHECK(!strcmp(before, after), "the working directory changed: [%s] to [%s]", before, after);
	CHECK((int) I.shape[0] == s.info.nspect && (int) I.shape[1] == s.info.nrays && lam.shape[0] == I.shape[0], "shapes");
	if (outfile != NULL) {
		f = fopen(outfile, "wb");
		CHECK(f != NULL, "cannot write %s", outfile);
		if (f != NULL) {
			hdr[0] = (int) I.shape[0];
			hdr[1] = (int) I.shape[1];
			hdr[2] = (int) n.shape[0];
			hdr[3] = (int) n.shape[1];
			fwrite(hdr, sizeof(int), 4, f);
			fwrite(lam.data, sizeof(double), lam.shape[0], f);
			fwrite(I.data, sizeof(double), I.shape[0] * I.shape[1], f);
			fwrite(n.data, sizeof(double), n.shape[0] * n.shape[1], f);
			fclose(f);
		}
	}
	free(before);
	free(after);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	freeColumn(&c);
}

/* ------- begin -------------------------- nomem.c ---------------- */

/* --- Q-103 (tests/e2e/alloc_nomem.py): the run of testCompare, with
	   one thread, that goes on after a failure. A step that fails is
	   reported on stderr as "NOMEM stage=... code=... where=... message=..."
	   and made again once (the injection of RH_ALLOC_FAIL_AT is
	   one-shot, so the second try runs clean): the tables, the model
	   and the solver again; a failure of the atmosphere, init, solve or
	   synthesize starts again from rh_solver_set_atmos. The spectrum
	   and the populations go to the file, for the comparison with the
	   run without a failure -- ------------------------------------- */

static int nomemFailures;

typedef struct MuBuf {
	double *I, *Q, *U, *V;
	size_t  count;
} MuBuf;

static void muAlloc(MuBuf *b, size_t count, int stokes)
{
	b->count = count;
	b->I     = (double *) calloc(count, sizeof(double));
	b->Q     = stokes ? (double *) calloc(count, sizeof(double)) : NULL;
	b->U     = stokes ? (double *) calloc(count, sizeof(double)) : NULL;
	b->V     = stokes ? (double *) calloc(count, sizeof(double)) : NULL;
}

static void muFree(MuBuf *b)
{
	free(b->I);
	free(b->Q);
	free(b->U);
	free(b->V);
	memset(b, 0, sizeof *b);
}

/* --- The atmosphere of the moving variant: a velocity ramp -- ---- */

static rh_atmos *newAtmosMoving(const Column *c)
{
	rh_atmos_desc d;
	rh_atmos     *a;
	double       *vel = (double *) malloc((size_t) c->ndep * sizeof(double));
	int           k;

	describe(c, &d);
	for (k = 0; k < c->ndep; k++) vel[k] = 4.0e3 * (double) k / (double) c->ndep;
	d.vel = vel;
	MUST_(rh_atmos_create(&d, &a, &e_));
	free(vel);
	return a;
}

/* --- The CO molecule with two line lists (the second is appended to
	   the lines of the first by readmolecule): the file for optMolFile -- */

static void writeCoMolecule(const char *file)
{
	char  line[1024];
	FILE *in = fopen(path("Molecules/CO.molecule"), "r"), *out = fopen(file, "w");

	if (in == NULL || out == NULL) {
		fprintf(stderr, "FAIL: cannot make %s\n", file);
		exit(1);
	}
	while (fgets(line, sizeof line, in) != NULL) {
		if (!strncmp(line, "## end", 6)) break;
		fputs(line, out);
	}
	fprintf(out, "  %s\n  %s\n", path("Molecules/CO/vmax=3_Jmax=49_dv=1_26"), path("Molecules/CO/vmax=3_Jmax=49_dv=1_26"));
	fclose(in);
	fclose(out);
}

/* --- The atmosphere of the polarized variants: a field that is not along the line of sight -- */

static rh_atmos *newAtmosField(const Column *c)
{
	rh_atmos_desc d;
	rh_atmos     *a;
	double       *B   = (double *) malloc((size_t) c->ndep * sizeof(double));
	double       *gam = (double *) malloc((size_t) c->ndep * sizeof(double));
	double       *chi = (double *) malloc((size_t) c->ndep * sizeof(double));
	int           k;

	for (k = 0; k < c->ndep; k++) {
		B[k]   = 0.05;
		gam[k] = 0.7;
		chi[k] = 0.3;
	}
	describe(c, &d);
	d.B     = B;
	d.gamma = gam;
	d.chi   = chi;
	MUST_(rh_atmos_create(&d, &a, &e_));
	free(B);
	free(gam);
	free(chi);
	return a;
}

/* --- An atmosphere with radiation incident at the top (the synthmu variant: interpolated in mu to the client's) -- */

static rh_atmos *newAtmosItop(const Column *c, const rh_model_info *info)
{
	rh_atmos_desc d;
	rh_atmos     *a;
	size_t        n    = (size_t) info->nspect * (size_t) info->nrays, i;
	double       *itop = (double *) malloc(n * sizeof(double));

	for (i = 0; i < n; i++) itop[i] = 1.0e-9 * (1.0 + 0.1 * (double) (i % 5));
	describe(c, &d);
	d.itop        = itop;
	d.itop_nspect = info->nspect;
	d.itop_nrays  = info->nrays;
	MUST_(rh_atmos_create(&d, &a, &e_));
	free(itop);
	return a;
}

static int nomemReport(const char *stage, rh_status st, const rh_error *e)
{
	if (st == RH_OK) return 0;
	nomemFailures++;
	fprintf(stderr, "NOMEM stage=%s code=%s where=%s message=%s\n", stage, rh_status_name(st), e->where, e->message);
	return 1;
}

static void testNomem(const char *outfile, const char *variant)
{
	Setup               s;
	Column              c;
	rh_atmos           *a, *a2 = NULL;
	rh_solver          *sv   = NULL;
	int                 warm = 0, pass, moving = 0, polarized = 0, nmu = 0, nrays = 5, itop = 0;
	static const double muClient[2] = {0.35, 0.8};
	MuBuf               mub         = {0};
	char                molfile[1100];
	rh_solve_info       info = newInfo();
	rh_solve_params     p    = defaults();
	rh_synth_request    rq   = {.size = sizeof rq};
	rh_spectrum         sp   = newSpectrum();
	rh_array            I, n, lam;
	rh_error            e;
	rh_status           st;
	int                 attempt;
	FILE               *f;
	int                 hdr[4];

	if (variant == NULL || !strcmp(variant, "default")) {
	} else if (!strcmp(variant, "newton"))
		optMethod = "newton_krylov";
	else if (!strcmp(variant, "fixed"))
		optMethod = "fixed_point";
	else if (!strcmp(variant, "approx"))
		optAngle = "approximate";
	else if (!strcmp(variant, "full")) { /* the Imu in memory; angle-dependent PRD is slow: a few iterations only */
		optAngle = "full";
		optIter  = 2;
		nrays    = 3;
	} else if (!strcmp(variant, "fullng")) { /* the same with Ng acceleration and a damped PRD iteration: Redistribute */
		optAngle      = "full";
		optIter       = 2;
		nrays         = 3;
		optMethod     = "ng";
		optPrdDamping = "0.8";
	} else if (!strcmp(variant, "warm"))
		warm = 1;
	else if (!strcmp(variant, "moving")) /* backgrrecno of a moving atmosphere */
		moving = 1;
	else if (!strcmp(variant, "kurucz")) /* a Kurucz line list */
		optKurucz = "Atoms/Kurucz/gf06302_1564.kur";
	else if (!strcmp(variant, "mol")) { /* a molecule with two line lists */
		snprintf(molfile, sizeof molfile, "%s.co.molecule", outfile != NULL ? outfile : "nomem");
		writeCoMolecule(molfile);
		optMolFile = molfile;
	} else if (!strcmp(variant, "errlim")) /* the error estimate of the stop test */
		optErrLimit = "0.01";
	else if (!strcmp(variant, "ng")) { /* Ng acceleration of the populations, the PRD and the molecules from the first iterations */
		optMethod     = "ng";
		optPrdDamping = "0.8";
		optNg         = "delay = 2\norder = 2\nperiod = 2\nmolecules = true\n[solver.ng.prd]\nng_delay = 1\nng_order = 2\nng_period = 2\niter_limit = 0.0";
	} else if (!strcmp(variant, "synthmu")) { /* a synthesis at the client's mu, with incident radiation at the top */
		nmu  = 2;
		itop = 1;
	} else if (!strcmp(variant, "stokes")) { /* a Zeeman atom in a field, the full Stokes equations, and a synthesis at the client's mu */
		optMode   = "full_stokes";
		polarized = 1;
		nmu       = 2;
		optIter   = 2;
	} else if (!strcmp(variant, "actmol")) { /* CO active, with lines (the file of the mol variant) */
		snprintf(molfile, sizeof molfile, "%s.co.molecule", outfile != NULL ? outfile : "nomem");
		writeCoMolecule(molfile);
		optMolFile  = molfile;
		optActiveCO = 1;
		optIter     = 3;
	} else if (!strcmp(variant, "bgscat")) { /* the iteration of the background scattering, with the Kurucz line scattering */
		optBgScatter = "n_max_iter = 20\niter_limit = 1e-4\nanderson_depth = 3";
		optKurucz    = "Atoms/Kurucz/gf06302_1564.kur";
		optSource    = "linear"; /* the iteration needs the linear solver, or albedos below linear_albedo */
		optIter      = 3;
	} else if (!strcmp(variant, "tables")) { /* the tables of the model: an opacity fudge, a table of wavelengths */
		optFudge     = "Atmos/opacity_fudge.input";
		optWaveTable = "Atoms/wave_files/CaH+K.wave";
	} else if (!strcmp(variant, "hydro")) { /* the hydrostatic equilibrium of the column */
		optHydro   = 1;
		optActiveH = 1;
		optMethod  = "ng";
		optIter    = 4;
	} else {
		fprintf(stderr, "FAIL: nomem variant %s\n", variant);
		exit(64);
	}
	readColumn(&c, "Atmos/FALC_82.atmos");
	memset(&s, 0, sizeof s);
	options(&s.opt, 3, nrays);
	for (attempt = 0; attempt < 2; attempt++) {
		memset(&e, 0, sizeof e);
		st = rh_tables_create_from_files(s.opt, fileEnv(), &s.tables, &e);
		if (!nomemReport("tables", st, &e)) break;
	}
	CHECK(st == RH_OK, "tables: %s", rh_status_name(st));
	if (st != RH_OK) exit(1);
	for (attempt = 0; attempt < 2; attempt++) {
		memset(&e, 0, sizeof e);
		st = rh_model_create(s.opt, s.tables, fileEnv(), (moving ? RH_MODEL_MOVING : 0u) | (polarized ? RH_MODEL_POLARIZED : 0u), &s.model, &e);
		if (!nomemReport("model", st, &e)) break;
	}
	CHECK(st == RH_OK, "model: %s", rh_status_name(st));
	if (st != RH_OK) exit(1);
	s.info.size = sizeof s.info;
	MUST_(rh_model_info_get(s.model, &s.info, &e_));
	rq.stokes_full = polarized;
	if (nmu > 0) {
		muAlloc(&mub, (size_t) s.info.nspect * (size_t) nmu, polarized);
		rq.mu   = muClient;
		rq.n_mu = nmu;
		rq.I    = mub.I;
		rq.Q    = mub.Q;
		rq.U    = mub.U;
		rq.V    = mub.V;
	}
	for (attempt = 0; attempt < 2; attempt++) {
		memset(&e, 0, sizeof e);
		st = rh_solver_create(s.model, s.env, &sv, &e);
		if (!nomemReport("solver", st, &e)) break;
	}
	CHECK(st == RH_OK, "solver: %s", rh_status_name(st));
	if (st != RH_OK) exit(1);
	a = moving ? newAtmosMoving(&c) : polarized ? newAtmosField(&c)
								  : itop        ? newAtmosItop(&c, &s.info)
												: newAtmos(&c, 1.0);
	if (warm) a2 = newAtmos(&c, 1.01);
	for (attempt = 0; attempt < 2; attempt++) {
		const char *stage = "set_atmos";

		memset(&e, 0, sizeof e);
		st = RH_OK;
		/* --- The chain; the warm variant has a second atmosphere that
			   keeps b of the first and starts from it, and a failure
			   in either starts the chain again -- ------------------- */

		for (pass = 0; pass <= warm && st == RH_OK; pass++) {
			stage = "set_atmos";
			st    = rh_solver_set_atmos(sv, pass ? a2 : a, warm ? RH_KEEP_FOR_WARM : 0, &e);
			if (st == RH_OK) {
				stage = "init";
				st    = rh_solver_init(sv, pass ? RH_START_WARM : RH_START_COLD, &e);
			}
			if (st == RH_OK) {
				stage = "solve";
				st    = rh_solver_solve(sv, &p, &info, &e);
			}
			if (st == RH_OK) {
				stage = "synthesize";
				st    = rh_solver_synthesize(sv, &rq, &sp, &e);
			}
		}
		if (!nomemReport(stage, st, &e)) break;
	}
	CHECK(st == RH_OK, "the run: %s", rh_status_name(st));
	CHECK(info.outcome != RH_OUTCOME_FAILED, "outcome %d", info.outcome);
	if (st == RH_OK) {
		MUST_(rh_solver_view(sv, RH_Q_INTENSITY, 0, &I, &e_));
		MUST_(rh_solver_view(sv, RH_Q_POPULATION, 0, &n, &e_));
		MUST_(rh_solver_view(sv, RH_Q_WAVELENGTH, 0, &lam, &e_));
		if (outfile != NULL) {
			f = fopen(outfile, "wb");
			CHECK(f != NULL, "cannot write %s", outfile);
			if (f != NULL) {
				hdr[0] = (int) I.shape[0];
				hdr[1] = (int) I.shape[1];
				hdr[2] = (int) n.shape[0];
				hdr[3] = (int) n.shape[1];
				fwrite(hdr, sizeof(int), 4, f);
				fwrite(lam.data, sizeof(double), lam.shape[0], f);
				fwrite(I.data, sizeof(double), I.shape[0] * I.shape[1], f);
				fwrite(n.data, sizeof(double), n.shape[0] * n.shape[1], f);
				fwrite(&sp.stokes, sizeof(int), 1, f);
				if (sp.stokes) {
					fwrite(sp.Q, sizeof(double), (size_t) sp.nspect * (size_t) sp.nrays, f);
					fwrite(sp.U, sizeof(double), (size_t) sp.nspect * (size_t) sp.nrays, f);
					fwrite(sp.V, sizeof(double), (size_t) sp.nspect * (size_t) sp.nrays, f);
				}
				if (nmu > 0) { /* the synthesis at the client's mu */
					fwrite(mub.I, sizeof(double), mub.count, f);
					if (polarized) {
						fwrite(mub.Q, sizeof(double), mub.count, f);
						fwrite(mub.U, sizeof(double), mub.count, f);
						fwrite(mub.V, sizeof(double), mub.count, f);
					}
				}
				fclose(f);
			}
		}
	}
	fprintf(stderr, "NOMEM failures=%d\n", nomemFailures);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	if (a2 != NULL) rh_atmos_destroy(a2);
	muFree(&mub);
	teardown(&s);
	freeColumn(&c);
}
/* ------- end ---------------------------- nomem.c ---------------- */

/* --- Four threads give the result of one, to 1e-10 relative (the sums over the wavelengths are
	   done in another order) -- ---------------------------------- */

static void testThreads(void)
{
	Setup         s1, s4;
	Column        c;
	rh_atmos     *a;
	rh_solver    *v1, *v4;
	Result        r1, r4;
	rh_solve_info info = newInfo();
	size_t        i;
	double        dI = 0.0, dn = 0.0;

	readColumn(&c, "Atmos/FALC_82.atmos");
	a          = newAtmos(&c, 1.0);
	optThreads = 1;
	setup(&s1, 3, 5, 0, NULL);
	v1 = newSolver(&s1);
	run(v1, a, &info, 0, RH_START_COLD);
	copy(v1, &r1);
	optThreads = 4;
	setup(&s4, 3, 5, 0, NULL);
	v4 = newSolver(&s4);
	run(v4, a, &info, 0, RH_START_COLD);
	CHECK(info.converged, "the 4-thread solve did not converge");
	copy(v4, &r4);
	CHECK(r1.nI == r4.nI && r1.nn == r4.nn, "shapes");
	for (i = 0; i < r1.nI; i++) dI = fmax(dI, fabs(r4.I[i] - r1.I[i]) / fabs(r1.I[i]));
	for (i = 0; i < r1.nn; i++) dn = fmax(dn, fabs(r4.n[i] - r1.n[i]) / fabs(r1.n[i]));
	fprintf(stderr, "threads: max relative difference 4 vs 1 thread: intensity %.3e, populations %.3e\n", dI, dn);
	CHECK(dI < 1e-10 && dn < 1e-10, "4 threads differ from 1: %.3e %.3e", dI, dn);
	optThreads = 1;
	freeResult(&r1);
	freeResult(&r4);
	rh_solver_destroy(v1);
	rh_solver_destroy(v4);
	rh_atmos_destroy(a);
	teardown(&s1);
	teardown(&s4);
	freeColumn(&c);
}

/* --- Two solvers on one model, different atmospheres, calls
	   interleaved: the results are those of each alone, to the bit -- */

static void testInterleaved(void)
{
	Setup            s;
	Column           c;
	rh_atmos        *a1, *a2;
	rh_solver       *P, *Q;
	rh_solve_params  p = defaults();
	rh_synth_request r = {.size = sizeof r};
	Result           ref1, ref2, g1, g2;
	rh_solve_info    info = newInfo();

	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, NULL);
	a1 = newAtmos(&c, 1.0);
	a2 = newAtmos(&c, 1.03);
	P  = newSolver(&s);
	run(P, a1, &info, 0, RH_START_COLD);
	copy(P, &ref1);
	rh_solver_destroy(P);
	P = newSolver(&s);
	run(P, a2, &info, 0, RH_START_COLD);
	copy(P, &ref2);
	rh_solver_destroy(P);

	P = newSolver(&s);
	Q = newSolver(&s);
	MUST_(rh_solver_set_atmos(P, a1, 0, &e_));
	MUST_(rh_solver_set_atmos(Q, a2, 0, &e_));
	MUST_(rh_solver_init(P, RH_START_COLD, &e_));
	MUST_(rh_solver_init(Q, RH_START_COLD, &e_));
	MUST_(rh_solver_solve(P, &p, NULL, &e_));
	MUST_(rh_solver_solve(Q, &p, NULL, &e_));
	MUST_(rh_solver_synthesize(Q, &r, NULL, &e_));
	MUST_(rh_solver_synthesize(P, &r, NULL, &e_));
	copy(P, &g1);
	copy(Q, &g2);
	CHECK(same(&ref1, &g1), "solver P differs from its solo run");
	CHECK(same(&ref2, &g2), "solver Q differs from its solo run");
	CHECK(!same(&g1, &g2), "the two atmospheres gave the same result");
	freeResult(&ref1);
	freeResult(&ref2);
	freeResult(&g1);
	freeResult(&g2);
	rh_solver_destroy(Q);
	rh_solver_destroy(P);
	rh_atmos_destroy(a1);
	rh_atmos_destroy(a2);
	teardown(&s);
	freeColumn(&c);
}

/* ------- begin -------------------------- shared.c --------------- */

/* --- Q-88: solvers on client threads, sharing one model and one env.
	   A moving atmosphere with hybrid PRD (prd.angle_dependence =
	   "approximate") reaches the Jgas buffers of the formal solution.
	   The results of each column are those of the column alone on one
	   thread, to the bit -- ------------------------------------ */

typedef struct Shared {
	Setup        *s;
	const Column *c;
	int           id, ncol;
	Result        res[3];
	atomic_int   *started;
} Shared;

static rh_atmos *columnAtmos(const Column *c, int j)
{
	rh_atmos_desc d;
	rh_atmos     *a;
	double       *T   = (double *) malloc((size_t) c->ndep * sizeof(double));
	double       *vel = (double *) malloc((size_t) c->ndep * sizeof(double));
	int           k;

	describe(c, &d);
	for (k = 0; k < c->ndep; k++) {
		T[k]   = c->T[k] * (1.0 + 0.015 * j);
		vel[k] = 4.0e3 * (double) k / (double) c->ndep;
	}
	d.T   = T;
	d.vel = vel;
	MUST_(rh_atmos_create(&d, &a, &e_));
	free(T);
	free(vel);
	return a;
}

static void *solveColumns(void *arg)
{
	Shared *sh = (Shared *) arg;
	int     n;

	for (n = 0; n < sh->ncol; n++) {
		int           j    = (n + sh->id) % 3; /* each thread another order */
		rh_atmos     *a    = columnAtmos(sh->c, j);
		rh_solver    *sv   = newSolver(sh->s);
		rh_solve_info info = newInfo();

		run(sv, a, &info, 0, RH_START_COLD);
		copy(sv, &sh->res[j]);
		rh_solver_destroy(sv);
		rh_atmos_destroy(a);
	}
	return NULL;
}

static void testShared(void)
{
	enum { T = 4 };
	Setup       s;
	Column      c;
	Shared      sh[T];
	pthread_t   th[T];
	Result      ref[3];
	rh_env_desc ed;
	int         i, j;

	memset(&ed, 0, sizeof ed);
	ed.size     = sizeof ed;
	ed.nthreads = 1;
	optAngle    = "approximate";
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 3, 3, RH_MODEL_MOVING, &ed);
	memset(sh, 0, sizeof sh);
	sh[0] = (Shared) {&s, &c, 0, 3, {{0}}, NULL};
	solveColumns(&sh[0]); /* alone */
	for (j = 0; j < 3; j++) ref[j] = sh[0].res[j];
	for (i = 0; i < T; i++) {
		sh[i] = (Shared) {&s, &c, i, 3, {{0}}, NULL};
		CHECK(pthread_create(&th[i], NULL, solveColumns, &sh[i]) == 0, "pthread_create");
	}
	for (i = 0; i < T; i++) pthread_join(th[i], NULL);
	for (i = 0; i < T; i++)
		for (j = 0; j < 3; j++) {
			CHECK(same(&ref[j], &sh[i].res[j]), "thread %d, column %d differs from the column alone", i, j);
			freeResult(&sh[i].res[j]);
		}
	CHECK(!same(&ref[0], &ref[1]), "the columns gave the same result");
	for (j = 0; j < 3; j++) freeResult(&ref[j]);
	teardown(&s);
	freeColumn(&c);
}

/* --- One client thread solves and ends: no Jgas buffer is left (the
	   leak check of the ASan build sees a buffer that no thread-local
	   pointer reaches any more) -- ----------------------------------- */

static void *soloThread(void *arg)
{
	Shared *sh = (Shared *) arg;

	sh->ncol = 1;
	solveColumns(sh);
	return NULL;
}

static void testJgasLeak(void)
{
	Setup       s;
	Column      c;
	Shared      sh = {0};
	pthread_t   th;
	rh_env_desc ed;
	int         pass;

	memset(&ed, 0, sizeof ed);
	ed.size  = sizeof ed;
	optAngle = "approximate";
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 3, 3, RH_MODEL_MOVING, &ed);
	for (pass = 0; pass < 2; pass++) { /* one thread, then 4 threads in the sweep of one solver */
		optThreads = 1;
		sh         = (Shared) {&s, &c, 0, 1, {{0}}, NULL};
		pthread_create(&th, NULL, soloThread, &sh);
		pthread_join(th, NULL);
		freeResult(&sh.res[0]);
	}
	teardown(&s);
	optThreads = 4;
	setup(&s, 3, 3, RH_MODEL_MOVING, &ed);
	sh = (Shared) {&s, &c, 0, 1, {{0}}, NULL};
	pthread_create(&th, NULL, soloThread, &sh);
	pthread_join(th, NULL);
	freeResult(&sh.res[0]);
	optThreads = 1;
	teardown(&s);
	freeColumn(&c);
}

/* --- Two solvers on two threads share an env; the stop request from
	   this thread stops both: at a boundary, then now; set, it holds
	   for a solve that starts later; cleared, a solve runs again -- --- */

typedef struct Stopper {
	Setup        *s;
	const Column *c;
	int           j;
	rh_status     st;
	rh_solve_info info;
	atomic_int    done;
	atomic_int    messages; /* this solver's own log messages */
} Stopper;

/* the counter of the Stopper whose solver runs on this thread (nthreads = 1: the log is called on it) */
static _Thread_local atomic_int *ownMessages;

static void countMessages(void *data, int level, const char *tag, const char *fragment)
{
	(void) data;
	(void) tag;
	(void) fragment;
	if (level != RH_LOG_MESSAGE) return;
	if (ownMessages) atomic_fetch_add(ownMessages, 1);
}

static void *stopSolve(void *arg)
{
	Stopper        *x  = (Stopper *) arg;
	rh_atmos       *a  = columnAtmos(x->c, x->j);
	rh_solver      *sv = newSolver(x->s);
	rh_solve_params p  = defaults();
	rh_error        e;

	ownMessages = &x->messages;
	x->info     = newInfo();
	memset(&e, 0, sizeof e);
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	x->st = rh_solver_solve(sv, &p, &x->info, &e);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	atomic_store(&x->done, 1);
	return NULL;
}

/* until each solver has logged n messages of its own (a sum over both lets a fast solver run ahead of a slow one) */
static void waitMessages(Stopper *x, int n)
{
	int w;

	for (w = 0; w < 120000 && (atomic_load(&x[0].messages) < n || atomic_load(&x[1].messages) < n); w++) usleep(1000);
}

static void testStopShared(void)
{
	Setup       s;
	Column      c;
	Stopper     x[2];
	pthread_t   th[2];
	rh_env_desc ed;
	int         i, phase;

	memset(&ed, 0, sizeof ed);
	ed.size      = sizeof ed;
	ed.nthreads  = 1;
	ed.log       = countMessages;
	optIter      = 1000;
	optIterLimit = "1e-30"; /* never converges: only the request ends it */
	optAngle     = "approximate";
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 3, 3, RH_MODEL_MOVING, &ed);
	/* phases: 0 request at a boundary mid-solve; 1 the request still set: the next solves stop at their first boundary;
	   2 cleared, solves run on until the next request at a boundary; 3 cleared, request now */
	for (phase = 0; phase < 4; phase++) {
		int mid = (phase != 1);

		if (phase >= 2) MUST_(rh_env_clear_stop(s.env));
		memset(x, 0, sizeof x);
		for (i = 0; i < 2; i++) {
			x[i].s = &s;
			x[i].c = &c;
			x[i].j = i;
			pthread_create(&th[i], NULL, stopSolve, &x[i]);
		}
		if (mid) {
			waitMessages(x, 30);
			CHECK(!atomic_load(&x[0].done) && !atomic_load(&x[1].done), "phase %d: a solve ended before the request", phase);
			MUST_(rh_env_request_stop(s.env, phase == 3 ? RH_STOP_NOW : RH_STOP_AT_BOUNDARY));
		}
		for (i = 0; i < 2; i++) pthread_join(th[i], NULL);
		for (i = 0; i < 2; i++) {
			if (phase == 3)
				CHECK(x[i].st == RH_E_STOPPED || (x[i].st == RH_OK && x[i].info.outcome == RH_OUTCOME_STOPPED), "phase 3 solver %d: %s, outcome %d", i, rh_status_name(x[i].st), x[i].info.outcome);
			else
				CHECK(x[i].st == RH_OK && x[i].info.outcome == RH_OUTCOME_STOPPED, "phase %d solver %d: %s, outcome %d", phase, i, rh_status_name(x[i].st), x[i].info.outcome);
			if (phase == 1) CHECK(x[i].info.niter <= 1, "phase 1 solver %d: niter %d with the request set", i, x[i].info.niter);
			if (phase == 2) CHECK(x[i].info.niter >= 2, "phase 2 solver %d: niter %d after the clear", i, x[i].info.niter);
		}
		fprintf(stderr, "stop_shared phase %d: %s/%d iterations, %s/%d\n", phase, rh_status_name(x[0].st), x[0].info.niter, rh_status_name(x[1].st), x[1].info.niter);
	}
	optIter      = 25;
	optIterLimit = "0.01";
	teardown(&s);
	freeColumn(&c);
}
/* --- The inversion pattern (Q-89 c): K columns with smoothly varying T and v,
	   T solvers on T client threads sharing one model and one env, column i on
	   solver i mod T, each solver taking its columns in increasing order, the
	   first cold and every later one warm-started from the solver's previous
	   column. The same chains one after another on one thread give the
	   reference: every column, bit for bit. A cold solve is also independent of
	   what the solver did before, and of a failed column before it -- ------- */

enum { invK = 12,
	   invT = 4 };

typedef struct Chain {
	Setup        *s;
	const Column *c;
	int           id;
	Result        res[invK];
	int           niter[invK], converged[invK];
} Chain;

static rh_atmos *invAtmos(const Column *c, int i)
{
	rh_atmos_desc d;
	rh_atmos     *a;
	double       *T   = (double *) malloc((size_t) c->ndep * sizeof(double));
	double       *vel = (double *) malloc((size_t) c->ndep * sizeof(double));
	int           k;

	describe(c, &d);
	for (k = 0; k < c->ndep; k++) {
		T[k]   = c->T[k] * (1.0 + 0.04 * sin(0.15 * i));
		vel[k] = 4.0e3 * (double) k / (double) c->ndep * (1.0 + 0.05 * cos(0.15 * i));
	}
	d.T   = T;
	d.vel = vel;
	MUST_(rh_atmos_create(&d, &a, &e_));
	free(T);
	free(vel);
	return a;
}

static void *warmChain(void *arg)
{
	Chain     *ch = (Chain *) arg;
	rh_solver *sv = newSolver(ch->s);
	int        i;

	for (i = ch->id; i < invK; i += invT) {
		rh_atmos     *a    = invAtmos(ch->c, i);
		rh_solve_info info = newInfo();

		run(sv, a, &info, RH_KEEP_FOR_WARM, i == ch->id ? RH_START_COLD : RH_START_WARM);
		copy(sv, &ch->res[i]);
		ch->niter[i]     = info.niter;
		ch->converged[i] = info.converged;
		rh_atmos_destroy(a);
	}
	rh_solver_destroy(sv);
	return NULL;
}

static void testInversion(void)
{
	Setup           s;
	Column          c;
	Chain           th[invT], ref[invT];
	pthread_t       pt[invT];
	Result          cold[invK], fresh, after;
	rh_env_desc     ed;
	rh_solver      *sv, *fv;
	rh_atmos       *a, *bad;
	rh_solve_info   info = newInfo();
	rh_solve_params p    = defaults();
	rh_error        e    = {0};
	rh_status       st;
	rh_atmos_desc   d;
	double         *T, *vt;
	long            nvals = 0, ncols = 0, warmIter = 0, coldTotal = 0;
	int             i, j, k, jf = 3, ja = 7;

	memset(&ed, 0, sizeof ed);
	ed.size     = sizeof ed;
	ed.nthreads = 1;
	optAngle    = "approximate";
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 3, 3, RH_MODEL_MOVING, &ed);
	memset(th, 0, sizeof th);
	memset(ref, 0, sizeof ref);
	for (i = 0; i < invT; i++) {
		ref[i] = (Chain) {&s, &c, i, {{0}}, {0}, {0}};
		warmChain(&ref[i]); /* the reference: one chain after the other on this thread */
	}
	for (i = 0; i < invT; i++) {
		th[i] = (Chain) {&s, &c, i, {{0}}, {0}, {0}};
		CHECK(pthread_create(&pt[i], NULL, warmChain, &th[i]) == 0, "pthread_create");
	}
	for (i = 0; i < invT; i++) pthread_join(pt[i], NULL);
	for (i = 0; i < invT; i++)
		for (j = i; j < invK; j += invT) {
			CHECK(same(&ref[i].res[j], &th[i].res[j]), "column %d (solver %d): threaded differs from sequential", j, i);
			CHECK(ref[i].niter[j] == th[i].niter[j] && th[i].converged[j], "column %d: iterations %d vs %d, converged %d", j, ref[i].niter[j], th[i].niter[j], th[i].converged[j]);
			ncols++;
			nvals += (long) (th[i].res[j].nI + th[i].res[j].nn);
			if (j != i) warmIter += th[i].niter[j]; /* warm solves: not the first of the chain */
		}
	/* cold: one solver, all columns in turn, each started cold */
	sv = newSolver(&s);
	for (j = 0; j < invK; j++) {
		info = newInfo();
		a    = invAtmos(&c, j);
		run(sv, a, &info, 0, RH_START_COLD);
		copy(sv, &cold[j]);
		CHECK(info.converged, "cold column %d did not converge", j);
		rh_atmos_destroy(a);
		if (j >= invT) coldTotal += info.niter; /* the same columns as warmIter */
	}
	/* (a) the cold solve of column jf on the solver that has done 0..11 equals the one on a fresh solver; the
	   first of each chain (cold in the chain) equals the cold solve as well */
	fv   = newSolver(&s);
	a    = invAtmos(&c, jf);
	info = newInfo();
	run(fv, a, &info, 0, RH_START_COLD);
	copy(fv, &fresh);
	CHECK(same(&fresh, &cold[jf]), "(a) cold column %d after other columns differs from a fresh solver", jf);
	rh_solver_destroy(fv);
	rh_atmos_destroy(a);
	freeResult(&fresh);
	for (i = 0; i < invT; i++) CHECK(same(&ref[i].res[i], &cold[i]), "first column %d of chain %d differs from its cold solve", i, i);
	/* (b) a failing column (jagged temperature, as state_failed_solve), then column ja cold on the same solver */
	T  = (double *) malloc((size_t) c.ndep * sizeof(double));
	vt = (double *) malloc((size_t) c.ndep * sizeof(double));
	describe(&c, &d);
	for (k = 0; k < c.ndep; k++) {
		T[k] = c.T[k] * ((k % 2) ? 0.5 : 2.0);
		if (T[k] < 3000.0) T[k] = 3000.0;
		vt[k] = 0.5 * c.vturb[k];
	}
	d.T     = T;
	d.vturb = vt;
	MUST_(rh_atmos_create(&d, &bad, &e_));
	free(T);
	free(vt);
	MUST_(rh_solver_set_atmos(sv, bad, RH_KEEP_FOR_WARM, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	info = newInfo();
	st   = rh_solver_solve(sv, &p, &info, &e);
	CHECK(st == RH_E_NUMERIC && info.outcome == RH_OUTCOME_FAILED, "(b) the jagged column gave %s, outcome %d", rh_status_name(st), info.outcome);
	a    = invAtmos(&c, ja);
	info = newInfo();
	run(sv, a, &info, 0, RH_START_COLD);
	copy(sv, &after);
	CHECK(same(&after, &cold[ja]), "(b) column %d cold after a failed column differs from the reference cold solve", ja);
	rh_atmos_destroy(a);
	rh_atmos_destroy(bad);
	freeResult(&after);
	rh_solver_destroy(sv);
	/* (c) */
	CHECK(warmIter <= coldTotal, "(c) warm solves took %ld iterations in total, cold ones %ld", warmIter, coldTotal);
	fprintf(stderr, "inversion: %ld columns (%d solvers on %d threads, threaded against sequential), %ld values compared bit for bit, per column populations and I\n", ncols, invT, invT, nvals);
	fprintf(stderr, "inversion: warm-started columns (%d of them) %ld iterations in total, the same columns cold %ld\n", invK - invT, warmIter, coldTotal);
	for (j = 0; j < invK; j++) freeResult(&cold[j]);
	for (i = 0; i < invT; i++)
		for (j = i; j < invK; j += invT) {
			freeResult(&ref[i].res[j]);
			freeResult(&th[i].res[j]);
		}
	teardown(&s);
	freeColumn(&c);
}
/* ------- end ---------------------------- shared.c --------------- */

/* --- A warm start: the departure coefficients of the solve on one
	   atmosphere start the next, a slightly different one. It
	   converges, in fewer iterations than a cold start, to the same
	   result within the convergence limit -- ---------------------- */

static void testWarm(void)
{
	Setup         s;
	Column        c;
	rh_atmos     *a1, *a2;
	rh_solver    *W, *C;
	rh_solve_info iw = newInfo(), ic = newInfo(), i1 = newInfo();
	Result        rw, rc;
	size_t        k;
	double        worst = 0.0;

	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, NULL);
	a1 = newAtmos(&c, 1.0);
	a2 = newAtmos(&c, 1.01);
	W  = newSolver(&s);
	run(W, a1, &i1, RH_KEEP_FOR_WARM, RH_START_COLD);
	run(W, a2, &iw, RH_KEEP_FOR_WARM, RH_START_WARM); /* the set that replaces the atmosphere keeps b */
	copy(W, &rw);
	C = newSolver(&s);
	run(C, a2, &ic, 0, RH_START_COLD);
	copy(C, &rc);
	CHECK(iw.converged && ic.converged, "converged: warm %d cold %d", iw.converged, ic.converged);
	CHECK(iw.niter < ic.niter, "the warm start took %d iterations, the cold one %d", iw.niter, ic.niter);
	for (k = 0; k < rw.nn; k++) worst = fmax(worst, fabs(rw.n[k] - rc.n[k]) / fabs(rc.n[k]));
	CHECK(worst < 5.0e-2, "populations of the warm and the cold solve differ by %g", worst);
	fprintf(stderr, "warm: %d iterations, cold: %d, populations agree to %g\n", iw.niter, ic.niter, worst);
	freeResult(&rw);
	freeResult(&rc);
	rh_solver_destroy(W);
	rh_solver_destroy(C);
	rh_atmos_destroy(a1);
	rh_atmos_destroy(a2);
	teardown(&s);
	freeColumn(&c);
}

/* --- The env's log function receives the messages of the build and of
	   the solve; its stop poll ends a solve at an iteration boundary -- */

typedef struct Count {
	int messages, warnings, bad;
	int polls, off; /* off: the poll no longer stops */
} Count;

static void logger(void *data, int level, const char *tag, const char *fragment)
{
	Count *c = (Count *) data;

	if (fragment == NULL || (level != RH_LOG_MESSAGE && level != RH_LOG_WARNING && level != RH_LOG_ERROR)) c->bad++;
	if (level == RH_LOG_MESSAGE) c->messages++;
	if (level == RH_LOG_WARNING) {
		c->warnings++;
		if (tag == NULL) c->bad++;
	}
}

static rh_stop_request poll(void *data, rh_stop_point where)
{
	Count *c = (Count *) data;

	if (where != RH_STOP_BOUNDARY || c->off) return RH_RUN;
	return (++c->polls >= 2) ? RH_STOP_AT_BOUNDARY : RH_RUN;
}

static void testLogStop(void)
{
	Setup           s;
	Column          c;
	Count           cnt = {0};
	rh_env_desc     ed;
	rh_atmos       *a;
	rh_solver      *sv;
	rh_solve_info   info = newInfo();
	rh_error        e;
	rh_status       st;
	rh_solve_params p = defaults();

	memset(&ed, 0, sizeof ed);
	ed.size      = sizeof ed;
	ed.nthreads  = 1;
	ed.log       = logger;
	ed.log_data  = &cnt;
	ed.stop      = poll;
	ed.stop_data = &cnt;
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, &ed);
	CHECK(cnt.messages > 0, "no message from the model build");
	a  = newAtmos(&c, 1.0);
	sv = newSolver(&s);
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	cnt.messages = 0;
	st           = rh_solver_solve(sv, &p, &info, &e);
	CHECK(st == RH_OK, "the stopped solve returned %s (%s)", rh_status_name(st), e.message);
	CHECK(info.outcome == RH_OUTCOME_STOPPED && !info.converged, "outcome %d", info.outcome);
	CHECK(info.niter >= 1 && info.niter < 25, "niter %d", info.niter);
	CHECK(cnt.messages > 0, "no message from the solve");
	CHECK(cnt.bad == 0, "%d malformed calls of the log function", cnt.bad);
	/* a solve cannot be resumed: the next needs an init; a spectrum of the state that the stop left is allowed */
	REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_));
	{
		rh_synth_request rq = {.size = sizeof rq};

		cnt.off = 1; /* no more stops */
		MUST_(rh_solver_synthesize(sv, &rq, NULL, &e_));
	}
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	freeColumn(&c);
}
/* ------- end ---------------------------- tests.c ---------------- */

/* ------- begin -------------------------- dump.c ----------------- */

/* --- A column given in a file of SI values (written by
	   tests/e2e/api_vs_rh.py, which converts the MULTI file that rh reads
	   with factors of its own), solved through the API; the results go
	   to a file. All little-endian:
		   in:  int32 ndep, scale, has_nH, has_field, itop_nspect, itop_nrays, moving, polarized, stokes, threads;
				double gravity; depth, T, ne, vel, vturb [ndep]; nH [6][ndep] if has_nH;
				B, gamma, chi [ndep] if has_field; itop [nspect][nrays] if itop_nspect > 0
		   out: int32 nspect, nrays, nlevel, ndep, nstokes; lambda [nspect]; I [nspect][nrays]; Q, U, V the same
				if nstokes is 4; the populations of the active atom [nlevel][ndep] -- ----- */

static double *readDoubles(FILE *f, size_t n)
{
	double *v = (double *) malloc(n * sizeof(double));

	if (fread(v, sizeof(double), n, f) != n) {
		fprintf(stderr, "FAIL: short read of the column file\n");
		exit(1);
	}
	return v;
}

static void testDump(const char *outfile, const char *infile)
{
	FILE            *f = fopen(infile, "rb");
	int              h[10], nd;
	double           g, *depth, *T, *ne, *vel, *vturb, *nH = NULL, *B = NULL, *gam = NULL, *chi = NULL, *itop = NULL;
	rh_atmos_desc    d;
	rh_atmos        *a;
	Setup            s;
	rh_solver       *sv;
	rh_solve_info    info = newInfo();
	rh_solve_params  p    = defaults();
	rh_synth_request r    = {.size = sizeof r};
	rh_spectrum      sp   = newSpectrum();
	rh_array         n, lam;

	if (f == NULL || fread(h, sizeof(int), 10, f) != 10 || fread(&g, sizeof g, 1, f) != 1) {
		fprintf(stderr, "FAIL: cannot read %s\n", infile);
		exit(1);
	}
	nd    = h[0];
	depth = readDoubles(f, (size_t) nd);
	T     = readDoubles(f, (size_t) nd);
	ne    = readDoubles(f, (size_t) nd);
	vel   = readDoubles(f, (size_t) nd);
	vturb = readDoubles(f, (size_t) nd);
	if (h[2]) nH = readDoubles(f, 6 * (size_t) nd);
	if (h[3]) {
		B   = readDoubles(f, (size_t) nd);
		gam = readDoubles(f, (size_t) nd);
		chi = readDoubles(f, (size_t) nd);
	}
	if (h[4] > 0) itop = readDoubles(f, (size_t) h[4] * (size_t) h[5]);
	fclose(f);

	memset(&d, 0, sizeof d);
	d.size = sizeof d;
	d.ndep = nd;
	strcpy(d.id, "api_vs_rh");
	d.scale       = h[1];
	d.depth       = depth;
	d.gravity     = g;
	d.T           = T;
	d.ne          = ne;
	d.vel         = vel;
	d.vturb       = vturb;
	d.nH          = nH;
	d.B           = B;
	d.gamma       = gam;
	d.chi         = chi;
	d.itop        = itop;
	d.itop_nspect = h[4];
	d.itop_nrays  = h[5];
	MUST_(rh_atmos_create(&d, &a, &e_));

	optThreads = h[9];
	optMode    = h[7] ? "field_free" : NULL;
	setup(&s, 3, 5, (h[6] ? RH_MODEL_MOVING : 0u) | (h[7] ? RH_MODEL_POLARIZED : 0u), NULL);
	sv = newSolver(&s);
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	MUST_(rh_solver_solve(sv, &p, &info, &e_));
	CHECK(info.outcome == RH_OUTCOME_CONVERGED, "outcome %d after %d iterations", info.outcome, info.niter);
	r.stokes_full = h[8];
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
	MUST_(rh_solver_view(sv, RH_Q_POPULATION, 0, &n, &e_));
	MUST_(rh_solver_view(sv, RH_Q_WAVELENGTH, 0, &lam, &e_));
	CHECK(h[8] == (sp.Q != NULL && sp.U != NULL && sp.V != NULL), "Q, U, V given or not as asked");
	if (outfile != NULL && (f = fopen(outfile, "wb")) != NULL) {
		int hdr[5];

		hdr[0] = sp.nspect;
		hdr[1] = sp.nrays;
		hdr[2] = (int) n.shape[0];
		hdr[3] = (int) n.shape[1];
		hdr[4] = h[8] ? 4 : 1;
		fwrite(hdr, sizeof(int), 5, f);
		fwrite(lam.data, sizeof(double), lam.shape[0], f);
		fwrite(sp.I, sizeof(double), (size_t) sp.nspect * (size_t) sp.nrays, f);
		if (h[8]) {
			fwrite(sp.Q, sizeof(double), (size_t) sp.nspect * (size_t) sp.nrays, f);
			fwrite(sp.U, sizeof(double), (size_t) sp.nspect * (size_t) sp.nrays, f);
			fwrite(sp.V, sizeof(double), (size_t) sp.nspect * (size_t) sp.nrays, f);
		}
		fwrite(n.data, sizeof(double), n.shape[0] * n.shape[1], f);
		fclose(f);
	} else
		CHECK(0, "cannot write %s", outfile != NULL ? outfile : "(no file)");
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	free(depth);
	free(T);
	free(ne);
	free(vel);
	free(vturb);
	free(nH);
	free(B);
	free(gam);
	free(chi);
	free(itop);
}
/* ------- end ---------------------------- dump.c ----------------- */

/* ------- begin -------------------------- bad.c ------------------ */

/* --- Bad descriptors, one per check: a valid descriptor, one thing
	   changed, refused with RH_E_INPUT -- --------------------------- */

typedef struct Bad {
	const char *name;
	void (*mutate)(Column *c, rh_atmos_desc *d, double *work);
	const char *message; /* what the refusal says: the check that fired */
} Bad;

#define MUTATOR(name_, ...)                                      \
	static void name_(Column *c, rh_atmos_desc *d, double *work) \
	{                                                            \
		(void) c;                                                \
		(void) d;                                                \
		(void) work;                                             \
		__VA_ARGS__;                                             \
	}

MUTATOR(mSizeSmall, d->size = sizeof(size_t))
MUTATOR(mNdepOne, d->ndep = 1)
MUTATOR(mNdepTwo, d->ndep = 2)
MUTATOR(mNdepZero, d->ndep = 0)
MUTATOR(mNdepNegative, d->ndep = -5)
MUTATOR(mNdepAbsurd, d->ndep = 2000000000)
MUTATOR(mIdUnterminated, memset(d->id, 'x', sizeof d->id))
MUTATOR(mScaleUnknown, d->scale = 7)
MUTATOR(mScaleZero, d->scale = 0)
MUTATOR(mDepthNull, d->depth = NULL)
MUTATOR(mDepthRepeated, work[0] = 1.0; memcpy(work, c->depth, (size_t) c->ndep * sizeof(double)); work[5] = work[4]; d->depth = work)
MUTATOR(mDepthDecreasing, memcpy(work, c->depth, (size_t) c->ndep * sizeof(double)); work[10] = work[3]; d->depth = work)
MUTATOR(mDepthNegative, memcpy(work, c->depth, (size_t) c->ndep * sizeof(double)); work[0] = -1.0; d->depth = work)
MUTATOR(mDepthNaN, memcpy(work, c->depth, (size_t) c->ndep * sizeof(double)); work[7] = NAN; d->depth = work)
MUTATOR(mHeightIncreasing, d->scale = RH_SCALE_HEIGHT) /* the column mass increases with the index: not a height */
MUTATOR(mGravityZero, d->gravity = 0.0)
MUTATOR(mGravityNaN, d->gravity = NAN)
MUTATOR(mTNull, d->T = NULL)
MUTATOR(mTZero, memcpy(work, c->T, (size_t) c->ndep * sizeof(double)); work[20] = 0.0; d->T = work)
MUTATOR(mTNegative, memcpy(work, c->T, (size_t) c->ndep * sizeof(double)); work[20] = -5.0; d->T = work)
MUTATOR(mTNaN, memcpy(work, c->T, (size_t) c->ndep * sizeof(double)); work[20] = NAN; d->T = work)
MUTATOR(mTInf, memcpy(work, c->T, (size_t) c->ndep * sizeof(double)); work[20] = INFINITY; d->T = work)
MUTATOR(mNeNegative, memcpy(work, c->ne, (size_t) c->ndep * sizeof(double)); work[3] = -1.0; d->ne = work)
MUTATOR(mNeInf, memcpy(work, c->ne, (size_t) c->ndep * sizeof(double)); work[3] = INFINITY; d->ne = work)
MUTATOR(mVelNaN, memcpy(work, c->vel, (size_t) c->ndep * sizeof(double)); work[3] = NAN; d->vel = work)
MUTATOR(mVturbNegative, memcpy(work, c->vturb, (size_t) c->ndep * sizeof(double)); work[3] = -1.0; d->vturb = work)
MUTATOR(mNHNegative, memcpy(work, c->nH, 6 * (size_t) c->ndep * sizeof(double)); work[100] = -1.0; d->nH = work)
MUTATOR(mNHNaN, memcpy(work, c->nH, 6 * (size_t) c->ndep * sizeof(double)); work[100] = NAN; d->nH = work)
MUTATOR(mNHMissingTau, d->nH = NULL; d->scale = RH_SCALE_TAU500)
MUTATOR(mFieldPartial, d->B = c->T)
MUTATOR(mFieldTwoOfThree, d->B = c->T; d->gamma = c->T)
MUTATOR(mFieldBNegative, memcpy(work, c->T, (size_t) c->ndep * sizeof(double)); work[0] = -1.0; d->B = work; d->gamma = c->vel; d->chi = c->vel)
MUTATOR(mFieldNaN, d->B = c->vel; d->gamma = c->vel; d->chi = work; work[0] = NAN; { int k; for (k = 1; k < c->ndep; k++) work[k] = 0.0; })
MUTATOR(mItopZeroSize, d->itop = c->T; d->itop_nspect = 0; d->itop_nrays = 3)
MUTATOR(mItopSizesWithoutData, d->itop_nspect = 4; d->itop_nrays = 3)
MUTATOR(mItopNegative, work[0] = -1.0; d->itop = work; d->itop_nspect = 1; d->itop_nrays = 1)

MUTATOR(mNeNaN, memcpy(work, c->ne, (size_t) c->ndep * sizeof(double)); work[3] = NAN; d->ne = work)
MUTATOR(mNeZero, memcpy(work, c->ne, (size_t) c->ndep * sizeof(double)); work[3] = 0.0; d->ne = work)
MUTATOR(mVelInf, memcpy(work, c->vel, (size_t) c->ndep * sizeof(double)); work[3] = INFINITY; d->vel = work)
MUTATOR(mFieldBInf, memcpy(work, c->T, (size_t) c->ndep * sizeof(double)); work[0] = INFINITY; d->B = work; d->gamma = c->vel; d->chi = c->vel)
MUTATOR(mTauNotMonotonic, d->scale = RH_SCALE_TAU500; memcpy(work, c->depth, (size_t) c->ndep * sizeof(double)); work[10] = work[3]; d->depth = work)
MUTATOR(mItopNaN, work[0] = NAN; d->itop = work; d->itop_nspect = 1; d->itop_nrays = 1)
MUTATOR(mItopOverflow, d->itop = c->T; d->itop_nspect = 2147483647; d->itop_nrays = 2147483647)

static const Bad bad[] = {
	{"bad_size", mSizeSmall, "size"},
	{"bad_ndep_one", mNdepOne, "ndep"},
	{"bad_ndep_two", mNdepTwo, "ndep = 2, not in 3"},
	{"bad_ndep_zero", mNdepZero, "ndep"},
	{"bad_ndep_negative", mNdepNegative, "ndep"},
	{"bad_ndep_absurd", mNdepAbsurd, "ndep"},
	{"bad_id_unterminated", mIdUnterminated, "NUL-terminated"},
	{"bad_scale_unknown", mScaleUnknown, "RH_SCALE_"},
	{"bad_scale_zero", mScaleZero, "RH_SCALE_"},
	{"bad_depth_null", mDepthNull, "depth (column mass) is NULL"},
	{"bad_depth_repeated", mDepthRepeated, "strictly"},
	{"bad_depth_decreasing", mDepthDecreasing, "strictly"},
	{"bad_depth_negative", mDepthNegative, "not positive"},
	{"bad_depth_nan", mDepthNaN, "depth (column mass)[7] = nan is not finite"},
	{"bad_height_increasing", mHeightIncreasing, "strictly"},
	{"bad_gravity_zero", mGravityZero, "gravity"},
	{"bad_gravity_nan", mGravityNaN, "gravity"},
	{"bad_T_null", mTNull, "T is NULL"},
	{"bad_T_zero", mTZero, "T[20] = 0 is not above"},
	{"bad_T_negative", mTNegative, "T[20] = -5 is not above"},
	{"bad_T_nan", mTNaN, "T[20] = nan is not finite"},
	{"bad_T_inf", mTInf, "T[20] = inf is not finite"},
	{"bad_ne_negative", mNeNegative, "ne[3] = -1 is not above"},
	{"bad_ne_inf", mNeInf, "ne[3] = inf is not finite"},
	{"bad_vel_nan", mVelNaN, "vel[3] = nan is not finite"},
	{"bad_vturb_negative", mVturbNegative, "vturb[3] = -1 is not at least"},
	{"bad_nH_negative", mNHNegative, "nH[100] = -1 is not at least"},
	{"bad_nH_nan", mNHNaN, "nH[100] = nan is not finite"},
	{"bad_nH_missing_tau", mNHMissingTau, "nH is NULL"},
	{"bad_field_partial", mFieldPartial, "the field is B, gamma and chi"},
	{"bad_field_two_of_three", mFieldTwoOfThree, "the field is B, gamma and chi"},
	{"bad_field_B_negative", mFieldBNegative, "B[0] = -1 is not at least"},
	{"bad_field_nan", mFieldNaN, "chi[0] = nan is not finite"},
	{"bad_itop_zero_size", mItopZeroSize, "itop has 0 x 3"},
	{"bad_itop_sizes_without_data", mItopSizesWithoutData, "itop is NULL"},
	{"bad_itop_negative", mItopNegative, "itop[0] = -1 is not at least"},
	{"bad_ne_nan", mNeNaN, "ne[3] = nan is not finite"},
	{"bad_ne_zero", mNeZero, "ne[3] = 0 is not above"},
	{"bad_vel_inf", mVelInf, "vel[3] = inf is not finite"},
	{"bad_field_B_inf", mFieldBInf, "B[0] = inf is not finite"},
	{"bad_tau500_not_monotonic", mTauNotMonotonic, "strictly"},
	{"bad_itop_nan", mItopNaN, "itop[0] = nan is not finite"},
	{"bad_itop_overflow", mItopOverflow, "more than 1000000 wavelengths"},
};

static int testBad(const char *name)
{
	size_t i;

	for (i = 0; i < sizeof bad / sizeof *bad; i++)
		if (!strcmp(bad[i].name, name)) {
			Column        c;
			rh_atmos_desc d;
			rh_atmos     *a = NULL;
			double       *work;

			readColumn(&c, "Atmos/FALC_82.atmos");
			work = (double *) malloc(6 * (size_t) c.ndep * sizeof(double) + 64);
			describe(&c, &d);
			bad[i].mutate(&c, &d, work);
			rh_error  e;
			rh_status st;

			memset(&e, 0, sizeof e);
			st = rh_atmos_create(&d, &a, &e);
			CHECK(st == RH_E_INPUT && e.code == st, "%s: status %s, record %s", name, rh_status_name(st), rh_status_name(e.code));
			CHECK(a == NULL, "an atmosphere was made");
			CHECK(strstr(e.message, bad[i].message) != NULL, "%s: the message \"%s\" does not say \"%s\"", name, e.message, bad[i].message);
			free(work);
			freeColumn(&c);
			return 1;
		}
	return 0;
}

static void testGoodDescriptor(void)
{
	Column        c;
	rh_atmos_desc d;
	rh_atmos     *a;
	double        tau[4] = {0.001, 0.01, 0.1, 1.0}, h[4] = {300e3, 200e3, 100e3, 0.0}, T[4] = {5000, 5000, 5000, 5000}, z[4] = {0, 0, 0, 0},
		   ne[4] = {1e18, 1e18, 1e18, 1e18};
	rh_atmos_desc e4;

	readColumn(&c, "Atmos/FALC_82.atmos");
	describe(&c, &d);
	MUST_(rh_atmos_create(&d, &a, &e_));
	rh_atmos_destroy(a);

	/* --- nH, with a height scale, and a field and the boundary ---- */

	memset(&e4, 0, sizeof e4);
	e4.size = sizeof e4;
	e4.ndep = 4;
	strcpy(e4.id, "four");
	e4.scale   = RH_SCALE_HEIGHT;
	e4.depth   = h;
	e4.gravity = 274.0;
	e4.T       = T;
	e4.ne      = ne;
	e4.vel     = z;
	e4.vturb   = z;
	{
		double nH[24]  = {0};
		double itop[6] = {0, 0, 0, 0, 0, 0};

		e4.nH          = nH;
		e4.B           = z;
		e4.gamma       = z;
		e4.chi         = z;
		e4.itop        = itop;
		e4.itop_nspect = 2;
		e4.itop_nrays  = 3;
		MUST_(rh_atmos_create(&e4, &a, &e_));
		rh_atmos_destroy(a);
		e4.scale = RH_SCALE_TAU500;
		e4.depth = tau;
		MUST_(rh_atmos_create(&e4, &a, &e_));
		rh_atmos_destroy(a);
	}
	freeColumn(&c);
}
/* ------- end ---------------------------- bad.c ------------------ */

/* ------- begin -------------------------- states.c --------------- */

static void testOptions(const char *which)
{
	rh_options *o;
	rh_model   *m = NULL;
	rh_tables  *t = NULL;

	MUST_(rh_options_create(&o, &e_));
	if (!strcmp(which, "opt_unknown_key")) {
		REFUSED(RH_E_INPUT, rh_options_set(o, "solver.no_such_key", "1", &e_));
		REFUSED(RH_E_INPUT, rh_options_set(o, "SOLVER", "\"NG\"", &e_)); /* the legacy name is not a key */
		REFUSED(RH_E_INPUT, rh_options_set(o, "solver", "1", &e_));      /* a table is no key */
	} else if (!strcmp(which, "opt_bad_literal")) {
		REFUSED(RH_E_INPUT, rh_options_set(o, "solver.n_max_iter", "abc", &e_));
		REFUSED(RH_E_INPUT, rh_options_set(o, "solver.n_max_iter", "", &e_));
		REFUSED(RH_E_INPUT, rh_options_set(o, "solver.n_max_iter", "1\ny = 2", &e_));
		REFUSED(RH_E_INPUT, rh_options_set(o, "solver.n_max_iter", "1979-05-27", &e_)); /* a date is no value of the configuration */
		REFUSED(RH_E_INPUT, rh_options_set(o, "solver.method", "ng", &e_));             /* a string without quotes */
		MUST_(rh_options_set(o, "solver.n_max_iter", "7", &e_));
	} else if (!strcmp(which, "opt_null_args")) {
		REFUSED(RH_E_INPUT, rh_options_set(NULL, "a", "1", &e_));
		REFUSED(RH_E_INPUT, rh_options_set(o, NULL, "1", &e_));
		REFUSED(RH_E_INPUT, rh_options_set(o, "solver.n_max_iter", NULL, &e_));
		REFUSED(RH_E_INPUT, rh_options_load_toml(o, NULL, 5, &e_));
		REFUSED(RH_E_INPUT, rh_options_create(NULL, &e_));
	} else if (!strcmp(which, "opt_load_invalid")) {
		const char bad1[] = "[solver\nn_max_iter = 1\n", bad2[] = "[solver]\nn_max_iter = 1\nno_such = 2\n", bad3[] = "[nosuchtable]\nx = 1\n",
				   bad4[] = "when = 1979-05-27\n", bad5[] = "[solver]\nn_max_iter = 1\n[run]\nthreads = 2\nbogus = 1\n";

		REFUSED(RH_E_INPUT, rh_options_load_toml(o, bad1, strlen(bad1), &e_));
		REFUSED(RH_E_INPUT, rh_options_load_toml(o, bad2, strlen(bad2), &e_));
		REFUSED(RH_E_INPUT, rh_options_load_toml(o, bad3, strlen(bad3), &e_));
		REFUSED(RH_E_INPUT, rh_options_load_toml(o, bad4, strlen(bad4), &e_));
		REFUSED(RH_E_INPUT, rh_options_load_toml(o, bad5, strlen(bad5), &e_));
		/* a refused document changes nothing, also its good keys: the options are still empty, so that a key that the
		   model refuses (a file store) set now is the only one in */
		MUST_(rh_options_set(o, "solver.n_max_iter", "1", &e_));
	} else if (!strcmp(which, "opt_ignored_keys")) {
		/* the file keys that the library never reads: refused where they are given, whatever the value */
		static const char *keys[] = {"atmosphere.file", "atmosphere.itop_file", "polarization.field_file", "run.stop_file", "storage.dir"};
		static const char *docs[] = {"[atmosphere]\nfile = \"a.atmos\"\n", "[atmosphere]\nitop_file = \"top.dat\"\n",
									 "[polarization]\nfield_file = \"b.B\"\n", "[run]\nstop_file = \"stop\"\n", "[storage]\ndir = \"/x\"\n"};
		size_t             i;
		rh_error           e = {0};
		rh_status          st;

		for (i = 0; i < 5; i++) {
			st = rh_options_set(o, keys[i], "\"none\"", &e);
			CHECK(st == RH_E_INPUT && strstr(e.message, keys[i]) != NULL && strstr(e.message, "does not read") != NULL, "set %s: %s \"%s\"", keys[i],
				  rh_status_name(st), e.message);
			st = rh_options_load_toml(o, docs[i], strlen(docs[i]), &e);
			CHECK(st == RH_E_INPUT && strstr(e.message, keys[i]) != NULL, "load %s: %s \"%s\"", keys[i], rh_status_name(st), e.message);
		}
	} else if (!strcmp(which, "opt_load_atomic")) {
		/* a document with a bad key after good ones changes nothing: the model is made from the options as they were */
		const char    good[] = "[angles]\nn_rays = 3\n", bad[] = "[angles]\nn_rays = 4\n[run]\nthreads = 1\nbogus = 2\n";
		rh_tables    *t4 = NULL;
		rh_model     *m4 = NULL;
		rh_model_info mi;

		rh_options_destroy(o);
		options(&o, 0, 3);
		MUST_(rh_options_load_toml(o, good, strlen(good), &e_));
		REFUSED(RH_E_INPUT, rh_options_load_toml(o, bad, strlen(bad), &e_));
		MUST_(rh_tables_create_from_files(o, fileEnv(), &t4, &e_));
		MUST_(rh_model_create(o, t4, fileEnv(), 0, &m4, &e_));
		mi.size = sizeof mi;
		MUST_(rh_model_info_get(m4, &mi, &e_));
		CHECK(mi.nrays == 3, "n_rays of the refused document was taken: %d rays", mi.nrays);
		rh_model_release(m4);
		rh_tables_release(t4);
	} else if (!strcmp(which, "opt_locale")) {
		/* a decimal comma in LC_NUMERIC of the process changes nothing: the same solve, to the bit */
		Setup         s1, s2;
		Column        c;
		rh_atmos     *a;
		rh_solver    *v1, *v2;
		Result        r1, r2;
		rh_solve_info info    = newInfo();
		const char   *names[] = {"de_DE.UTF-8", "de_DE.utf8", "de_DE"};
		size_t        i;
		int           found = 0;

		rh_options_destroy(o);
		readColumn(&c, "Atmos/FALC_82.atmos");
		setup(&s1, 0, 3, 0, NULL);
		a  = newAtmos(&c, 1.0);
		v1 = newSolver(&s1);
		run(v1, a, &info, 0, RH_START_COLD);
		copy(v1, &r1);
		for (i = 0; i < 3 && !found; i++) found = setlocale(LC_NUMERIC, names[i]) != NULL;
		if (!found) {
			fprintf(stderr, "opt_locale: no comma-decimal locale installed: skipped\n");
		} else {
			CHECK(strchr(localeconv()->decimal_point, ',') != NULL, "the locale has the decimal point \"%s\"", localeconv()->decimal_point);
			setup(&s2, 0, 3, 0, NULL);
			v2 = newSolver(&s2);
			run(v2, a, &info, 0, RH_START_COLD);
			copy(v2, &r2);
			CHECK(same(&r1, &r2), "the solve in a decimal-comma locale differs");
			freeResult(&r2);
			rh_solver_destroy(v2);
			teardown(&s2);
			setlocale(LC_NUMERIC, "C");
		}
		freeResult(&r1);
		rh_solver_destroy(v1);
		rh_atmos_destroy(a);
		teardown(&s1);
		freeColumn(&c);
		return;
	} else {
		/* --- The options of the model: set, replace, refuse -- ------ */

		rh_options_destroy(o);
		options(&o, 0, 3);
		MUST_(rh_tables_create_from_files(o, fileEnv(), &t, &e_));
		if (!strcmp(which, "opt_set_replaces")) {
			const char two[] = "[storage.prd_weights]\nstore = \"memory\"\n";

			MUST_(rh_options_set(o, "storage.prd_weights.store", "\"file\"", &e_));
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			MUST_(rh_options_load_toml(o, two, strlen(two), &e_)); /* replaces the set */
			MUST_(rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			rh_model_release(m);
			MUST_(rh_options_set(o, "storage.prd_weights.store", "\"file\"", &e_)); /* and the set replaces the loaded */
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			MUST_(rh_options_set(o, "storage.prd_weights.store", "\"memory\"", &e_));
			MUST_(rh_model_create(o, t, fileEnv(), 0, &m, &e_)); /* the options stay usable for more models */
			rh_model_release(m);
			m = NULL;
		} else if (!strcmp(which, "opt_refused_stores")) {
			static const char *keys[] = {"storage.background.store", "storage.prd_weights.store", "storage.imu.store"};
			size_t             i;

			for (i = 0; i < 3; i++) {
				MUST_(rh_options_set(o, keys[i], "\"file\"", &e_));
				REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
				MUST_(rh_options_set(o, keys[i], "\"memory\"", &e_));
			}
			MUST_(rh_options_set(o, "storage.background.reuse", "true", &e_));
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			{
				rh_tables *t3 = NULL;

				REFUSED(RH_E_INPUT, rh_tables_create_from_files(o, fileEnv(), &t3, &e_)); /* the same options, the same refusal */
			}
		} else if (!strcmp(which, "opt_refused_output")) {
			static const char *keys[] = {"output.opacity", "output.j", "output.metals", "output.background", "output.radrate", "output.collrate",
										 "output.damping", "output.jgas", "output.stats", "restart.j", "restart.jgas"};
			size_t             i;

			for (i = 0; i < sizeof keys / sizeof *keys; i++) {
				MUST_(rh_options_set(o, keys[i], "false", &e_)); /* "no output" is allowed */
				MUST_(rh_model_create(o, t, fileEnv(), 0, &m, &e_));
				rh_model_release(m);
				MUST_(rh_options_set(o, keys[i], "true", &e_));
				REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
				MUST_(rh_options_set(o, keys[i], "false", &e_));
			}
			MUST_(rh_options_set(o, "output.result_file", "\"none\"", &e_));
			MUST_(rh_options_set(o, "output.result_file", "\"result.h5\"", &e_));
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			MUST_(rh_options_set(o, "output.result_file", "\"none\"", &e_));
			MUST_(rh_options_set(o, "restart.state_file", "\"state.h5\"", &e_));
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
		} else if (!strcmp(which, "opt_refused_other")) {
			MUST_(rh_options_set(o, "run.geometry", "\"plane_2d\"", &e_));
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			MUST_(rh_options_set(o, "run.geometry", "\"plane_1d\"", &e_));
			MUST_(rh_options_set(o, "run.mode", "\"ray\"", &e_));
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			MUST_(rh_options_set(o, "run.mode", "\"run\"", &e_));
			MUST_(rh_options_set(o, "ray.muz", "0.5", &e_));
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
		} else if (!strcmp(which, "opt_caps")) {
			rh_error  e = {0};
			rh_status st;

			MUST_(rh_options_set(o, "run.threads", "4097", &e_));
			st = rh_model_create(o, t, fileEnv(), 0, &m, &e);
			CHECK(st == RH_E_INPUT && strstr(e.message, "run.threads") != NULL && strstr(e.message, "4096") != NULL, "threads: %s \"%s\"", rh_status_name(st), e.message);
			st = rh_tables_create_from_files(o, fileEnv(), &(rh_tables *) {NULL}, &e);
			CHECK(st == RH_E_INPUT, "tables with run.threads = 4097: %s", rh_status_name(st));
			MUST_(rh_options_set(o, "run.threads", "1", &e_));
			MUST_(rh_options_set(o, "angles.n_rays", "1001", &e_));
			st = rh_model_create(o, t, fileEnv(), 0, &m, &e);
			CHECK(st == RH_E_INPUT && strstr(e.message, "angles.n_rays") != NULL && strstr(e.message, "1000") != NULL, "rays: %s \"%s\"", rh_status_name(st), e.message);
			MUST_(rh_options_set(o, "angles.n_rays", "3", &e_));
			MUST_(rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			rh_model_release(m);
			m = NULL;
		} else if (!strcmp(which, "opt_polarized_mode")) {
			/* a polarized model needs a polarization mode: with "none" no Stokes parameter would come out */
			rh_error  e  = {0};
			rh_status st = rh_model_create(o, t, fileEnv(), RH_MODEL_POLARIZED, &m, &e);

			CHECK(st == RH_E_INPUT && strstr(e.message, "polarization.mode") != NULL, "%s \"%s\"", rh_status_name(st), e.message);
			MUST_(rh_options_set(o, "polarization.mode", "\"field_free\"", &e_));
			MUST_(rh_model_create(o, t, fileEnv(), RH_MODEL_POLARIZED, &m, &e_));
			rh_model_release(m);
			m = NULL;
		} else if (!strcmp(which, "opt_literal_string")) {
			/* a TOML literal string ('memory') is the same value as "memory" */
			MUST_(rh_options_set(o, "storage.background.store", "'memory'", &e_));
			MUST_(rh_options_set(o, "storage.imu.store", "'memory'", &e_));
			MUST_(rh_options_set(o, "storage.prd_weights.store", "'memory'", &e_));
			MUST_(rh_model_create(o, t, fileEnv(), 0, &m, &e_));
			rh_model_release(m);
			m = NULL;
			MUST_(rh_options_set(o, "storage.imu.store", "'file'", &e_));
			REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
		} else if (!strcmp(which, "opt_bad_enum")) {
			rh_error  e = {0};
			rh_status st;

			MUST_(rh_options_set(o, "solver.method", "\"quasi_newton\"", &e_));
			st = rh_model_create(o, t, fileEnv(), 0, &m, &e);
			CHECK(st == RH_E_INPUT && strstr(e.message, "solver.method") != NULL, "status %s message \"%s\"", rh_status_name(st), e.message);
			MUST_(rh_options_set(o, "solver.method", "\"ng\"", &e_));
			MUST_(rh_options_set(o, "solver.anderson.depth", "3", &e_)); /* a table of another method */
			st = rh_model_create(o, t, fileEnv(), 0, &m, &e);
			CHECK(st == RH_E_INPUT && strstr(e.message, "solver") != NULL, "status %s message \"%s\"", rh_status_name(st), e.message);
		} else if (!strcmp(which, "opt_missing_files")) {
			MUST_(rh_options_set(o, "abundances.file", "\"/no/such/abundance.input\"", &e_));
			REFUSED(RH_E_DATA, rh_model_create(o, t, fileEnv(), 0, &m, &e_));
		} else if (!strcmp(which, "tables_missing_file")) {
			rh_tables *t2 = NULL;

			char lit[1100];

			snprintf(lit, sizeof lit, "\"%s\"", path("CMakeLists.txt")); /* a file that opens and is not a table */
			MUST_(rh_options_set(o, "data.gaunt_ff", lit, &e_));
			REFUSED(RH_E_DATA, rh_tables_create_from_files(o, fileEnv(), &t2, &e_));
			CHECK(t2 == NULL, "tables were made");
		}
		CHECK(m == NULL, "a model was left");
		rh_tables_release(t);
	}
	rh_options_destroy(o);
}

/* --- Q-146: the loader. The library opens no file; the client's loader gives the bytes of every
	   name. loader_memory: one atom (CaII) comes from memory under a name that exists on no disk,
	   the rest from files; every load is released. loader_missing: a loader that says a name is
	   not there (ENOENT) gives the error of a missing file. loader_none: an env without a loader,
	   and no env, give RH_E_STATE ("no loader") -- --------------------------------------------- */

#define MEMORY_ATOM "in-memory/CaII-from-bytes.atom"

typedef struct LoaderLog {
	int            loads, releases, served, refused;
	unsigned char *mem; /* the bytes of MEMORY_ATOM, owned by the test */
	size_t         memSize;
	const char    *missing; /* a name the loader does not have */
	int            missingErr;
} LoaderLog;

static int logLoad(void *user, const char *name, const void **data, size_t *size)
{
	LoaderLog *l = (LoaderLog *) user;

	l->loads++;
	if (!strcmp(name, MEMORY_ATOM)) {
		*data = l->mem;
		*size = l->memSize;
		l->served++;
		return 0;
	}
	if (l->missing != NULL && !strcmp(name, l->missing)) {
		l->refused++;
		return l->missingErr;
	}
	return rh_file_load(NULL, name, data, size);
}

static void logRelease(void *user, const void *data, size_t size)
{
	LoaderLog *l = (LoaderLog *) user;

	l->releases++;
	if (data != (const void *) l->mem) rh_file_release(NULL, data, size); /* what the memory loader keeps is its own */
}

static void testLoader(const char *which)
{
	LoaderLog   l;
	rh_options *o;
	rh_env     *env = NULL;
	rh_env_desc d;
	rh_tables  *t = NULL;
	rh_model   *m = NULL;
	rh_error    e;
	rh_status   st;

	memset(&l, 0, sizeof l);
	memset(&d, 0, sizeof d);
	d.size = sizeof d;
	options(&o, 0, 3);
	if (!strcmp(which, "loader_none")) {
		/* an env without a loader, and no env at all: the library opens no file */
		MUST_(rh_env_create(&d, &env, &e_));
		memset(&e, 0, sizeof e);
		st = rh_tables_create_from_files(o, env, &t, &e);
		CHECK(st == RH_E_STATE && strstr(e.message, "no loader") != NULL && t == NULL, "tables, env without loader: %s \"%s\"", rh_status_name(st), e.message);
		memset(&e, 0, sizeof e);
		st = rh_tables_create_from_files(o, NULL, &t, &e);
		CHECK(st == RH_E_STATE && strstr(e.message, "no loader") != NULL && t == NULL, "tables, no env: %s \"%s\"", rh_status_name(st), e.message);
		MUST_(rh_tables_create_from_files(o, fileEnv(), &t, &e_));
		memset(&e, 0, sizeof e);
		st = rh_model_create(o, t, env, 0, &m, &e);
		CHECK(st == RH_E_STATE && strstr(e.message, "no loader") != NULL && m == NULL, "model, env without loader: %s \"%s\"", rh_status_name(st), e.message);
		CHECK(rh_env_set_loader(NULL, rh_file_load, rh_file_release, NULL) == RH_E_INPUT, "NULL env");
		MUST_(rh_env_set_loader(env, rh_file_load, rh_file_release, NULL));
		MUST_(rh_model_create(o, t, env, 0, &m, &e_));
		rh_model_release(m);
		MUST_(rh_env_set_loader(env, NULL, NULL, NULL)); /* removed again */
		memset(&e, 0, sizeof e);
		m  = NULL;
		st = rh_model_create(o, t, env, 0, &m, &e);
		CHECK(st == RH_E_STATE && m == NULL, "model, loader removed: %s", rh_status_name(st));
		rh_tables_release(t);
		rh_env_release(env);
		rh_options_destroy(o);
		return;
	}

	/* --- The rest of the cases: the options name the atom under MEMORY_ATOM, the loader serves it -- */
	{
		static const char *atoms[] = {"H_6", "C", "O", "Si", "Al", "CaII", "Fe", "He", "Mg", "N", "Na", "S"};
		char               lit[4096], *p = lit;
		const void        *bytes;
		size_t             i, size;
		rh_model_info      ref, got;
		rh_options        *o2;
		rh_model          *mf;
		rh_tables         *tf;

		p += sprintf(p, "[\n");
		for (i = 0; i < sizeof atoms / sizeof *atoms; i++) {
			if (!strcmp(atoms[i], "CaII"))
				p += sprintf(p, "  { file = \"%s\", active = true, initial = \"%s\" },\n", MEMORY_ATOM, optCaInitial);
			else
				p += sprintf(p, "  { file = \"%s/Atoms/%s.atom\" },\n", srcdir, atoms[i]);
		}
		p += sprintf(p, "]");
		MUST_(rh_options_set(o, "species.atoms", lit, &e_));
		MUST_(rh_env_create(&d, &env, &e_));
		MUST_(rh_env_set_loader(env, logLoad, logRelease, &l));

		/* the bytes of the atom: the file's, read here, kept by the test (they are on no disk under the name) */
		snprintf(lit, sizeof lit, "%s/Atoms/CaII.atom", srcdir);
		CHECK(rh_file_load(NULL, lit, &bytes, &size) == 0, "reading CaII.atom");
		l.mem = (unsigned char *) malloc(size);
		memcpy(l.mem, bytes, size);
		l.memSize = size;
		rh_file_release(NULL, bytes, size);

		if (!strcmp(which, "loader_memory")) {
			MUST_(rh_tables_create_from_files(o, env, &t, &e_));
			CHECK(l.loads == 6 && l.releases == 6, "six tables: %d loads, %d releases", l.loads, l.releases);
			MUST_(rh_model_create(o, t, env, 0, &m, &e_));
			CHECK(l.served == 1, "the memory atom was served %d times", l.served);
			CHECK(l.loads == l.releases && l.loads > 6 + 12 + 12, "%d loads, %d releases", l.loads, l.releases);
			memset(&got, 0, sizeof got);
			got.size = sizeof got;
			MUST_(rh_model_info_get(m, &got, &e_));

			/* the same model from the files: the same shape */

			options(&o2, 0, 3);
			MUST_(rh_tables_create_from_files(o2, fileEnv(), &tf, &e_));
			MUST_(rh_model_create(o2, tf, fileEnv(), 0, &mf, &e_));
			memset(&ref, 0, sizeof ref);
			ref.size = sizeof ref;
			MUST_(rh_model_info_get(mf, &ref, &e_));
			CHECK(got.nspect == ref.nspect && got.nrays == ref.nrays && got.nactive == ref.nactive && got.nactive == 1, "model from memory: %d %d %d, from files: %d %d %d",
				  got.nspect, got.nrays, got.nactive, ref.nspect, ref.nrays, ref.nactive);
			rh_model_release(mf);
			rh_tables_release(tf);
			rh_options_destroy(o2);
			rh_model_release(m);
			rh_tables_release(t);
		} else if (!strcmp(which, "loader_missing")) {
			char abund[1100];

			MUST_(rh_tables_create_from_files(o, env, &t, &e_));
			/* a name that the loader does not have: the error of a file that is not there, as for the files
			   of opt_missing_files; the options name it, the loader says ENOENT */
			snprintf(abund, sizeof abund, "\"%s\"", "in-memory/no-such-abundance.input");
			MUST_(rh_options_set(o, "abundances.file", abund, &e_));
			l.missing    = "in-memory/no-such-abundance.input";
			l.missingErr = ENOENT;
			memset(&e, 0, sizeof e);
			st = rh_model_create(o, t, env, 0, &m, &e);
			CHECK(st == RH_E_DATA && m == NULL && l.refused == 1 && strstr(e.message, "Unable to open input file") != NULL && strstr(e.message, l.missing) != NULL,
				  "missing abundance file: %s \"%s\" (refused %d)", rh_status_name(st), e.message, l.refused);
			CHECK(l.loads == l.releases + 1, "a load that failed is not released: %d loads, %d releases", l.loads, l.releases);

			/* another error of the loader is the same failure; a table that is not there is the error of a missing table */
			l.missing    = "in-memory/no-such-abundance.input";
			l.missingErr = EACCES;
			memset(&e, 0, sizeof e);
			st = rh_model_create(o, t, env, 0, &m, &e);
			CHECK(st == RH_E_DATA && m == NULL, "loader error EACCES: %s \"%s\"", rh_status_name(st), e.message);
			rh_tables_release(t);
			t         = NULL;
			l.refused = 2; /* (the two refusals of the abundance file) */
			{
				char gaunt[1100];

				snprintf(gaunt, sizeof gaunt, "\"%s\"", "in-memory/no-such-pf.input");
				MUST_(rh_options_set(o, "data.kurucz_pf", gaunt, &e_));
				snprintf(abund, sizeof abund, "\"%s\"", path("Atoms/abundance.input"));
				MUST_(rh_options_set(o, "abundances.file", abund, &e_)); /* the file again: the loader has it */
				l.missing    = "in-memory/no-such-pf.input";
				l.missingErr = ENOENT;
				memset(&e, 0, sizeof e);
				st = rh_tables_create_from_files(o, env, &t, &e);
				CHECK(st == RH_OK && t != NULL && l.refused == 3, "a table that the loader does not have is recorded as absent: %s (refused %d)", rh_status_name(st), l.refused);
				memset(&e, 0, sizeof e);
				st = rh_model_create(o, t, env, 0, &m, &e); /* rule R: it fails where the table is first needed */
				CHECK(st == RH_E_DATA && m == NULL && strstr(e.message, "in-memory/no-such-pf.input") != NULL, "missing table: %s \"%s\"", rh_status_name(st), e.message);
				rh_tables_release(t);
			}
		}
		free(l.mem);
		rh_env_release(env);
	}
	rh_options_destroy(o);
}

static void testArgs(const char *which)
{
	Setup s;

	if (!strcmp(which, "args_env")) {
		rh_env_desc d;
		rh_env     *env = NULL;

		memset(&d, 0, sizeof d);
		REFUSED(RH_E_INPUT, rh_env_create(&d, &env, &e_)); /* size 0 */
		d.size     = sizeof d;
		d.nthreads = -1;
		REFUSED(RH_E_INPUT, rh_env_create(&d, &env, &e_));
		d.nthreads = 1;
		REFUSED(RH_E_INPUT, rh_env_create(NULL, &env, &e_));
		REFUSED(RH_E_INPUT, rh_env_create(&d, NULL, &e_));
		MUST_(rh_env_create(&d, &env, &e_));
		rh_env_release(env);
		rh_env_release(NULL);
		return;
	}
	if (!strcmp(which, "args_model")) {
		rh_options   *o;
		rh_tables    *t;
		rh_model     *m = NULL;
		rh_model_info info;

		options(&o, 0, 3);
		MUST_(rh_tables_create_from_files(o, fileEnv(), &t, &e_));
		REFUSED(RH_E_INPUT, rh_model_create(NULL, t, fileEnv(), 0, &m, &e_));
		REFUSED(RH_E_INPUT, rh_model_create(o, NULL, fileEnv(), 0, &m, &e_));
		REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 0, NULL, &e_));
		REFUSED(RH_E_INPUT, rh_model_create(o, t, fileEnv(), 4u, &m, &e_)); /* a flag that is not there */
		REFUSED(RH_E_INPUT, rh_tables_create_from_files(NULL, fileEnv(), &t, &e_));
		MUST_(rh_model_create(o, t, fileEnv(), 0, &m, &e_));
		memset(&info, 0, sizeof info);
		REFUSED(RH_E_INPUT, rh_model_info_get(m, &info, &e_)); /* size 0 */
		info.size = sizeof info;
		REFUSED(RH_E_INPUT, rh_model_info_get(NULL, &info, &e_));
		MUST_(rh_model_info_get(m, &info, &e_));
		CHECK(info.nspect > 100 && info.nrays == 3 && info.nactive == 1 && info.flags == 0, "info %d %d %d", info.nspect, info.nrays, info.nactive);
		CHECK(info.mu != NULL && info.wmu != NULL && info.mu[0] > 0.0 && info.mu[0] <= 1.0, "mu");
		{
			double w = 0.0;
			int    k;

			for (k = 0; k < info.nrays; k++) w += info.wmu[k];
			CHECK(fabs(w - 1.0) < 1e-12 || fabs(w - 0.5) < 1e-12, "weights sum to %g", w);
		}
		rh_model_release(m);
		rh_tables_release(t);
		rh_options_destroy(o);
		return;
	}
	if (!strcmp(which, "args_solver")) {
		Column           c;
		rh_atmos        *a;
		rh_solver       *sv   = NULL;
		rh_solve_params  p    = defaults();
		rh_solve_info    info = newInfo();
		rh_synth_request r    = {.size = sizeof r};
		rh_spectrum      sp   = newSpectrum();
		rh_array         v;

		readColumn(&c, "Atmos/FALC_82.atmos");
		setup(&s, 0, 3, 0, NULL);
		a = newAtmos(&c, 1.0);
		REFUSED(RH_E_INPUT, rh_solver_create(NULL, NULL, &sv, &e_));
		REFUSED(RH_E_INPUT, rh_solver_create(s.model, NULL, NULL, &e_));
		sv = newSolver(&s);
		REFUSED(RH_E_INPUT, rh_solver_set_atmos(NULL, a, 0, &e_));
		REFUSED(RH_E_INPUT, rh_solver_set_atmos(sv, NULL, 0, &e_));
		REFUSED(RH_E_INPUT, rh_solver_set_atmos(sv, a, 8u, &e_));
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
		REFUSED(RH_E_INPUT, rh_solver_init(NULL, RH_START_COLD, &e_));
		REFUSED(RH_E_INPUT, rh_solver_init(sv, (rh_start) 5, &e_));
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		REFUSED(RH_E_INPUT, rh_solver_solve(NULL, &p, &info, &e_));
		REFUSED(RH_E_INPUT, rh_solver_solve(sv, NULL, &info, &e_));
		p.size = 4;
		REFUSED(RH_E_INPUT, rh_solver_solve(sv, &p, &info, &e_));
		p            = defaults();
		p.n_max_iter = -1;
		REFUSED(RH_E_INPUT, rh_solver_solve(sv, &p, &info, &e_));
		p            = defaults();
		p.iter_limit = NAN;
		REFUSED(RH_E_INPUT, rh_solver_solve(sv, &p, &info, &e_));
		p.iter_limit = -1.0;
		REFUSED(RH_E_INPUT, rh_solver_solve(sv, &p, &info, &e_));
		p         = defaults();
		info.size = 3;
		REFUSED(RH_E_INPUT, rh_solver_solve(sv, &p, &info, &e_));
		REFUSED(RH_E_INPUT, rh_solver_synthesize(NULL, &r, &sp, &e_));
		REFUSED(RH_E_INPUT, rh_solver_synthesize(sv, NULL, &sp, &e_));
		r.size = 1;
		REFUSED(RH_E_INPUT, rh_solver_synthesize(sv, &r, &sp, &e_));
		r.size  = sizeof r;
		sp.size = 1;
		REFUSED(RH_E_INPUT, rh_solver_synthesize(sv, &r, &sp, &e_));
		REFUSED(RH_E_INPUT, rh_solver_view(NULL, RH_Q_WAVELENGTH, 0, &v, &e_));
		REFUSED(RH_E_INPUT, rh_solver_view(sv, RH_Q_WAVELENGTH, 0, NULL, &e_));
		REFUSED(RH_E_INPUT, rh_solver_view(sv, (rh_quantity) 99, 0, &v, &e_));
		REFUSED(RH_E_INPUT, rh_solver_view(sv, RH_Q_POPULATION, 1, &v, &e_)); /* one active atom */
		REFUSED(RH_E_INPUT, rh_solver_view(sv, RH_Q_POPULATION, -1, &v, &e_));
		REFUSED(RH_E_INPUT, rh_solver_view(sv, RH_Q_J, 3, &v, &e_)); /* only the populations have an index */
		rh_solver_destroy(sv);
		rh_atmos_destroy(a);
		teardown(&s);
		freeColumn(&c);
		return;
	}
}

/* --- Calls in the wrong state: RH_E_STATE, and the solver is usable
	   when the right call follows -- ------------------------------- */

static void testState(const char *which)
{
	Setup            s;
	Column           c;
	rh_atmos        *a;
	rh_solver       *sv;
	rh_solve_params  p    = defaults();
	rh_solve_info    info = newInfo();
	rh_synth_request r    = {.size = sizeof r};
	rh_spectrum      sp   = newSpectrum();
	rh_array         v;

	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, NULL);
	a  = newAtmos(&c, 1.0);
	sv = newSolver(&s);

	if (!strcmp(which, "state_init_without_atmos")) {
		REFUSED(RH_E_STATE, rh_solver_init(sv, RH_START_COLD, &e_));
	} else if (!strcmp(which, "state_solve_without_atmos")) {
		REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_));
		CHECK(info.outcome == RH_OUTCOME_NOT_RUN, "outcome %d", info.outcome);
	} else if (!strcmp(which, "state_solve_without_init")) {
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
		REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_));
		CHECK(info.outcome == RH_OUTCOME_NOT_RUN, "outcome %d", info.outcome);
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_)); /* the refusal left the solver as it was */
		MUST_(rh_solver_solve(sv, &p, &info, &e_));
		CHECK(info.converged, "not converged");
	} else if (!strcmp(which, "state_synthesize_without_init")) {
		REFUSED(RH_E_STATE, rh_solver_synthesize(sv, &r, &sp, &e_));
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
		REFUSED(RH_E_STATE, rh_solver_synthesize(sv, &r, &sp, &e_));
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		MUST_(rh_solver_synthesize(sv, &r, &sp, &e_)); /* a spectrum of the starting state is allowed, and repeats */
		MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
		CHECK(sp.nspect == s.info.nspect && sp.nrays == 3 && sp.I != NULL && sp.lambda != NULL && sp.Q == NULL, "spectrum");
	} else if (!strcmp(which, "state_second_solve")) {
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		MUST_(rh_solver_solve(sv, &p, &info, &e_));
		REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_)); /* Gamma is freed: a solve cannot be resumed */
		CHECK(info.converged, "the info of the solve was lost by the refusal");
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		MUST_(rh_solver_solve(sv, &p, &info, &e_));
	} else if (!strcmp(which, "state_warm_without_kept")) {
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
		REFUSED(RH_E_STATE, rh_solver_init(sv, RH_START_WARM, &e_)); /* nothing kept */
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));               /* the refusal leaves the atmosphere */
	} else if (!strcmp(which, "state_views")) {
		MUST_(rh_solver_view(sv, RH_Q_WAVELENGTH, 0, &v, &e_));
		CHECK(v.ndim == 1 && (int) v.shape[0] == s.info.nspect && v.data[0] > 0.0, "wavelength view");
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_ELECTRON_DENSITY, 0, &v, &e_));
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_POPULATION, 0, &v, &e_));
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_J, 0, &v, &e_));
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_));
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
		MUST_(rh_solver_view(sv, RH_Q_ELECTRON_DENSITY, 0, &v, &e_));
		CHECK(v.ndim == 1 && (int) v.shape[0] == c.ndep, "ne view");
		CHECK(fabs(v.data[40] / c.ne[40] - 1.0) < 1e-12, "ne %g and the descriptor's %g", v.data[40], c.ne[40]);
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_POPULATION, 0, &v, &e_));
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		MUST_(rh_solver_view(sv, RH_Q_POPULATION, 0, &v, &e_));
		CHECK(v.ndim == 2 && v.shape[1] == (size_t) c.ndep && v.shape[0] > 2, "population view %zu x %zu", v.shape[0], v.shape[1]);
		MUST_(rh_solver_view(sv, RH_Q_POPULATION_LTE, 0, &v, &e_));
		MUST_(rh_solver_view(sv, RH_Q_J, 0, &v, &e_));
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_));
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_STOKES_Q, 0, &v, &e_));
		MUST_(rh_solver_synthesize(sv, &r, NULL, &e_));
		MUST_(rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_));
		CHECK(v.ndim == 2 && (int) v.shape[0] == s.info.nspect && v.shape[1] == 3, "I view");
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_STOKES_Q, 0, &v, &e_)); /* no field */
	} else if (!strcmp(which, "state_stale_intensity")) {
		/* the intensity view is that of the last synthesis of the last state: a solve (whatever it ends with, a refused
		   one too) takes it away until the next synthesis */
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
		MUST_(rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_));
		MUST_(rh_solver_solve(sv, &p, &info, &e_));
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_)); /* the solve changed the state */
		MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
		MUST_(rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_));
		REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_)); /* refused: a solve cannot be resumed */
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_));
	} else if (!strcmp(which, "state_failed_solve")) {
		/* a jagged temperature (x2 and x0.5 on alternate points, at least 3000 K, the microturbulence halved): the
		   statistical equilibrium has a negative population, a trial step of the solver that does not hold (RH_E_TRIAL
		   inside, never to the caller); the outcome is FAILED, the status RH_E_NUMERIC, and a synthesis of that state is
		   refused until the solver is initialised again */
		rh_atmos_desc d;
		rh_atmos     *two;
		double       *T = (double *) malloc((size_t) c.ndep * sizeof(double)), *vt = (double *) malloc((size_t) c.ndep * sizeof(double));
		int           k;

		describe(&c, &d);
		for (k = 0; k < c.ndep; k++) {
			T[k] = c.T[k] * ((k % 2) ? 0.5 : 2.0);
			if (T[k] < 3000.0) T[k] = 3000.0;
			vt[k] = 0.5 * c.vturb[k];
		}
		d.T     = T;
		d.vturb = vt;
		MUST_(rh_atmos_create(&d, &two, &e_));
		free(T);
		free(vt);
		MUST_(rh_solver_set_atmos(sv, two, 0, &e_));
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		{
			rh_error  e  = {0};
			rh_status st = rh_solver_solve(sv, &p, &info, &e);

			CHECK(st == RH_E_NUMERIC && e.code == RH_E_NUMERIC, "the failed solve returned %s, record %s", rh_status_name(st), rh_status_name(e.code));
			CHECK(info.outcome == RH_OUTCOME_FAILED, "outcome %d", info.outcome);
			CHECK(strstr(e.message, "negative population") != NULL, "message \"%s\"", e.message);
		}
		REFUSED(RH_E_STATE, rh_solver_synthesize(sv, &r, &sp, &e_));
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_));
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_)); /* the way out: another atmosphere, an init, and it runs */
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		MUST_(rh_solver_solve(sv, &p, &info, &e_));
		CHECK(info.converged, "not converged after the failure");
		MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
		rh_atmos_destroy(two);
	} else if (!strcmp(which, "state_refusals_keep")) {
		/* a refused descriptor or init keeps a solved solver usable (part 1); the info is NOT_RUN after a set */
		rh_atmos_desc d;
		rh_atmos     *b;
		double       *itop = (double *) calloc(4 * 3, sizeof(double));
		rh_array      n0, n1;
		Result        before, after;

		run(sv, a, &info, 0, RH_START_COLD);
		CHECK(info.converged, "first solve");
		copy(sv, &before);
		describe(&c, &d);
		d.itop        = itop;
		d.itop_nspect = 4;
		d.itop_nrays  = 3;
		MUST_(rh_atmos_create(&d, &b, &e_));
		REFUSED(RH_E_INPUT, rh_solver_set_atmos(sv, b, 0, &e_));       /* the sizes of itop are not the model's */
		MUST_(rh_solver_view(sv, RH_Q_ELECTRON_DENSITY, 0, &n0, &e_)); /* the atmosphere is the old one */
		MUST_(rh_solver_view(sv, RH_Q_POPULATION, 0, &n1, &e_));
		MUST_(rh_solver_synthesize(sv, &r, &sp, &e_)); /* and so is the initialized, solved state */
		copy(sv, &after);
		CHECK(before.nn == after.nn && !memcmp(before.n, after.n, before.nn * sizeof(double)), "the populations changed by a refused set_atmos");
		REFUSED(RH_E_STATE, rh_solver_init(sv, RH_START_WARM, &e_)); /* nothing kept */
		freeResult(&before);
		copy(sv, &before);
		CHECK(before.nn == after.nn && !memcmp(before.n, after.n, before.nn * sizeof(double)), "the populations changed by a refused init");
		MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
		REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_)); /* the solve is done, and its info is kept */
		CHECK(info.converged && info.outcome == RH_OUTCOME_CONVERGED, "info after the refusals: outcome %d", info.outcome);
		MUST_(rh_solver_set_atmos(sv, a, 0, &e_));                /* a good set: the solve info is NOT_RUN */
		REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_)); /* no init yet */
		CHECK(info.outcome == RH_OUTCOME_NOT_RUN && !info.converged && info.niter == 0, "info after set_atmos: outcome %d niter %d", info.outcome, info.niter);
		MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
		MUST_(rh_solver_solve(sv, &p, &info, &e_));
		CHECK(info.converged, "solve after the refusals");
		freeResult(&before);
		freeResult(&after);
		rh_atmos_destroy(b);
		free(itop);
	} else if (!strcmp(which, "state_itop_size")) {
		rh_atmos_desc d;
		rh_atmos     *b;
		double       *itop = (double *) calloc(4 * 3, sizeof(double));

		describe(&c, &d);
		d.itop        = itop;
		d.itop_nspect = 4;
		d.itop_nrays  = 3;
		MUST_(rh_atmos_create(&d, &b, &e_)); /* what the model needs is checked at the set */
		REFUSED(RH_E_INPUT, rh_solver_set_atmos(sv, b, 0, &e_));
		rh_atmos_destroy(b);
		free(itop);
		REFUSED(RH_E_STATE, rh_solver_init(sv, RH_START_COLD, &e_)); /* (a first set that is refused leaves no atmosphere) */
	} else if (!strcmp(which, "state_moving_atmosphere")) {
		rh_atmos_desc d;
		rh_atmos     *b;
		double       *vel = (double *) calloc((size_t) c.ndep, sizeof(double));
		int           k;

		for (k = 0; k < c.ndep; k++) vel[k] = 5.0e3;
		describe(&c, &d);
		d.vel = vel;
		MUST_(rh_atmos_create(&d, &b, &e_));
		REFUSED(RH_E_DATA, rh_solver_set_atmos(sv, b, 0, &e_)); /* the model was not built for velocities */
		rh_atmos_destroy(b);
		free(vel);
	} else if (!strcmp(which, "state_polarized_atmosphere")) {
		rh_atmos_desc d;
		rh_atmos     *b;
		double       *B = (double *) calloc((size_t) c.ndep, sizeof(double));
		int           k;

		for (k = 0; k < c.ndep; k++) B[k] = 0.05;
		describe(&c, &d);
		d.B     = B;
		d.gamma = c.vel;
		d.chi   = c.vel;
		MUST_(rh_atmos_create(&d, &b, &e_));
		REFUSED(RH_E_DATA, rh_solver_set_atmos(sv, b, 0, &e_));
		rh_atmos_destroy(b);
		free(B);
	} else {
		fprintf(stderr, "FAIL: no test %s\n", which);
		failures++;
	}
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	freeColumn(&c);
}
/* ------- end ---------------------------- states.c --------------- */

/* ------- begin -------------------------- checkpoint.c ----------- */

/* --- Checkpoint and restart (Q-112): a solve that stopped is saved to
	   memory, restored in a new solver and continued; the continuation
	   is bit for bit the solve that did not stop (same thread count) -- */

typedef struct Blob {
	unsigned char *p;
	size_t         n, cap, pos, failAt; /* failAt: the write function fails beyond this many bytes (0: never) */
} Blob;

static int blobWrite(void *user, const void *buf, size_t n)
{
	Blob *b = (Blob *) user;

	if (b->failAt > 0 && b->n + n > b->failAt) return 1;
	if (b->n + n > b->cap) {
		b->cap = 2 * (b->n + n);
		b->p   = (unsigned char *) realloc(b->p, b->cap);
	}
	memcpy(b->p + b->n, buf, n);
	b->n += n;
	return 0;
}

static int blobRead(void *user, void *buf, size_t n)
{
	Blob *b = (Blob *) user;

	if (b->pos + n > b->n) return 1;
	memcpy(buf, b->p + b->pos, n);
	b->pos += n;
	return 0;
}

static void blobFree(Blob *b)
{
	free(b->p);
	memset(b, 0, sizeof *b);
}

/* --- The stop poll: stop at the k-th boundary, or now at the k-th
	   point of the other kinds (0: never) -- ---------------------- */

typedef struct Ck {
	int boundary, between, sweep, stopB, stopG, stopS, off, warnings;
} Ck;

static rh_stop_request ckPoll(void *data, rh_stop_point where)
{
	Ck *k = (Ck *) data;

	if (k->off) return RH_RUN;
	if (where == RH_STOP_BOUNDARY) return (++k->boundary == k->stopB) ? RH_STOP_AT_BOUNDARY : RH_RUN;
	if (where == RH_STOP_BETWEEN_G) return (++k->between == k->stopG) ? RH_STOP_NOW : RH_RUN;
	return (++k->sweep == k->stopS) ? RH_STOP_NOW : RH_RUN;
}

static void ckLog(void *data, int level, const char *tag, const char *fragment)
{
	Ck *k = (Ck *) data;

	(void) tag;
	(void) fragment;
	if (level == RH_LOG_WARNING && tag != NULL && !strcmp(tag, "rhSolverRestore")) k->warnings++; /* the warnings of the restore only */
}

static int      ckRays  = 3; /* the rays of the model of ckOpen */
static unsigned ckFlags = 0; /* the flags of the model of ckOpen */

typedef struct CkEnv {
	Setup     s;
	Ck        ck;
	Column    c;
	rh_atmos *a;
} CkEnv;

static rh_atmos *ckRamp(const Column *c, double amplitude)
{
	rh_atmos_desc d;
	rh_atmos     *a;
	double       *vel = (double *) malloc((size_t) c->ndep * sizeof(double));
	int           k;

	describe(c, &d);
	for (k = 0; k < c->ndep; k++) vel[k] = amplitude * (double) k / (double) c->ndep;
	d.vel = vel;
	MUST_(rh_atmos_create(&d, &a, &e_));
	free(vel);
	return a;
}

static void ckOpen(CkEnv *E, int threads, int prd)
{
	rh_env_desc ed;

	memset(E, 0, sizeof *E);
	memset(&ed, 0, sizeof ed);
	ed.size      = sizeof ed;
	ed.nthreads  = threads;
	ed.log       = ckLog;
	ed.log_data  = &E->ck;
	ed.stop      = ckPoll;
	ed.stop_data = &E->ck;
	optThreads   = threads;
	readColumn(&E->c, "Atmos/FALC_82.atmos");
	setup(&E->s, prd, ckRays, ckFlags, &ed);
	E->a       = (ckFlags & RH_MODEL_MOVING) ? ckRamp(&E->c, 4.0e3) : newAtmos(&E->c, 1.0);
	E->ck.off  = 1;
	optThreads = 1;
}

static void ckClose(CkEnv *E)
{
	rh_atmos_destroy(E->a);
	teardown(&E->s);
	freeColumn(&E->c);
}

static void ckStops(CkEnv *E, int b, int g, int s)
{
	Ck *k = &E->ck;

	k->boundary = k->between = k->sweep = 0;
	k->stopB                            = b;
	k->stopG                            = g;
	k->stopS                            = s;
	k->off                              = (b == 0 && g == 0 && s == 0);
}

typedef struct CkOut {
	double       *n, *J;
	size_t        nn, nJ;
	rh_solve_info info;
} CkOut;

static void ckGrab(rh_solver *sv, CkOut *o, const rh_solve_info *info)
{
	rh_array n, J;

	MUST_(rh_solver_view(sv, RH_Q_POPULATION, 0, &n, &e_));
	MUST_(rh_solver_view(sv, RH_Q_J, 0, &J, &e_));
	o->nn = n.shape[0] * n.shape[1];
	o->nJ = J.shape[0] * J.shape[1];
	o->n  = (double *) malloc(o->nn * sizeof(double));
	o->J  = (double *) malloc(o->nJ * sizeof(double));
	memcpy(o->n, n.data, o->nn * sizeof(double));
	memcpy(o->J, J.data, o->nJ * sizeof(double));
	o->info = *info;
}

static void ckFree(CkOut *o)
{
	free(o->n);
	free(o->J);
}

static int ckSame(const CkOut *a, const CkOut *b)
{
	return a->nn == b->nn && a->nJ == b->nJ && !memcmp(a->n, b->n, a->nn * sizeof(double)) && !memcmp(a->J, b->J, a->nJ * sizeof(double)) &&
		   a->info.niter == b->info.niter && a->info.outcome == b->info.outcome;
}

/* --- A solve from a cold start, to its end or to a stop; returns the
	   status of rh_solver_solve -- --------------------------------- */

static rh_status ckSolve(CkEnv *E, rh_solver **svp, CkOut *o)
{
	rh_solve_params p    = defaults();
	rh_solve_info   info = newInfo();
	rh_error        e;
	rh_status       st;

	*svp = newSolver(&E->s);
	MUST_(rh_solver_set_atmos(*svp, E->a, 0, &e_));
	MUST_(rh_solver_init(*svp, RH_START_COLD, &e_));
	st = rh_solver_solve(*svp, &p, &info, &e);
	if (o != NULL) ckGrab(*svp, o, &info);
	return st;
}

/* --- Restore blob in a new solver of the env and solve on -- ----- */

static rh_status ckResume(CkEnv *E, const Blob *blob, CkOut *o, const rh_atmos *a, rh_error *err)
{
	rh_solve_params p    = defaults();
	rh_solve_info   info = newInfo();
	rh_solver      *sv   = newSolver(&E->s);
	Blob            rd   = *blob;
	rh_status       st;

	rd.pos = 0;
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	st = rh_solver_restore(sv, blobRead, &rd, err);
	if (st == RH_OK) {
		MUST_(rh_solver_solve(sv, &p, &info, &e_));
		if (o != NULL) ckGrab(sv, o, &info);
	}
	rh_solver_destroy(sv);
	return st;
}

static void ckSetMethod(const char *method, const char *errLimit)
{
	optMethod   = method;
	optErrLimit = errLimit;
}

/* --- One case: the straight solve, then the solve stopped at (b, g, s),
	   saved, restored in a new solver and continued. Returns the blob
	   of the stop for the caller (or frees it) -- ------------------- */

static void ckCase(CkEnv *E, const char *label, int b, int g, int s, const CkOut *straight, Blob *keep)
{
	rh_solver *sv;
	CkOut      cont;
	Blob       bl = {0}, bl2 = {0};
	rh_error   e;
	rh_status  st;

	ckStops(E, b, g, s);
	st = ckSolve(E, &sv, NULL);
	CHECK(st == ((b > 0) ? RH_OK : RH_E_STOPPED), "%s: the stopped solve returned %s", label, rh_status_name(st));
	MUST_(rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &bl, &e_));
	MUST_(rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &bl2, &e_));
	CHECK(bl.n == bl2.n && !memcmp(bl.p, bl2.p, bl.n), "%s: two saves of one state differ", label);
	rh_solver_destroy(sv);
	E->ck.off = 1;
	memset(&e, 0, sizeof e);
	E->ck.warnings = 0;
	st             = ckResume(E, &bl, &cont, E->a, &e);
	CHECK(st == RH_OK, "%s: restore returned %s (%s)", label, rh_status_name(st), e.message);
	CHECK(E->ck.warnings == 0, "%s: %d warnings at a restore at the thread count of the save", label, E->ck.warnings);
	if (st == RH_OK) CHECK(ckSame(straight, &cont), "%s: the continuation is not bit for bit the straight solve (niter %d vs %d)", label, cont.info.niter, straight->info.niter);
	/* the restore goes on: the continuation does less work than the straight solve (it is not a start from scratch) */
	if (st == RH_OK) CHECK(cont.info.n_sweeps < straight->info.n_sweeps, "%s: the continuation took %ld sweeps, the straight solve %ld", label, cont.info.n_sweeps, straight->info.n_sweeps);
	if (st == RH_OK) ckFree(&cont);
	blobFree(&bl2);
	if (keep != NULL)
		*keep = bl;
	else
		blobFree(&bl);
}

static void testCheckpoint(const char *which)
{
	CkEnv       E;
	CkOut       straight;
	rh_solver  *sv;
	char        label[128];
	int         k, niter;
	const char *method = NULL, *errLimit = NULL;
	int         threads = 1, prd = 3;

	if (!strcmp(which, "ckpt_newton"))
		method = "newton_krylov";
	else if (!strcmp(which, "ckpt_fixed"))
		method = "fixed_point";
	else if (!strcmp(which, "ckpt_errlimit"))
		errLimit = "0.01";
	else if (!strcmp(which, "ckpt_t2"))
		threads = 2;
	else if (!strcmp(which, "ckpt_t4"))
		threads = 4;
	else if (!strcmp(which, "ckpt_crd"))
		prd = 0;
	else if (!strcmp(which, "ckpt_ring")) /* a ring of two pairs: full and wrapping from the fourth iteration on */
		optAnderson = "depth = 2";
	else if (!strcmp(which, "ckpt_reject")) /* a strict safeguard: trials are rejected and the history restarts, a stop falls after a rejected trial */
		optAnderson = "depth = 3\nsafeguard = 0.01\ndelay = 0";
	else if (!strcmp(which, "ckpt_dropped")) /* a low condition limit: pairs are dropped from the history */
		optAnderson = "cond_max = 10.0";
	else if (!strcmp(which, "ckpt_relative")) /* relative variables (the scales are in the blob), a ring that fills */
		optAnderson = "variables = \"relative\"\ndepth = 3";
	else if (!strcmp(which, "ckpt_per_block")) /* the coefficients of each block */
		optAnderson = "coefficients = \"per_block\"\nvariables = \"relative\"\ndepth = 3";
	else if (!strcmp(which, "ckpt_bg")) { /* the angle-dependent PRD with the linear formal solution iterates the background scattering */
		optAngle  = "approximate";
		optSource = "linear";
	} else if (!strcmp(which, "ckpt_bg_newton")) {
		optAngle  = "approximate";
		optSource = "linear";
		method    = "newton_krylov";
	}
	ckSetMethod(method, errLimit);
	ckOpen(&E, threads, prd);
	{
		rh_status st = ckSolve(&E, &sv, &straight);

		CHECK(st == RH_OK, "the straight solve returned %s", rh_status_name(st));
		REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &(Blob) {0}, &e_));
		rh_solver_destroy(sv);
	}
	niter = straight.info.niter;
	fprintf(stderr, "%s: the straight solve takes %d iterations (%s)\n", which, niter, straight.info.converged ? "converged" : "limit");
	CHECK(niter >= 4, "a solve of %d iterations is too short for the test", niter);
	/* every boundary; a stop at a boundary and a stop now in the next sweep and between G (equal blobs below) */
	for (k = 1; k < niter; k++) {
		snprintf(label, sizeof label, "%s: boundary %d", which, k);
		ckCase(&E, label, k, 0, 0, &straight, NULL);
	}
	snprintf(label, sizeof label, "%s: now (between G) 3", which);
	ckCase(&E, label, 0, 3, 0, &straight, NULL);
	snprintf(label, sizeof label, "%s: now (in a sweep) 40", which);
	ckCase(&E, label, 0, 0, 40, &straight, NULL);
	ckFree(&straight);
	ckClose(&E);
	ckSetMethod(NULL, NULL);
	optAngle    = "averaged";
	optSource   = "bezier3";
	optAnderson = NULL;
}

/* --- A stop now and a stop at the boundary before it leave the same
	   checkpoint, byte for byte -- ----------------------------------- */

static void testCheckpointNow(const char *which)
{
	static const char *const methods[] = {"anderson", "newton_krylov", "fixed_point"};
	CkEnv                    E;
	int                      m, v;

	(void) which;
	for (v = 0; v < 2; v++) {
		optAngle  = v ? "approximate" : "averaged";
		optSource = v ? "linear" : "bezier3";
		for (m = 0; m < 3; m++) {
			rh_solver *sv;
			Blob       a = {0}, b = {0};
			int        k;
			rh_status  st;

			ckSetMethod(methods[m], NULL);
			ckOpen(&E, 1, 3);
			/* the third boundary: the state after three iterations */
			ckStops(&E, 3, 0, 0);
			st = ckSolve(&E, &sv, NULL);
			CHECK(st == RH_OK, "%s: boundary stop returned %s", methods[m], rh_status_name(st));
			MUST_(rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &a, &e_));
			rh_solver_destroy(sv);
			/* a stop now at the 20th evaluation of G or the 300th point of a sweep, wherever it falls: the blob is that of
			   the last boundary passed, which is the state after the stop count's iteration; find the count of boundaries
			   passed by saving, and compare with the boundary stop at that count */
			for (k = 0; k < 3; k++) {
				static const int sweeps[3] = {100, 700, 1500};
				int              passed;
				Blob             c = {0};

				ckStops(&E, 0, 0, sweeps[k]);
				st = ckSolve(&E, &sv, NULL);
				CHECK(st == RH_E_STOPPED, "%s: stop now returned %s", methods[m], rh_status_name(st));
				MUST_(rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &c, &e_));
				passed = E.ck.boundary;
				rh_solver_destroy(sv);
				ckStops(&E, passed, 0, 0);
				st = ckSolve(&E, &sv, NULL);
				if (passed == 0)
					CHECK(st == RH_OK || st == RH_E_STOPPED, "%s: %s", methods[m], rh_status_name(st));
				else {
					CHECK(st == RH_OK, "%s: boundary stop %d returned %s", methods[m], passed, rh_status_name(st));
					MUST_(rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &b, &e_));
					CHECK(b.n == c.n && !memcmp(b.p, c.p, b.n), "%s (%s, %s): the checkpoint of a stop now at sweep point %d differs from that of the boundary %d (%zu, %zu bytes)", methods[m],
						  optAngle, optSource, sweeps[k], passed, c.n, b.n);
				}
				rh_solver_destroy(sv);
				blobFree(&b);
				blobFree(&c);
			}
			blobFree(&a);
			ckClose(&E);
		}
	}
	ckSetMethod(NULL, NULL);
	optAngle  = "averaged";
	optSource = "bezier3";
}
/* --- A solve stopped at the third boundary, saved; the blob for the tests below -- */

static void ckBlobOf(CkEnv *E, Blob *b)
{
	rh_solver *sv;
	rh_status  st;

	ckStops(E, 3, 0, 0);
	st = ckSolve(E, &sv, NULL);
	CHECK(st == RH_OK, "the stopped solve returned %s", rh_status_name(st));
	MUST_(rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, b, &e_));
	rh_solver_destroy(sv);
	E->ck.off = 1;
}

static void testCheckpointRefuse(void)
{
	CkEnv           E;
	rh_solver      *sv;
	rh_solve_info   info = newInfo();
	rh_solve_params p    = defaults();
	Blob            b = {0}, junk = {0};
	rh_status       st;

	/* --- calls out of order: no atmosphere, no solve, a solve that ended -- */

	ckOpen(&E, 1, 3);
	sv = newSolver(&E.s);
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &b, &e_));
	REFUSED(RH_E_STATE, rh_solver_restore(sv, blobRead, &junk, &e_));
	REFUSED(RH_E_INPUT, rh_solver_save(NULL, RH_CHECKPOINT_EXACT, blobWrite, &b, &e_));
	REFUSED(RH_E_INPUT, rh_solver_restore(NULL, blobRead, &junk, &e_));
	MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
	REFUSED(RH_E_INPUT, rh_solver_save(sv, RH_CHECKPOINT_EXACT, NULL, &b, &e_));
	REFUSED(RH_E_INPUT, rh_solver_save(sv, (rh_checkpoint_level) 7, blobWrite, &b, &e_));
	REFUSED(RH_E_INPUT, rh_solver_restore(sv, NULL, &junk, &e_));
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &b, &e_)); /* not initialised */
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &b, &e_)); /* initialised, no solve */
	MUST_(rh_solver_solve(sv, &p, &info, &e_));
	CHECK(info.converged, "no convergence");
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &b, &e_)); /* converged */
	rh_solver_destroy(sv);
	CHECK(b.n == 0, "%zu bytes written by refused saves", b.n);

	/* --- a solve that reached its iteration limit -- */

	sv = newSolver(&E.s);
	MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	p.n_max_iter = 2;
	MUST_(rh_solver_solve(sv, &p, &info, &e_));
	CHECK(info.outcome == RH_OUTCOME_LIMIT, "outcome %d", info.outcome);
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &b, &e_));
	/* a stopped solve, then init again: nothing to save */
	rh_solver_destroy(sv);
	ckBlobOf(&E, &b);
	CHECK(b.n > 100, "a blob of %zu bytes", b.n);
	sv = newSolver(&E.s);
	MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
	MUST_(rh_solver_restore(sv, blobRead, &(Blob) {b.p, b.n, b.n, 0, 0}, &e_));
	MUST_(rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &junk, &e_)); /* a restored solver can be saved again: the same blob */
	CHECK(junk.n == b.n && !memcmp(junk.p, b.p, b.n), "the blob saved again after a restore differs (%zu, %zu bytes)", junk.n, b.n);
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &b, &e_));
	rh_solver_destroy(sv);
	blobFree(&b);
	blobFree(&junk);
	ckClose(&E);

	/* --- the solvers and options that cannot be saved: RH_E_INPUT, saying which -- */

	{
		static const struct {
			const char *method, *angle;
			int         iter;
		} bad[] = {{"ng", "averaged", 25}, {"anderson", "full", 2}};
		int n;

		for (n = 0; n < 2; n++) {
			rh_error err;

			optMethod = bad[n].method;
			optAngle  = bad[n].angle;
			optIter   = bad[n].iter;
			ckOpen(&E, 1, 3);
			ckStops(&E, 1, 0, 0);
			st = ckSolve(&E, &sv, NULL);
			CHECK(st == RH_OK, "%s/%s: the stopped solve returned %s", bad[n].method, bad[n].angle, rh_status_name(st));
			memset(&err, 0, sizeof err);
			st = rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &b, &err);
			CHECK(st == RH_E_INPUT && strstr(err.message, n == 0 ? "ng" : "prd.angle_dependence") != NULL, "%s/%s: save returned %s (%s)", bad[n].method, bad[n].angle, rh_status_name(st), err.message);
			memset(&err, 0, sizeof err);
			st = rh_solver_restore(sv, blobRead, &junk, &err);
			CHECK(st == RH_E_INPUT, "%s/%s: restore returned %s (%s)", bad[n].method, bad[n].angle, rh_status_name(st), err.message);
			CHECK(b.n == 0, "%s/%s: %zu bytes written by a refused save", bad[n].method, bad[n].angle, b.n);
			rh_solver_destroy(sv);
			ckClose(&E);
		}
		optMethod = NULL;
		optAngle  = "averaged";
		optIter   = 25;
	}
}

/* --- Blobs that are damaged, cut short or of another run -- ------- */

static void testCheckpointCorrupt(void)
{
	CkEnv           E;
	Blob            good = {0}, b = {0};
	rh_solver      *sv;
	rh_solve_params p    = defaults();
	rh_solve_info   info = newInfo();
	size_t          n, cuts[10], flips[14];
	size_t          i;
	rh_error        err;
	rh_status       st;

	ckOpen(&E, 1, 3);
	ckBlobOf(&E, &good);
	n = good.n;
	CHECK(n > 1000, "a blob of %zu bytes", n);

	/* the write callback that fails */
	{
		Blob w = {0};

		w.failAt = n / 2;
		sv       = newSolver(&E.s);
		MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
		MUST_(rh_solver_restore(sv, blobRead, &(Blob) {good.p, good.n, 0, 0, 0}, &e_));
		REFUSED(RH_E_DATA, rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &w, &e_));
		rh_solver_destroy(sv);
		blobFree(&w);
	}

	cuts[0] = 0, cuts[1] = 1, cuts[2] = 19, cuts[3] = 20, cuts[4] = 100, cuts[5] = 250, cuts[6] = n / 2, cuts[7] = n - 100, cuts[8] = n - 8, cuts[9] = n - 1;
	for (i = 0; i < 10; i++) {
		Blob cut = good;

		cut.n   = cuts[i];
		cut.pos = 0;
		sv      = newSolver(&E.s);
		MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
		REFUSED(RH_E_DATA, rh_solver_restore(sv, blobRead, &cut, &e_));
		/* a refused restore leaves the solver not initialised */
		REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_));
		if (i == 0) { /* and it can be initialised and solved */
			MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
			MUST_(rh_solver_solve(sv, &p, &info, &e_));
			CHECK(info.converged, "no convergence after a refused restore");
		}
		rh_solver_destroy(sv);
	}
	/* one byte of the head, the header, the middle, the checksum changed */
	flips[0] = 0, flips[1] = 4, flips[2] = 8, flips[3] = 12, flips[4] = 16, flips[5] = 20, flips[6] = 28, flips[7] = 36, flips[8] = 60, flips[9] = 300, flips[10] = n / 2, flips[11] = n - 100,
	flips[12] = n - 9, flips[13] = n - 1;
	for (i = 0; i < 14; i++) {
		Blob bad = good;

		bad.p = (unsigned char *) malloc(n);
		memcpy(bad.p, good.p, n);
		bad.p[flips[i]] ^= 0x55;
		bad.pos = 0;
		sv      = newSolver(&E.s);
		MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
		memset(&err, 0, sizeof err);
		st = rh_solver_restore(sv, blobRead, &bad, &err);
		CHECK(st == RH_E_DATA && err.message[0] != '\0', "byte %zu changed: restore returned %s (%s)", flips[i], rh_status_name(st), err.message);
		rh_solver_destroy(sv);
		free(bad.p);
	}
	/* the good blob is as good as ever */
	{
		CkOut o;

		st = ckResume(&E, &good, &o, E.a, &err);
		CHECK(st == RH_OK, "the good blob returned %s", rh_status_name(st));
		if (st == RH_OK) ckFree(&o);
	}
	(void) b;
	blobFree(&good);
	ckClose(&E);
}

/* --- Blobs of another run: the atmosphere, its velocities, the
	   wavelength grid, the solver; another thread count warns -- --- */

/* --- The compact level (Q-115): populations, rho and ne; the restore makes one scattering pass and a fresh solve.
	   For each solver, a solve stopped at a boundary, saved at both levels, the compact blob restored in a new
	   solver: it converges, to the populations of the straight solve within a few times the iteration limit (the
	   two are converged to the limit, not equal), in a few more iterations than the straight solve had left; the
	   blob is smaller -- -------------------------------------------------------------------------------- */

static double ckMaxRel(const double *a, const double *b, size_t n)
{
	double m = 0.0;
	size_t i;

	for (i = 0; i < n; i++) {
		double r = fabs(a[i] - b[i]) / fmax(fabs(a[i]), 1.0e-300);

		if (r > m) m = r;
	}
	return m;
}

static void testCheckpointCompact(const char *which)
{
	CkEnv       E;
	CkOut       straight;
	rh_solver  *sv;
	char        label[128];
	const char *method = NULL, *limit = "1.0e-4";
	int         k, niter, stops[2];

	if (!strcmp(which, "ckpt_compact_newton"))
		method = "newton_krylov";
	else if (!strcmp(which, "ckpt_compact_fixed")) {
		method  = "fixed_point";
		limit   = "1.0e-2";
		optIter = 80;
	} else if (!strcmp(which, "ckpt_compact_ne")) /* ne is in the state (solve_ne = iteration) */
		optSolveNe = "iteration";
	optIterLimit = limit;
	ckSetMethod(method, NULL);
	ckOpen(&E, 1, 3);
	{
		rh_status st = ckSolve(&E, &sv, &straight);

		CHECK(st == RH_OK, "the straight solve returned %s", rh_status_name(st));
		rh_solver_destroy(sv);
	}
	niter = straight.info.niter;
	fprintf(stderr, "%s: the straight solve takes %d iterations (%s), iter_limit %s\n", which, niter, straight.info.converged ? "converged" : "limit", limit);
	CHECK(straight.info.converged && niter >= 6, "a solve of %d iterations (converged %d) is too short for the test", niter, straight.info.converged);
	stops[0] = 2;
	stops[1] = niter / 2;
	for (k = 0; k < 2; k++) {
		Blob      ex = {0}, cp = {0};
		CkOut     cont;
		rh_error  e;
		rh_status st;
		double    dn, dJ, tol = 10.0 * atof(limit);

		snprintf(label, sizeof label, "%s: boundary %d", which, stops[k]);
		ckStops(&E, stops[k], 0, 0);
		st = ckSolve(&E, &sv, NULL);
		CHECK(st == RH_OK, "%s: the stopped solve returned %s", label, rh_status_name(st));
		MUST_(rh_solver_save(sv, RH_CHECKPOINT_EXACT, blobWrite, &ex, &e_));
		MUST_(rh_solver_save(sv, RH_CHECKPOINT_COMPACT, blobWrite, &cp, &e_));
		CHECK(cp.n < ex.n, "%s: the compact blob has %zu bytes, the exact one %zu", label, cp.n, ex.n);
		rh_solver_destroy(sv);
		E.ck.off = 1;
		memset(&e, 0, sizeof e);
		E.ck.warnings = 0;
		st            = ckResume(&E, &cp, &cont, E.a, &e);
		CHECK(st == RH_OK, "%s: the compact restore returned %s (%s)", label, rh_status_name(st), e.message);
		if (st == RH_OK) {
			dn = ckMaxRel(straight.n, cont.n, straight.nn);
			dJ = ckMaxRel(straight.J, cont.J, straight.nJ);
			fprintf(stderr, "%s: exact %zu bytes, compact %zu; compact restore converged=%d in %d iterations (straight %d); max rel diff of n %.2e, of J %.2e\n", label, ex.n, cp.n, cont.info.converged,
					cont.info.niter, niter, dn, dJ);
			CHECK(cont.info.converged, "%s: the continuation did not converge (niter %d)", label, cont.info.niter);
			CHECK(dn < tol && dJ < tol, "%s: populations differ by %.2e and J by %.2e from the straight solve (tolerance %.1e = 10 x iter_limit)", label, dn, dJ, tol);
			CHECK(cont.info.niter <= niter - stops[k] + 6, "%s: the compact restart took %d iterations, the straight solve had %d left", label, cont.info.niter, niter - stops[k]);
			ckFree(&cont);
		}
		/* a restored compact solver has no stopped solve to save (it is fresh): RH_E_STATE, until it has solved and stopped */
		{
			rh_solver *s2   = newSolver(&E.s);
			Blob       junk = {0};

			MUST_(rh_solver_set_atmos(s2, E.a, 0, &e_));
			MUST_(rh_solver_restore(s2, blobRead, &(Blob) {cp.p, cp.n, cp.n, 0, 0}, &e_));
			REFUSED(RH_E_STATE, rh_solver_save(s2, RH_CHECKPOINT_COMPACT, blobWrite, &junk, &e_));
			rh_solver_destroy(s2);
		}
		blobFree(&ex);
		blobFree(&cp);
	}
	ckFree(&straight);
	ckClose(&E);
	ckSetMethod(NULL, NULL);
	optIterLimit = "0.01";
	optSolveNe   = NULL;
	optIter      = 25;
}

/* --- What is refused at the compact level, as at the exact one -- */

static void testCheckpointCompactRefuse(void)
{
	CkEnv           E;
	rh_solver      *sv;
	rh_solve_info   info = newInfo();
	rh_solve_params p    = defaults();
	Blob            b = {0}, good = {0};
	rh_status       st;
	rh_error        err;
	size_t          n, i, cuts[8], flips[14];
	CkOut           o;

	ckOpen(&E, 1, 3);
	sv = newSolver(&E.s);
	MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_COMPACT, blobWrite, &b, &e_)); /* not initialised */
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_COMPACT, blobWrite, &b, &e_)); /* no solve */
	MUST_(rh_solver_solve(sv, &p, &info, &e_));
	REFUSED(RH_E_STATE, rh_solver_save(sv, RH_CHECKPOINT_COMPACT, blobWrite, &b, &e_)); /* converged */
	REFUSED(RH_E_INPUT, rh_solver_save(sv, RH_CHECKPOINT_COMPACT, NULL, &b, &e_));
	REFUSED(RH_E_INPUT, rh_solver_save(NULL, RH_CHECKPOINT_COMPACT, blobWrite, &b, &e_));
	rh_solver_destroy(sv);
	CHECK(b.n == 0, "%zu bytes written by refused saves", b.n);

	/* the blob: damaged, cut, of another atmosphere, of another solver, a failing write */
	ckBlobOf(&E, &good); /* (exact) */
	blobFree(&good);
	ckStops(&E, 3, 0, 0);
	st = ckSolve(&E, &sv, NULL);
	CHECK(st == RH_OK, "the stopped solve returned %s", rh_status_name(st));
	{
		Blob w = {0};

		w.failAt = 100;
		REFUSED(RH_E_DATA, rh_solver_save(sv, RH_CHECKPOINT_COMPACT, blobWrite, &w, &e_));
		blobFree(&w);
	}
	MUST_(rh_solver_save(sv, RH_CHECKPOINT_COMPACT, blobWrite, &good, &e_));
	rh_solver_destroy(sv);
	E.ck.off = 1;
	n        = good.n;
	CHECK(n > 1000, "a compact blob of %zu bytes", n);
	cuts[0] = 0, cuts[1] = 1, cuts[2] = 19, cuts[3] = 20, cuts[4] = 250, cuts[5] = n / 2, cuts[6] = n - 8, cuts[7] = n - 1;
	for (i = 0; i < 8; i++) {
		Blob cut = good;

		cut.n   = cuts[i];
		cut.pos = 0;
		sv      = newSolver(&E.s);
		MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
		REFUSED(RH_E_DATA, rh_solver_restore(sv, blobRead, &cut, &e_));
		REFUSED(RH_E_STATE, rh_solver_solve(sv, &p, &info, &e_)); /* a refused restore leaves the solver not initialised */
		rh_solver_destroy(sv);
	}
	flips[0] = 0, flips[1] = 4, flips[2] = 8, flips[3] = 12, flips[4] = 16, flips[5] = 20, flips[6] = 28, flips[7] = 36, flips[8] = 60, flips[9] = 300, flips[10] = n / 2, flips[11] = n - 100,
	flips[12] = n - 9, flips[13] = n - 1;
	for (i = 0; i < 14; i++) {
		Blob bad = good;

		bad.p = (unsigned char *) malloc(n);
		memcpy(bad.p, good.p, n);
		bad.p[flips[i]] ^= 0x55;
		bad.pos = 0;
		sv      = newSolver(&E.s);
		MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
		memset(&err, 0, sizeof err);
		st = rh_solver_restore(sv, blobRead, &bad, &err);
		CHECK(st == RH_E_DATA && err.message[0] != '\0', "byte %zu changed: restore returned %s (%s)", flips[i], rh_status_name(st), err.message);
		rh_solver_destroy(sv);
		free(bad.p);
	}
	{
		rh_atmos *warmer = newAtmos(&E.c, 1.01);

		memset(&err, 0, sizeof err);
		st = ckResume(&E, &good, &o, warmer, &err);
		CHECK(st == RH_E_DATA && strstr(err.message, "atmosphere") != NULL, "another atmosphere: %s (%s)", rh_status_name(st), err.message);
		rh_atmos_destroy(warmer);
	}
	st = ckResume(&E, &good, &o, E.a, &err);
	CHECK(st == RH_OK, "the good compact blob returned %s", rh_status_name(st));
	if (st == RH_OK) ckFree(&o);
	ckClose(&E);

	/* another solver than the saver's: refused by the header (RH_E_DATA) */
	ckSetMethod("newton_krylov", NULL);
	ckOpen(&E, 1, 3);
	memset(&err, 0, sizeof err);
	st = ckResume(&E, &good, &o, E.a, &err);
	CHECK(st == RH_E_DATA && strstr(err.message, "solver") != NULL, "another solver: %s (%s)", rh_status_name(st), err.message);
	ckClose(&E);
	ckSetMethod(NULL, NULL);
	blobFree(&good);

	/* NG and the angle-dependent PRD cannot be saved at either level */
	{
		static const struct {
			const char *method, *angle;
			int         iter;
		} bad[] = {{"ng", "averaged", 25}, {"anderson", "full", 2}};
		int m;

		for (m = 0; m < 2; m++) {
			optMethod = bad[m].method;
			optAngle  = bad[m].angle;
			optIter   = bad[m].iter;
			ckOpen(&E, 1, 3);
			ckStops(&E, 1, 0, 0);
			st = ckSolve(&E, &sv, NULL);
			CHECK(st == RH_OK, "%s/%s: the stopped solve returned %s", bad[m].method, bad[m].angle, rh_status_name(st));
			memset(&err, 0, sizeof err);
			st = rh_solver_save(sv, RH_CHECKPOINT_COMPACT, blobWrite, &b, &err);
			CHECK(st == RH_E_INPUT && strstr(err.message, m == 0 ? "ng" : "prd.angle_dependence") != NULL, "%s/%s: save returned %s (%s)", bad[m].method, bad[m].angle, rh_status_name(st), err.message);
			CHECK(b.n == 0, "%s/%s: %zu bytes written by a refused save", bad[m].method, bad[m].angle, b.n);
			rh_solver_destroy(sv);
			ckClose(&E);
		}
		optMethod = NULL;
		optAngle  = "averaged";
		optIter   = 25;
	}
}

static void testCheckpointIdentity(void)
{
	CkEnv     E;
	Blob      good = {0};
	rh_error  err;
	rh_status st;
	CkOut     o;

	ckOpen(&E, 1, 3);
	ckBlobOf(&E, &good);

	/* another temperature, another velocity */
	{
		rh_atmos *warmer = newAtmos(&E.c, 1.01);

		memset(&err, 0, sizeof err);
		st = ckResume(&E, &good, &o, warmer, &err);
		CHECK(st == RH_E_DATA && strstr(err.message, "atmosphere") != NULL, "another atmosphere: %s (%s)", rh_status_name(st), err.message);
		rh_atmos_destroy(warmer);
	}
	ckClose(&E);

	/* another velocity: a moving model, the velocity ramp of the save and a steeper one */
	{
		Blob      mb = {0};
		rh_atmos *steeper;

		ckFlags = RH_MODEL_MOVING;
		ckOpen(&E, 1, 3);
		ckBlobOf(&E, &mb);
		steeper = ckRamp(&E.c, 4.4e3);
		memset(&err, 0, sizeof err);
		st = ckResume(&E, &mb, &o, steeper, &err);
		CHECK(st == RH_E_DATA && strstr(err.message, "velocities") != NULL, "another velocity: %s (%s)", rh_status_name(st), err.message);
		st = ckResume(&E, &mb, &o, E.a, &err);
		CHECK(st == RH_OK, "the same velocity: %s (%s)", rh_status_name(st), err.message);
		if (st == RH_OK) ckFree(&o);
		rh_atmos_destroy(steeper);
		ckClose(&E);
		ckFlags = 0;
		blobFree(&mb);
	}

	/* another number of rays */
	ckRays = 5;
	ckOpen(&E, 1, 3);
	memset(&err, 0, sizeof err);
	st = ckResume(&E, &good, &o, E.a, &err);
	CHECK(st == RH_E_DATA && strstr(err.message, "rays") != NULL, "another number of rays: %s (%s)", rh_status_name(st), err.message);
	ckClose(&E);
	ckRays = 3;

	/* another solver, other options of the iteration */
	{
		static const struct {
			const char *method, *kurucz, *errlimit, *what;
		} other[] = {{"newton_krylov", NULL, NULL, "solver"}, {NULL, NULL, "0.01", "solver.error_limit"}};
		int m;

		for (m = 0; m < 2; m++) {
			optMethod   = other[m].method;
			optKurucz   = other[m].kurucz;
			optErrLimit = other[m].errlimit;
			ckOpen(&E, 1, 3);
			memset(&err, 0, sizeof err);
			st = ckResume(&E, &good, &o, E.a, &err);
			CHECK(st == RH_E_DATA && strstr(err.message, other[m].what) != NULL, "another %s: %s (%s)", other[m].what, rh_status_name(st), err.message);
			ckClose(&E);
		}
		optMethod   = NULL;
		optKurucz   = NULL;
		optErrLimit = NULL;
	}

	/* another thread count: a warning, and the solve goes on to the same result to rounding */
	{
		CkEnv      E2;
		CkOut      straight, cont;
		rh_solver *sv;
		size_t     i;
		double     dn = 0.0;

		ckOpen(&E, 1, 3);
		CHECK(ckSolve(&E, &sv, &straight) == RH_OK, "the one-thread solve");
		rh_solver_destroy(sv);
		ckClose(&E);
		ckOpen(&E2, 2, 3);
		E2.ck.warnings = 0;
		memset(&err, 0, sizeof err);
		st = ckResume(&E2, &good, &cont, E2.a, &err);
		CHECK(st == RH_OK, "restore at another thread count: %s (%s)", rh_status_name(st), err.message);
		CHECK(E2.ck.warnings == 1, "%d warnings at a restore at another thread count", E2.ck.warnings);
		if (st == RH_OK) {
			CHECK(cont.info.converged, "no convergence after a restore at another thread count");
			for (i = 0; i < cont.nn; i++) dn = fmax(dn, fabs(cont.n[i] - straight.n[i]) / fabs(straight.n[i]));
			fprintf(stderr, "ckpt_identity: saved at 1 thread, continued at 2: the populations differ from the one-thread solve by %.2e\n", dn);
			CHECK(dn < 1e-6, "the continuation differs from the one-thread solve by %.3e", dn);
			ckFree(&cont);
		}
		ckFree(&straight);
		ckClose(&E2);
	}
	blobFree(&good);
}

/* ------- end ---------------------------- checkpoint.c ----------- */

/* ------- begin -------------------------- synthmu.c --------------- */

/* --- Q-125: rh_solver_synthesize at a client's mu (n_mu > 0): a ray state on a
	   clone of the model, from the state of the solver, in memory. The tests
	   (K = 1: |I_ray - I_main| / |I_main| <= iter_limit at a mu of the model's
	   rays, measured by the study of Q-109) -- ----------------------------- */

static rh_status muCall(rh_solver *sv, int stokes, const double *mu, int n, MuBuf *b, rh_spectrum *sp, rh_error *e)
{
	rh_synth_request r = {.size = sizeof r};

	r.stokes_full = stokes;
	r.mu          = mu;
	r.n_mu        = n;
	r.I           = b->I;
	r.Q           = b->Q;
	r.U           = b->U;
	r.V           = b->V;
	return rh_solver_synthesize(sv, &r, sp, e);
}

/* --- The solver's own intensity at its model's rays and its J, copied -- */

static double *viewCopy(rh_solver *sv, rh_quantity q, size_t *n0, size_t *n1)
{
	rh_array v;
	double  *c;

	MUST_(rh_solver_view(sv, q, 0, &v, &e_));
	c = (double *) malloc(v.shape[0] * v.shape[1] * sizeof(double));
	memcpy(c, v.data, v.shape[0] * v.shape[1] * sizeof(double));
	if (n0 != NULL) *n0 = v.shape[0];
	if (n1 != NULL) *n1 = v.shape[1];
	return c;
}

/* --- max over wavelengths of |ray - main| / |main| of the column l of the
	   ray (nmu columns) against the column k of the main (nrays columns);
	   scale: relative to the largest |main| of the column instead (for Q, U, V) -- */

static double colDiff(const double *ray, size_t nmu, size_t l, const double *mn, size_t nrays, size_t k, size_t nspect, int scale)
{
	double d = 0.0, m = 0.0;
	size_t j;

	for (j = 0; j < nspect; j++) m = fmax(m, fabs(mn[j * nrays + k]));
	for (j = 0; j < nspect; j++) {
		double den = scale ? m : fabs(mn[j * nrays + k]);

		if (den > 0.0) d = fmax(d, fabs(ray[j * nmu + l] - mn[j * nrays + k]) / den);
	}
	return d;
}

/* --- At the model's own mu: K = 1. The static, the hybrid-PRD and the moving
	   cases; the value at iter_limit 1e-6 is larger than at 1e-8 -- ------ */

static double nodesDiff(const char *which, const char *limit, int check)
{
	Setup         s;
	Column        c;
	rh_atmos     *a;
	rh_solver    *sv;
	rh_solve_info info = newInfo();
	rh_spectrum   sp   = newSpectrum();
	MuBuf         b, b2;
	size_t        nspect, nrays, k, jn0, jn1;
	double       *mainI, *mainI2, *J, *J2, d = 0.0, lim = atof(limit);
	int           moving = (strstr(which, "moving") != NULL), hybrid = (strstr(which, "hybrid") != NULL), full = (strstr(which, "full") != NULL), n;

	optIterLimit = limit;
	optIter      = 200;
	optScatter   = 100;
	if (hybrid) optAngle = "approximate";
	if (full) optAngle = "full"; /* the rays take the quadrature and the Imu of the solver (N-78, Q-152) */
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, (hybrid || full) ? 3 : 0, 3, moving ? RH_MODEL_MOVING : 0u, NULL);
	a  = moving ? newAtmosMoving(&c) : newAtmos(&c, 1.0);
	sv = newSolver(&s);
	run(sv, a, &info, 0, RH_START_COLD);
	CHECK(info.converged, "%s: the solve did not converge", which);
	mainI = viewCopy(sv, RH_Q_INTENSITY, &nspect, &nrays);
	J     = viewCopy(sv, RH_Q_J, &jn0, &jn1);
	n     = s.info.nrays;
	muAlloc(&b, nspect * (size_t) n, 0);
	muAlloc(&b2, nspect * (size_t) n, 0);
	MUST_(muCall(sv, 0, s.info.mu, n, &b, &sp, &e_));
	CHECK(sp.nrays == n && sp.I == b.I && sp.Q == NULL && sp.stokes == 0 && sp.nspect == (int) nspect, "%s: the spectrum is the client's: nrays %d, I %p, stokes %d", which, sp.nrays, (void *) sp.I,
		  sp.stokes);
	for (k = 0; k < (size_t) n; k++) d = fmax(d, colDiff(b.I, (size_t) n, k, mainI, nrays, k, nspect, 0));
	fprintf(stderr, "%s: iter_limit %s: max over wavelengths and the %d model rays of |I_ray - I_main| / |I_main| = %.3e (%.3f iter_limit)\n", which, limit, n, d, d / lim);
	if (check) {
		CHECK(d <= lim, "%s: the ray differs from the model's ray by %.3e, more than iter_limit %s", which, d, limit);

		/* --- the solver is as it was: the model's intensity and J, bit for bit; the same call again gives the same bits -- */

		mainI2 = viewCopy(sv, RH_Q_INTENSITY, NULL, NULL);
		J2     = viewCopy(sv, RH_Q_J, NULL, NULL);
		CHECK(!memcmp(mainI, mainI2, nspect * nrays * sizeof(double)), "%s: the call changed the intensity of the model's rays", which);
		CHECK(!memcmp(J, J2, jn0 * jn1 * sizeof(double)), "%s: the call changed J", which);
		free(mainI2);
		free(J2);
		MUST_(muCall(sv, 0, s.info.mu, n, &b2, &sp, &e_));
		CHECK(!memcmp(b.I, b2.I, b.count * sizeof(double)), "%s: the same call again gave other bits", which);
	}
	free(mainI);
	free(J);
	muFree(&b);
	muFree(&b2);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	freeColumn(&c);
	optIterLimit = "0.01";
	optIter      = 25;
	optScatter   = 2;
	optAngle     = "averaged";
	return d;
}

static void testSynthMuNodes(const char *which)
{
	const int   full = (strstr(which, "full") != NULL); /* the full angle-dependent PRD solve is slower: looser limits */
	const char *l6 = full ? "1e-4" : "1e-6", *l8 = full ? "1e-6" : "1e-8";
	double      d6 = nodesDiff(which, l6, 1), d8 = nodesDiff(which, l8, 1);

	CHECK(d8 < d6, "%s: the difference does not shrink with iter_limit: %.3e at %s, %.3e at %s", which, d6, l6, d8, l8);
}

/* --- Many mu in one call are one call per mu (to the bit), in any order; the
	   populations of the solver are what the result depends on (negative
	   control: the start of the iteration gives another result) -- ------- */

static void testSynthMuMany(void)
{
	static const double mu[7] = {0.05, 0.2, 0.37, 0.62, 0.8, 0.93, 1.0};
	Setup               s;
	Column              c;
	rh_atmos           *a;
	rh_solver          *sv, *cold;
	rh_solve_info       info = newInfo();
	rh_spectrum         sp   = newSpectrum();
	MuBuf               all, one, rev;
	size_t              nspect, k, j, bad = 0;
	double              rmu[7], dneg = 0.0;
	int                 q;

	optIterLimit = "1e-8";
	optIter      = 200;
	optScatter   = 100;
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, NULL);
	a      = newAtmos(&c, 1.0);
	sv     = newSolver(&s);
	nspect = (size_t) s.info.nspect;
	run(sv, a, &info, 0, RH_START_COLD);
	muAlloc(&all, nspect * 7, 0);
	muAlloc(&one, nspect, 0);
	muAlloc(&rev, nspect * 7, 0);
	{
		/* the cost, printed: one synthesis of the model's rays, a call with 1 mu and with 7 mu (the ray state is made, used and freed in each) */

		struct timespec  t0, t1, t2, t3;
		rh_synth_request r0 = {.size = sizeof r0};

		clock_gettime(CLOCK_MONOTONIC, &t0);
		MUST_(rh_solver_synthesize(sv, &r0, &sp, &e_));
		clock_gettime(CLOCK_MONOTONIC, &t1);
		MUST_(muCall(sv, 0, mu, 1, &one, &sp, &e_));
		clock_gettime(CLOCK_MONOTONIC, &t2);
		MUST_(muCall(sv, 0, mu, 7, &all, &sp, &e_));
		clock_gettime(CLOCK_MONOTONIC, &t3);
		fprintf(stderr, "synthmu_many: time: synthesis of the model's 3 rays %.3f s, a call with 1 mu %.3f s, with 7 mu %.3f s\n", (double) (t1.tv_sec - t0.tv_sec) + 1e-9 * (double) (t1.tv_nsec - t0.tv_nsec),
				(double) (t2.tv_sec - t1.tv_sec) + 1e-9 * (double) (t2.tv_nsec - t1.tv_nsec), (double) (t3.tv_sec - t2.tv_sec) + 1e-9 * (double) (t3.tv_nsec - t2.tv_nsec));
	}
	MUST_(muCall(sv, 0, mu, 7, &all, &sp, &e_));
	for (q = 0; q < 7; q++) {
		MUST_(muCall(sv, 0, &mu[q], 1, &one, &sp, &e_));
		for (j = 0; j < nspect; j++) bad += (one.I[j] != all.I[j * 7 + (size_t) q]);
		rmu[q] = mu[6 - q];
	}
	CHECK(bad == 0, "one call per mu: %zu of %zu values differ from the call with 7 mu", bad, 7 * nspect);
	MUST_(muCall(sv, 0, rmu, 7, &rev, &sp, &e_));
	for (q = 0, bad = 0; q < 7; q++)
		for (j = 0; j < nspect; j++) bad += (rev.I[j * 7 + (size_t) q] != all.I[j * 7 + (size_t) (6 - q)]);
	CHECK(bad == 0, "the reversed list: %zu values differ", bad);

	/* --- negative control: a solver that did not solve (the populations of the start) -- */

	cold = newSolver(&s);
	MUST_(rh_solver_set_atmos(cold, a, 0, &e_));
	MUST_(rh_solver_init(cold, RH_START_COLD, &e_));
	MUST_(muCall(cold, 0, mu, 7, &rev, &sp, &e_));
	for (k = 0; k < 7 * nspect; k++) dneg = fmax(dneg, fabs(rev.I[k] - all.I[k]) / fabs(all.I[k]));
	fprintf(stderr, "synthmu_many: negative control (the populations of the start instead of the solution): max relative difference %.3e\n", dneg);
	CHECK(dneg > 1e-3, "the result does not depend on the populations of the solver: %.3e", dneg);
	rh_solver_destroy(cold);
	muFree(&all);
	muFree(&one);
	muFree(&rev);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	freeColumn(&c);
	optIterLimit = "0.01";
	optIter      = 25;
	optScatter   = 2;
}

/* --- The LTE limit: populations in LTE, no solve. The line source function
	   is the Planck function, J enters through the background scattering
	   only, which the synthesis iterates to 1e-12: the ray is the model's
	   ray to 1e-10. And limb darkening of the flux-weighted continuum -- --- */

static void testSynthMuLte(void)
{
	Setup            s;
	Column           c;
	rh_atmos        *a;
	rh_solver       *sv;
	rh_spectrum      sp = newSpectrum();
	MuBuf            b;
	size_t           nspect, nrays, k, j, kmin = 0, kmax = 0;
	double          *mainI, d = 0.0, sum1 = 0.0, sumMin = 0.0;
	int              n;
	rh_synth_request r = {.size = sizeof r};

	optIterLimit = "1e-12";
	optScatter   = 400;
	optCaInitial = "lte";
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, NULL);
	a  = newAtmos(&c, 1.0);
	sv = newSolver(&s);
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	n = s.info.nrays;
	muAlloc(&b, (size_t) s.info.nspect * (size_t) n, 0);
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_)); /* the model's rays, from the start (J = 0): the scattering iteration */
	mainI = viewCopy(sv, RH_Q_INTENSITY, &nspect, &nrays);
	MUST_(muCall(sv, 0, s.info.mu, n, &b, &sp, &e_)); /* no synthesis of the model's rays again: the J of the one above */
	for (k = 0; k < (size_t) n; k++) d = fmax(d, colDiff(b.I, (size_t) n, k, mainI, nrays, k, nspect, 0));
	fprintf(stderr, "synthmu_lte: max |I_ray - I_main| / |I_main| at the model's mu, LTE populations, iter_limit 1e-12: %.3e\n", d);
	CHECK(d <= 1e-10, "LTE: the ray differs from the model's ray by %.3e", d);
	for (k = 1; k < (size_t) n; k++) {
		if (s.info.mu[k] < s.info.mu[kmin]) kmin = k;
		if (s.info.mu[k] > s.info.mu[kmax]) kmax = k;
	}
	for (j = 0; j < nspect; j++) {
		sum1 += b.I[j * (size_t) n + kmax];
		sumMin += b.I[j * (size_t) n + kmin];
	}
	CHECK(sum1 > sumMin, "limb darkening: the flux at mu = %g (%g) is not above that at mu = %g (%g)", s.info.mu[kmax], sum1, s.info.mu[kmin], sumMin);
	free(mainI);
	muFree(&b);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	freeColumn(&c);
	optIterLimit = "0.01";
	optScatter   = 2;
	optCaInitial = "zero_radiation";
}

/* --- Q-130: create, solve and destroy in a loop. Under LeakSanitizer the
	   test fails on a leak (the leak report at exit gives a non-zero status);
	   without a sanitizer the heap must not grow after the first cycles:
	   mallinfo2 (glibc 2.33 and later) counts the bytes in use exactly,
	   otherwise the resident set size from /proc/self/statm is compared
	   with a tolerance; where neither exists the growth check is skipped
	   (the cycles still run) -- -------------------------------------- */

#if defined(__SANITIZE_ADDRESS__)
#define REPEAT_SANITIZED 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define REPEAT_SANITIZED 1
#endif
#endif

static long repeatHeap(const char **how, long *tolerance)
{
#ifdef REPEAT_SANITIZED
	*how       = "sanitizer (LeakSanitizer decides)";
	*tolerance = 0;
	return -1;
#elif defined(__GLIBC__) && defined(__GLIBC_PREREQ)
#if __GLIBC_PREREQ(2, 33)
	struct mallinfo2 m = mallinfo2();

	*how       = "mallinfo2 (bytes in use)";
	*tolerance = 64 * 1024;
	return (long) (m.uordblks + m.hblkhd);
#else
	{
		struct mallinfo m = mallinfo(); /* glibc before 2.33: int fields, exact below 2 GiB */

		*how       = "mallinfo (bytes in use)";
		*tolerance = 64 * 1024;
		return (long) m.uordblks + (long) m.hblkhd;
	}
#endif
#endif
#ifdef __linux__
	{
		FILE *f = fopen("/proc/self/statm", "r");
		long  size, rss;

		if (f != NULL) {
			if (fscanf(f, "%ld %ld", &size, &rss) == 2) {
				fclose(f);
				*how       = "resident set size";
				*tolerance = 4L * 1024 * 1024;
				return rss * sysconf(_SC_PAGESIZE);
			}
			fclose(f);
		}
	}
#endif
	*how       = "none available";
	*tolerance = 0;
	return -1;
}

static void testRepeat(void)
{
	enum { NCYCLES = 20,
		   NSETTLE = 3 };
	Column      c;
	const char *how;
	long        tol, before = -1, after = -1;
	int         cycle;

	readColumn(&c, "Atmos/FALC_82.atmos");
	optIter = 3; /* a few iterations: the leaks are in the setup and the teardown, not in the count */
	for (cycle = 0; cycle < NCYCLES; cycle++) {
		Setup         s;
		rh_atmos     *a;
		rh_solver    *sv;
		rh_solve_info info = newInfo();

		setup(&s, 0, 3, 0, NULL);
		a  = newAtmos(&c, 1.0);
		sv = newSolver(&s);
		run(sv, a, &info, 0, RH_START_COLD);
		CHECK(info.niter > 0, "cycle %d: no iteration ran", cycle);
		rh_solver_destroy(sv);
		rh_atmos_destroy(a);
		teardown(&s);
		if (cycle == NSETTLE - 1) before = repeatHeap(&how, &tol);
	}
	after = repeatHeap(&how, &tol);
	if (before >= 0 && after >= 0) {
		CHECK(after - before <= tol, "the heap grew by %ld bytes in %d cycles after the first %d (limit %ld, %s)", after - before, NCYCLES - NSETTLE, NSETTLE, tol, how);
		fprintf(stderr, "repeat: %d cycles, heap (%s) %ld to %ld bytes after cycle %d and the last\n", NCYCLES, how, before, after, NSETTLE);
	} else
		fprintf(stderr, "repeat: %d cycles, no growth check: %s\n", NCYCLES, how);
	freeColumn(&c);
}

/* --- B-154: an active molecule's line profiles (phi, wphi) and CO collision
	   rates (C_ul) belong to the atmosphere: one solver is given an atmosphere
	   many times (init and solve each time, so that getProfiles and COcollisions
	   run), alternating between two. Each atmosphere left them behind for the next
	   to write over. Under LeakSanitizer a leak fails the test; without it the
	   heap in use must not grow after the first cycles. The same atmosphere gives
	   the same numbers at the first and the last cycle -- ------------------ */

static void testMolAtmosRepeat(void)
{
	enum { NCYCLES = 9,
		   NSETTLE = 3 };
	Setup       s;
	Column      c;
	rh_atmos   *a[2];
	rh_solver  *sv;
	Result      first = {0}, last = {0};
	char        molfile[64];
	const char *how;
	long        tol, before = -1, after = -1;
	int         cycle;

	snprintf(molfile, sizeof molfile, "b154.co.molecule");
	writeCoMolecule(molfile);
	optMolFile  = molfile;
	optActiveCO = 1;
	optIter     = 1;
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, NULL);
	a[0] = newAtmos(&c, 1.0);
	a[1] = newAtmos(&c, 1.01);
	sv   = newSolver(&s);
	for (cycle = 0; cycle < NCYCLES; cycle++) {
		rh_solve_info info = newInfo();

		run(sv, a[cycle % 2], &info, 0, RH_START_COLD);
		CHECK(info.niter > 0, "cycle %d: no iteration ran", cycle);
		if (cycle == 0) copy(sv, &first);
		if (cycle == NSETTLE - 1) before = repeatHeap(&how, &tol);
		if (cycle == NCYCLES - 1) copy(sv, &last); /* an even cycle: the atmosphere of cycle 0 */
	}
	CHECK(same(&first, &last), "the same atmosphere gave different numbers at cycle 0 and %d", NCYCLES - 1);
	freeResult(&last);
	after = repeatHeap(&how, &tol);
	if (before >= 0 && after >= 0) {
		CHECK(after - before <= tol, "the heap grew by %ld bytes in %d cycles after the first %d (limit %ld, %s)", after - before, NCYCLES - NSETTLE, NSETTLE, tol, how);
		fprintf(stderr, "mol_atmos_repeat: %d atmospheres, heap (%s) %ld to %ld bytes after cycle %d and the last\n", NCYCLES, how, before, after, NSETTLE);
	} else
		fprintf(stderr, "mol_atmos_repeat: %d atmospheres, no growth check: %s\n", NCYCLES, how);
	freeResult(&first);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a[0]);
	rh_atmos_destroy(a[1]);
	teardown(&s);
	freeColumn(&c);
	remove(molfile);
	optMolFile  = NULL;
	optActiveCO = 0;
	optIter     = 25;
}

/* --- B-147: a repeated synthesis at the model's rays gives the same numbers bit
	   for bit (it ran once, and the second call returns it), and an init makes
	   it run again (from the same start, the same numbers) -- ------------ */

static void testSynthRepeat(void)
{
	Setup            s;
	Column           c;
	rh_atmos        *a;
	rh_solver       *sv;
	rh_spectrum      sp = newSpectrum();
	size_t           nspect, nrays, n1, n2, k, Ndiff = 0;
	double          *I1, *I2, *I3;
	rh_synth_request r = {.size = sizeof r};

	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, NULL);
	a  = newAtmos(&c, 1.0);
	sv = newSolver(&s);
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
	I1 = viewCopy(sv, RH_Q_INTENSITY, &nspect, &nrays);
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
	I2 = viewCopy(sv, RH_Q_INTENSITY, &n1, &n2);
	for (k = 0; k < nspect * nrays; k++) Ndiff += (I1[k] != I2[k]);
	CHECK(n1 == nspect && n2 == nrays && Ndiff == 0, "a repeated synthesis changed %zu of %zu intensities", Ndiff, nspect * nrays);
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
	I3 = viewCopy(sv, RH_Q_INTENSITY, &n1, &n2);
	for (Ndiff = 0, k = 0; k < nspect * nrays; k++) Ndiff += (I1[k] != I3[k]);
	CHECK(Ndiff == 0, "the synthesis after a new cold init differs in %zu intensities from the first", Ndiff);
	fprintf(stderr, "synth_repeat: %zu intensities, a repeat and a re-init give the same numbers\n", nspect * nrays);
	free(I1);
	free(I2);
	free(I3);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	freeColumn(&c);
}

/* --- rh_solver_stats (Q-131): zero before a solve, filled after one, with
	   the counts of rh_solve_info, and zero again after a new init -- ---- */

static void testStats(void)
{
	Setup           s;
	Column          c;
	rh_atmos       *a;
	rh_solver      *sv;
	rh_solve_info   info = newInfo();
	rh_solve_stats  st   = {.size = sizeof st};
	rh_solve_params p;
	rh_error        e;
	int             k, found = 0;
	double          wall_total = 0.0;

	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 3, 5, 0, NULL);
	a  = newAtmos(&c, 1.0);
	sv = newSolver(&s);
	MUST_(rh_solver_stats(sv, &st, &e_));
	CHECK(st.n_stage == 0 && st.niter == 0 && st.n_sweeps == 0 && st.n_formal == 0, "stats before any solve are not empty");
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	p = defaults();
	MUST_(rh_solver_solve(sv, &p, &info, &e_));
	MUST_(rh_solver_stats(sv, &st, &e_));
	CHECK(st.size == sizeof st, "size changed");
	CHECK(st.niter == info.niter && st.n_sweeps == info.n_sweeps && st.n_formal == info.n_formal, "counts %d %ld %ld against rh_solve_info %d %ld %ld",
		  st.niter, st.n_sweeps, st.n_formal, info.niter, info.n_sweeps, info.n_formal);
	CHECK(st.n_formal > 0 && st.n_rates > 0 && st.n_background > 0 && st.background_seconds >= 0.0, "counters %ld %ld %ld %g", st.n_formal, st.n_rates, st.n_background, st.background_seconds);
	CHECK(st.n_stage > 0 && st.n_stage <= RH_STATS_MAX_STAGES && st.n_stage_dropped == 0, "n_stage %d dropped %d", st.n_stage, st.n_stage_dropped);
	for (k = 0; k < st.n_stage; k++) {
		const rh_stage_time *g = &st.stage[k];

		CHECK(g->name[0] != '\0' && memchr(g->name, 0, sizeof g->name) != NULL, "stage %d: name not a string", k);
		CHECK(g->count > 0 && g->wall >= 0.0 && g->cpu >= 0.0 && g->level >= 0, "stage %s: count %ld wall %g cpu %g level %d", g->name, g->count, g->wall, g->cpu, g->level);
		if (!strcmp(g->name, "Iteration Total")) {
			found++;
			wall_total = g->wall;
			CHECK(g->count == 1 && g->wall > 0.0 && g->cpu > 0.0, "Iteration Total: count %ld wall %g cpu %g", g->count, g->wall, g->cpu);
		}
	}
	CHECK(found == 1, "no stage 'Iteration Total' (%d stages)", st.n_stage);
	CHECK(wall_total <= info.seconds * 1.01 + 1e-3, "the iteration wall time %g exceeds that of the solve %g", wall_total, info.seconds);

	/* --- Another solve replaces them; a smaller size is refused, a larger one taken;
		   a new init empties them -- ----------------------------------- */

	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	MUST_(rh_solver_stats(sv, &st, &e_));
	CHECK(st.n_stage == 0 && st.n_formal == 0, "stats after init are not empty");
	MUST_(rh_solver_solve(sv, &p, &info, &e_));
	MUST_(rh_solver_stats(sv, &st, &e_));
	for (found = 0, k = 0; k < st.n_stage; k++)
		if (!strcmp(st.stage[k].name, "Iteration Total")) found += (int) st.stage[k].count;
	CHECK(found == 1 && st.n_formal == info.n_formal, "the second solve: Iteration Total count %d, n_formal %ld against %ld", found, st.n_formal, info.n_formal);
	st.size = sizeof st - 1;
	CHECK(rh_solver_stats(sv, &st, &e) == RH_E_INPUT, "a size below that of the first version is not refused");
	st.size = sizeof st;
	{
		/* a client built against a later, larger struct gets what this library knows,
		   and the bytes beyond it are left alone */
		union {
			rh_solve_stats s;
			unsigned char  pad[sizeof(rh_solve_stats) + 64];
		} big;
		memset(&big, 0xab, sizeof big);
		big.s.size = sizeof big;
		CHECK(rh_solver_stats(sv, &big.s, &e) == RH_OK, "a larger size is refused");
		CHECK(big.s.size == sizeof big && big.s.n_formal == st.n_formal && big.pad[sizeof(rh_solve_stats)] == 0xab &&
				  big.pad[sizeof big - 1] == 0xab,
			  "a larger size: wrong members, or bytes written beyond the struct");
	}
	CHECK(rh_solver_stats(NULL, &st, &e) == RH_E_INPUT && rh_solver_stats(sv, NULL, &e) == RH_E_INPUT, "NULL not refused");
	fprintf(stderr, "stats: %d stages, %d iterations, %ld formal solutions, iteration wall %.3f s\n", st.n_stage, st.niter, st.n_formal, wall_total);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);
	freeColumn(&c);
}

/* --- The refusals, each before anything changes; the request in a larger or an
	   older struct -- -------------------------------------------------- */

static void testSynthMuRefuse(void)
{
	Setup            s;
	Column           c;
	rh_atmos        *a;
	rh_solver       *sv;
	rh_array         v;
	rh_spectrum      sp = newSpectrum();
	MuBuf            b;
	rh_error         e;
	double           bad[1], one[1] = {0.5}, big[3 * sizeof(rh_synth_request) / sizeof(double)];
	rh_synth_request r = {.size = sizeof r};
	size_t           k;
	char             what[64];
	double           badmu[] = {0.0, -0.1, 1.0000001, NAN, INFINITY, 2.0};

	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, NULL);
	a  = newAtmos(&c, 1.0);
	sv = newSolver(&s);
	muAlloc(&b, (size_t) s.info.nspect, 1);

	/* --- the state: no atmosphere, an atmosphere but no init -- */

	REFUSED(RH_E_STATE, muCall(sv, 0, one, 1, &b, &sp, &e_));
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	REFUSED(RH_E_STATE, muCall(sv, 0, one, 1, &b, &sp, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));

	/* --- the arguments: each refused with RH_E_INPUT, none runs the synthesis of the model's rays -- */

	for (k = 0; k < sizeof badmu / sizeof *badmu; k++) {
		bad[0] = badmu[k];
		snprintf(what, sizeof what, "mu = %g", bad[0]);
		memset(&e, 0, sizeof e);
		CHECK(muCall(sv, 0, bad, 1, &b, &sp, &e) == RH_E_INPUT && strstr(e.message, "not in (0, 1]") != NULL, "%s: %s", what, e.message);
	}
	{
		const double two[2] = {0.3, 0.0};

		REFUSED(RH_E_INPUT, muCall(sv, 0, two, 2, &b, &sp, &e_)); /* the second of two */
	}
	REFUSED(RH_E_INPUT, muCall(sv, 0, one, -1, &b, &sp, &e_));
	REFUSED(RH_E_INPUT, muCall(sv, 0, NULL, 1, &b, &sp, &e_));
	{
		MuBuf nb = b;

		nb.I = NULL;
		REFUSED(RH_E_INPUT, muCall(sv, 0, one, 1, &nb, &sp, &e_));
		nb   = b;
		nb.U = NULL;
		REFUSED(RH_E_INPUT, muCall(sv, 0, one, 1, &nb, &sp, &e_)); /* Q, U, V together or not at all */
		nb   = b;
		nb.Q = nb.U = nb.V = NULL;
		REFUSED(RH_E_INPUT, muCall(sv, 1, one, 1, &nb, &sp, &e_)); /* stokes_full needs them */
	}
	r.stokes_full = 0;
	r.size        = offsetof(rh_synth_request, stokes_full); /* below the first version */
	REFUSED(RH_E_INPUT, rh_solver_synthesize(sv, &r, &sp, &e_));
	r.size = offsetof(rh_synth_request, I); /* covers n_mu but not I: n_mu > 0 cannot be served */
	r.n_mu = 1;
	r.mu   = one;
	r.I    = b.I;
	REFUSED(RH_E_INPUT, rh_solver_synthesize(sv, &r, &sp, &e_));
	{
		/* a request of a later version: a larger size is accepted if what is beyond sizeof is zero */

		rh_synth_request *q = (rh_synth_request *) big;

		memset(big, 0, sizeof big);
		q->size = sizeof *q + 16;
		q->mu   = one;
		q->n_mu = 1;
		q->I    = b.I;
		REFUSED(RH_E_STATE, rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_)); /* none of the above ran a synthesis */
		MUST_(rh_solver_synthesize(sv, q, &sp, &e_));
		CHECK(sp.nrays == 1 && sp.I == b.I, "a larger zero-tailed request: nrays %d", sp.nrays);
		((unsigned char *) big)[sizeof *q + 3] = 1;
		REFUSED(RH_E_INPUT, rh_solver_synthesize(sv, q, &sp, &e_)); /* a member that this library does not know */
	}
	MUST_(rh_solver_view(sv, RH_Q_INTENSITY, 0, &v, &e_)); /* the accepted call ran the synthesis of the model's rays first */

	/* --- the struct of the first version (size 16 on LP64): n_mu = 0, the model's rays; and the spectrum of the first version -- */

	{
		struct {
			size_t size;
			int    stokes_full;
		} old           = {16, 0};
		rh_spectrum osp = newSpectrum();

		osp.size   = offsetof(rh_spectrum, V) + sizeof osp.V;
		osp.stokes = 77;
		MUST_(rh_solver_synthesize(sv, (const rh_synth_request *) &old, &osp, &e_));
		CHECK(osp.nrays == s.info.nrays && osp.I != NULL && osp.stokes == 77, "the first-version request and spectrum: nrays %d, stokes %d (must stay as it was)", osp.nrays, osp.stokes);
		old.size = sizeof old.size + sizeof old.stokes_full;
		MUST_(rh_solver_synthesize(sv, (const rh_synth_request *) &old, NULL, &e_));
	}

	/* --- a failed first set leaves no atmosphere: the call is refused -- */

	{
		rh_solver    *s2 = newSolver(&s);
		rh_atmos_desc d;
		rh_atmos     *bd;
		double       *itop = (double *) calloc(4 * 3, sizeof(double));

		describe(&c, &d);
		d.itop        = itop;
		d.itop_nspect = 4;
		d.itop_nrays  = 3;
		MUST_(rh_atmos_create(&d, &bd, &e_));
		REFUSED(RH_E_INPUT, rh_solver_set_atmos(s2, bd, 0, &e_));
		REFUSED(RH_E_STATE, muCall(s2, 0, one, 1, &b, &sp, &e_));
		rh_atmos_destroy(bd);
		free(itop);
		rh_solver_destroy(s2);
	}
	muFree(&b);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	teardown(&s);

	optAngle = "averaged";
	optIter  = 25;

	/* --- a hydrostatic model (if the API builds one) -- */

	{
		rh_options *o = NULL;
		rh_tables  *t = NULL;
		rh_model   *m = NULL;
		rh_status   st;

		options(&o, 0, 3);
		MUST_(rh_options_set(o, "solver.method", "\"ng\"", &e_));
		MUST_(rh_options_set(o, "atmosphere.hydrostatic", "true", &e_));
		MUST_(rh_tables_create_from_files(o, fileEnv(), &t, &e_));
		memset(&e, 0, sizeof e);
		st = rh_model_create(o, t, fileEnv(), 0, &m, &e);
		if (st != RH_OK) {
			fprintf(stderr, "synthmu_refuse: atmosphere.hydrostatic = true is refused at the model (%s): nothing to refuse at the synthesis\n", e.message);
		} else {
			rh_model_info mi = {.size = sizeof mi};
			rh_solver    *sh;
			rh_atmos     *ah    = newAtmos(&c, 1.0);
			double        m1[1] = {0.5}, I1[1000];

			MUST_(rh_model_info_get(m, &mi, &e_));
			CHECK(mi.nspect < 1000, "buffer");
			MUST_(rh_solver_create(m, NULL, &sh, &e_));
			MUST_(rh_solver_set_atmos(sh, ah, 0, &e_));
			MUST_(rh_solver_init(sh, RH_START_COLD, &e_));
			{
				rh_synth_request hr = {.size = sizeof hr};

				hr.mu   = m1;
				hr.n_mu = 1;
				hr.I    = I1;
				memset(&e, 0, sizeof e);
				CHECK(rh_solver_synthesize(sh, &hr, NULL, &e) == RH_E_INPUT && strstr(e.message, "hydrostatic") != NULL, "hydrostatic: %s", e.message);
			}
			rh_solver_destroy(sh);
			rh_atmos_destroy(ah);
			rh_model_release(m);
		}
		rh_tables_release(t);
		rh_options_destroy(o);
	}
	freeColumn(&c);
}

/* --- An atmosphere with incident radiation at the top: at a mu of the model's
	   rays the ray is the model's ray (K = 1); a mu outside the nodes is
	   clamped, with one message per call; between the nodes the result is
	   finite and between the results at the nodes, per wavelength, within a
	   margin that the test states -- ---------------------------------------- */

typedef struct Clamp {
	int clamp, other;
} Clamp;

static void clampLog(void *data, int level, const char *tag, const char *fragment)
{
	Clamp *c = (Clamp *) data;

	(void) level;
	(void) tag;
	if (fragment != NULL && strstr(fragment, "outside the model's rays") != NULL)
		c->clamp++;
	else
		c->other++;
}

static void testSynthMuItop(void)
{
	Setup         s;
	Column        c;
	rh_atmos     *a0, *a;
	rh_atmos_desc d;
	rh_solver    *sv, *sv0;
	rh_solve_info info = newInfo();
	rh_spectrum   sp   = newSpectrum();
	rh_env_desc   ed;
	Clamp         cl = {0, 0};
	MuBuf         b, bm;
	size_t        nspect, nrays, k, j;
	double       *I0, *itop, *mainI, dn = 0.0, mu0 = 2.0, mu1 = 0.0, mid;
	int           n, ka = -1, kb = -1;

	memset(&ed, 0, sizeof ed);
	ed.size      = sizeof ed;
	ed.nthreads  = 1;
	ed.log       = clampLog;
	ed.log_data  = &cl;
	optIterLimit = "1e-8";
	optIter      = 200;
	optScatter   = 100;
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, 0, &ed);
	n   = s.info.nrays;
	a0  = newAtmos(&c, 1.0);
	sv0 = newSolver(&s);
	run(sv0, a0, &info, 0, RH_START_COLD);
	I0   = viewCopy(sv0, RH_Q_INTENSITY, &nspect, &nrays);
	itop = (double *) malloc(nspect * nrays * sizeof(double));
	for (j = 0; j < nspect * nrays; j++) itop[j] = 0.3 * I0[j];
	describe(&c, &d);
	d.itop        = itop;
	d.itop_nspect = (int) nspect;
	d.itop_nrays  = (int) nrays;
	MUST_(rh_atmos_create(&d, &a, &e_));
	sv = newSolver(&s);
	run(sv, a, &info, 0, RH_START_COLD);
	CHECK(info.converged, "the solve with incident radiation did not converge");
	mainI = viewCopy(sv, RH_Q_INTENSITY, NULL, NULL);
	muAlloc(&b, nspect * (size_t) n, 0);
	cl.clamp = 0;
	MUST_(muCall(sv, 0, s.info.mu, n, &b, &sp, &e_));
	for (k = 0; k < (size_t) n; k++) dn = fmax(dn, colDiff(b.I, (size_t) n, k, mainI, nrays, k, nspect, 0));
	fprintf(stderr, "synthmu_itop: at the model's mu: max relative difference %.3e (iter_limit 1e-8); messages about clamping: %d\n", dn, cl.clamp);
	CHECK(dn <= 1e-8, "itop: the ray differs from the model's ray by %.3e", dn);
	CHECK(cl.clamp == 0, "a message about clamping for mu at the nodes");

	/* --- below and above the nodes: one message per call, however many mu are outside -- */

	for (k = 0; k < (size_t) n; k++) {
		mu0 = fmin(mu0, s.info.mu[k]);
		mu1 = fmax(mu1, s.info.mu[k]);
	}
	{
		double out[3] = {0.5 * mu0, 0.25 * mu0, mu1};
		MuBuf  bo;

		muAlloc(&bo, nspect * 3, 0);
		cl.clamp = 0;
		MUST_(muCall(sv, 0, out, 3, &bo, &sp, &e_));
		CHECK(cl.clamp == 1, "two mu below the smallest node: %d messages, wanted 1", cl.clamp);
		for (k = 0; k < nspect * 3; k++)
			if (!(isfinite(bo.I[k]) && bo.I[k] > 0.0)) {
				CHECK(0, "clamped mu: I = %g", bo.I[k]);
				break;
			}
		muFree(&bo);
	}

	/* --- between two neighbouring nodes -- */

	for (k = 0; k < (size_t) n; k++) {
		if (s.info.mu[k] == mu0) ka = (int) k;
	}
	for (k = 0; k < (size_t) n; k++)
		if (s.info.mu[k] > mu0 && (kb < 0 || s.info.mu[k] < s.info.mu[kb])) kb = (int) k;
	mid = 0.5 * (s.info.mu[ka] + s.info.mu[kb]);
	muAlloc(&bm, nspect, 0);
	cl.clamp = 0;
	MUST_(muCall(sv, 0, &mid, 1, &bm, &sp, &e_));
	CHECK(cl.clamp == 0, "a mu between the nodes gave a message about clamping");
	{
		size_t outside = 0;
		double worst   = 0.0;

		for (j = 0; j < nspect; j++) {
			double lo = fmin(mainI[j * nrays + (size_t) ka], mainI[j * nrays + (size_t) kb]);
			double hi = fmax(mainI[j * nrays + (size_t) ka], mainI[j * nrays + (size_t) kb]);
			double mg = 0.1 * hi; /* the margin: the intensity is not monotonic in mu in every line */

			if (!(bm.I[j] >= lo - mg && bm.I[j] <= hi + mg)) {
				outside++;
				worst = fmax(worst, fmax(lo - bm.I[j], bm.I[j] - hi) / hi);
			}
		}
		fprintf(stderr, "synthmu_itop: mu = %g between the nodes %g and %g: %zu of %zu wavelengths outside the neighbours' range +- 10%% (worst %.3e)\n", mid, s.info.mu[ka], s.info.mu[kb], outside, nspect,
				worst);
		CHECK(outside == 0, "%zu wavelengths outside the range of the two neighbouring rays +- 10%%", outside);
	}
	free(I0);
	free(itop);
	free(mainI);
	muFree(&b);
	muFree(&bm);
	rh_solver_destroy(sv);
	rh_solver_destroy(sv0);
	rh_atmos_destroy(a);
	rh_atmos_destroy(a0);
	teardown(&s);
	freeColumn(&c);
	optIterLimit = "0.01";
	optIter      = 25;
	optScatter   = 2;
}

/* --- Stokes: a polarized model, field-free configured; stokes_full gives Q, U, V
	   at the nodes as the model's rays do (relative to the largest value of each
	   column: they cross zero); a model without a field gives zeros and stokes 0 -- */

static void testSynthMuStokes(void)
{
	Setup            s;
	Column           c;
	rh_atmos_desc    d;
	rh_atmos        *a, *a0;
	rh_solver       *sv, *sv0;
	rh_solve_info    info = newInfo();
	rh_spectrum      sp   = newSpectrum();
	rh_synth_request r    = {.size = sizeof r};
	MuBuf            b;
	size_t           nspect, nrays, k, j;
	double          *B, *gam, *chi, *mI, *mQ, *mU, *mV, dI = 0.0, dQ = 0.0, dU = 0.0, dV = 0.0, vmax = 0.0;
	int              n;

	optIterLimit = "1e-8";
	optIter      = 200;
	optScatter   = 100;
	optMode      = "field_free";
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 0, 3, RH_MODEL_POLARIZED, NULL);
	B   = (double *) malloc((size_t) c.ndep * sizeof(double));
	gam = (double *) malloc((size_t) c.ndep * sizeof(double));
	chi = (double *) malloc((size_t) c.ndep * sizeof(double));
	for (k = 0; k < (size_t) c.ndep; k++) {
		B[k]   = 0.05;
		gam[k] = 0.7;
		chi[k] = 0.3;
	}
	describe(&c, &d);
	d.B     = B;
	d.gamma = gam;
	d.chi   = chi;
	MUST_(rh_atmos_create(&d, &a, &e_));
	sv = newSolver(&s);
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	MUST_(rh_solver_solve(sv, &(rh_solve_params) {.size = sizeof(rh_solve_params)}, &info, &e_));
	CHECK(info.converged, "the polarized solve did not converge");
	n             = s.info.nrays;
	r.stokes_full = 1;
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
	CHECK(sp.Q != NULL && sp.stokes == 1, "the model's rays with stokes_full: stokes %d", sp.stokes);
	nspect = (size_t) sp.nspect;
	nrays  = (size_t) sp.nrays;
	mI     = (double *) malloc(nspect * nrays * sizeof(double));
	mQ     = (double *) malloc(nspect * nrays * sizeof(double));
	mU     = (double *) malloc(nspect * nrays * sizeof(double));
	mV     = (double *) malloc(nspect * nrays * sizeof(double));
	memcpy(mI, sp.I, nspect * nrays * sizeof(double));
	memcpy(mQ, sp.Q, nspect * nrays * sizeof(double));
	memcpy(mU, sp.U, nspect * nrays * sizeof(double));
	memcpy(mV, sp.V, nspect * nrays * sizeof(double));
	muAlloc(&b, nspect * (size_t) n, 1);
	MUST_(muCall(sv, 1, s.info.mu, n, &b, &sp, &e_));
	CHECK(sp.stokes == 1 && sp.Q == b.Q && sp.U == b.U && sp.V == b.V && sp.nrays == n, "Q, U, V of the call: stokes %d", sp.stokes);
	for (k = 0; k < (size_t) n; k++) {
		dI = fmax(dI, colDiff(b.I, (size_t) n, k, mI, nrays, k, nspect, 0));
		dQ = fmax(dQ, colDiff(b.Q, (size_t) n, k, mQ, nrays, k, nspect, 1));
		dU = fmax(dU, colDiff(b.U, (size_t) n, k, mU, nrays, k, nspect, 1));
		dV = fmax(dV, colDiff(b.V, (size_t) n, k, mV, nrays, k, nspect, 1));
	}
	for (j = 0; j < nspect * (size_t) n; j++) vmax = fmax(vmax, fabs(b.V[j]));
	fprintf(stderr, "synthmu_stokes: at the model's mu: max relative difference I %.3e, Q %.3e, U %.3e, V %.3e of the largest value (iter_limit 1e-8); max |V| %.3e\n", dI, dQ, dU, dV, vmax);
	CHECK(dI <= 1e-8 && dQ <= 1e-8 && dU <= 1e-8 && dV <= 1e-8, "Stokes: I %.3e Q %.3e U %.3e V %.3e", dI, dQ, dU, dV);
	CHECK(vmax > 0.0, "V is zero everywhere");

	/* --- stokes_full = 0 on a field-free configuration: not solved, zeros, stokes 0 (the buffers are not needed) -- */

	MUST_(muCall(sv, 0, s.info.mu, n, &b, &sp, &e_)); /* another Stokes mode: the model's rays are synthesized again first */
	CHECK(sp.stokes == 0 && sp.Q == NULL, "stokes_full = 0: stokes %d", sp.stokes);
	for (j = 0; j < nspect * (size_t) n; j++)
		if (b.Q[j] != 0.0 || b.U[j] != 0.0 || b.V[j] != 0.0) {
			CHECK(0, "stokes_full = 0: Q, U, V are not zero at %zu", j);
			break;
		}
	{
		MuBuf nb = b;

		nb.Q = nb.U = nb.V = NULL;
		MUST_(muCall(sv, 0, s.info.mu, n, &nb, &sp, &e_)); /* and without the buffers */
	}
	muFree(&b);
	free(mI);
	free(mQ);
	free(mU);
	free(mV);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	free(B);
	free(gam);
	free(chi);
	teardown(&s);

	/* --- a model without a field: stokes_full with the buffers gives zeros and stokes 0 -- */

	optMode = NULL;
	setup(&s, 0, 3, 0, NULL);
	a0  = newAtmos(&c, 1.0);
	sv0 = newSolver(&s);
	MUST_(rh_solver_set_atmos(sv0, a0, 0, &e_));
	MUST_(rh_solver_init(sv0, RH_START_COLD, &e_));
	muAlloc(&b, (size_t) s.info.nspect * (size_t) s.info.nrays, 1); /* (another wavelength grid: no Zeeman wavelengths) */
	memset(b.Q, 0xff, b.count * sizeof(double));                    /* NaN patterns: the call must overwrite them */
	MUST_(muCall(sv0, 1, s.info.mu, s.info.nrays, &b, &sp, &e_));
	CHECK(sp.stokes == 0 && sp.Q == NULL, "no field: stokes %d", sp.stokes);
	for (j = 0; j < b.count; j++)
		if (b.Q[j] != 0.0 || b.U[j] != 0.0 || b.V[j] != 0.0) {
			CHECK(0, "no field: Q, U, V are not zero at %zu", j);
			break;
		}
	muFree(&b);
	rh_solver_destroy(sv0);
	rh_atmos_destroy(a0);
	teardown(&s);
	freeColumn(&c);
	optIterLimit = "0.01";
	optIter      = 25;
	optScatter   = 2;
}

/* --- Two solvers on two threads of one model, each at client mu, are the results of
	   each alone, to the bit. A moving atmosphere with the hybrid PRD: the ray state
	   makes its own background and reaches the Jgas buffers -- ------------ */

typedef struct MuThread {
	Setup        *s;
	const Column *c;
	int           id;
	double        mu[5];
	MuBuf         b;
} MuThread;

static void *muThread(void *arg)
{
	MuThread     *t    = (MuThread *) arg;
	rh_atmos     *a    = columnAtmos(t->c, t->id);
	rh_solver    *sv   = newSolver(t->s);
	rh_solve_info info = newInfo();
	rh_spectrum   sp   = newSpectrum();
	int           rep;

	run(sv, a, &info, 0, RH_START_COLD);
	muAlloc(&t->b, (size_t) t->s->info.nspect * 5, 0);
	for (rep = 0; rep < 3; rep++) MUST_(muCall(sv, 0, t->mu, 5, &t->b, &sp, &e_));
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	return NULL;
}

static void testSynthMuThreads(void)
{
	Setup       s;
	Column      c;
	MuThread    solo[2], par[2];
	pthread_t   th[2];
	rh_env_desc ed;
	int         i;

	memset(&ed, 0, sizeof ed);
	ed.size     = sizeof ed;
	ed.nthreads = 1;
	optAngle    = "approximate";
	readColumn(&c, "Atmos/FALC_82.atmos");
	setup(&s, 3, 3, RH_MODEL_MOVING, &ed);
	for (i = 0; i < 2; i++) {
		static const double mus[2][5] = {{0.15, 0.4, 0.66, 0.9, 1.0}, {0.07, 0.3, 0.5, 0.71, 0.95}};

		solo[i] = (MuThread) {&s, &c, i, {0}, {0}};
		memcpy(solo[i].mu, mus[i], sizeof mus[i]);
		par[i] = solo[i];
		muThread(&solo[i]); /* alone */
	}
	for (i = 0; i < 2; i++) CHECK(pthread_create(&th[i], NULL, muThread, &par[i]) == 0, "pthread_create");
	for (i = 0; i < 2; i++) pthread_join(th[i], NULL);
	for (i = 0; i < 2; i++) {
		CHECK(!memcmp(solo[i].b.I, par[i].b.I, solo[i].b.count * sizeof(double)), "thread %d: the result at client mu differs from the solver alone", i);
		muFree(&solo[i].b);
		muFree(&par[i].b);
	}
	CHECK(memcmp(solo[0].mu, solo[1].mu, sizeof solo[0].mu) != 0, "unreachable");
	teardown(&s);
	freeColumn(&c);
	optAngle = "averaged";
}

/* --- After a compact restore (J is not in the blob: one formal solution with the populations fixed),
	   the call runs the synthesis of the model's rays first and is the model's ray at its mu (K = 1) -- */

static void testSynthMuRestore(void)
{
	CkEnv            E;
	CkOut            out;
	rh_solver       *sv;
	Blob             cp = {0}, rd;
	rh_spectrum      sp = newSpectrum();
	MuBuf            b;
	size_t           nspect, nrays, k;
	double          *mainI, d = 0.0;
	int              n;
	rh_synth_request r = {.size = sizeof r};

	optIterLimit = "1e-6";
	optIter      = 200;
	optScatter   = 100;
	ckOpen(&E, 1, 0);
	ckStops(&E, 2, 0, 0);
	CHECK(ckSolve(&E, &sv, &out) == RH_OK, "the solve that stops");
	MUST_(rh_solver_save(sv, RH_CHECKPOINT_COMPACT, blobWrite, &cp, &e_));
	rh_solver_destroy(sv);
	ckFree(&out);
	E.ck.off = 1;
	sv       = newSolver(&E.s);
	rd       = cp;
	rd.pos   = 0;
	MUST_(rh_solver_set_atmos(sv, E.a, 0, &e_));
	MUST_(rh_solver_restore(sv, blobRead, &rd, &e_));
	n = E.s.info.nrays;
	muAlloc(&b, (size_t) E.s.info.nspect * (size_t) n, 0);
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_)); /* the model's rays first: the scattering iteration from the J of the restore */
	mainI = viewCopy(sv, RH_Q_INTENSITY, &nspect, &nrays);
	MUST_(muCall(sv, 0, E.s.info.mu, n, &b, &sp, &e_));
	for (k = 0; k < (size_t) n; k++) d = fmax(d, colDiff(b.I, (size_t) n, k, mainI, nrays, k, nspect, 0));
	fprintf(stderr, "synthmu_restore: after a compact restore: max relative difference at the model's mu %.3e (iter_limit 1e-6)\n", d);
	CHECK(d <= 1e-6, "after a compact restore the ray differs from the model's ray by %.3e", d);
	free(mainI);
	muFree(&b);
	blobFree(&cp);
	rh_solver_destroy(sv);
	ckClose(&E);
	optIterLimit = "0.01";
	optIter      = 25;
	optScatter   = 2;
}

/* --- tests/e2e/synth_mu_rays.py: the options of a run of the program (a run.toml without
	   [[output.rays]]; relative file names are of the working directory) and its atmosphere
	   file, solved through the API, then the synthesis at the mu of the arguments.
	   out (little-endian): int32 nspect, nrays, nmu; mu[nmu]; I of the model's rays [nspect][nrays]; I of
	   the client's mu [nspect][nmu] -- ---------------------------------------- */

static void testSynthMuToml(const char *tomlfile, const char *atmosfile, const char *outfile, int nmu, char **mus)
{
	FILE            *f = fopen(tomlfile, "rb");
	char            *doc;
	long             len;
	rh_options      *opt;
	rh_tables       *tables;
	rh_model        *model;
	rh_model_info    info = {.size = sizeof info};
	Column           c;
	rh_atmos        *a;
	rh_solver       *sv;
	rh_solve_params  p  = defaults();
	rh_solve_info    si = newInfo();
	rh_synth_request r  = {.size = sizeof r};
	rh_spectrum      sp = newSpectrum();
	MuBuf            b;
	double          *mu = (double *) malloc((size_t) nmu * sizeof(double));
	double          *mainI;
	size_t           nspect, nrays;
	int              k, hdr[3];

	if (f == NULL) {
		fprintf(stderr, "FAIL: cannot read %s\n", tomlfile);
		exit(1);
	}
	fseek(f, 0, SEEK_END);
	len = ftell(f);
	fseek(f, 0, SEEK_SET);
	doc = (char *) malloc((size_t) len + 1);
	if (fread(doc, 1, (size_t) len, f) != (size_t) len) exit(1);
	fclose(f);
	for (k = 0; k < nmu; k++) mu[k] = atof(mus[k]);
	MUST_(rh_options_create(&opt, &e_));
	MUST_(rh_options_load_toml(opt, doc, (size_t) len, &e_));
	free(doc);
	MUST_(rh_tables_create_from_files(opt, fileEnv(), &tables, &e_));
	MUST_(rh_model_create(opt, tables, fileEnv(), 0, &model, &e_));
	MUST_(rh_model_info_get(model, &info, &e_));
	readColumn(&c, atmosfile);
	a = newAtmos(&c, 1.0);
	MUST_(rh_solver_create(model, NULL, &sv, &e_));
	MUST_(rh_solver_set_atmos(sv, a, 0, &e_));
	MUST_(rh_solver_init(sv, RH_START_COLD, &e_));
	MUST_(rh_solver_solve(sv, &p, &si, &e_));
	CHECK(si.converged, "the solve did not converge (%d iterations)", si.niter);
	MUST_(rh_solver_synthesize(sv, &r, &sp, &e_));
	mainI = viewCopy(sv, RH_Q_INTENSITY, &nspect, &nrays);
	muAlloc(&b, nspect * (size_t) nmu, 0);
	MUST_(muCall(sv, 0, mu, nmu, &b, &sp, &e_));
	f = fopen(outfile, "wb");
	CHECK(f != NULL, "cannot write %s", outfile);
	if (f != NULL) {
		hdr[0] = (int) nspect;
		hdr[1] = (int) nrays;
		hdr[2] = nmu;
		fwrite(hdr, sizeof(int), 3, f);
		fwrite(mu, sizeof(double), (size_t) nmu, f);
		fwrite(mainI, sizeof(double), nspect * nrays, f);
		fwrite(b.I, sizeof(double), nspect * (size_t) nmu, f);
		fclose(f);
	}
	free(mainI);
	free(mu);
	muFree(&b);
	rh_solver_destroy(sv);
	rh_atmos_destroy(a);
	rh_model_release(model);
	rh_tables_release(tables);
	rh_options_destroy(opt);
	freeColumn(&c);
}
/* ------- end ---------------------------- synthmu.c --------------- */

int main(int argc, char *argv[])
{
	const char *name;

	if (argc < 3) {
		fprintf(stderr, "usage: api_test NAME SRCDIR [OUTFILE]\n");
		return 64;
	}
	name   = argv[1];
	srcdir = argv[2];
	if (!strcmp(name, "compare"))
		testCompare(argc > 3 ? argv[3] : NULL);
	else if (!strcmp(name, "nomem"))
		testNomem(argc > 3 ? argv[3] : NULL, argc > 4 ? argv[4] : NULL);
	else if (!strcmp(name, "dump") && argc > 4)
		testDump(argv[3], argv[4]);
	else if (!strcmp(name, "threads"))
		testThreads();
	else if (!strcmp(name, "interleaved"))
		testInterleaved();
	else if (!strcmp(name, "warm"))
		testWarm();
	else if (!strcmp(name, "log_stop"))
		testLogStop();
	else if (!strcmp(name, "shared_solvers"))
		testShared();
	else if (!strcmp(name, "stop_shared"))
		testStopShared();
	else if (!strcmp(name, "inversion"))
		testInversion();
	else if (!strcmp(name, "ckpt_refuse"))
		testCheckpointRefuse();
	else if (!strcmp(name, "ckpt_corrupt"))
		testCheckpointCorrupt();
	else if (!strcmp(name, "ckpt_identity"))
		testCheckpointIdentity();
	else if (!strcmp(name, "ckpt_now"))
		testCheckpointNow(name);
	else if (!strcmp(name, "ckpt_compact_refuse"))
		testCheckpointCompactRefuse();
	else if (!strncmp(name, "ckpt_compact", 12))
		testCheckpointCompact(name);
	else if (!strncmp(name, "ckpt_", 5))
		testCheckpoint(name);
	else if (!strcmp(name, "jgas_thread_exit"))
		testJgasLeak();
	else if (!strcmp(name, "good_descriptor"))
		testGoodDescriptor();
	else if (!strncmp(name, "bad_", 4)) {
		if (!testBad(name)) {
			fprintf(stderr, "FAIL: no test %s\n", name);
			return 64;
		}
	} else if (!strncmp(name, "loader_", 7))
		testLoader(name);
	else if (!strncmp(name, "opt_", 4) || !strcmp(name, "tables_missing_file"))
		testOptions(name);
	else if (!strncmp(name, "args_", 5))
		testArgs(name);
	else if (!strncmp(name, "state_", 6))
		testState(name);
	else if (!strncmp(name, "synthmu_nodes", 13))
		testSynthMuNodes(name);
	else if (!strcmp(name, "synthmu_many"))
		testSynthMuMany();
	else if (!strcmp(name, "synthmu_lte"))
		testSynthMuLte();
	else if (!strcmp(name, "repeat"))
		testRepeat();
	else if (!strcmp(name, "mol_atmos_repeat"))
		testMolAtmosRepeat();
	else if (!strcmp(name, "synth_repeat"))
		testSynthRepeat();
	else if (!strcmp(name, "stats"))
		testStats();
	else if (!strcmp(name, "synthmu_refuse"))
		testSynthMuRefuse();
	else if (!strcmp(name, "synthmu_itop"))
		testSynthMuItop();
	else if (!strcmp(name, "synthmu_stokes"))
		testSynthMuStokes();
	else if (!strcmp(name, "synthmu_threads"))
		testSynthMuThreads();
	else if (!strcmp(name, "synthmu_restore"))
		testSynthMuRestore();
	else if (!strcmp(name, "synthmu_toml") && argc > 6)
		testSynthMuToml(argv[3], argv[4], argv[5], argc - 6, argv + 6);
	else if (!strcmp(name, "version")) {
		const char *s = rh_version_string();

		/* the library (api_so_version: librh.so) against this header */
		CHECK(rh_version() == RH_VERSION, "rh_version() %d, header RH_VERSION %d", rh_version(), RH_VERSION);
		CHECK(RH_VERSION == RH_VERSION_MAJOR * 10000 + RH_VERSION_MINOR * 100 + RH_VERSION_PATCH && RH_VERSION >= 30000, "RH_VERSION %d", RH_VERSION);
		CHECK(s != NULL && !strncmp(s, "3.0.0", 5) && (s[5] == '\0' || s[5] == ' '), "version string \"%s\"", s != NULL ? s : "(null)");
	} else if (!strcmp(name, "status_names")) {
		CHECK(!strcmp(rh_status_name(RH_E_STATE), "RH_E_STATE") && !strcmp(rh_status_name((rh_status) 99), "RH_E_UNKNOWN"), "names");
	} else {
		fprintf(stderr, "FAIL: no test %s\n", name);
		return 64;
	}
	if (failures > 0) {
		fprintf(stderr, "%s: %d checks failed\n", name, failures);
		return 1;
	}
	fprintf(stderr, "%s: ok\n", name);
	return 0;
}
