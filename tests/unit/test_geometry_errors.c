/* ------- file: -------------------------- test_geometry_errors.c --

	   The error paths of the geometry code (Q-59), in the process, so
	   that LeakSanitizer also checks the frees. Built three times, for
	   the 1-D (GEOM_1D), 2-D (GEOM_2D) and 3-D (GEOM_3D) geometry. Each
	   failure returns its status with the routine that recorded it, and
	   closes the files the function opened: the number of open file
	   descriptors is the same before and after (all are counted,
	   portably: CI also runs on macOS). The files are made in a
	   directory of the test's own (atmos_file.h).

	   Since Q-74 c the program parses the atmosphere (rh_io) and the
	   geometry builds from what was parsed: the errors of the file
	   (it does not open, ends early, a magnetic field file that does
	   not open) are the parser's, those of the values (an unknown depth
	   scale, a boundary value that does not exist, a grid that is not
	   monotonic, height scale without nH) are the geometry's build, from
	   a file that parses complete. Both come through
	   rhReadAtmosphere and rhReadBoundary, the program's reading
	   (src/program/atmosread.c), whose context closes the file on
	   every failure:

	   -- 1-D: an atmosphere that does not open, that ends early
		  (getLine), with an unknown depth scale (build), with a height
		  scale and no nH (build), a magnetic field file that does not
		  open (readB), a complete one with and without the field; the
		  irradiation at the top: a file that does not open, one that
		  is empty and a good one; convertScales with a background
		  that cannot be read (readBackground) and with a reference
		  optical depth that does not increase (zero background
		  opacity): the work arrays are freed;
	   -- 2-D and 3-D: an atmosphere that does not open, that ends
		  early, with an invalid boundary value (build; the context
		  closed); an angle set the geometry does not know (initRays,
		  RH_E_INPUT); a magnetic field file that does not open (readB);
		  a complete atmosphere (the file is open in the context for
		  the boundary radiation) and a boundary read that cannot read
		  the irradiation (the file closed); generated atmospheres with
		  their boundary radiation after the atmosphere data (2-D: FIXED
		  horizontal boundaries, irradiated top and bottom; 3-D:
		  irradiated top and bottom) read through to the grid;
	   -- 2-D: the three short-characteristic solvers with a THERMALIZED
		  top boundary, which the 2-D reader accepts but the solvers do
		  not have (RH_E_DATA); setStencil with a negative fraction
		  (RH_E_NUMERIC);
	   -- all: writeGeometry and writeFlux to files that cannot be
		  opened.
	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "background.h"
#include "inputs.h"
#include "error.h"
#include "xdr.h"
#include "state.h"
#include "constant.h"
#include "geometryprogram.h"
#include "atmosio.h"
#include "atmosread.h"
#include "atmos_file.h"
#include "check.h"

#define MISSING "no_such_directory/no_such.file"
#define ATMOS   "atmos.test"

/* --- The number of open file descriptors --         -------------- */

static int openFds(void)
{
	long max = sysconf(_SC_OPEN_MAX);
	int  fd, count = 0;

	if (max < 0 || max > 4096) max = 4096;
	for (fd = 0; fd < max; fd++)
		if (fcntl(fd, F_GETFD) != -1) count++;
	return count;
}

/* --- The functions of the geometry under test carry its suffix
	   (Q-73): GEO(getBoundary) is getBoundary_1D, _2D or _3D -- --- */

#if defined(GEOM_1D)
#define GEO(name) name##_1D
#define GP        (&geometryProgram1D)
#elif defined(GEOM_2D)
#define GEO(name) name##_2D
#define GP        (&geometryProgram2D)
#else
#define GEO(name) name##_3D
#define GP        (&geometryProgram3D)
#endif

/* --- The recorded error is code from routine, its message contains
	   text; no file was left open; clears the error -- ------------- */

static void expectError(rh_status got, rh_status code, const char *routine,
						const char *text, int nopen, const char *what)
{
	CHECK(got == code && Failed(rh) && rh->error.code == code,
		  "%s: status %d, recorded %d, want %d", what, (int) got,
		  (int) rh->error.code, (int) code);
	CHECK(rh->error.routine && !strcmp(rh->error.routine, routine),
		  "%s: routine %s, want %s", what, rh->error.routine, routine);
	CHECK(rh->error.message && strstr(rh->error.message, text),
		  "%s: message \"%s\" lacks \"%s\"", what, rh->error.message, text);
	CHECK(openFds() == nopen, "%s: a file was left open", what);
	ClearError(rh);
}

#if defined(GEOM_1D)
/* --- A text file with the given contents --        -------------- */

static void writeText(const char *path, const char *text)
{
	FILE *fp = fopen(path, "w");

	CHECK(fp != NULL, "cannot create %s", path);
	if (fp == NULL) return;
	fputs(text, fp);
	fclose(fp);
}
#endif

/* --- The output files that cannot be opened --      -------------- */

static void testWriters(void)
{
	int nopen = openFds();

	strcpy(rh->options->input.geometry_output, MISSING);
	expectError(GEO(writeGeometry)(rh, rh->solver->geometry), RH_E_DATA, "writeGeometry",
				"Unable to open output file " MISSING, nopen, "geometry not written");
	expectError(GEO(writeFlux)(rh, MISSING), RH_E_DATA, "writeFlux",
				"Unable to open output", nopen, "flux not written");
}

#if defined(GEOM_1D)

/* ------- 1-D: the MULTI atmosphere and the irradiation -- -------- */

/* --- Each reader call gets a zeroed rh->atmos and a geometry of its
	   own: what a reader puts there stays reachable in atm[] (the
	   atmosphere of the previous call is kept there; freeing it is
	   phase 4), so LeakSanitizer reports only what a failure itself
	   loses -- */

static RHAtmos     atm[24];
static Geometry    geo[24];
static Grid        grid[24];
static AtmosReader ctx;
static int         Nused = -1;

static void fresh(void)
{
	if (Nused >= 0) atm[Nused] = *rh->atmos;
	Nused++;
	memset(rh->atmos, 0, sizeof(*rh->atmos));
	/* what the atmosphere's reset cleared before Q-68 (4) and now lives in
	   the solver: the background file fields (their arrays belong to the
	   test, and so does the descriptor) and H-minus */
	rh->solver->background.backgrflags = NULL;
	rh->solver->background.backgrrecno = NULL;
	storeDestroy(&rh->solver->background.store);
	free(rh->solver->nHmin);
	rh->solver->nHmin            = NULL;
	rh->solver->nHmin_generation = 0;
	geo[Nused].rays              = &rh->model->rays;
	/* what a reader reads and writes: the atmosphere's grid and its geometry */
	geo[Nused].grid = rh->atmos->grid = &grid[Nused];
	rh->solver->geometry              = &geo[Nused];
	atmosReaderInit(&ctx);
	rh->model->grid_set = FALSE; /* each atmosphere is the first of a model */
}

static void testMULTI(void)
{
	int nopen = openFds(), k, n;

	strcpy(rh->options->input.atmos_input, MISSING);
	fresh();
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "MULTIatmos",
				"Unable to open inputfile " MISSING, nopen, "atmosphere missing");

	/* --- Ends before the number of depth points -- ---------------- */

	writeText(ATMOS, "TEST\nMass scale\n4.44\n");
	strcpy(rh->options->input.atmos_input, ATMOS);
	fresh();
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "getLine",
				"Reached end of input file", nopen, "atmosphere ends early");

	/* --- Complete files whose values the build refuses: a depth scale
		   that does not exist, and a height scale without nH -- ------ */

	writeAtmos1D(ATMOS, "Xscale", 0);
	fresh();
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "MULTIatmos",
				"Unknown depth scale string in file " ATMOS ": Xscale", nopen, "unknown depth scale");
	writeAtmos1D(ATMOS, "Height", 0);
	fresh();
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "MULTIatmos",
				"Height scale should be COLUMNMASS when nH not supplied: File " ATMOS, nopen,
				"height scale without nH");

	/* --- A complete atmosphere whose magnetic field file does not
		   open: readB, parsed after the atmosphere, fails -- ---------- */

	writeAtmos1D(ATMOS, "Mass", 1);
	fresh();
	rh->model->rays.Nrays        = 1;
	rh->model->rays.angleSet.set = SET_VERTICAL;
	CHECK_OK(GEO(initRays)(rh));
	strcpy(rh->options->input.Stokes_input, MISSING);
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "readB",
				"Unable to open inputfile " MISSING, nopen, "magnetic field missing");

	/* --- A complete atmosphere with its field: the build from what
		   was parsed (the units, nHtot as the sum of the populations) --- */

	writeField("field.test", AF_NDEP);
	strcpy(rh->options->input.Stokes_input, "field.test");
	rh->options->input.xdr_endian = TRUE;
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(openFds() == nopen, "%s", "the files of a good 1-D read are not closed");
	CHECK(rh->atmos->Ndim == 1 && rh->atmos->Nspace == AF_NDEP && rh->atmos->N[0] == AF_NDEP &&
			  rh->atmos->NHydr == N_HYDROGEN_MULTI && rh->atmos->Stokes && !strcmp(rh->atmos->ID, "TESTATM"),
		  "%s", "1-D atmosphere header");
	CHECK(rh->atmos->gravity == POW10(4.44) * CM_TO_M, "gravity %g", rh->atmos->gravity);
	CHECK(grid[Nused].scale == COLUMN_MASS && grid[Nused].Ndep == AF_NDEP, "%s", "1-D grid");
	for (k = 0; k < AF_NDEP; k++) {
		double nHtot = 0.0;

		CHECK(rh->atmos->T[k] == afValue(AF_T, k) && rh->atmos->B[k] == afValue(AF_B, k) &&
				  rh->atmos->gamma_B[k] == afValue(AF_GAMMA, k) && rh->atmos->chi_B[k] == afValue(AF_CHI, k),
			  "T and the field at k = %d", k);
		CHECK(rh->atmos->ne[k] == afValue(AF_NE, k) / CUBE(CM_TO_M) &&
				  rh->atmos->vturb[k] == afValue(AF_VTURB, k) * KM_TO_M &&
				  grid[Nused].vel[k] == afValue(AF_VX, k) * KM_TO_M,
			  "units at k = %d", k);
		CHECK(grid[Nused].cmass[k] == POW10(-4.0 + k) * (G_TO_KG / SQ(CM_TO_M)), "cmass at k = %d", k);
		for (n = 0; n < N_HYDROGEN_MULTI; n++) {
			CHECK(rh->atmos->nH[n][k] == afValue(AF_NH0 + n, k) / CUBE(CM_TO_M), "nH[%d][%d]", n, k);
			nHtot += rh->atmos->nH[n][k];
		}
		CHECK(rh->atmos->nHtot[k] == nHtot, "nHtot at k = %d", k);
	}
	CHECK(rh->atmos->moving, "%s", "a velocity of 250 m/s is not moving");
	strcpy(rh->options->input.Stokes_input, "none");
	unlink("field.test");

	fresh(); /* what the last read made is in atm[] now */
}

/* --- convertScales: a background that cannot be read (readBackground)
	   and a reference optical depth that does not increase (the
	   background opacity read is zero): the active set and the density
	   are freed (LeakSanitizer) --                  -------------- */

static void testScales(void)
{
	static double lambda[1] = {500.0}, height[2], tau[2], cmass[2] = {1.0e-2, 1.0e-1},
				  nHtot[2] = {1.0e20, 1.0e21};
	static int       recno[1];
	static flags     bflags[1];
	static ActiveSet as[1];
	static Geometry  g;
	static Grid      gr;
	char             zeros[16 * 2 * sizeof(double)];
	int              nopen = openFds(), fd;

	rh->run.Nthreads                   = 1;
	rh->model->spectrum.Nspect         = 1;
	rh->model->spectrum.lambda         = lambda;
	rh->model->spectrum.as             = as;
	rh->atmos->Nspace                  = 2;
	rh->atmos->nHtot                   = nHtot;
	rh->model->wght_per_H              = 1.4;
	rh->model->lambda_ref              = 500.0;
	rh->solver->background.backgrflags = bflags;
	rh->solver->background.backgrrecno = recno;
	storeDestroy(&rh->solver->background.store);
	rh->solver->background.store = fileStoreFromFd(rh, -1);
	rh->solver->background.store->ops->set_format(rh->solver->background.store, sizeof(double), 0);
	strcpy(rh->atmos->ID, "test atmosphere");
	g.grid          = &gr;
	g.grid->Ndep    = 2;
	g.grid->scale   = COLUMN_MASS;
	g.grid->height  = height;
	g.grid->cmass   = cmass;
	g.grid->tau_ref = tau;

	expectError(convertScales(rh, &g), RH_E_DATA, "readBackground",
				"Error reading file", nopen, "background not readable");

	memset(zeros, 0, sizeof(zeros));
	fd = open("background.test", O_RDWR | O_CREAT | O_TRUNC, 0644);
	CHECK(fd >= 0 && write(fd, zeros, sizeof(zeros)) == (ssize_t) sizeof(zeros), "%s",
		  "cannot write background.test");
	storeDestroy(&rh->solver->background.store);
	rh->solver->background.store = fileStoreFromFd(rh, fd);
	rh->solver->background.store->ops->set_format(rh->solver->background.store, sizeof(double), 0);
	expectError(convertScales(rh, &g), RH_E_DATA, "convertScales",
				"reference optical depth tau_ref is not strictly increasing", nopen + 1,
				"tau_ref does not increase");
	storeDestroy(&rh->solver->background.store); /* closes fd */
	unlink("background.test");
}

static void testBoundary(void)
{
	int nopen       = openFds(), s, r;
	int Nrays_saved = rh->model->rays.Nrays;

	rh->model->rays.Nrays      = 2;
	rh->model->spectrum.Nspect = 3;
	writeAtmos1D(ATMOS, "Mass", 1);
	strcpy(rh->options->input.atmos_input, ATMOS);

	/* --- The irradiation that does not open, is empty, is too short
		   for the wavelengths, and a good one -- ------------------- */

	strcpy(rh->options->input.Itop, MISSING);
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(ctx.plan.top && !ctx.plan.bottom, "%s", "the plan of an irradiated top");
	expectError(rhReadBoundary(rh, GP, &ctx), RH_E_DATA, "getBoundary",
				"Unable to open inputfile " MISSING, nopen, "irradiation missing");
	CHECK(grid[Nused].Itop == NULL, "%s", "a missing irradiation made the matrix");

	writeText("Itop.test", "");
	strcpy(rh->options->input.Itop, "Itop.test");
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	expectError(rhReadBoundary(rh, GP, &ctx), RH_E_DATA, "getBoundary",
				"Unable to read irradiation data at TOP of atmosphere", nopen,
				"irradiation empty");
	writeXdrValues("Itop.test", AF_ITOP, 5);
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	expectError(rhReadBoundary(rh, GP, &ctx), RH_E_DATA, "getBoundary",
				"Unable to read irradiation data at TOP of atmosphere", nopen,
				"irradiation for fewer wavelengths");
	CHECK(grid[Nused].Itop == NULL, "%s", "a failed irradiation made the matrix");

	writeXdrValues("Itop.test", AF_ITOP, 6);
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK_OK(rhReadBoundary(rh, GP, &ctx));
	CHECK(openFds() == nopen, "%s", "the irradiation file is not closed");
	for (s = 0; s < 3; s++)
		for (r = 0; r < 2; r++)
			CHECK(grid[Nused].Itop[s][r] == afValue(AF_ITOP, s * 2 + r), "Itop[%d][%d]", s, r);

	/* --- No irradiation: nothing is read -- ----------------------- */

	strcpy(rh->options->input.Itop, "none");
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(!ctx.plan.top, "%s", "the plan of a ZERO top");
	CHECK_OK(rhReadBoundary(rh, GP, &ctx));
	CHECK(grid[Nused].Itop == NULL, "%s", "a ZERO top has radiation");
	unlink("Itop.test");

	fresh();
	rh->model->rays.Nrays = Nrays_saved;
}

/* --- A failed parse leaves the atmosphere of the last good read and
	   its boundary plan as they were: a re-read of a bad file, then the
	   irradiation of the first atmosphere is still read -- ---------- */

static void testFailedReread(void)
{
	int          nopen       = openFds(), s, r;
	int          Nrays_saved = rh->model->rays.Nrays;
	double      *T;
	int          generation;
	BoundaryPlan plan;

	rh->model->rays.Nrays      = 2;
	rh->model->spectrum.Nspect = 3;
	writeAtmos1D(ATMOS, "Mass", 1);
	writeXdrValues("Itop.test", AF_ITOP, 6);
	strcpy(rh->options->input.atmos_input, ATMOS);
	strcpy(rh->options->input.Itop, "Itop.test");
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(ctx.plan.top, "%s", "the plan of an irradiated top");
	T          = rh->atmos->T;
	generation = rh->atmos->generation;
	plan       = ctx.plan;

	writeText("bad.test", "TEST\nMass scale\n4.44\n");
	strcpy(rh->options->input.atmos_input, "bad.test");
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "getLine",
				"Reached end of input file", nopen, "re-read of a bad atmosphere");
	CHECK(rh->atmos->T == T && rh->atmos->generation == generation, "%s",
		  "a failed parse changed the atmosphere");
	CHECK(!memcmp(&ctx.plan, &plan, sizeof(plan)) && ctx.plan.top, "%s",
		  "a failed parse changed the boundary plan");
	CHECK_OK(rhReadBoundary(rh, GP, &ctx));
	CHECK(grid[Nused].Itop != NULL, "%s", "no irradiation after a failed re-read");
	for (s = 0; s < 3; s++)
		for (r = 0; r < 2; r++)
			CHECK(grid[Nused].Itop[s][r] == afValue(AF_ITOP, s * 2 + r), "Itop[%d][%d]", s, r);
	unlink("Itop.test");
	unlink("bad.test");

	fresh();
	rh->model->rays.Nrays = Nrays_saved;
}

#else

/* ------- 2-D and 3-D: the XDR atmosphere --          -------------- */

/* --- The atmosphere file of the geometry: a grid of AF_NX points in
	   x (AF_NY in y in 3-D) and AF_NZ in z, NHydr = 2; the boundary
	   values top and bottom, and for 2-D the horizontal boundary
	   (PERIODIC unless the test says FIXED); part says how much is
	   written (atmos_file.h), Nspect the wavelengths of the boundary
	   radiation after the atmosphere data -- ----------------------- */

#if defined(GEOM_2D)
static void writeAtmosFile(const char *path, int hb, int top, int bottom, int part, int Nspect)
{
	writeAtmos2D(path, hb, top, bottom, part, Nspect);
}
#define NSPACE_G (AF_NX * AF_NZ)
#else
static void writeAtmosFile(const char *path, int hb, int top, int bottom, int part, int Nspect)
{
	(void) hb;
	writeAtmos3D(path, top, bottom, part, Nspect);
}
#define NSPACE_G (AF_NX * AF_NY * AF_NZ)
#endif

/* --- Each reader call gets a zeroed rh->atmos and a geometry of its
	   own: what a reader puts there stays reachable in atm[] (the
	   atmosphere of the previous call is kept there; freeing it is
	   phase 4), so LeakSanitizer reports only what a failure itself
	   loses -- */

static RHAtmos     atm[24];
static Geometry    geo[24];
static Grid        grid[24];
static AtmosReader ctx;
static int         Nused = -1;

static void fresh(void)
{
	if (Nused >= 0) atm[Nused] = *rh->atmos;
	Nused++;
	memset(rh->atmos, 0, sizeof(*rh->atmos));
	/* what the atmosphere's reset cleared before Q-68 (4) and now lives in
	   the solver: the background file fields (their arrays belong to the
	   test, and so does the descriptor) and H-minus */
	rh->solver->background.backgrflags = NULL;
	rh->solver->background.backgrrecno = NULL;
	storeDestroy(&rh->solver->background.store);
	free(rh->solver->nHmin);
	rh->solver->nHmin            = NULL;
	rh->solver->nHmin_generation = 0;
	geo[Nused].rays              = &rh->model->rays;
	/* what a reader reads and writes: the atmosphere's grid and its geometry */
	geo[Nused].grid = rh->atmos->grid = &grid[Nused];
	rh->solver->geometry              = &geo[Nused];
	atmosReaderInit(&ctx);
	rh->model->grid_set = FALSE; /* each atmosphere is the first of a model */
}

/* --- The grid of the atmosphere read last -- --------------------- */

#define GRID (grid[Nused])

static void testAtmos(void)
{
	int nopen = openFds();

	strcpy(rh->options->input.atmos_input, MISSING);
	fresh();
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "readAtmos",
				"Unable to open inputfile " MISSING, nopen, "atmosphere missing");

	/* --- Ends after the grid size: the stream is destroyed and the
		   file closed --                                 -------------- */

	strcpy(rh->options->input.atmos_input, ATMOS);
	writeAtmosFile(ATMOS, AF_PERIODIC, AF_ZERO, AF_THERMALIZED, AF_GRID, 0);
	fresh();
#if defined(GEOM_2D)
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "readAtmos",
				"Unable to read NHydr from file " ATMOS, nopen, "atmosphere ends early");
#else
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "readAtmos",
				"Unable to read grid size and NHydr from file " ATMOS, nopen,
				"atmosphere ends early");
#endif

	/* --- A complete file with a boundary value that does not exist:
		   the build refuses it and the context is closed -- --------- */

	writeAtmosFile(ATMOS, AF_PERIODIC, 7, AF_THERMALIZED, AF_NO_TAIL, 0);
	fresh();
#if defined(GEOM_2D)
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "readAtmos",
				"Invalid boundary value at TOP: 7", nopen, "invalid boundary value");
#else
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "readAtmos",
				"Invalid boundary condition value at TOP: 7", nopen, "invalid boundary value");
#endif

	/* --- An angle set the geometry does not know: initRays fails and
		   makes no rays; it makes them once the set is right -- ----- */

	writeAtmosFile(ATMOS, AF_PERIODIC, AF_IRRADIATED, AF_THERMALIZED, AF_NO_TAIL, 0);
	rh->model->rays.angleSet.set = (enum angleset) 99;
	expectError(GEO(initRays)(rh), RH_E_INPUT, "initRays", "Did not recognize angleset: 99", nopen,
				"unknown angle set");
	CHECK(rh->model->rays.mux == NULL, "%s", "a failed initRays made rays");
	rh->model->rays.angleSet.set = SET_A2;
	CHECK_OK(GEO(initRays)(rh));

	/* --- A magnetic field file that does not open: readB, parsed after
		   the atmosphere, fails and the atmosphere file is closed -- -- */

	fresh();
	strcpy(rh->options->input.Stokes_input, MISSING);
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "readB", "Unable to open inputfile " MISSING,
				nopen, "magnetic field missing");
	strcpy(rh->options->input.Stokes_input, "none");

	/* --- A complete atmosphere: the file stays open in the context
		   for the boundary radiation, which is not in it, so that
		   the boundary read fails and closes it -- ------------------ */

	fresh();
	rh->model->spectrum.Nspect = 3;
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(openFds() == nopen + 1, "%s", "the atmosphere file is not open for the boundary radiation");
	CHECK(ctx.plan.top && !ctx.plan.bottom, "%s", "the plan of an irradiated top");
	expectError(rhReadBoundary(rh, GP, &ctx),
#if defined(GEOM_2D)
				RH_E_DATA, "getBoundary", "Unable to read proper amount from input atmosphere",
#else
				RH_E_DATA, "getBoundary", "Unable to read boundary irradiation from file " ATMOS,
#endif
				nopen, "irradiation missing");
	CHECK(GRID.Itop == NULL, "%s", "a failed boundary read made the matrix");

	/* --- The context is the program's: closing it makes the file go --- */

	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(openFds() == nopen + 1, "%s", "the context does not hold the file");
	atmosReaderClose(&ctx);
	CHECK(openFds() == nopen, "%s", "atmosReaderClose left the file open");
}

/* --- Generated atmospheres with the boundary radiation after the
	   atmosphere data: the build from what was parsed (units, nHtot,
	   the grid), the plan, and the radiation read through to the
	   grid, equal to what was written -- ------------------------- */

static void checkRows(double **m, int tag, int Nrow, int Ncol, const char *what)
{
	int s, l, bad = 0;

	CHECK(m != NULL, "%s: not read", what);
	if (m == NULL) return;
	for (s = 0; s < Nrow; s++)
		for (l = 0; l < Ncol; l++)
			if (m[s][l] != afValue(tag, s * Ncol + l)) bad++;
	CHECK(bad == 0, "%s: %d of %d values differ from the file", what, bad, Nrow * Ncol);
}

static void testTail(void)
{
	int k, n, nopen = openFds(), Nspect = 2, Nspace = NSPACE_G;

	strcpy(rh->options->input.atmos_input, ATMOS);
	rh->model->spectrum.Nspect = Nspect;

	/* --- Irradiated top and bottom (2-D: FIXED horizontal boundaries
		   too), the tail written for two wavelengths -- ------------- */

	writeAtmosFile(ATMOS, AF_FIXED, AF_IRRADIATED, AF_IRRADIATED, AF_ALL, Nspect);
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(openFds() == nopen + 1, "%s", "the atmosphere file is not open for its tail");
	CHECK(ctx.plan.top && ctx.plan.bottom, "%s", "the plan of an irradiated top and bottom");
#if defined(GEOM_2D)
	CHECK(ctx.plan.left_right && ctx.plan.Nhoriz == AF_NX && ctx.plan.Nvert == AF_NZ, "%s",
		  "the plan of FIXED horizontal boundaries");
	CHECK(GRID.hboundary == FIXED && GRID.bvalue[TOP] == IRRADIATED && GRID.bvalue[BOTTOM] == IRRADIATED &&
			  GRID.Nx == AF_NX && GRID.Nz == AF_NZ,
		  "%s", "2-D grid conditions");
	CHECK(GRID.dx[0] == afValue(AF_DX, 0) * KM_TO_M && GRID.dx[1] == afValue(AF_DX, 1) * KM_TO_M &&
			  GRID.dx[2] == afValue(AF_DX, 2),
		  "%s", "2-D dx (the last increment of a FIXED grid is not scaled)");
	CHECK(GRID.x[0] == 0.0 && GRID.x[2] == GRID.x[1] + GRID.dx[1] && GRID.dz[0] == 100.0 * KM_TO_M &&
			  GRID.dz[1] == 0.0 && GRID.z[0] == 200.0 * KM_TO_M,
		  "%s", "2-D x, z and dz");
	for (k = 0; k < Nspace; k++)
		CHECK(GRID.vx[k] == afValue(AF_VX, k) * KM_TO_M && GRID.vz[k] == afValue(AF_VZ, k) * KM_TO_M,
			  "velocities at k = %d", k);
#else
	CHECK(!ctx.plan.left_right && ctx.plan.Nhoriz == AF_NX * AF_NY, "%s", "the plan of 3-D");
	CHECK(GRID.z_boundary_value[TOP] == IRRADIATED && GRID.z_boundary_value[BOTTOM] == IRRADIATED &&
			  GRID.Nx == AF_NX && GRID.Ny == AF_NY && GRID.Nz == AF_NZ && GRID.Nplane == AF_NX * AF_NY,
		  "%s", "3-D grid conditions");
	CHECK(GRID.dx == 100.0 * KM_TO_M && GRID.dy == 50.0 * KM_TO_M && GRID.z[1] == 100.0 * KM_TO_M, "%s",
		  "3-D dx, dy and z");
	for (k = 0; k < Nspace; k++)
		CHECK(GRID.vx[k] == afValue(AF_VX, k) * KM_TO_M && GRID.vy[k] == afValue(AF_VY, k) * KM_TO_M &&
				  GRID.vz[k] == afValue(AF_VZ, k) * KM_TO_M,
			  "velocities at k = %d", k);
#endif
	CHECK(rh->atmos->Nspace == Nspace && rh->atmos->NHydr == AF_NH && !rh->atmos->Stokes, "%s", "atmosphere sizes");
	CHECK(strstr(rh->atmos->ID, ATMOS) == rh->atmos->ID, "ID %s", rh->atmos->ID);
	for (k = 0; k < Nspace; k++) {
		double nHtot = 0.0;

		CHECK(rh->atmos->T[k] == afValue(AF_T, k) && rh->atmos->ne[k] == afValue(AF_NE, k) &&
				  rh->atmos->vturb[k] == afValue(AF_VTURB, k) * KM_TO_M,
			  "T, ne and vturb at k = %d", k);
		for (n = 0; n < AF_NH; n++) {
			CHECK(rh->atmos->nH[n][k] == afValue(AF_NH0 + n, k), "nH[%d][%d]", n, k);
			nHtot += rh->atmos->nH[n][k];
		}
		CHECK(rh->atmos->nHtot[k] == nHtot, "nHtot at k = %d", k);
	}
	CHECK(rh->atmos->moving, "%s", "a velocity of hundreds of m/s is not moving");

	CHECK_OK(rhReadBoundary(rh, GP, &ctx));
	CHECK(openFds() == nopen, "%s", "the atmosphere file is not closed after its tail");
#if defined(GEOM_2D)
	checkRows(GRID.Itop, AF_ITOP, Nspect, AF_NX, "2-D Itop");
	checkRows(GRID.Ibottom, AF_IBOTTOM, Nspect, AF_NX, "2-D Ibottom");
	checkRows(GRID.Ileft, AF_ILEFT, Nspect, AF_NZ, "2-D Ileft");
	checkRows(GRID.Iright, AF_IRIGHT, Nspect, AF_NZ, "2-D Iright");
#else
	checkRows(GRID.Itop, AF_ITOP, Nspect, AF_NX * AF_NY, "3-D Itop");
	checkRows(GRID.Ibottom, AF_IBOTTOM, Nspect, AF_NX * AF_NY, "3-D Ibottom");
#endif

	/* --- The wrong number of wavelengths: the file is too short -- --- */

	fresh();
	rh->model->spectrum.Nspect = Nspect + 1;
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	expectError(rhReadBoundary(rh, GP, &ctx), RH_E_DATA, "getBoundary",
#if defined(GEOM_2D)
				"Unable to read proper amount from input atmosphere",
#else
				"Unable to read boundary irradiation from file " ATMOS,
#endif
				nopen, "the tail for fewer wavelengths");
	CHECK(GRID.Itop == NULL && GRID.Ibottom == NULL, "%s", "a failed tail kept matrices");

	/* --- Only the top irradiated: the file holds that and no more -- */

	writeAtmosFile(ATMOS, AF_PERIODIC, AF_IRRADIATED, AF_THERMALIZED, AF_ALL, Nspect);
	fresh();
	rh->model->spectrum.Nspect = Nspect;
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK_OK(rhReadBoundary(rh, GP, &ctx));
#if defined(GEOM_2D)
	checkRows(GRID.Itop, AF_ITOP, Nspect, AF_NX, "2-D Itop alone");
#else
	checkRows(GRID.Itop, AF_ITOP, Nspect, AF_NX * AF_NY, "3-D Itop alone");
#endif
	CHECK(GRID.Ibottom == NULL, "%s", "radiation that is not irradiated was read");
#if defined(GEOM_2D)
	CHECK(GRID.Ileft == NULL, "%s", "side radiation of PERIODIC boundaries was read");
#endif

	/* --- Ray mode of 3-D reads no boundary: the file stays open in the
		   context until it is closed (B-102); it holds none here --- */

	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(openFds() == nopen + 1, "%s", "the context does not hold the file");
	atmosReaderClose(&ctx);
	CHECK(openFds() == nopen, "%s", "the context did not close the file");

	fresh(); /* what the last read made is in atm[] now */
}

/* --- A failed parse leaves the atmosphere of the last good read and
	   its boundary plan as they were. The file of the new parse
	   replaces the old stream, so the tail of the first file is
	   gone: the boundary read says so (and does not assign) -- ---- */

static void testFailedReread(void)
{
	int          nopen = openFds(), Nspect = 2;
	double      *T;
	int          generation;
	BoundaryPlan plan;

	strcpy(rh->options->input.atmos_input, ATMOS);
	rh->model->spectrum.Nspect = Nspect;
	writeAtmosFile(ATMOS, AF_FIXED, AF_IRRADIATED, AF_IRRADIATED, AF_ALL, Nspect);
	fresh();
	CHECK_OK(rhReadAtmosphere(rh, GP, &ctx));
	CHECK(ctx.plan.top && ctx.plan.bottom, "%s", "the plan of an irradiated top and bottom");
	T          = rh->atmos->T;
	generation = rh->atmos->generation;
	plan       = ctx.plan;

	writeAtmosFile("bad.test", AF_PERIODIC, AF_ZERO, AF_THERMALIZED, AF_GRID, 0);
	strcpy(rh->options->input.atmos_input, "bad.test");
	expectError(rhReadAtmosphere(rh, GP, &ctx), RH_E_DATA, "readAtmos",
#if defined(GEOM_2D)
				"Unable to read NHydr from file bad.test",
#else
				"Unable to read grid size and NHydr from file bad.test",
#endif
				nopen, "re-read of a bad atmosphere");
	CHECK(rh->atmos->T == T && rh->atmos->generation == generation, "%s",
		  "a failed parse changed the atmosphere");
	CHECK(!memcmp(&ctx.plan, &plan, sizeof(plan)) && ctx.plan.top && ctx.plan.bottom, "%s",
		  "a failed parse changed the boundary plan");
	strcpy(rh->options->input.atmos_input, ATMOS);
	expectError(rhReadBoundary(rh, GP, &ctx), RH_E_STATE, "getBoundary", "is not open", nopen,
				"boundary read after a failed re-read");
	CHECK(GRID.Itop == NULL && GRID.Ibottom == NULL, "%s", "a boundary read without a file made matrices");
	unlink("bad.test");

	fresh();
}

#endif

#if defined(GEOM_2D)

/* ------- 2-D: the solvers and the stencils --       -------------- */

static void testSolvers(void)
{
	static Geometry geo;
	static Grid     grid;
	static Rays     rays;
	static double   mux[1] = {0.5}, chi[6], S[6], I[6], *Sv[4], *Iv[4], buf[2][24];
	Stencil         st;
	int             nopen = openFds();

	geo.rays              = &rays;
	geo.grid              = &grid;
	geo.grid->Nx          = 2;
	geo.grid->Nz          = 3;
	geo.grid->hboundary   = PERIODIC;
	geo.grid->bvalue[TOP] = THERMALIZED;
	geo.rays->mux         = mux;
	for (int n = 0; n < 4; n++) {
		Sv[n] = buf[0] + 6 * n;
		Iv[n] = buf[1] + 6 * n;
	}
	expectError(Piecewise_Linear_2D(rh, &geo, 0, 0, FALSE, chi, S, I, NULL), RH_E_DATA,
				"Piecewise_Linear_2D", "Boundary condition THERMALIZED not implemented for TOP",
				nopen, "linear solver, THERMALIZED top");
	expectError(Piecewise_Bezier3_2D(rh, &geo, 0, 0, FALSE, chi, S, I, NULL), RH_E_DATA,
				"Piecewise_Bezier3_2D", "Boundary condition THERMALIZED not implemented for TOP",
				nopen, "Bezier solver, THERMALIZED top");
	expectError(Piece_Stokes_Bezier3_2D(rh, &geo, 0, 0, FALSE, chi, Sv, Iv, NULL), RH_E_DATA,
				"Piecewise_Bezier3_2D", "Boundary condition THERMALIZED not implemented for TOP",
				nopen, "polarized solver, THERMALIZED top");

	expectError(GEO(setStencil)(rh, &geo, &st, UPWIND, HORIZONTAL, 1.0, -0.5, 0, 1, SC_LINEAR, DOWN),
				RH_E_NUMERIC, "setStencil", "Fractional index for interpolation should be > 0.0",
				nopen, "negative fraction");
}

#endif

int main(void)
{
	char dir[] = "test_geometry_errors_XXXXXX";

	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;
	strcpy(rh->options->input.abund_input, RH_SOURCE_DIR "/Atoms/abundance.input");
	strcpy(rh->options->input.pfData, RH_SOURCE_DIR "/Atoms/pf_Kurucz.input");
	strcpy(rh->options->input.Stokes_input, "none");
	strcpy(rh->options->input.Itop, "none");
	rh->atmos->H_LTE = FALSE;

	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_geometry_errors: directory");
		return 1;
	}
#if defined(GEOM_1D)
	testMULTI();
	testBoundary();
	testFailedReread();
	testScales();
#else
	testAtmos();
	testTail();
	testFailedReread();
#endif
#if defined(GEOM_2D)
	testSolvers();
#endif
	testWriters();
	unlink(ATMOS);
	if (chdir("..") == 0) rmdir(dir);

	return check_summary(
#if defined(GEOM_1D)
		"test_geometry_errors_1d"
#elif defined(GEOM_2D)
		"test_geometry_errors_2d"
#else
		"test_geometry_errors_3d"
#endif
	);
}
