/* ------- file: -------------------------- test_geometry_errors.c --

	   The error paths of the geometry code (Q-59), in the process, so
	   that LeakSanitizer also checks the frees. Built three times, for
	   the 1-D (GEOM_1D), 2-D (GEOM_2D) and 3-D (GEOM_3D) geometry. Each
	   failure returns its status with the routine that recorded it, and
	   closes the files the function opened: the number of open file
	   descriptors is the same before and after (all are counted,
	   portably: CI also runs on macOS). The files are made in a
	   directory of the test's own:

	   -- 1-D: MULTIatmos of a file that does not open, of one that ends
		  early (getLine), of one with an unknown depth scale (the depth
		  scale is freed, the file closed) and of a complete one whose
		  magnetic field file does not open (readB; closed); getBoundary
		  of an irradiation file that does not open and of one that is
		  empty (closed); convertScales with a background that cannot be
		  read (readBackground) and with a reference optical depth that
		  does not increase (zero background opacity): the work arrays
		  are freed;
	   -- 2-D and 3-D: readAtmos of a file that does not open, of one
		  that ends early and of one with an invalid boundary value (the
		  XDR stream destroyed, the file closed); an angle set the
		  geometry does not know (initRays, RH_E_INPUT); a magnetic
		  field file that does not open (readB, the last read); a complete
		  atmosphere read (the file stays open for getBoundary) and then
		  getBoundary that cannot read the irradiation (the file closed);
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
#elif defined(GEOM_2D)
#define GEO(name) name##_2D
#else
#define GEO(name) name##_3D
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
/* --- A text file with the given contents --         -------------- */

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

	strcpy(rh->model.input.geometry_output, MISSING);
	expectError(GEO(writeGeometry)(rh, rh->solver.geometry), RH_E_DATA, "writeGeometry",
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

static RHAtmos  atm[8];
static Geometry geo[8];
static Grid     grid[8];
static int      Nused = -1;

static void fresh(void)
{
	if (Nused >= 0) atm[Nused] = rh->atmos;
	Nused++;
	memset(&rh->atmos, 0, sizeof(rh->atmos));
	/* what the atmosphere's reset cleared before Q-68 (4) and now lives in
	   the solver: the background file fields (their arrays belong to the
	   test, and so does the descriptor) and H-minus */
	rh->solver.background.backgrflags   = NULL;
	rh->solver.background.backgrrecno   = NULL;
	rh->solver.background.backgrbytes   = 0;
	rh->solver.background.backgretaexp  = 0;
	rh->solver.background.fd_background = 0;
	free(rh->solver.nHmin);
	rh->solver.nHmin            = NULL;
	rh->solver.nHmin_generation = 0;
	geo[Nused].rays             = &rh->model.rays;
	/* what a reader reads and writes: the atmosphere's grid and its geometry */
	geo[Nused].grid = rh->atmos.grid = &grid[Nused];
	rh->solver.geometry              = &geo[Nused];
}

static void testMULTI(void)
{
	int nopen = openFds();

	strcpy(rh->model.input.atmos_input, MISSING);
	fresh();
	expectError(MULTIatmos(rh), RH_E_DATA, "MULTIatmos",
				"Unable to open inputfile " MISSING, nopen, "atmosphere missing");

	/* --- Ends before the number of depth points --   -------------- */

	writeText(ATMOS, "TEST\nMass scale\n4.44\n");
	strcpy(rh->model.input.atmos_input, ATMOS);
	fresh();
	expectError(MULTIatmos(rh), RH_E_DATA, "getLine",
				"Reached end of input file", nopen, "atmosphere ends early");

	/* --- A depth scale that does not exist: the scale array is
		   freed and the file closed --                   -------------- */

	writeText(ATMOS, "TEST\nXscale\n4.44\n2\n"
					 "-4.0 9000.0 1.0e10 0.0 1.0\n"
					 "-3.0 8000.0 1.0e11 0.0 1.0\n");
	fresh();
	expectError(MULTIatmos(rh), RH_E_DATA, "MULTIatmos",
				"Unknown depth scale string in file " ATMOS ": Xscale", nopen,
				"unknown depth scale");

	/* --- A complete atmosphere whose magnetic field file does not
		   open: readB, the last read, fails and MULTIatmos closes the
		   atmosphere file --                             -------------- */

	writeText(ATMOS, "TEST\nMass scale\n4.44\n2\n"
					 "-4.0 9000.0 1.0e10 0.0 1.0\n"
					 "-3.0 8000.0 1.0e11 0.0 1.0\n");
	fresh();
	rh->model.rays.Nrays        = 1;
	rh->model.rays.angleSet.set = SET_VERTICAL;
	CHECK_OK(GEO(initRays)(rh));
	strcpy(rh->model.input.Stokes_input, MISSING);
	expectError(MULTIatmos(rh), RH_E_DATA, "readB",
				"Unable to open inputfile " MISSING, nopen, "magnetic field missing");
	strcpy(rh->model.input.Stokes_input, "none");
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

	rh->model.input.Nthreads            = 1;
	rh->model.spectrum.Nspect           = 1;
	rh->model.spectrum.lambda           = lambda;
	rh->model.spectrum.as               = as;
	rh->atmos.Nspace                    = 2;
	rh->atmos.nHtot                     = nHtot;
	rh->model.wght_per_H                = 1.4;
	rh->model.lambda_ref                = 500.0;
	rh->solver.background.backgrflags   = bflags;
	rh->solver.background.backgrrecno   = recno;
	rh->solver.background.backgrbytes   = sizeof(double);
	rh->solver.background.backgretaexp  = 0;
	rh->solver.background.fd_background = -1;
	strcpy(rh->atmos.ID, "test atmosphere");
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
	rh->solver.background.fd_background = fd;
	expectError(convertScales(rh, &g), RH_E_DATA, "convertScales",
				"reference optical depth tau_ref is not strictly increasing", nopen + 1,
				"tau_ref does not increase");
	close(fd);
	rh->solver.background.fd_background = -1;
	unlink("background.test");
}

static void testBoundary(void)
{
	static Grid grid;
	int         nopen = openFds();

	rh->atmos.grid         = &grid;
	grid.vboundary[TOP]    = IRRADIATED;
	grid.vboundary[BOTTOM] = THERMALIZED;
	int Nrays_saved        = rh->model.rays.Nrays;

	rh->model.rays.Nrays      = 2;
	rh->model.spectrum.Nspect = 3;

	strcpy(rh->model.input.Itop, MISSING);
	expectError(GEO(getBoundary)(rh), RH_E_DATA, "getBoundary",
				"Unable to open inputfile " MISSING, nopen, "irradiation missing");
	freeMatrix(rh, (void **) grid.Itop);

	writeText("Itop.test", "");
	strcpy(rh->model.input.Itop, "Itop.test");
	expectError(GEO(getBoundary)(rh), RH_E_DATA, "getBoundary",
				"Unable to read irradiation data at TOP of atmosphere", nopen,
				"irradiation empty");
	freeMatrix(rh, (void **) grid.Itop);
	strcpy(rh->model.input.Itop, "none");
	rh->model.rays.Nrays = Nrays_saved;
	rh->atmos.grid       = NULL;
}

#else

/* ------- 2-D and 3-D: the XDR atmosphere --          -------------- */

/* --- An atmosphere file of the geometry: a grid of 2 points in each
	   direction (Nz = 3), NHydr = 2, boundary values top and bottom;
	   upto: write only the items before it (0: all) -- ------------- */

enum { UPTO_ALL,
	   UPTO_GRID,
	   UPTO_BOUNDARY };

static void writeAtmos3(const char *path, int top, int bottom, int upto)
{
	FILE  *fp = fopen(path, "w");
	XDR    xdrs;
	int    Nx = 2, Ny = 2, Nz = 3, NHydr = 2, hb = PERIODIC, Nspace, n;
	double v[64], dx = 100.0, z[3] = {200.0, 100.0, 0.0};

	CHECK(fp != NULL, "cannot create %s", path);
	if (fp == NULL) return;
	xdrstdio_create(&xdrs, fp, XDR_ENCODE);
#if defined(GEOM_2D)
	(void) Ny;
	Nspace = Nx * Nz;
	xdr_int(&xdrs, &Nx);
	xdr_int(&xdrs, &Nz);
	if (upto != UPTO_GRID) {
		xdr_int(&xdrs, &NHydr);
		if (upto != UPTO_BOUNDARY) {
			xdr_int(&xdrs, &hb);
			xdr_int(&xdrs, &top);
			xdr_int(&xdrs, &bottom);
			for (n = 0; n < Nx; n++) xdr_double(&xdrs, &dx);
		}
	}
#else
	(void) hb;
	Nspace = Nx * Ny * Nz;
	xdr_int(&xdrs, &Nx);
	xdr_int(&xdrs, &Ny);
	xdr_int(&xdrs, &Nz);
	if (upto != UPTO_GRID) {
		xdr_int(&xdrs, &NHydr);
		if (upto != UPTO_BOUNDARY) {
			xdr_int(&xdrs, &top);
			xdr_int(&xdrs, &bottom);
			xdr_double(&xdrs, &dx);
			xdr_double(&xdrs, &dx);
		}
	}
#endif
	if (upto == UPTO_ALL) {
		for (n = 0; n < 3; n++) xdr_double(&xdrs, &z[n]);
		for (n = 0; n < Nspace; n++) v[n] = 6000.0; /* T */
		for (n = 0; n < Nspace; n++) xdr_double(&xdrs, &v[n]);
		for (n = 0; n < Nspace; n++) v[n] = 1.0e18; /* ne */
		for (n = 0; n < Nspace; n++) xdr_double(&xdrs, &v[n]);
#if defined(GEOM_2D)
		for (n = 0; n < 3 * Nspace; n++) v[n % Nspace] = 0.0; /* vturb, vx, vz */
		for (n = 0; n < 3 * Nspace; n++) xdr_double(&xdrs, &v[n % Nspace]);
#else
		for (n = 0; n < 4 * Nspace; n++) v[n % Nspace] = 0.0; /* vturb, vx, vy, vz */
		for (n = 0; n < 4 * Nspace; n++) xdr_double(&xdrs, &v[n % Nspace]);
#endif
		for (n = 0; n < NHydr * Nspace; n++) v[n % Nspace] = 1.0e20; /* nH */
		for (n = 0; n < NHydr * Nspace; n++) xdr_double(&xdrs, &v[n % Nspace]);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
}

/* --- Each reader call gets a zeroed rh->atmos and a geometry of its
	   own: what a reader puts there stays reachable in atm[] (the
	   atmosphere of the previous call is kept there; freeing it is
	   phase 4), so LeakSanitizer reports only what a failure itself
	   loses -- */

static RHAtmos  atm[8];
static Geometry geo[8];
static Grid     grid[8];
static int      Nused = -1;

static void fresh(void)
{
	if (Nused >= 0) atm[Nused] = rh->atmos;
	Nused++;
	memset(&rh->atmos, 0, sizeof(rh->atmos));
	/* what the atmosphere's reset cleared before Q-68 (4) and now lives in
	   the solver: the background file fields (their arrays belong to the
	   test, and so does the descriptor) and H-minus */
	rh->solver.background.backgrflags   = NULL;
	rh->solver.background.backgrrecno   = NULL;
	rh->solver.background.backgrbytes   = 0;
	rh->solver.background.backgretaexp  = 0;
	rh->solver.background.fd_background = 0;
	free(rh->solver.nHmin);
	rh->solver.nHmin            = NULL;
	rh->solver.nHmin_generation = 0;
	geo[Nused].rays             = &rh->model.rays;
	/* what a reader reads and writes: the atmosphere's grid and its geometry */
	geo[Nused].grid = rh->atmos.grid = &grid[Nused];
	rh->solver.geometry              = &geo[Nused];
}

static void testAtmos(void)
{
	int nopen = openFds();

	strcpy(rh->model.input.atmos_input, MISSING);
	fresh();
	expectError(GEO(readAtmos)(rh), RH_E_DATA, "readAtmos",
				"Unable to open inputfile " MISSING, nopen, "atmosphere missing");

	/* --- Ends after the grid size: the stream is destroyed and the
		   file closed --                                 -------------- */

	strcpy(rh->model.input.atmos_input, ATMOS);
	writeAtmos3(ATMOS, ZERO, THERMALIZED, UPTO_GRID);
#if defined(GEOM_2D)
	fresh();
	expectError(GEO(readAtmos)(rh), RH_E_DATA, "readAtmos",
				"Unable to read NHydr from file " ATMOS, nopen, "atmosphere ends early");
#else
	fresh();
	expectError(GEO(readAtmos)(rh), RH_E_DATA, "readAtmos",
				"Unable to read grid size and NHydr from file " ATMOS, nopen,
				"atmosphere ends early");
#endif

	/* --- A boundary value that does not exist --       -------------- */

	writeAtmos3(ATMOS, 7, THERMALIZED, UPTO_ALL);
#if defined(GEOM_2D)
	fresh();
	expectError(GEO(readAtmos)(rh), RH_E_DATA, "readAtmos",
				"Invalid boundary value at TOP: 7", nopen, "invalid boundary value");
#else
	fresh();
	expectError(GEO(readAtmos)(rh), RH_E_DATA, "readAtmos",
				"Invalid boundary condition value at TOP: 7", nopen, "invalid boundary value");
#endif

	/* --- An angle set the geometry does not know: initRays fails and
		   makes no rays; it makes them once the set is right -- ----- */

	writeAtmos3(ATMOS, IRRADIATED, THERMALIZED, UPTO_ALL);
	rh->model.rays.angleSet.set = (enum angleset) 99;
	expectError(GEO(initRays)(rh), RH_E_INPUT, "initRays", "Did not recognize angleset: 99", nopen,
				"unknown angle set");
	CHECK(rh->model.rays.mux == NULL, "%s", "a failed initRays made rays");
	rh->model.rays.angleSet.set = SET_A2;
	CHECK_OK(GEO(initRays)(rh));

	/* --- A magnetic field file that does not open: readB, the last
		   read, fails and the atmosphere file is closed -- ---------- */

	fresh();
	strcpy(rh->model.input.Stokes_input, MISSING);
	expectError(GEO(readAtmos)(rh), RH_E_DATA, "readB", "Unable to open inputfile " MISSING,
				nopen, "magnetic field missing");
	strcpy(rh->model.input.Stokes_input, "none");

	/* --- A complete atmosphere: the file stays open for getBoundary,
		   which cannot read the irradiation at the top and closes it */

	fresh();
	rh->model.spectrum.Nspect = 3;
	CHECK_OK(GEO(readAtmos)(rh));
	CHECK(openFds() == nopen + 1, "%s", "the atmosphere file is not open for getBoundary");
	expectError(GEO(getBoundary)(rh), RH_E_DATA, "getBoundary",
#if defined(GEOM_2D)
				"Unable to read proper amount from input atmosphere",
#else
				"Unable to read boundary irradiation from file " ATMOS,
#endif
				nopen, "irradiation missing");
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
	strcpy(rh->model.input.abund_input, RH_SOURCE_DIR "/Atoms/abundance.input");
	strcpy(rh->model.input.pfData, RH_SOURCE_DIR "/Atoms/pf_Kurucz.input");
	strcpy(rh->model.input.Stokes_input, "none");
	strcpy(rh->model.input.Itop, "none");
	rh->atmos.H_LTE = FALSE;

	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_geometry_errors: directory");
		return 1;
	}
#if defined(GEOM_1D)
	testMULTI();
	testBoundary();
	testScales();
	unlink("Itop.test");
#else
	testAtmos();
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
