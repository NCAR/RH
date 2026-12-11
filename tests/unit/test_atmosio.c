/* ------- file: -------------------------- test_atmosio.c ----------

	   The parsers of the atmosphere, the boundary radiation and the
	   reader context of rh_io (Q-74 c, atmosio.c), in the process, so
	   that LeakSanitizer also checks the frees. The files are
	   generated (atmos_file.h; the shipped 2-D and 3-D atmospheres have
	   no boundary radiation after the atmosphere data, so this is the
	   test of the continuation of the XDR stream): a good file parses
	   into the structure with the numbers of the file, a malformed one
	   fails with the message of the reader of old and closes what it
	   opened (the number of open file descriptors is the same before
	   and after, except for the 2-D and 3-D atmosphere file that the
	   context keeps open for the boundary radiation), the boundary
	   parse of 2-D and 3-D continues the stream of the atmosphere
	   (Itop, Ibottom, and for FIXED horizontal boundaries Ileft and
	   Iright, as written) and a boundary parse with a wrong number of
	   wavelengths fails with the message of old.

	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "xdr.h"
#include "state.h"
#include "atmosio.h"
#include "atmos_file.h"
#include "check.h"

#define MISSING "no_such_directory/no_such.file"
#define ATMOS   "atmos.test"

static int openFds(void)
{
	long max = sysconf(_SC_OPEN_MAX);
	int  fd, count = 0;

	if (max < 0 || max > 4096) max = 4096;
	for (fd = 0; fd < max; fd++)
		if (fcntl(fd, F_GETFD) != -1) count++;
	return count;
}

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

static void writeText(const char *path, const char *text)
{
	FILE *fp = fopen(path, "w");

	CHECK(fp != NULL, "cannot create %s", path);
	if (fp == NULL) return;
	fputs(text, fp);
	fclose(fp);
}

/* --- The array holds what afValue says -- ----------------------- */

static void checkArray(const double *a, int tag, int n, const char *what)
{
	int k, bad = 0;

	CHECK(a != NULL, "%s: not parsed", what);
	if (a == NULL) return;
	for (k = 0; k < n; k++)
		if (a[k] != afValue(tag, k)) bad++;
	CHECK(bad == 0, "%s: %d of %d values differ from the file", what, bad, n);
}

static void checkRows(double **m, int tag, int Nrow, int Ncol, const char *what)
{
	int s, l, bad = 0;

	CHECK(m != NULL, "%s: not parsed", what);
	if (m == NULL) return;
	for (s = 0; s < Nrow; s++)
		for (l = 0; l < Ncol; l++)
			if (m[s][l] != afValue(tag, s * Ncol + l)) bad++;
	CHECK(bad == 0, "%s: %d of %d values differ from the file", what, bad, Nrow * Ncol);
}

/* ------- 1-D -- ---------------------------------------------- */

static void test1D(void)
{
	Atmos1DData d;
	AtmosReader ctx;
	AtmosData   ad;
	int         nopen = openFds();

	atmosReaderInit(&ctx);
	strcpy(rh->options->input.atmos_input, MISSING);
	expectError(parseAtmos1D(rh, &ctx, &d), RH_E_DATA, "MULTIatmos",
				"Unable to open inputfile " MISSING, nopen, "atmosphere missing");

	/* --- Ends before the number of depth points; a header line that
		   holds nothing readable -- ---------------------------------- */

	strcpy(rh->options->input.atmos_input, ATMOS);
	writeText(ATMOS, "TEST\nMass scale\n4.44\n");
	expectError(parseAtmos1D(rh, &ctx, &d), RH_E_DATA, "getLine", "Reached end of input file", nopen,
				"atmosphere ends early");
	writeText(ATMOS, "TEST\nMass scale\nabc\n2\n");
	expectError(parseAtmos1D(rh, &ctx, &d), RH_E_DATA, "MULTIatmos", "At checkpoint 1", nopen,
				"gravity unreadable");
	writeText(ATMOS, "TEST\nMass\n4.44\n2\n-4.0 9000.0 1.0e10 0.0\n");
	expectError(parseAtmos1D(rh, &ctx, &d), RH_E_DATA, "MULTIatmos", "At checkpoint 2", nopen,
				"a depth point with four items");

	/* --- Without nH: the columns as read, nH allocated and zero -- --- */

	writeAtmos1D(ATMOS, "Mass", 0);
	CHECK_OK(parseAtmos1D(rh, &ctx, &d));
	CHECK(openFds() == nopen, "%s", "the 1-D atmosphere file is not closed after the parse");
	CHECK(!strcmp(d.ID, "TESTATM") && !strcmp(d.scaleStr, "Mass") && d.gravity == 4.44 && d.Ndep == AF_NDEP,
		  "header: ID %s scale %s g %g Ndep %d", d.ID, d.scaleStr, d.gravity, d.Ndep);
	checkArray(d.T, AF_T, AF_NDEP, "1-D T");
	checkArray(d.ne, AF_NE, AF_NDEP, "1-D ne");
	checkArray(d.vel, AF_VX, AF_NDEP, "1-D v");
	checkArray(d.vturb, AF_VTURB, AF_NDEP, "1-D vturb");
	CHECK(d.dscale[1] == -3.0, "dscale %g", d.dscale[1]);
	CHECK(d.NnH == 0 && d.nH != NULL && d.nH[5][AF_NDEP - 1] == 0.0, "%s", "nH rows without nH");
	memset(&ad, 0, sizeof(ad));
	ad.topology = ONE_D_PLANE;
	ad.u.d1     = d;
	freeAtmosData(rh, &ad);

	/* --- With nH: six rows per depth point; a part of them is an error - */

	writeAtmos1D(ATMOS, "Height", 1);
	CHECK_OK(parseAtmos1D(rh, &ctx, &d));
	CHECK(d.NnH == AF_NDEP, "NnH %d", d.NnH);
	checkArray(d.nH[0], AF_NH0, AF_NDEP, "1-D nH[0] row");
	CHECK(d.nH[3][2] == afValue(AF_NH0 + 3, 2), "%s", "nH[3][2]");
	ad.u.d1 = d;
	freeAtmosData(rh, &ad);

	writeText(ATMOS, "TEST\nMass\n4.44\n2\n-4.0 9000.0 1.0e10 0.0 1.0\n-3.0 8000.0 1.0e11 0.0 1.0\n"
					 "1 2 3 4 5 6\n");
	expectError(parseAtmos1D(rh, &ctx, &d), RH_E_DATA, "MULTIatmos",
				"Reached end of input file " ATMOS " before all data was read", nopen,
				"nH rows end early");
	writeText(ATMOS, "TEST\nMass\n4.44\n2\n-4.0 9000.0 1.0e10 0.0 1.0\n-3.0 8000.0 1.0e11 0.0 1.0\n"
					 "1 2 3 4 5\n");
	expectError(parseAtmos1D(rh, &ctx, &d), RH_E_DATA, "MULTIatmos", "At checkpoint 3", nopen,
				"an nH row with five items");

	/* --- The irradiation at the top: Nspect x Nrays doubles -- ------ */

	{
		BoundaryData bd;

		strcpy(rh->options->input.Itop, MISSING);
		expectError(parseBoundary1D(rh, 3, 2, &bd), RH_E_DATA, "getBoundary",
					"Unable to open inputfile " MISSING, nopen, "irradiation missing");
		CHECK(bd.Itop == NULL, "%s", "a missing irradiation allocated");

		strcpy(rh->options->input.Itop, "Itop.test");
		writeXdrValues("Itop.test", AF_ITOP, 6);
		CHECK_OK(parseBoundary1D(rh, 3, 2, &bd));
		checkRows(bd.Itop, AF_ITOP, 3, 2, "1-D Itop");
		freeBoundaryData(rh, &bd);
		CHECK(openFds() == nopen, "%s", "the irradiation file is not closed");

		expectError(parseBoundary1D(rh, 4, 2, &bd), RH_E_DATA, "getBoundary",
					"Unable to read irradiation data at TOP of atmosphere", nopen,
					"irradiation of a wrong number of wavelengths");
		CHECK(bd.Itop == NULL, "%s", "a failed irradiation keeps its matrix");
		writeText("Itop.test", "");
		expectError(parseBoundary1D(rh, 3, 2, &bd), RH_E_DATA, "getBoundary",
					"Unable to read irradiation data at TOP of atmosphere", nopen,
					"irradiation empty");
		strcpy(rh->options->input.Itop, "none");
		unlink("Itop.test");
	}
}

/* ------- 2-D and 3-D: the XDR atmosphere and the stream that continues -- */

static void test2D(void)
{
	Atmos2DData  d;
	AtmosReader  ctx;
	AtmosData    ad;
	BoundaryData bd;
	int          nopen = openFds(), Nspace = AF_NX * AF_NZ;

	atmosReaderInit(&ctx);
	strcpy(rh->options->input.atmos_input, MISSING);
	expectError(parseAtmos2D(rh, &ctx, &d), RH_E_DATA, "readAtmos", "Unable to open inputfile " MISSING,
				nopen, "atmosphere missing");

	/* --- Cut after each stage: the stream destroyed, the file closed --- */

	strcpy(rh->options->input.atmos_input, ATMOS);
	writeAtmos2D(ATMOS, AF_PERIODIC, AF_ZERO, AF_ZERO, AF_GRID, 0);
	expectError(parseAtmos2D(rh, &ctx, &d), RH_E_DATA, "readAtmos", "Unable to read NHydr from file " ATMOS,
				nopen, "atmosphere ends after the grid size");
	writeAtmos2D(ATMOS, AF_PERIODIC, AF_ZERO, AF_ZERO, AF_HEADER, 0);
	expectError(parseAtmos2D(rh, &ctx, &d), RH_E_DATA, "readAtmos",
				"Unable to read boundary conditions from file " ATMOS, nopen, "atmosphere ends after NHydr");
	writeAtmos2D(ATMOS, AF_PERIODIC, AF_ZERO, AF_ZERO, AF_NO_TAIL, 0);
	CHECK(truncate(ATMOS, 100) == 0, "%s", "cannot truncate");
	expectError(parseAtmos2D(rh, &ctx, &d), RH_E_DATA, "readAtmos", "Unable to read", nopen,
				"atmosphere cut in the arrays");

	/* --- A good file, PERIODIC and no tail: the values as written, the
		   file open in the context; the boundary parse (nothing to
		   read) closes it -- ------------------------------------- */

	writeAtmos2D(ATMOS, AF_PERIODIC, AF_ZERO, AF_THERMALIZED, AF_NO_TAIL, 0);
	CHECK_OK(parseAtmos2D(rh, &ctx, &d));
	CHECK(openFds() == nopen + 1 && ctx.fp != NULL && ctx.xdrOpen, "%s", "the 2-D atmosphere file is not kept open");
	CHECK(d.Nx == AF_NX && d.Nz == AF_NZ && d.NHydr == AF_NH && d.bc[0] == AF_PERIODIC && d.bc[1] == AF_ZERO &&
			  d.bc[2] == AF_THERMALIZED,
		  "header: %d x %d NHydr %d bc %d %d %d", d.Nx, d.Nz, d.NHydr, d.bc[0], d.bc[1], d.bc[2]);
	CHECK(strstr(d.ID, ATMOS) == d.ID, "ID %s", d.ID);
	checkArray(d.dx, AF_DX, AF_NX, "2-D dx");
	CHECK(d.z[0] == 200.0 && d.z[1] == 100.0, "%s", "2-D z");
	checkArray(d.T, AF_T, Nspace, "2-D T");
	checkArray(d.ne, AF_NE, Nspace, "2-D ne");
	checkArray(d.vturb, AF_VTURB, Nspace, "2-D vturb");
	checkArray(d.vx, AF_VX, Nspace, "2-D vx");
	checkArray(d.vz, AF_VZ, Nspace, "2-D vz");
	checkArray(d.nH[0], AF_NH0, Nspace, "2-D nH[0]");
	checkArray(d.nH[1], AF_NH0 + 1, Nspace, "2-D nH[1]");
	memset(&ad, 0, sizeof(ad));
	ad.topology = TWO_D_PLANE;
	ad.u.d2     = d;
	freeAtmosData(rh, &ad);
	ctx.plan.Nhoriz = AF_NX;
	ctx.plan.Nvert  = AF_NZ;
	CHECK_OK(parseBoundary2D(rh, &ctx, 3, &bd));
	CHECK(bd.Itop == NULL && bd.Ibottom == NULL && bd.Ileft == NULL && bd.Iright == NULL, "%s",
		  "a boundary that holds nothing read something");
	CHECK(openFds() == nopen && ctx.fp == NULL && !ctx.xdrOpen, "%s", "the boundary parse did not close the context");
	expectError(parseBoundary2D(rh, &ctx, 3, &bd), RH_E_STATE, "getBoundary", "is not open", nopen,
				"a boundary parse without the atmosphere");

	/* --- FIXED horizontal boundaries, irradiated top and bottom, with
		   their tail for two wavelengths -- ---------------------------- */

	writeAtmos2D(ATMOS, AF_FIXED, AF_IRRADIATED, AF_IRRADIATED, AF_ALL, 2);
	CHECK_OK(parseAtmos2D(rh, &ctx, &d));
	CHECK(d.bc[0] == AF_FIXED && d.bc[1] == AF_IRRADIATED && d.bc[2] == AF_IRRADIATED, "%s", "bc of the tail file");
	ad.u.d2 = d;
	freeAtmosData(rh, &ad);
	ctx.plan.top = ctx.plan.bottom = ctx.plan.left_right = TRUE;
	ctx.plan.Nhoriz                                      = AF_NX;
	ctx.plan.Nvert                                       = AF_NZ;
	CHECK_OK(parseBoundary2D(rh, &ctx, 2, &bd));
	checkRows(bd.Itop, AF_ITOP, 2, AF_NX, "2-D Itop");
	checkRows(bd.Ibottom, AF_IBOTTOM, 2, AF_NX, "2-D Ibottom");
	checkRows(bd.Ileft, AF_ILEFT, 2, AF_NZ, "2-D Ileft");
	checkRows(bd.Iright, AF_IRIGHT, 2, AF_NZ, "2-D Iright");
	freeBoundaryData(rh, &bd);
	CHECK(openFds() == nopen, "%s", "the 2-D tail left the file open");

	/* --- The same file read for three wavelengths: the file is too
		   short, the message of old, the file closed, nothing kept -- - */

	CHECK_OK(parseAtmos2D(rh, &ctx, &d));
	ad.u.d2 = d;
	freeAtmosData(rh, &ad);
	ctx.plan.top = ctx.plan.bottom = ctx.plan.left_right = TRUE;
	ctx.plan.Nhoriz                                      = AF_NX;
	ctx.plan.Nvert                                       = AF_NZ;
	expectError(parseBoundary2D(rh, &ctx, 3, &bd), RH_E_DATA, "getBoundary",
				"Unable to read proper amount from input atmosphere", nopen, "tail for too many wavelengths");
	CHECK(bd.Itop == NULL && bd.Ileft == NULL, "%s", "a failed boundary parse keeps its matrices");

	/* --- Only the top irradiated, PERIODIC: Ibottom and the sides are not in the file */

	writeAtmos2D(ATMOS, AF_PERIODIC, AF_IRRADIATED, AF_THERMALIZED, AF_ALL, 2);
	CHECK_OK(parseAtmos2D(rh, &ctx, &d));
	ad.u.d2 = d;
	freeAtmosData(rh, &ad);
	ctx.plan.top        = TRUE; /* the plan stays as the build wrote it: set all of it */
	ctx.plan.bottom     = FALSE;
	ctx.plan.left_right = FALSE;
	ctx.plan.Nhoriz     = AF_NX;
	ctx.plan.Nvert      = AF_NZ;
	CHECK_OK(parseBoundary2D(rh, &ctx, 2, &bd));
	checkRows(bd.Itop, AF_ITOP, 2, AF_NX, "2-D Itop alone");
	CHECK(bd.Ibottom == NULL && bd.Ileft == NULL, "%s", "unplanned boundary radiation was read");
	freeBoundaryData(rh, &bd);

	/* --- A parse closes the context of an earlier one -- ------------ */

	CHECK_OK(parseAtmos2D(rh, &ctx, &d));
	ad.u.d2 = d;
	freeAtmosData(rh, &ad);
	CHECK_OK(parseAtmos2D(rh, &ctx, &d));
	CHECK(openFds() == nopen + 1, "%s", "a second parse did not close the first context");
	ad.u.d2 = d;
	freeAtmosData(rh, &ad);
	atmosReaderClose(&ctx);
	atmosReaderClose(&ctx);
	CHECK(openFds() == nopen, "%s", "atmosReaderClose left the file open");
	unlink(ATMOS);
}

static void test3D(void)
{
	Atmos3DData  d;
	AtmosReader  ctx;
	AtmosData    ad;
	BoundaryData bd;
	int          nopen = openFds(), Nspace = AF_NX * AF_NY * AF_NZ, Nplane = AF_NX * AF_NY;

	atmosReaderInit(&ctx);
	strcpy(rh->options->input.atmos_input, MISSING);
	expectError(parseAtmos3D(rh, &ctx, &d), RH_E_DATA, "readAtmos", "Unable to open inputfile " MISSING,
				nopen, "atmosphere missing");

	strcpy(rh->options->input.atmos_input, ATMOS);
	writeAtmos3D(ATMOS, AF_ZERO, AF_ZERO, AF_GRID, 0);
	expectError(parseAtmos3D(rh, &ctx, &d), RH_E_DATA, "readAtmos",
				"Unable to read grid size and NHydr from file " ATMOS, nopen, "atmosphere ends after the grid size");
	writeAtmos3D(ATMOS, AF_ZERO, AF_ZERO, AF_HEADER, 0);
	expectError(parseAtmos3D(rh, &ctx, &d), RH_E_DATA, "readAtmos",
				"Unable to read boundary conditions from file " ATMOS, nopen, "atmosphere ends after NHydr");
	writeAtmos3D(ATMOS, AF_ZERO, AF_ZERO, AF_NO_TAIL, 0);
	CHECK(truncate(ATMOS, 150) == 0, "%s", "cannot truncate");
	expectError(parseAtmos3D(rh, &ctx, &d), RH_E_DATA, "readAtmos", "Unable to read", nopen,
				"atmosphere cut in the arrays");

	/* --- Irradiated top and bottom with their tail for two wavelengths --- */

	writeAtmos3D(ATMOS, AF_IRRADIATED, AF_IRRADIATED, AF_ALL, 2);
	CHECK_OK(parseAtmos3D(rh, &ctx, &d));
	CHECK(openFds() == nopen + 1 && ctx.fp != NULL, "%s", "the 3-D atmosphere file is not kept open");
	CHECK(d.Nx == AF_NX && d.Ny == AF_NY && d.Nz == AF_NZ && d.NHydr == AF_NH && d.bc[0] == AF_IRRADIATED &&
			  d.bc[1] == AF_IRRADIATED && d.dx == 100.0 && d.dy == 50.0,
		  "%s", "3-D header");
	CHECK(d.z[0] == 200.0 && d.z[1] == 100.0, "%s", "3-D z");
	checkArray(d.T, AF_T, Nspace, "3-D T");
	checkArray(d.ne, AF_NE, Nspace, "3-D ne");
	checkArray(d.vturb, AF_VTURB, Nspace, "3-D vturb");
	checkArray(d.vx, AF_VX, Nspace, "3-D vx");
	checkArray(d.vy, AF_VY, Nspace, "3-D vy");
	checkArray(d.vz, AF_VZ, Nspace, "3-D vz");
	checkArray(d.nH[0], AF_NH0, Nspace, "3-D nH[0]");
	checkArray(d.nH[1], AF_NH0 + 1, Nspace, "3-D nH[1]");
	memset(&ad, 0, sizeof(ad));
	ad.topology = THREE_D_PLANE;
	ad.u.d3     = d;
	freeAtmosData(rh, &ad);
	ctx.plan.top = ctx.plan.bottom = TRUE;
	ctx.plan.Nhoriz                = Nplane;
	CHECK_OK(parseBoundary3D(rh, &ctx, 2, &bd));
	checkRows(bd.Itop, AF_ITOP, 2, Nplane, "3-D Itop");
	checkRows(bd.Ibottom, AF_IBOTTOM, 2, Nplane, "3-D Ibottom");
	freeBoundaryData(rh, &bd);
	CHECK(openFds() == nopen && ctx.fp == NULL, "%s", "the 3-D tail left the file open");

	CHECK_OK(parseAtmos3D(rh, &ctx, &d));
	ad.u.d3 = d;
	freeAtmosData(rh, &ad);
	ctx.plan.top = ctx.plan.bottom = TRUE;
	ctx.plan.Nhoriz                = Nplane;
	expectError(parseBoundary3D(rh, &ctx, 3, &bd), RH_E_DATA, "getBoundary",
				"Unable to read boundary irradiation from file " ATMOS, nopen, "tail for too many wavelengths");
	expectError(parseBoundary3D(rh, &ctx, 3, &bd), RH_E_STATE, "getBoundary", "is not open", nopen,
				"a boundary parse without the atmosphere");

	/* --- 3-D ray mode never reads the boundary: the context keeps the
		   file until it is closed -- ----------------------------------- */

	writeAtmos3D(ATMOS, AF_THERMALIZED, AF_ZERO, AF_NO_TAIL, 0);
	CHECK_OK(parseAtmos3D(rh, &ctx, &d));
	ad.u.d3 = d;
	freeAtmosData(rh, &ad);
	CHECK(openFds() == nopen + 1, "%s", "the context does not hold the file");
	atmosReaderClose(&ctx);
	CHECK(openFds() == nopen, "%s", "atmosReaderClose left the file open");
	unlink(ATMOS);
}

int main(void)
{
	char dir[] = "test_atmosio_XXXXXX";

	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;
	rh->atmos->H_LTE        = FALSE;
	strcpy(rh->options->input.Stokes_input, "none");
	strcpy(rh->options->input.Itop, "none");

	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_atmosio: directory");
		return 1;
	}
	test1D();
	test2D();
	test3D();
	unlink(ATMOS);
	if (chdir("..") == 0) rmdir(dir);
	return check_summary("test_atmosio");
}
