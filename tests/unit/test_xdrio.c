/* ------- file: -------------------------- test_xdrio.c ------------

	   The error paths of the XDR readers and writers of src/io and of
	   readj.c (Q-58), in the process, so that LeakSanitizer also checks
	   the frees. Each failure returns its status with the routine that
	   recorded it and closes the files the function opened: the number
	   of open file descriptors is the same before and after (all are
	   counted, portably: CI also runs on macOS). The files with fixed
	   names (Jgas.dat, brs.out, radrate.H.out) are made in a directory
	   of the test's own:

	   -- populations (Q-77): writePopulations (core), readPopsFile
		  (rh_io) and restorePopulations (core): a round trip; a file
		  that does not open, is empty or is cut; populations of another
		  atmosphere and of another number of levels (restorePopulations,
		  the texts of xdr_populations); a restart that was not
		  attached (RH_E_STATE); an output file that cannot be opened;
		  the same for a molecule (restoreMolPops);
	   -- readJgas: Jgas.dat missing and too short (the file is closed);
	   -- readJlambda from a file that is not open;
	   -- readB (rh_io, Q-74 c): "none", a file that does not open, one
		  that is empty (the file is closed, the arrays freed) and two
		  that are complete, XDR and native;
	   -- readRadRate and readBRS of files that do not exist (the NON_ICE
		  file molecules.out is read by the program, Q-74 b: test_readers);
		  writeMolecules, writeAtmos, writeSpectrum and
		  writeOpacity to files that cannot be opened.
	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "inputs.h"
#include "error.h"
#include "xdr.h"
#include "state.h"
#include "atmosio.h"
#include "check.h"

#define MISSING   "no_such_directory/no_such.file"
#define NSPACE    3
#define NLEVEL    2
#define NSPECT    4
#define POPS_FILE "pops.test.out"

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

/* --- A file with the given bytes --                 -------------- */

static void writeBytes(const char *path, const void *bytes, size_t n)
{
	FILE *fp = fopen(path, "w");

	CHECK(fp != NULL, "cannot create %s", path);
	if (fp == NULL) return;
	if (n > 0) CHECK(fwrite(bytes, 1, n, fp) == n, "cannot write %s", path);
	fclose(fp);
}

static void testPopulations(void)
{
	static Atom     atom;
	static Molecule molecule;
	RHPopsRestart  *restart = NULL;
	int             nopen   = openFds(), i, k;

	initAtom(&atom);
	atom.index                  = 0; /* a solver record of globals.c (Q-66) */
	atom.Nlevel                 = NLEVEL;
	atomState(rh, &atom)->n     = matrix_double(rh, NLEVEL, NSPACE);
	atomState(rh, &atom)->nstar = matrix_double(rh, NLEVEL, NSPACE);
	for (i = 0; i < NLEVEL; i++)
		for (k = 0; k < NSPACE; k++) {
			atomState(rh, &atom)->n[i][k]     = 1.0 + i + 0.1 * k;
			atomState(rh, &atom)->nstar[i][k] = 2.0 + i + 0.1 * k;
		}

	/* --- Round trip: the core's encoder (writePopulations), the
		   decoder of rh_io (readPopsFile), the copy of the core
		   (restorePopulations), Q-77 -- --------------------------- */

	atom.popsoutFile = POPS_FILE;
	atom.popsinFile  = POPS_FILE;
	CHECK_OK(writePopulations(rh, &atom));
	CHECK_OK(readPopsFile(rh, "readPopulations", POPS_FILE, &restart));
	CHECK(restart != NULL && restart->Nlevel == NLEVEL && restart->Nspace == NSPACE &&
			  !strcmp(restart->atmosID, "test atmosphere"),
		  "%s", "the header of the populations file");
	CHECK(restart != NULL && restart->n[1 * NSPACE + 2] == 2.0 + 0.2, "%s", "the n block of the file");
	atom.pops_restart             = restart;
	atomState(rh, &atom)->n[1][2] = 0.0;
	CHECK_OK(restorePopulations(rh, &atom));
	CHECK(atomState(rh, &atom)->n[1][2] == 2.0 + 0.2, "populations read back as %g", atomState(rh, &atom)->n[1][2]);
	CHECK(openFds() == nopen, "%s", "the round trip left a file open");

	/* --- Another atmosphere --                         -------------- */

	strcpy(rh->atmos.ID, "another atmosphere");
	expectError(restorePopulations(rh, &atom), RH_E_DATA, "xdr_populations",
				"Populations were computed with atmosphere", nopen, "another atmosphere");
	strcpy(rh->atmos.ID, "test atmosphere");

	/* --- Another number of levels --                   -------------- */

	atom.Nlevel = NLEVEL + 1;
	expectError(restorePopulations(rh, &atom), RH_E_DATA, "xdr_populations",
				"Populations have 2 levels at 3 depths", nopen, "another number of levels");
	atom.Nlevel = NLEVEL;

	/* --- A restart the program did not attach: the client's omission --- */

	atom.pops_restart = NULL;
	expectError(restorePopulations(rh, &atom), RH_E_STATE, "restorePopulations",
				"rhReadPopsRestart", nopen, "populations not attached");
	freePopsRestart(restart);
	restart = NULL;

	/* --- A file that does not open, one that is empty, one that is
		   cut inside the n block (the header says more than there is) --- */

	expectError(readPopsFile(rh, "readPopulations", MISSING, &restart), RH_E_DATA, "readPopulations",
				"Unable to open input file " MISSING, nopen, "populations missing");
	CHECK(restart == NULL, "%s", "a failed read leaves no restart");
	writeBytes("empty.pops", "", 0);
	expectError(readPopsFile(rh, "readPopulations", "empty.pops", &restart), RH_E_DATA, "readPopulations",
				"Unable to read from input file empty.pops", nopen, "populations empty");
	{
		FILE  *fp = fopen(POPS_FILE, "r");
		char   bytes[200];
		size_t got;

		CHECK(fp != NULL, "%s", "the populations file is there");
		if (fp != NULL) {
			got = fread(bytes, 1, sizeof(bytes), fp);
			fclose(fp);
			writeBytes("cut.pops", bytes, got < 40 ? got : 40);
			expectError(readPopsFile(rh, "readMolPops", "cut.pops", &restart), RH_E_DATA, "readMolPops",
						"Unable to read from input file cut.pops", nopen, "populations cut");
		}
	}
	atom.popsoutFile = MISSING;
	expectError(writePopulations(rh, &atom), RH_E_DATA, "writePopulations",
				"Unable to open output file " MISSING, nopen, "populations not written");

	/* --- A molecule: the same, with its routine names -- --------- */

	molecule.popsFile                = MISSING;
	molecule.Nv                      = NLEVEL;
	moleculeState(rh, &molecule)->nv = atomState(rh, &atom)->n;
	expectError(restoreMolPops(rh, &molecule), RH_E_STATE, "restoreMolPops",
				"rhReadPopsRestart", nopen, "molecular populations not attached");
	expectError(readPopsFile(rh, "readMolPops", MISSING, &restart), RH_E_DATA, "readMolPops",
				"Unable to open input file " MISSING, nopen, "molecular populations missing");

	freeMatrix(rh, (void **) atomState(rh, &atom)->n);
	freeMatrix(rh, (void **) atomState(rh, &atom)->nstar);
	atomState(rh, &atom)->n = atomState(rh, &atom)->nstar = NULL;
	remove(POPS_FILE);
	remove("empty.pops");
	remove("cut.pops");
}

/* --- The program's side of Jgas.dat (Q-76 d): jgasWrite writes it where
	   writeSpectrum did, jgasReadRestart reads it for initSolution -- */

static void testJgasFile(void)
{
	double    **Jgas = matrix_double(rh, NSPECT, NSPACE);
	Radiation  *rad  = &rh->solver.radiation;
	int         nspect, k, nopen = openFds();
	struct stat sb;
	char       *save = strdup(rh->model.input.spectrum_output);

	rh->model.spectrum.Nspect = NSPECT;
	rh->atmos.Nspace          = NSPACE;
	for (nspect = 0; nspect < NSPECT; nspect++)
		for (k = 0; k < NSPACE; k++) Jgas[nspect][k] = 1.0 + 100.0 * nspect + 0.5 * k;
	rad->Jgas = Jgas;

	/* each condition of the write alone keeps the file from being made */
	strcpy(rh->model.input.spectrum_output, "spectrum.out");
	rad->updateJ                  = TRUE;
	rh->model.NPRDactive          = 1;
	rh->model.input.PRD_angle_dep = PRD_ANGLE_APPROX;
	rad->updateJ                  = FALSE;
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite without updateJ");
	rad->updateJ         = TRUE;
	rh->model.NPRDactive = 0;
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite without PRD lines");
	rh->model.NPRDactive          = 1;
	rh->model.input.PRD_angle_dep = PRD_ANGLE_DEP;
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite with angle dependence full");
	rh->model.input.PRD_angle_dep = PRD_ANGLE_APPROX;
	strcpy(rh->model.input.spectrum_output, "none");
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite with no spectrum output");
	strcpy(rh->model.input.spectrum_output, "spectrum.out");

	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) == 0 &&
			  sb.st_size == (off_t) (NSPECT * NSPACE * sizeof(double)),
		  "%s", "jgasWrite");
	CHECK(openFds() == nopen, "%s", "jgasWrite leaves a file open");

	/* the restart: not asked for, not the approximation, no file, then the file */
	rad->Jgas                   = NULL;
	rh->commandline.restartJgas = FALSE;
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart == NULL, "%s", "jgasReadRestart not asked for");
	rh->commandline.restartJgas = TRUE;
	rh->model.NPRDactive        = 0;
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart == NULL, "%s", "jgasReadRestart without PRD lines");
	rh->model.NPRDactive = 1;
	rename("Jgas.dat", "Jgas.saved");
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart == NULL, "%s", "jgasReadRestart without the file");
	rename("Jgas.saved", "Jgas.dat");
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart != NULL, "%s", "jgasReadRestart");
	if (rad->Jgas_restart != NULL) {
		int same = 1;

		for (nspect = 0; nspect < NSPECT; nspect++)
			for (k = 0; k < NSPACE; k++)
				if (rad->Jgas_restart[nspect][k] != Jgas[nspect][k]) same = 0;
		CHECK(same, "%s", "jgasReadRestart values");
	}
	/* a second call frees the first's; a cut file fails and frees the array */
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart != NULL, "%s", "jgasReadRestart again");
	CHECK(truncate("Jgas.dat", 3 * sizeof(double)) == 0, "%s", "truncate Jgas.dat");
	expectError(jgasReadRestart(rh), RH_E_DATA, "readJgas", "Error reading Jgas.dat", nopen, "Jgas.dat cut");
	CHECK(rad->Jgas_restart == NULL, "%s", "a failed jgasReadRestart leaves Jgas_restart allocated");
	remove("Jgas.dat");
	rad->updateJ                = FALSE;
	rh->commandline.restartJgas = FALSE;
	rh->model.NPRDactive        = 0;
	strcpy(rh->model.input.spectrum_output, save);
	free(save);
	freeMatrix(rh, (void **) Jgas);
}

static void testJ(void)
{
	double J[NSPACE], **Jgas = matrix_double(rh, NSPECT, NSPACE);
	char   bytes[3 * sizeof(double)] = {0};
	int    nopen                     = openFds();

	expectError(readJgas(rh, Jgas), RH_E_DATA, "readJgas", "Cannot open Jgas.dat for reading",
				nopen, "Jgas.dat missing");
	writeBytes("Jgas.dat", bytes, sizeof(bytes));
	expectError(readJgas(rh, Jgas), RH_E_DATA, "readJgas", "Error reading Jgas.dat (12 values",
				nopen, "Jgas.dat too short");
	remove("Jgas.dat");

	rh->solver.radiation.fd_J = -1;
	expectError(readJlambda(rh, 1, J), RH_E_DATA, "readJlambda", "Error reading file: offset = 24",
				nopen, "J file not open");
	freeMatrix(rh, (void **) Jgas);
	testJgasFile();
}

static void testReadB(void)
{
	FieldData field;
	int       nopen = openFds(), k;
	double    values[3 * NSPACE];
	FILE     *fp;
	XDR       xdrs;

	strcpy(rh->model.input.Stokes_input, "none");
	CHECK(readB(rh, NSPACE, &field) == RH_OK && !field.present && field.B == NULL, "%s",
		  "readB of \"none\"");

	strcpy(rh->model.input.Stokes_input, MISSING);
	expectError(readB(rh, NSPACE, &field), RH_E_DATA, "readB", "Unable to open inputfile " MISSING,
				nopen, "magnetic field missing");
	CHECK(!field.present && field.B == NULL, "%s", "a field that did not open is present");

	writeBytes("empty.B", "", 0);
	strcpy(rh->model.input.Stokes_input, "empty.B");
	rh->model.input.xdr_endian = FALSE;
	expectError(readB(rh, NSPACE, &field), RH_E_DATA, "readB",
				"Unable to read from input file empty.B", nopen, "magnetic field empty");
	CHECK(!field.present && field.B == NULL && field.gamma_B == NULL && field.chi_B == NULL, "%s",
		  "a field that did not read keeps arrays");
	remove("empty.B");

	/* --- Complete files: three records of NSPACE doubles, native and XDR --- */

	for (k = 0; k < 3 * NSPACE; k++) values[k] = 0.125 * (k + 1);
	writeBytes("native.B", (const char *) values, sizeof(values));
	strcpy(rh->model.input.Stokes_input, "native.B");
	CHECK(readB(rh, NSPACE, &field) == RH_OK && field.present, "%s", "native field not read");
	CHECK(field.B[0] == values[0] && field.gamma_B[NSPACE - 1] == values[2 * NSPACE - 1] &&
			  field.chi_B[1] == values[2 * NSPACE + 1],
		  "%s", "native field values");
	freeFieldData(&field);

	fp = fopen("xdr.B", "w");
	CHECK(fp != NULL, "%s", "cannot create xdr.B");
	if (fp != NULL) {
		xdrstdio_create(&xdrs, fp, XDR_ENCODE);
		for (k = 0; k < 3 * NSPACE; k++) xdr_double(&xdrs, &values[k]);
		xdr_destroy(&xdrs);
		fclose(fp);
	}
	strcpy(rh->model.input.Stokes_input, "xdr.B");
	rh->model.input.xdr_endian = TRUE;
	CHECK(readB(rh, NSPACE, &field) == RH_OK && field.present, "%s", "XDR field not read");
	CHECK(field.B[2] == values[2] && field.gamma_B[0] == values[NSPACE] &&
			  field.chi_B[NSPACE - 1] == values[3 * NSPACE - 1],
		  "%s", "XDR field values");
	freeFieldData(&field);
	CHECK(openFds() == nopen, "%s", "readB left a file open");
	remove("native.B");
	remove("xdr.B");
}

static void testOthers(void)
{
	static Atom atom;
	int         nopen = openFds();

	initAtom(&atom);
	atom.index = 1; /* its own solver record (Q-66) */
	strcpy(atom.ID, "H ");
	strcpy(rh->model.input.radrateFile, "radrate.out");
	expectError(readRadRate(rh, &atom), RH_E_DATA, "readRadRate",
				"Unable to open input file radrate.H.out", nopen, "radiative rates missing");

	expectError(readBRS(rh, "readBRS", "background.dat", FALSE), RH_E_DATA, "readBRS", "Unable to open input file brs.out", nopen,
				"brs.out missing");
	expectError(writeMolecules(rh, MISSING), RH_E_DATA, "writeMolecules",
				"Unable to open output file " MISSING, nopen, "molecules not written");

	strcpy(rh->model.input.atmos_output, MISSING);
	expectError(writeAtmos(rh), RH_E_DATA, "writeAtmos",
				"Unable to open output file " MISSING, nopen, "atmosphere not written");
	strcpy(rh->model.input.spectrum_output, MISSING);
	expectError(writeSpectrum(rh), RH_E_DATA, "writeSpectrum",
				"Unable to open output file " MISSING, nopen, "spectrum not written");
	strcpy(rh->model.input.opac_output, MISSING);
	expectError(writeOpacity(rh), RH_E_DATA, "writeOpacity",
				"Unable to open output file " MISSING, nopen, "opacities not written");
}

int main(void)
{
	char dir[] = "test_xdrio_XXXXXX";

	rh->commandline.logfile   = stderr;
	rh->commandline.quiet     = TRUE;
	rh->atmos.Nspace          = NSPACE;
	rh->model.spectrum.Nspect = NSPECT;
	strcpy(rh->atmos.ID, "test atmosphere");

	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_xdrio: directory");
		return 1;
	}
	testPopulations();
	testJ();
	testReadB();
	testOthers();
	if (chdir("..") == 0) rmdir(dir);

	return check_summary("test_xdrio");
}
