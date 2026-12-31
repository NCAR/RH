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
	   -- the restart files read by the program (Q-77 b): J.dat, J20.out,
		  radrate.XX.out, and what is not attached (RH_E_STATE);
	   -- the Imu of an earlier run into a memory store (Q-77 b): all rows,
		  a file one row short (also in ray mode), a missing file;
	   -- readB (rh_io, Q-74 c): "none", a file that does not open, one
		  that is empty (the file is closed, the arrays freed) and two
		  that are complete, XDR and native;
	   -- the same-file skip of the analysis copy of the index brs.out and
		  the check of output.dir (Q-78 c);
	   -- readBRS of a file that does not exist (the NON_ICE
		  file molecules.out is read by the program, Q-74 b: test_readers);
		  writeMolecules, writeAtmos, writeSpectrum and
		  writeOpacity to files that cannot be opened.
	   --                                              -------------- */

#include <stdio.h>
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
#include "outputpath.h"
#include "scratchfile.h"
#include "check.h"
#include "legacyrestart.h"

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

/* --- An Imu file of a run: the header (Q-98), then nrows rows of Nspace doubles -- */

static void writeImuFile(const char *path, const double *rows, long nrows, int Nspace)
{
	ScratchHeader h;
	size_t        bytes = (size_t) nrows * (size_t) Nspace * sizeof(double);
	int           fd    = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0666);

	CHECK(fd >= 0, "cannot create %s", path);
	if (fd < 0) return;
	scratchHeaderInit(&h, SCRATCH_IMU, sizeof(double), 0);
	h.Nspace   = (uint32_t) Nspace;
	h.recsize  = (uint64_t) Nspace * sizeof(double);
	h.reccount = (uint64_t) nrows;
	CHECK_OK(scratchHeaderWrite(rh, "test", fd, path, &h));
	CHECK(pwrite(fd, rows, bytes, (off_t) h.headersize) == (ssize_t) bytes, "cannot write %s", path);
	scratchHeaderFree(&h);
	close(fd);
}

/* the rows of an Imu file, after its header: the bytes (the number read, at most max) */

static size_t readImuRows(const char *path, void *buf, size_t max)
{
	ScratchHeader h;
	int           fd = open(path, O_RDONLY);
	ssize_t       n  = -1;

	if (fd < 0) return 0;
	if (scratchHeaderRead(rh, "test", fd, path, &h) == RH_OK) {
		n = pread(fd, buf, max, (off_t) h.headersize);
		scratchHeaderFree(&h);
	}
	ClearError(rh);
	close(fd);
	return n < 0 ? 0 : (size_t) n;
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
	atomState(rh, &atom)->pops_restart = restart;
	atomState(rh, &atom)->n[1][2]      = 0.0;
	CHECK_OK(restorePopulations(rh, &atom));
	CHECK(atomState(rh, &atom)->n[1][2] == 2.0 + 0.2, "populations read back as %g", atomState(rh, &atom)->n[1][2]);
	CHECK(openFds() == nopen, "%s", "the round trip left a file open");

	/* --- Another atmosphere --                         -------------- */

	strcpy(rh->atmos->ID, "another atmosphere");
	expectError(restorePopulations(rh, &atom), RH_E_DATA, "xdr_populations",
				"Populations were computed with atmosphere", nopen, "another atmosphere");
	strcpy(rh->atmos->ID, "test atmosphere");

	/* --- Another number of levels --                   -------------- */

	atom.Nlevel = NLEVEL + 1;
	expectError(restorePopulations(rh, &atom), RH_E_DATA, "xdr_populations",
				"Populations have 2 levels at 3 depths", nopen, "another number of levels");
	atom.Nlevel = NLEVEL;

	/* --- A restart the program did not attach: the client's omission --- */

	atomState(rh, &atom)->pops_restart = NULL;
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
	Radiation  *rad  = &rh->solver->radiation;
	int         nspect, k, nopen = openFds();
	struct stat sb;
	char       *save = strdup(rh->options->input.spectrum_output);

	rh->model->spectrum.Nspect = NSPECT;
	rh->atmos->Nspace          = NSPACE;
	for (nspect = 0; nspect < NSPECT; nspect++)
		for (k = 0; k < NSPACE; k++) Jgas[nspect][k] = 1.0 + 100.0 * nspect + 0.5 * k;
	rad->Jgas = Jgas;

	/* each condition of the write alone keeps the file from being made */
	strcpy(rh->options->input.spectrum_output, "spectrum.out");
	strcpy(rh->options->input.JgasFile, "Jgas.dat");
	rad->updateJ                     = TRUE;
	rh->model->NPRDactive            = 1;
	rh->options->input.PRD_angle_dep = PRD_ANGLE_APPROX;
	rad->updateJ                     = FALSE;
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite without updateJ");
	rad->updateJ          = TRUE;
	rh->model->NPRDactive = 0;
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite without PRD lines");
	rh->model->NPRDactive            = 1;
	rh->options->input.PRD_angle_dep = PRD_ANGLE_DEP;
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite with angle dependence full");
	rh->options->input.PRD_angle_dep = PRD_ANGLE_APPROX;
	strcpy(rh->options->input.spectrum_output, "none");
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite with no spectrum output");
	strcpy(rh->options->input.spectrum_output, "spectrum.out");
	rh->options->input.JgasFile[0] = '\0'; /* output.jgas off (Q-78 c) */
	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) != 0, "%s", "jgasWrite with no Jgas file named");
	strcpy(rh->options->input.JgasFile, "Jgas.dat");

	CHECK(jgasWrite(rh) == RH_OK && stat("Jgas.dat", &sb) == 0 &&
			  sb.st_size == (off_t) (NSPECT * NSPACE * sizeof(double)),
		  "%s", "jgasWrite");
	CHECK(openFds() == nopen, "%s", "jgasWrite leaves a file open");

	/* the restart: not asked for, not the approximation, no file, then the file */
	rad->Jgas                             = NULL;
	rh->commandline.restartJgas           = FALSE;
	rh->options->input.JgasRestartFile[0] = '\0';
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart == NULL, "%s", "jgasReadRestart not asked for (no name)");
	strcpy(rh->options->input.JgasRestartFile, "Jgas.dat");
	rh->commandline.restartJgas = TRUE;
	rh->model->NPRDactive       = 0;
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart == NULL, "%s", "jgasReadRestart without PRD lines");
	rh->model->NPRDactive = 1;
	rename("Jgas.dat", "Jgas.saved");
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart == NULL, "%s",
		  "jgasReadRestart of the legacy front end without the file: it probes");
	rh->commandline.restartJgas = FALSE; /* TOML: named, so a file that is not there is an error (B-104) */
	expectError(jgasReadRestart(rh), RH_E_DATA, "readJgas", "Cannot open Jgas.dat for reading", nopen,
				"jgasReadRestart of a named file that is not there");
	rename("Jgas.saved", "Jgas.dat");
	CHECK(jgasReadRestart(rh) == RH_OK && rad->Jgas_restart != NULL, "%s", "jgasReadRestart of a named file, TOML");
	rh->commandline.restartJgas = TRUE;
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
	rh->model->NPRDactive       = 0;
	strcpy(rh->options->input.spectrum_output, save);
	free(save);
	freeMatrix(rh, (void **) Jgas);
}

/* --- The files of an earlier run that the program reads (Q-77 b):
	   J.dat and J20.out into radiation.J_restart / J20_restart (a
	   file that does not open, one that is cut, the permission in the
	   text, the values), the rates (core encoder writeRadRate, decoder
	   of rh_io, copy of the core restoreRadRate), and what is not
	   attached (RH_E_STATE) -- ------------------------------------- */

static void testRestartFiles(void)
{
	Radiation      *rad   = &rh->solver->radiation;
	int             nopen = openFds(), k, nspect;
	double          values[NSPECT * NSPACE];
	static Atom     atom;
	AtomicLine      line;
	AtomicContinuum continuum;
	int             saveNPRD = rh->model->NPRDactive;

	for (k = 0; k < NSPECT * NSPACE; k++) values[k] = 0.5 + k;
	rh->model->NPRDactive              = 0; /* no Jgas, no Imu */
	rh->options->input.startJ          = OLD_J;
	rh->options->input.JRestartFile[0] = '\0';
	rad->updateJ                       = TRUE;
	expectError(rhReadRestart(rh), RH_E_INPUT, "rhReadRestart", "needs the J file of the earlier run (restart.j_file)",
				nopen, "a restart without a J file name");
	strcpy(rh->options->input.JFile, "J.test");
	strcpy(rh->options->input.JRestartFile, "J.test");

	expectError(rhReadRestart(rh), RH_E_DATA, "rhReadRestart", "Unable to open input file J.test with permission r+", nopen,
				"J.dat missing");

	/* the file written is not the one read (Q-77 c): the restart file is only read */
	strcpy(rh->options->input.JFile, "J.other");
	CHECK(rhReadRestart(rh) == RH_E_DATA && strstr(rh->error.message, "input file J.test with permission r") != NULL &&
			  strstr(rh->error.message, "r+") == NULL,
		  "%s", "J.dat missing, another file written: permission r");
	ClearError(rh);
	strcpy(rh->options->input.JFile, "J.test");
	rad->updateJ = FALSE;
	CHECK(rhReadRestart(rh) == RH_E_DATA && strstr(rh->error.message, "permission r") != NULL &&
			  strstr(rh->error.message, "r+") == NULL,
		  "%s", "J.dat missing, read only: permission r");
	ClearError(rh);
	rad->updateJ = TRUE;

	writeBytes("J.test", values, 1 * NSPACE * sizeof(double)); /* one record of NSPECT */
	expectError(rhReadRestart(rh), RH_E_DATA, "rhReadRestart", "Error reading file: offset = 24, recordsize = 24", nopen, "J.dat cut");
	CHECK(rad->J_restart == NULL, "%s", "a failed read keeps no J_restart");

	writeBytes("J.test", values, sizeof(values));
	CHECK_OK(rhReadRestart(rh));
	CHECK(rad->J_restart != NULL && rad->J_restart[NSPECT - 1][NSPACE - 1] == values[NSPECT * NSPACE - 1] &&
			  rad->J_restart[1][0] == values[NSPACE] && rad->J20_restart == NULL,
		  "%s", "J_restart values");
	CHECK(openFds() == nopen, "%s", "rhReadRestart left a file open");

	/* --- The Imu of an earlier run needs its name when PRD lines are active
		   and the angle dependence is full (a TOML restart without imu_file) --- */

	rh->model->NPRDactive                = 1;
	rh->options->input.PRD_angle_dep     = PRD_ANGLE_DEP;
	rh->options->input.ImuRestartFile[0] = '\0';
	expectError(rhReadRestart(rh), RH_E_INPUT, "rhReadRestart", "(restart.imu_file)", nopen, "no name for the Imu");
	rh->model->NPRDactive            = 0;
	rh->options->input.PRD_angle_dep = PRD_ANGLE_AVER;
	freeMatrixClear(rh, (void ***) &rad->J_restart);

	rh->options->input.backgr_pol = TRUE;
	expectError(rhReadRestart(rh), RH_E_DATA, "rhReadRestart", "Unable to open input file J20.out with permission r+", nopen,
				"J20.out missing");
	writeBytes("J20.out", values, sizeof(values));
	CHECK_OK(rhReadRestart(rh));
	CHECK(rad->J20_restart != NULL && rad->J20_restart[2][1] == values[2 * NSPACE + 1], "%s", "J20_restart values");
	freeMatrixClear(rh, (void ***) &rad->J_restart);
	freeMatrixClear(rh, (void ***) &rad->J20_restart);
	rh->options->input.backgr_pol = FALSE;
	remove("J.test");
	remove("J20.out");

	/* --- The rates: one line, one continuum, a round trip -- ------- */

	initAtom(&atom);
	atom.index = 1;
	strcpy(atom.ID, "H ");
	atom.active = TRUE;
	atom.Nline = atom.Ncont         = 1;
	atom.line                       = &line;
	atom.continuum                  = &continuum;
	line.atom                       = &atom;
	continuum.atom                  = &atom;
	atomState(rh, &atom)->line      = (TransitionState *) calloc(1, sizeof(TransitionState));
	atomState(rh, &atom)->continuum = (TransitionState *) calloc(1, sizeof(TransitionState));
	for (k = 0; k < 2; k++) {
		TransitionState *ts = (k == 0) ? atomState(rh, &atom)->line : atomState(rh, &atom)->continuum;
		int              j;

		ts->Rij = (double *) calloc(NSPACE, sizeof(double));
		ts->Rji = (double *) calloc(NSPACE, sizeof(double));
		for (j = 0; j < NSPACE; j++) {
			ts->Rij[j] = 1.0 + 10.0 * k + 0.1 * j;
			ts->Rji[j] = 2.0 + 10.0 * k + 0.1 * j;
		}
	}
	rh->model->atoms      = &atom;
	rh->model->Natom      = 1;
	rh->model->NPRDactive = 1;
	strcpy(rh->options->input.radrateFile, "none");
	atom.Nprd = 0;
	CHECK(!radrateRestartNeeded(rh, &atom), "%s", "no rates without RADRATE_OUTPUT and PRD lines");
	atom.Nprd = 1;
	CHECK(radrateRestartNeeded(rh, &atom), "%s", "rates with PRD lines");
	atom.Nprd = 0;
	strcpy(rh->options->input.radrateFile, "radrate.out");
	CHECK(radrateRestartNeeded(rh, &atom), "%s", "rates with RADRATE_OUTPUT");
	rh->options->input.startJ = NEW_J;
	CHECK(!radrateRestartNeeded(rh, &atom), "%s", "no rates without a restart");
	rh->options->input.startJ = OLD_J;

	expectError(rhReadRadrateRestart(rh), RH_E_DATA, "readRadRate", "Unable to open input file radrate.H.out", nopen,
				"radiative rates missing");
	CHECK(restoreRadRate(rh, &atom) == RH_OK, "%s", "no rates attached, no PRD lines: nothing to restore (TOML)");
	atom.Nprd = 1;
	expectError(restoreRadRate(rh, &atom), RH_E_STATE, "restoreRadRate", "rhReadRadrateRestart", nopen,
				"radiative rates not attached");
	atom.Nprd = 0;
	CHECK_OK(writeRadRate(rh, &atom));
	CHECK_OK(rhReadRadrateRestart(rh));
	CHECK(atomState(rh, &atom)->radrate_restart != NULL && atomState(rh, &atom)->radrate_restart[0] == 1.0 && atomState(rh, &atom)->radrate_restart[NSPACE + 2] == 2.2 &&
			  atomState(rh, &atom)->radrate_restart[3 * NSPACE + 1] == 12.1,
		  "%s", "radrate_restart values: the layout of xdr_radrate");
	for (k = 0; k < NSPACE; k++) atomState(rh, &atom)->line->Rij[k] = atomState(rh, &atom)->continuum->Rji[k] = 0.0;
	CHECK_OK(restoreRadRate(rh, &atom));
	CHECK(atomState(rh, &atom)->line->Rij[1] == 1.1 && atomState(rh, &atom)->continuum->Rji[2] == 12.2 &&
			  atomState(rh, &atom)->radrate_restart == NULL,
		  "%s", "restoreRadRate copies and frees");

	/* --- a file that is cut -- --------------------------------- */

	{
		FILE  *fp = fopen("radrate.H.out", "r");
		char   bytes[200];
		size_t got = 0;

		if (fp != NULL) {
			got = fread(bytes, 1, sizeof(bytes), fp);
			fclose(fp);
		}
		CHECK(got == 4 * NSPACE * 8, "%s", "the rates file is there, 4 records of 8-byte doubles");
		writeBytes("radrate.H.out", bytes, 60);
		expectError(rhReadRadrateRestart(rh), RH_E_DATA, "readRadRate", "Unable to read from input file radrate.H.out", nopen, "rates cut");
		CHECK(atomState(rh, &atom)->radrate_restart == NULL, "%s", "a failed read keeps no rates");
	}
	remove("radrate.H.out");
	for (k = 0; k < 2; k++) {
		TransitionState *ts = (k == 0) ? atomState(rh, &atom)->line : atomState(rh, &atom)->continuum;

		free(ts->Rij);
		free(ts->Rji);
	}
	free(atomState(rh, &atom)->line);
	free(atomState(rh, &atom)->continuum);
	atomState(rh, &atom)->line = atomState(rh, &atom)->continuum = NULL;
	rh->model->atoms                                             = NULL;
	rh->model->Natom                                             = 0;
	rh->model->NPRDactive                                        = saveNPRD;
	rh->options->input.startJ                                    = NEW_J;
	(void) nspect;
}

/* --- The Imu of an earlier run into a memory store (Q-77 b): every
	   row of the file is in the store (the first, a middle one, the
	   last), a file one row short or missing is an error, and the
	   file is closed -- --------------------------------------------- */

static void testImuRestart(void)
{
	enum { NPRD  = 2,
		   NRAYS = 3,
		   NROWS = 2 * NRAYS * NPRD };

	Radiation               *rad   = &rh->solver->radiation;
	int                      nopen = openFds(), k, r, nspect;
	static AtomicLine        line;
	static AtomicTransition  art[NSPECT];
	static AtomicTransition *arts[NSPECT];
	static int               Nrt[NSPECT];
	static ActiveSet         as[NSPECT];
	double                   J[NSPECT * NSPACE], rows[NROWS * NSPACE], got[NSPACE];
	ActiveSet               *save_as      = rh->model->spectrum.as;
	int                      save_Nactive = rh->model->Nactiveatom, save_Nrays = rh->model->rays.Nrays;
	RHImuStore              *ist;

	line.PRD = TRUE;
	for (nspect = 0; nspect < NSPECT; nspect++) {
		art[nspect].type         = ATOMIC_LINE;
		art[nspect].ptype.line   = &line;
		arts[nspect]             = &art[nspect];
		Nrt[nspect]              = (nspect == 0 || nspect == 2) ? 1 : 0; /* two PRD wavelengths */
		as[nspect].Nactiveatomrt = &Nrt[nspect];
		as[nspect].art           = &arts[nspect];
	}
	rh->model->spectrum.as           = as;
	rh->model->Nactiveatom           = 1;
	rh->model->rays.Nrays            = NRAYS;
	rh->model->NPRDactive            = 1;
	rh->options->input.PRD_angle_dep = PRD_ANGLE_DEP;
	rh->options->input.imu_store     = IMU_STORE_MEMORY;
	rh->options->input.startJ        = OLD_J;
	strcpy(rh->options->input.JFile, "J.test");
	strcpy(rh->options->input.JRestartFile, "J.test");
	strcpy(rh->options->input.ImuRestartFile, IMU_FILENAME);
	rad->updateJ = FALSE;
	CHECK(imuRowCount(rh) == NROWS, "%s", "imuRowCount of the test spectrum");

	for (k = 0; k < NSPECT * NSPACE; k++) J[k] = 0.5 + k;
	writeBytes("J.test", J, sizeof(J));
	for (r = 0; r < NROWS; r++)
		for (k = 0; k < NSPACE; k++) rows[r * NSPACE + k] = 100.0 + r + 0.01 * k;
	writeImuFile(IMU_FILENAME, rows, NROWS, NSPACE);

	CHECK_OK(rhReadRestart(rh));
	ist = rad->imu_store;
	CHECK(ist != NULL && rad->imu_restored && !strcmp(ist->ops->name, "memory"), "%s", "the Imu is in a memory store, marked filled");
	for (r = 0; ist != NULL && r < NROWS; r++) {
		int same = ist->ops->get(ist, r, got);

		for (k = 0; k < NSPACE; k++) same = same && got[k] == rows[r * NSPACE + k];
		CHECK(same, "memory Imu row %d (of %d) is the file's", r, NROWS); /* the first and the last among them */
	}
	CHECK(openFds() == nopen, "%s", "rhReadRestart of the Imu left a file open");

	/* --- a file one row short: the size of the store is the file's -- */

	writeImuFile(IMU_FILENAME, rows, NROWS - 1, NSPACE);
	expectError(rhReadRestart(rh), RH_E_DATA, "rhReadRestart", "Imu.dat has", nopen, "Imu.dat one row short");
	CHECK(!rad->imu_restored, "%s", "a failed read does not mark the Imu filled");
	rh->commandline.mode = RUN_MODE_RAY;
	CHECK(rhReadRestart(rh) == RH_E_DATA && strstr(rh->error.message, "ray mode") != NULL, "%s",
		  "Imu.dat one row short in ray mode: the text says so");
	ClearError(rh);
	rh->commandline.mode = RUN_MODE_RUN;

	remove(IMU_FILENAME);
	expectError(rhReadRestart(rh), RH_E_DATA, "rhReadRestart", "Unable to open input file Imu.dat", nopen, "Imu.dat missing");

	/* --- The file store of a run that writes another Imu.dat than the file it
		   restarts from (Q-77 c): filled from the restart file, which stays as
		   it was; the same names, and ray mode, leave the file to the store -- */

	imuStoreDestroy(&rad->imu_store);
	rh->options->input.imu_store = IMU_STORE_FILE;
	rh->solver->factories.imu    = fileImuStoreCreate;
	rad->updateJ                 = TRUE;
	strcpy(rh->options->input.ImuRestartFile, "Imu.old");
	writeImuFile("Imu.old", rows, NROWS, NSPACE);
	CHECK(imuRestartFills(rh), "%s", "the file store of a restart under another name is filled by the program");
	CHECK_OK(rhReadRestart(rh));
	ist = rad->imu_store;
	CHECK(ist != NULL && rad->imu_restored && !strcmp(ist->ops->name, "file"), "%s", "the Imu is in a file store, marked filled");
	{
		char   back[sizeof(rows) + 1]; /* one byte more than the rows should have */
		size_t n = readImuRows(IMU_FILENAME, back, sizeof(back));

		CHECK(n == sizeof(rows) && !memcmp(back, rows, sizeof(rows)), "%s", "a new Imu.dat has the rows of the restart file");
		n = readImuRows("Imu.old", back, sizeof(back));
		CHECK(n == sizeof(rows) && !memcmp(back, rows, sizeof(rows)), "%s", "the restart file is as it was");
	}
	strcpy(rh->options->input.ImuRestartFile, IMU_FILENAME);
	CHECK(!imuRestartFills(rh), "%s", "the file store of a restart under its own name opens the file itself");
	strcpy(rh->options->input.ImuRestartFile, "Imu.old");
	rad->updateJ = FALSE;
	CHECK(!imuRestartFills(rh), "%s", "ray mode reads the restart file in place");
	rad->updateJ              = TRUE;
	rh->solver->factories.imu = NULL;
	remove("Imu.old");
	remove(IMU_FILENAME);

	imuStoreDestroy(&rad->imu_store);
	CHECK(openFds() == nopen, "%s", "rhReadRestart into a file store left a file open once the store is closed");
	rh->options->input.imu_store = IMU_STORE_MEMORY;
	freeMatrixClear(rh, (void ***) &rad->J_restart);
	remove("J.test");
	rh->model->spectrum.as           = save_as;
	rh->model->Nactiveatom           = save_Nactive;
	rh->model->rays.Nrays            = save_Nrays;
	rh->model->NPRDactive            = 0;
	rh->options->input.PRD_angle_dep = PRD_ANGLE_AVER;
	rh->options->input.startJ        = NEW_J;
}

static void testJ(void)
{
	double J[NSPACE], **Jgas = matrix_double(rh, NSPECT, NSPACE);
	char   bytes[3 * sizeof(double)] = {0};
	int    nopen                     = openFds();

	expectError(readJgas(rh, "Jgas.dat", Jgas), RH_E_DATA, "readJgas", "Cannot open Jgas.dat for reading",
				nopen, "Jgas.dat missing");
	writeBytes("Jgas.dat", bytes, sizeof(bytes));
	expectError(readJgas(rh, "Jgas.dat", Jgas), RH_E_DATA, "readJgas", "Error reading Jgas.dat (12 values",
				nopen, "Jgas.dat too short");
	remove("Jgas.dat");

	(void) J;
	freeMatrix(rh, (void **) Jgas);
	testJgasFile();
	testRestartFiles();
}

/* --- Where the outputs go (Q-78 c): the directory in front of a name, an
	   absolute name left alone, a path that does not fit an error, J20.out
	   beside the J file (rhJ20Path), in the working directory for a
	   keyword run (legacyJ20Path, rh-convert) -- ------------------- */

static void testOutputPath(void)
{
	char path[OUTPUT_PATH_LENGTH], small[8];
	char dir[MAX_VALUE_LENGTH];

	strcpy(dir, rh->options->input.outputDir);
	rh->options->input.outputDir[0] = '\0';
	CHECK(rhOutputPath(rh, "t", "spectrum.out", path, sizeof(path)) == RH_OK && !strcmp(path, "spectrum.out"), "%s",
		  "rhOutputPath without a directory");
	strcpy(rh->options->input.outputDir, ".");
	CHECK(rhOutputPath(rh, "t", "J.dat", path, sizeof(path)) == RH_OK && !strcmp(path, "J.dat"), "%s",
		  "rhOutputPath with dir = \".\": the name as it is");
	strcpy(rh->options->input.outputDir, "./");
	CHECK(rhOutputPath(rh, "t", "J.dat", path, sizeof(path)) == RH_OK && !strcmp(path, "J.dat"), "%s",
		  "rhOutputPath with dir = \"./\": the name as it is");
	strcpy(rh->options->input.outputDir, "out");
	CHECK(rhOutputPath(rh, "t", "spectrum.out", path, sizeof(path)) == RH_OK && !strcmp(path, "out/spectrum.out"), "%s",
		  "rhOutputPath with a directory");
	strcpy(rh->options->input.outputDir, "out/");
	CHECK(rhOutputPath(rh, "t", "J.dat", path, sizeof(path)) == RH_OK && !strcmp(path, "out/J.dat"), "%s",
		  "rhOutputPath with a trailing slash");
	CHECK(rhOutputPath(rh, "t", "/abs/J.dat", path, sizeof(path)) == RH_OK && !strcmp(path, "/abs/J.dat"), "%s",
		  "rhOutputPath leaves an absolute name");
	expectError(rhOutputPath(rh, "t", "spectrum.out", small, sizeof(small)), RH_E_DATA, "t", "longer than 7",
				openFds(), "rhOutputPath: a path that does not fit");
	CHECK(rhJ20Path(rh, "t", "out/sub/J.dat", path, sizeof(path)) == RH_OK && !strcmp(path, "out/sub/J20.out"), "%s",
		  "rhJ20Path next to the J file");
	CHECK(rhJ20Path(rh, "t", "J.dat", path, sizeof(path)) == RH_OK && !strcmp(path, "J20.out"), "%s",
		  "rhJ20Path with no directory");
	CHECK(legacyJ20Path(rh, "t", "out/J.dat", path, sizeof(path)) == RH_OK && !strcmp(path, "J20.out"), "%s",
		  "legacyJ20Path of a keyword file: the working directory, as before");
	expectError(legacyJ20Path(rh, "t", "out/J.dat", small, 4), RH_E_DATA, "t", "longer than 3",
				openFds(), "legacyJ20Path: a path that does not fit");
	strcpy(rh->options->input.outputDir, dir);
}

/* --- The same-file skip of the analysis copy of the index (Q-78 c): the
	   file store has written brs.out; the copy asked for is that file
	   (no directory, "." or "./"), so it is not opened again. The file
	   is read-only, as the store left it: a second write would fail -- */

static void testIndexCopySkip(void)
{
	static const char   *dirs[] = {"", ".", "./"};
	char                 dir[MAX_VALUE_LENGTH];
	struct stat          st;
	int                  k, nopen = openFds();
	enum BackgroundStore store  = rh->options->input.background_store;
	bool_t               brs    = rh->options->input.outputBRS;
	bool_t               metals = rh->options->input.outputMetals, molecules = rh->options->input.outputMolecules;

	writeBytes("brs.out", "x", 1);
	chmod("brs.out", 0444);
	if (access("brs.out", W_OK) == 0) {
		printf("  (brs.out stays writable for this user: the index copy skip is not tested)\n");
		unlink("brs.out");
		return;
	}
	strcpy(dir, rh->options->input.outputDir);
	rh->options->input.background_store = BG_STORE_FILE;
	rh->options->input.outputBRS        = TRUE;
	rh->options->input.outputMetals     = FALSE;
	rh->options->input.outputMolecules  = FALSE;
	CHECK_OK(rhAttachAnalysisWriter(rh));
	for (k = 0; k < 3; k++) {
		strcpy(rh->options->input.outputDir, dirs[k]);
		CHECK(rh->solver->analysis.write(rh) == RH_OK, "the index copy is the store's brs.out (dir \"%s\"): not written again",
			  dirs[k]);
		if (Failed(rh)) ClearError(rh);
	}
	CHECK(stat("brs.out", &st) == 0 && st.st_size == 1, "%s", "brs.out as the store left it");
	CHECK(openFds() == nopen, "%s", "the index copy skip leaves no file open");
	strcpy(rh->options->input.outputDir, dir);
	rh->options->input.background_store = store;
	rh->options->input.outputBRS        = brs;
	rh->options->input.outputMetals     = metals;
	rh->options->input.outputMolecules  = molecules;
	rh->solver->analysis.write          = NULL;
	chmod("brs.out", 0644);
	unlink("brs.out");
}

/* --- output.dir is checked before anything is computed (Q-78 c) -- -- */

static void testCheckOutputDir(void)
{
	char dir[MAX_VALUE_LENGTH];
	int  nopen = openFds();

	strcpy(dir, rh->options->input.outputDir);
	rh->options->input.outputDir[0] = '\0';
	CHECK(rhCheckOutputDir(rh) == RH_OK, "%s", "no output.dir: nothing to check");
	strcpy(rh->options->input.outputDir, ".");
	CHECK(rhCheckOutputDir(rh) == RH_OK, "%s", "output.dir = \".\"");
	strcpy(rh->options->input.outputDir, "nodir");
	expectError(rhCheckOutputDir(rh), RH_E_INPUT, "rhCheckOutputDir", "output.dir \"nodir\" does not exist", nopen,
				"a missing output.dir");
	writeBytes("afile", "x", 1);
	strcpy(rh->options->input.outputDir, "afile");
	expectError(rhCheckOutputDir(rh), RH_E_INPUT, "rhCheckOutputDir", "output.dir \"afile\" is not a directory", nopen,
				"an output.dir that is a file");
	unlink("afile");
	mkdir("rodir", 0555);
	if (access("rodir", W_OK) == 0) {
		printf("  (rodir stays writable for this user: the not-writable case is not tested)\n");
	} else {
		strcpy(rh->options->input.outputDir, "rodir");
		expectError(rhCheckOutputDir(rh), RH_E_INPUT, "rhCheckOutputDir", "output.dir \"rodir\" is not writable", nopen,
					"a read-only output.dir");

		/* --- No output.dir: the working directory is the one (B-119) -- */

		rh->options->input.outputDir[0] = '\0';
		CHECK(chdir("rodir") == 0, "%s", "chdir to the read-only directory");
		expectError(rhCheckOutputDir(rh), RH_E_INPUT, "rhCheckOutputDir", "output directory \".\" is not writable", nopen,
					"a read-only working directory");
		CHECK(chdir("..") == 0, "%s", "chdir back");
	}
	rmdir("rodir");
	strcpy(rh->options->input.outputDir, dir);
}

static void testReadB(void)
{
	FieldData field;
	int       nopen = openFds(), k;
	double    values[3 * NSPACE];
	FILE     *fp;
	XDR       xdrs;

	strcpy(rh->options->input.Stokes_input, "none");
	CHECK(readB(rh, NSPACE, &field) == RH_OK && !field.present && field.B == NULL, "%s",
		  "readB of \"none\"");

	strcpy(rh->options->input.Stokes_input, MISSING);
	expectError(readB(rh, NSPACE, &field), RH_E_DATA, "readB", "Unable to open inputfile " MISSING,
				nopen, "magnetic field missing");
	CHECK(!field.present && field.B == NULL, "%s", "a field that did not open is present");

	writeBytes("empty.B", "", 0);
	strcpy(rh->options->input.Stokes_input, "empty.B");
	rh->options->input.xdr_endian = FALSE;
	expectError(readB(rh, NSPACE, &field), RH_E_DATA, "readB",
				"Unable to read from input file empty.B", nopen, "magnetic field empty");
	CHECK(!field.present && field.B == NULL && field.gamma_B == NULL && field.chi_B == NULL, "%s",
		  "a field that did not read keeps arrays");
	remove("empty.B");

	/* --- Complete files: three records of NSPACE doubles, native and XDR --- */

	for (k = 0; k < 3 * NSPACE; k++) values[k] = 0.125 * (k + 1);
	writeBytes("native.B", (const char *) values, sizeof(values));
	strcpy(rh->options->input.Stokes_input, "native.B");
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
	strcpy(rh->options->input.Stokes_input, "xdr.B");
	rh->options->input.xdr_endian = TRUE;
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
	strcpy(rh->options->input.radrateFile, "radrate.out");

	expectError(readBRS(rh, "readBRS", "background.dat", FALSE), RH_E_DATA, "readBRS", "Unable to open input file brs.out", nopen,
				"brs.out missing");
	expectError(writeMolecules(rh, MISSING), RH_E_DATA, "writeMolecules",
				"Unable to open output file " MISSING, nopen, "molecules not written");

	strcpy(rh->options->input.atmos_output, MISSING);
	expectError(writeAtmos(rh), RH_E_DATA, "writeAtmos",
				"Unable to open output file " MISSING, nopen, "atmosphere not written");
	strcpy(rh->options->input.spectrum_output, MISSING);
	expectError(writeSpectrum(rh), RH_E_DATA, "writeSpectrum",
				"Unable to open output file " MISSING, nopen, "spectrum not written");
	strcpy(rh->options->input.opac_output, MISSING);
	expectError(writeOpacity(rh), RH_E_DATA, "writeOpacity",
				"Unable to open output file " MISSING, nopen, "opacities not written");
}

int main(void)
{
	char dir[] = "test_xdrio_XXXXXX";

	rhLegacyInstallHooks(rh); /* the state of a keyword run: the readers of its restart files (Q-120) */
	rh->commandline.logfile    = stderr;
	rh->commandline.quiet      = TRUE;
	rh->atmos->Nspace          = NSPACE;
	rh->model->spectrum.Nspect = NSPECT;
	strcpy(rh->atmos->ID, "test atmosphere");

	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_xdrio: directory");
		return 1;
	}
	testPopulations();
	testJ();
	testImuRestart();
	testOutputPath();
	testIndexCopySkip();
	testCheckOutputDir();
	testReadB();
	testOthers();
	if (chdir("..") == 0) rmdir(dir);

	return check_summary("test_xdrio");
}
