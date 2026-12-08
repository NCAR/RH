/* ------- file: -------------------------- test_readers.c ----------

	   The error paths of the readers of model atoms, molecules and
	   abundances (Q-57), in the process, so that LeakSanitizer also
	   checks the frees. Each failure returns its status with the
	   routine that recorded it, and closes the files the reader opened:
	   the number of open file descriptors is the same before and after
	   (all of them are counted, so that a file left open by an inner
	   reader shows although the outer one closes its own list):

	   -- readAtom: a model atom file that does not open (RH_E_DATA,
		  with the path in the message, B-74), an element that is not
		  in the abundance table, a file that ends after its ID (the
		  failure of getLine, passed on); the atom's file is closed;
	   -- readAtom of an active atom reads its collision section with
		  it (Q-63) and closes its file; a collision record with an
		  unknown keyword fails in readCollisionData (RH_E_DATA), the
		  file closed and no records kept;
	   -- readSpeciesLists (rh_io, Q-72 b1): the list files of the legacy
		  front end: a count line that is not a number, a line with two
		  items, a list shorter than its count, the fields as the core
		  read them (ACTIVE by substring, UNKNOWN, the fourth field), a
		  Kurucz list with comments, one that does not open;
	   -- readAtomicModels (from the lists): atoms.input that does not open, a model
		  atom file that does not open and one without its ID line
		  (getAtomID, the second through getLine), a first model that
		  is not hydrogen (RH_E_INPUT);
	   -- readMolecularModels: molecules.input that does not open, a
		  molecule file without its ID line (getMoleculeID), a first
		  molecule that is not H2 (RH_E_INPUT), a molecule with charge 2
		  (readMolecule, RH_E_DATA), a line list that does not open and
		  one of an unknown type (readMolecularLines, RH_E_DATA);
	   -- readAbundance: an abundance file that does not open, a line
		  with one item, a partition-function file that does not open.
	   --                                              -------------- */

#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "check.h"

#define MISSING "no_such_directory/no_such.file"

/* --- The number of open file descriptors (portable: no /proc, as
	   CI also runs on macOS); a reader that leaves a file open raises
	   it --                                           -------------- */

static int openFds(void)
{
	long max = sysconf(_SC_OPEN_MAX);
	int  fd, count = 0;

	if (max < 0 || max > 4096) max = 4096;
	for (fd = 0; fd < max; fd++)
		if (fcntl(fd, F_GETFD) != -1) count++;
	return count;
}

/* --- A file with the given text; its name in path (a mkstemp
	   template) --                                    -------------- */

static void writeFile(char *path, const char *text)
{
	int fd = mkstemp(path);

	CHECK(fd >= 0, "cannot create %s", path);
	if (fd < 0) return;
	CHECK(write(fd, text, strlen(text)) == (ssize_t) strlen(text), "cannot write %s", path);
	close(fd);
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

/* --- The list files of the legacy front end into the lists of the
	   options (readSpeciesLists, rh_io): the core reads atoms and
	   molecules from them. zeroList is a list file with count 0 -- - */

static char zeroList[] = "test_readers_XXXXXX";

static rh_status lists(const char *atoms, const char *molecules)
{
	strcpy(rh->model.input.atoms_input, atoms);
	strcpy(rh->model.input.molecules_input, molecules);
	strcpy(rh->model.input.KuruczData, "none");
	return readSpeciesLists(rh);
}

static void testReadAtom(void)
{
	static Atom    atom;
	static Element hydrogen;
	char           noElement[] = "test_readers_XXXXXX", idOnly[] = "test_readers_XXXXXX";
	int            nopen = openFds();

	initAtom(&atom);
	atom.index = 0; /* a solver record of globals.c (Q-66) */
	expectError(readAtom(rh, &atom, MISSING), RH_E_DATA, "readAtom",
				"Unable to open input file " MISSING, nopen, "readAtom, missing file");

	/* --- An element that is not in the table (none is) -- ---------- */

	rh->model.Nelem    = 0;
	rh->model.elements = NULL;
	writeFile(noElement, "XX\n");
	expectError(readAtom(rh, &atom, noElement), RH_E_DATA, "readAtom",
				"No matching element in periodic table", nopen, "readAtom, unknown element");

	/* --- Hydrogen with its abundance, and a file that ends after the
		   ID: the failure of getLine is passed on -- ---------------- */

	strcpy(hydrogen.ID, "H ");
	hydrogen.abundance_set = TRUE;
	hydrogen.abund         = 1.0;
	hydrogen.weight        = 1.008;
	rh->model.Nelem        = 1;
	rh->model.elements     = &hydrogen;
	writeFile(idOnly, "H\n");
	expectError(readAtom(rh, &atom, idOnly), RH_E_DATA, "getLine",
				"", nopen, "readAtom, file ends after the ID");

	rh->model.Nelem    = 0;
	rh->model.elements = NULL;
	remove(noElement);
	remove(idOnly);
}

/* --- What freeAtom does not free (the free path is phase 4, Q-68):
	   the levels' stages, the populations file name of an active atom,
	   and the empty arrays of lines and continua -- --------------- */

static void freeAtomRest(Atom *atom)
{
	free(atom->stage);
	free(atom->popsoutFile);
	if (atom->Nline == 0) free(atom->line);
	if (atom->Ncont == 0) free(atom->continuum);
}

/* --- An active atom of two levels and no transitions, with a
	   collision section --                            -------------- */

static void testReadAtomCollisions(void)
{
	static Atom       atom;
	static Element    hydrogen;
	static double     T[1] = {6000.0}, vturb[1] = {0.0}, nHtot[1] = {1.0e20};
	static const char head[] =
		"H\n"
		"2 0 0 0\n"
		"     0.000   2.00 'H I 1S 2SE          ' 0\n"
		"109678.764   1.00 'H II                ' 1\n";
	char good[] = "test_readers_XXXXXX", bad[] = "test_readers_XXXXXX",
		 text[1024];
	int nopen = openFds(), Nthreads = rh->model.input.Nthreads;

	strcpy(hydrogen.ID, "H ");
	hydrogen.abundance_set   = TRUE;
	hydrogen.abund           = 1.0;
	hydrogen.weight          = 1.008;
	rh->model.Nelem          = 1;
	rh->model.elements       = &hydrogen;
	rh->atmos.Nspace         = 1;
	rh->atmos.T              = T;
	rh->atmos.vturb          = vturb;
	rh->atmos.nHtot          = nHtot;
	rh->model.input.Nthreads = 1;

	snprintf(text, sizeof(text), "%sTEMP 2 5000. 10000.\nCE 1 0 1e-16 2e-16\nEND\n", head);
	writeFile(good, text);
	initAtom(&atom);
	atom.index  = 0; /* a solver record of globals.c (Q-66) */
	atom.active = TRUE;
	CHECK(readAtom(rh, &atom, good) == RH_OK, "readAtom, active: %s",
		  rh->error.message ? rh->error.message : "");
	CHECK(openFds() == nopen, "readAtom, active: the atom file was left open");
	CHECK(atom.Ncoll == 1 && atom.coll != NULL && !strcmp(atom.coll[0].keyword, "CE") &&
			  atom.coll[0].i1 == 1 && atom.coll[0].i2 == 0 && atom.coll[0].Nitem == 2 &&
			  atom.coll[0].T[1] == 10000.0 && atom.coll[0].coeff[1] == 2e-16,
		  "readAtom, active: %d records, not the CE record of the file", atom.Ncoll);
	freeAtom(rh, &atom);
	freeAtomRest(&atom);
	ClearError(rh);

	snprintf(text, sizeof(text), "%sTEMP 2 5000. 10000.\nCE 1 0 1e-16 2e-16\nBOGUS 1 0\nEND\n", head);
	writeFile(bad, text);
	initAtom(&atom);
	atom.index  = 0; /* a solver record of globals.c (Q-66) */
	atom.active = TRUE;
	expectError(readAtom(rh, &atom, bad), RH_E_DATA, "readCollisionData",
				"Unknown keyword: !BOGUS!", nopen, "readAtom, unknown collision keyword");
	CHECK(atom.Ncoll == 0 && atom.coll == NULL,
		  "readAtom, unknown collision keyword: %d records kept", atom.Ncoll);
	freeAtom(rh, &atom);
	freeAtomRest(&atom);

	rh->model.Nelem    = 0;
	rh->model.elements = NULL;
	rh->atmos.Nspace   = 0;
	rh->atmos.T = rh->atmos.vturb = rh->atmos.nHtot = NULL;
	rh->model.input.Nthreads                        = Nthreads;
	remove(good);
	remove(bad);
}

static void testReadAtomicModels(void)
{
	char list[] = "test_readers_XXXXXX", calcium[] = "test_readers_XXXXXX",
		 empty[] = "test_readers_XXXXXX", text[3 * MAX_LINE_SIZE];
	int nopen    = openFds();

	expectError(lists(MISSING, zeroList), RH_E_DATA, "readAtomicModels",
				"Unable to open input file " MISSING, nopen, "atoms.input missing");

	/* --- A model atom file that does not open (getAtomID) -- -------- */

	writeFile(list, "1\n" MISSING " ACTIVE LTE_POPULATIONS\n");
	CHECK_OK(lists(list, zeroList));
	expectError(readAtomicModels(rh), RH_E_DATA, "getAtomID",
				"Unable to open inputfile " MISSING, nopen, "atoms.input, model missing");
	free(rh->model.atoms);
	rh->model.atoms = NULL;
	remove(list);

	/* --- A model atom file without its ID line: getAtomID closes it - */

	writeFile(empty, "# no ID\n");
	snprintf(text, sizeof(text), "1\n%s ACTIVE LTE_POPULATIONS\n", empty);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	CHECK_OK(lists(list, zeroList));
	expectError(readAtomicModels(rh), RH_E_DATA, "getLine", "", nopen,
				"atoms.input, model without ID");
	free(rh->model.atoms);
	rh->model.atoms = NULL;
	remove(list);
	remove(empty);

	/* --- The first model is not hydrogen --           -------------- */

	writeFile(calcium, "CA\n");
	snprintf(text, sizeof(text), "1\n%s ACTIVE LTE_POPULATIONS\n", calcium);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	CHECK_OK(lists(list, zeroList));
	expectError(readAtomicModels(rh), RH_E_INPUT, "readAtomicModels",
				"First atomic model is not hydrogen: CA", nopen, "atoms.input, CA first");
	free(rh->model.atoms);
	rh->model.atoms = NULL;
	remove(list);
	remove(calcium);
}

static void testReadMolecularModels(void)
{
	static Element hydrogen;
	char           list[] = "test_readers_XXXXXX", co[] = "test_readers_XXXXXX",
		 h2[] = "test_readers_XXXXXX", empty[] = "test_readers_XXXXXX",
		 lines[] = "test_readers_XXXXXX", text[3 * MAX_LINE_SIZE];
	int nopen    = openFds();

	expectError(lists(zeroList, MISSING), RH_E_DATA, "readMolecularModels",
				"Unable to open input file " MISSING, nopen, "molecules.input missing");

	/* --- A molecule file without its ID line: getMoleculeID closes
		   it --                                        -------------- */

	writeFile(empty, "# no ID\n");
	snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", empty);
	writeFile(list, text);
	CHECK_OK(lists(zeroList, list));
	expectError(readMolecularModels(rh), RH_E_DATA, "getLine", "", nopen,
				"molecules.input, molecule without ID");
	free(rh->model.molecules);
	rh->model.molecules = NULL;
	remove(list);
	remove(empty);

	/* --- The first molecule is not H2 --             -------------- */

	writeFile(co, "CO\n");
	snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", co);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	CHECK_OK(lists(zeroList, list));
	expectError(readMolecularModels(rh), RH_E_INPUT, "readMolecularModels",
				"must be H2, not CO", nopen, "molecules.input, CO first");
	free(rh->model.molecules);
	rh->model.molecules = NULL;
	remove(list);

	/* --- H2 with charge 2: readMolecule fails and closes its file - - */

	writeFile(h2, "H2\n2\n");
	snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", h2);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	CHECK_OK(lists(zeroList, list));
	expectError(readMolecularModels(rh), RH_E_DATA, "readMolecule",
				"Only neutral or singly charged positive molecules allowed", nopen,
				"H2 with charge 2");
	free(rh->model.molecules);
	rh->model.molecules = NULL;
	remove(list);
	remove(h2);

	/* --- H2 that reads up to its line lists (hydrogen in the table):
		   a line list that does not open, and one of an unknown type.
		   readMolecularLines fails, and each reader closes its file -- */

	strcpy(hydrogen.ID, "H ");
	hydrogen.abundance_set = TRUE;
	hydrogen.abund         = 1.0;
	hydrogen.weight        = 1.008;
	rh->model.Nelem        = 1;
	rh->model.elements     = &hydrogen;

	for (int k = 0; k < 2; k++) {
		if (k == 1) writeFile(lines, "1 BAD_TYPE GOORVITCH94\n");
		snprintf(text, sizeof(text),
				 "H2\n0\n2H\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n%s\n",
				 (k == 0) ? MISSING : lines);
		strcpy(h2, "test_readers_XXXXXX");
		writeFile(h2, text);
		snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", h2);
		strcpy(list, "test_readers_XXXXXX");
		writeFile(list, text);
		CHECK_OK(lists(zeroList, list));
		if (k == 0)
			expectError(readMolecularModels(rh), RH_E_DATA, "readMolecularLines",
						"Unable to open inputfile " MISSING, nopen, "H2, line list missing");
		else
			expectError(readMolecularModels(rh), RH_E_DATA, "readMolecularLines",
						"Unknown molecular line type: BAD_TYPE", nopen,
						"H2, line list of an unknown type");
		freeMolecule(rh, &rh->model.molecules[0]);
		free(rh->model.molecules);
		rh->model.molecules = NULL;
		remove(list);
		remove(h2);
	}
	remove(lines);
	remove(co);
	rh->model.Nelem    = 0;
	rh->model.elements = NULL;
}

/* --- readSpeciesLists: the list files of the legacy front end (Q-72
	   b1). Their failures keep the messages and the routine names of the
	   core readers that used to read them; the fields are kept as the
	   core read them (ACTIVE by substring, an unrecognised initial
	   solution as UNKNOWN, the fourth field even when it is not used),
	   and the Kurucz list skips comments and blank lines -- -------- */

static void testReadLists(void)
{
	char list[] = "test_readers_XXXXXX", kurucz[] = "test_readers_XXXXXX";
	int  nopen = openFds();

	/* --- A count line that is not a number (checkNread) -- --------- */

	writeFile(list, "# models\nmany\n");
	expectError(lists(list, zeroList), RH_E_DATA, "readAtomicModels",
				"Unable to read input file\n At checkpoint 1. Needed at least 1, read 0 item", nopen,
				"atoms.input, count line");
	remove(list);

	/* --- A line with two items; a list shorter than its count -- ---- */

	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, "1\nH.atom ACTIVE\n");
	expectError(lists(zeroList, list), RH_E_DATA, "readMolecularModels",
				"At checkpoint 2. Needed at least 3, read 2 items", nopen,
				"molecules.input, line with two items");
	remove(list);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, "2\nH.atom ACTIVE LTE_POPULATIONS\n");
	expectError(lists(list, zeroList), RH_E_DATA, "getLine",
				"Reached end of input file before all data was read", nopen,
				"atoms.input, fewer lines than the count");
	remove(list);

	/* --- The fields as the core read them --           -------------- */

	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, "# a\n4\n\nH.atom INACTIVE ZERO_RADIATION\nC.atom PASSIVE LTE_POPULATIONS pops.C.out\n"
					"O.atom PASSIVE whatever\nN.atom ACTIVE OLD_POPULATIONS pops.N.out extra\n");
	CHECK_OK(lists(list, zeroList));
	CHECK(rh->options.atoms.count == 4 && rh->options.molecules.count == 0 &&
			  !rh->options.kurucz.named,
		  "lists: %d atoms, %d molecules", rh->options.atoms.count, rh->options.molecules.count);
	if (rh->options.atoms.count == 4) {
		const SpeciesEntry *e = rh->options.atoms.entry;

		CHECK(!strcmp(e[0].file, "H.atom") && e[0].active && e[0].initial == ZERO_RADIATION &&
				  e[0].populations_file == NULL,
			  "lists: INACTIVE is ACTIVE, ZERO_RADIATION, no fourth field (B-101)");
		CHECK(!e[1].active && e[1].initial == LTE_POPULATIONS && !strcmp(e[1].populations_file, "pops.C.out"),
			  "lists: the fourth field is kept with LTE_POPULATIONS");
		CHECK(!e[2].active && e[2].initial == UNKNOWN, "lists: an unrecognised initial solution is UNKNOWN");
		CHECK(e[3].active && e[3].initial == OLD_POPULATIONS && !strcmp(e[3].populations_file, "pops.N.out"),
			  "lists: OLD_POPULATIONS with its file");
	}
	remove(list);

	/* --- Molecules: no ZERO_RADIATION; a count below 1 is kept for the
		   core to report -- ---------------------------------------- */

	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, "-2\n");
	CHECK_OK(lists(zeroList, list));
	CHECK(rh->options.molecules.count == -2 && rh->options.molecules.entry == NULL,
		  "lists: molecule count %d", rh->options.molecules.count);
	remove(list);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, "1\nH2.molecule PASSIVE ZERO_RADIATION\n");
	CHECK_OK(lists(zeroList, list));
	CHECK(rh->options.molecules.entry[0].initial == UNKNOWN,
		  "lists: ZERO_RADIATION is not an initial solution of a molecule");
	remove(list);

	/* --- The Kurucz list: a file named, comments and blank lines
		   skipped; a comment-only list is still named; one that does
		   not open is an error --                      -------------- */

	writeFile(kurucz, "# line lists\n\n  one.dat\n#two.dat\n\tthree.dat  \n");
	strcpy(rh->model.input.atoms_input, zeroList);
	strcpy(rh->model.input.molecules_input, zeroList);
	strcpy(rh->model.input.KuruczData, kurucz);
	CHECK_OK(readSpeciesLists(rh));
	CHECK(rh->options.kurucz.named && rh->options.kurucz.count == 2 &&
			  !strcmp(rh->options.kurucz.file[0], "one.dat") &&
			  !strcmp(rh->options.kurucz.file[1], "three.dat"),
		  "lists: Kurucz list: %d files", rh->options.kurucz.count);
	CHECK(rh->options.kurucz.count == 2 && !strcmp(rh->options.kurucz.line[0], "  one.dat\n") &&
			  !strcmp(rh->options.kurucz.line[1], "\tthree.dat  \n"),
		  "lists: Kurucz list: the raw lines are kept");
	remove(kurucz);
	strcpy(kurucz, "test_readers_XXXXXX");
	writeFile(kurucz, "# nothing\n");
	strcpy(rh->model.input.KuruczData, kurucz);
	CHECK_OK(readSpeciesLists(rh));
	CHECK(rh->options.kurucz.named && rh->options.kurucz.count == 0,
		  "lists: a comment-only Kurucz list is still named");
	remove(kurucz);
	strcpy(rh->model.input.KuruczData, MISSING);
	expectError(readSpeciesLists(rh), RH_E_DATA, "readKuruczLines",
				"Unable to open input file " MISSING, nopen, "Kurucz list missing");
	strcpy(rh->model.input.KuruczData, "none");
	CHECK_OK(readSpeciesLists(rh));
	CHECK(!rh->options.kurucz.named, "lists: KURUCZ_DATA = none is not named");
	optionsFree(rh);
}

static void testReadAbundance(void)
{
	char abund[] = "test_readers_XXXXXX";
	int  nopen   = openFds();

	/* --- The program reads the abundance file (rhReadModelFiles, Q-74
		   a2): one that cannot be opened is recorded as absent, and
		   readAbundance fails where it needs it -- ---------------- */

	strcpy(rh->model.input.abund_input, MISSING);
	CHECK_OK(rhReadModelFiles(rh));
	CHECK(!rh->model.files.abund.file.present && rh->model.files.abund.file.err == ENOENT, "%s",
		  "abundance file missing: recorded as absent, errno ENOENT");
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"Unable to open input file " MISSING, nopen, "abundance file missing");
	free(rh->model.elements);
	rh->model.elements = NULL;
	rh->model.Nelem    = 0;

	rh->model.input.abund_input[0] = '\0';
	CHECK_OK(rhReadModelFiles(rh));
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"No abundance file named (abundances.file)", nopen, "abundance file not named");
	free(rh->model.elements);
	rh->model.elements = NULL;
	rh->model.Nelem    = 0;

	/* --- A line without two items is an error at read time -- ----- */

	writeFile(abund, "H 12.00\nHE\n");
	strcpy(rh->model.input.abund_input, abund);
	expectError(rhReadModelFiles(rh), RH_E_DATA, "readAbundTable",
				"Unable to read input file", nopen, "abundance line with one item");
	CHECK(!rh->model.files.abund.file.present && rh->model.files.abund.N == 0, "%s",
		  "malformed abundance file: not present");
	remove(abund);

	strcpy(abund, "test_readers_XXXXXX");
	writeFile(abund, "H 12.00\n");
	strcpy(rh->model.input.abund_input, abund);
	/* --- rhReadData records a partition function file that cannot be
		   opened as absent (rule R of Q-74); readAbundance fails where it
		   needs it, with the message of the old reader -- --------- */

	strcpy(rh->model.input.pfData, MISSING);
	CHECK_OK(rhReadData(rh));
	CHECK(!rh->tables.pf.file.present && rh->tables.pf.file.err == ENOENT, "%s",
		  "pf file missing: recorded as absent, errno ENOENT");
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"Unable to open input file " MISSING " for partition function data", nopen,
				"partition-function file missing");
	free(rh->model.elements);
	rh->model.elements = NULL;
	rh->model.Nelem    = 0;

	/* --- Not named: the failure names the table and the key -- --- */

	rh->model.input.pfData[0] = '\0';
	CHECK_OK(rhReadData(rh));
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"No Kurucz partition function table named (data.kurucz_pf)", nopen,
				"partition-function file not named");
	free(rh->model.elements);
	rh->model.elements = NULL;
	rh->model.Nelem    = 0;
	remove(abund);

	/* --- A file that opens and does not parse is an error at read
		   time -- ----------------------------------------------- */

	{
		char pf[] = "test_readers_XXXXXX";

		writeFile(pf, "not a partition function table, too short");
		strcpy(rh->model.input.pfData, pf);
		expectError(rhReadData(rh), RH_E_DATA, "readPartitionTable",
					"Unable to read partition function data from test_readers_", nopen,
					"partition-function file malformed");
		CHECK(!rh->tables.pf.file.present, "%s", "malformed pf file: not present");
		remove(pf);
	}

	/* --- The real table parses; the copies readAbundance makes are
		   its own, scaled; the table stays as read -- ------------ */

	strcpy(rh->model.input.pfData, RH_SOURCE_DIR "/Atoms/pf_Kurucz.input");
	CHECK_OK(rhReadData(rh));
	CHECK(rh->tables.pf.file.present && rh->tables.pf.Npf == 201 && rh->tables.pf.Nelem == 99,
		  "pf table: present %d, Npf %d, Nelem %d", rh->tables.pf.file.present, rh->tables.pf.Npf,
		  rh->tables.pf.Nelem);
	{
		double pf00 = rh->tables.pf.pf[0][0][0];

		strcpy(abund, "test_readers_XXXXXX");
		writeFile(abund, "# comment\nH 12.00\nhe 10.93\n\nHE 11.00\nXX 1.0\n");
		strcpy(rh->model.input.abund_input, abund);
		CHECK_OK(rhReadModelFiles(rh));
		CHECK(rh->model.files.abund.file.present && rh->model.files.abund.N == 4 &&
				  !strcmp(rh->model.files.abund.entry[0].ID, "H ") &&
				  !strcmp(rh->model.files.abund.entry[1].ID, "HE") &&
				  rh->model.files.abund.entry[2].value == 11.0,
			  "%s", "abundance entries: file order, upper case, padded");
		CHECK_OK(readAbundance(rh));
		CHECK(fabs(rh->model.elements[1].abund - 0.1) < 1e-15, "%s",
			  "the last entry for an element wins, on the DEX scale");
		CHECK(rh->tables.pf.pf[0][0][0] == pf00, "%s", "the partition table is not scaled");
		CHECK(rh->model.elements[0].pf[0][0] == log(pf00), "%s", "the copy is the log of the table");
		remove(abund);
	}
	freeModel(rh);
	freeTablesData(rh);
}

/* --- The Barklem tables (Q-74 a): absent is recorded, a file that
	   does not parse is an error, the core fails where it needs one -- */

static void testBarklem(void)
{
	char                 bad[] = "test_readers_XXXXXX";
	int                  nopen = openFds();
	BarklemTable         t;
	const Barklemstruct *bs = NULL;

	memset(&t, 0, sizeof(t));
	CHECK_OK(readBarklemTable(rh, SP, MISSING, &t));
	CHECK(!t.file.present && t.file.err == ENOENT && t.bs.cross == NULL, "%s",
		  "Barklem table missing: recorded as absent");

	CHECK_OK(readBarklemTable(rh, SP, RH_SOURCE_DIR "/Atoms/Barklem_spdata.dat", &t));
	CHECK(t.file.present && t.bs.N1 == BARKLEM_SP_NS && t.bs.N2 == BARKLEM_SP_NP, "%s",
		  "Barklem s-p table read");
	CHECK(t.bs.neff1[1] - t.bs.neff1[0] > 0.0999 && t.bs.cross[0][0] > 0.0, "%s", "Barklem s-p grid and values");
	rh->tables.barklem[SP] = t;
	CHECK_OK(getBarklemTable(rh, SP, "test", &bs));
	CHECK(bs == &rh->tables.barklem[SP].bs, "%s", "getBarklemTable gives the table");

	writeFile(bad, "h1\nh2\nh3\n1.0 2.0\n");
	expectError(readBarklemTable(rh, PD, bad, &t), RH_E_DATA, "readBarklemTable",
				"Unable to read cross[0][2] from Barklem table test_readers_", nopen, "Barklem table truncated");
	CHECK(!t.file.present && t.bs.cross == NULL, "%s", "truncated Barklem table: not present, arrays freed");
	remove(bad);

	/* --- Absent where needed: named (the old text) and not named -- */

	snprintf(rh->tables.barklem[PD].file.path, sizeof(rh->tables.barklem[PD].file.path), "%s", MISSING);
	expectError(getBarklemTable(rh, PD, "test", &bs), RH_E_DATA, "test",
				"Unable to open input file " MISSING, nopen, "Barklem table named, absent");
	rh->tables.barklem[DF].file.path[0] = '\0';
	expectError(getBarklemTable(rh, DF, "test", &bs), RH_E_DATA, "test",
				"No Barklem d-f table named (data.barklem_df)", nopen, "Barklem table not named");
	freeTablesData(rh);
}

/* --- The opacity fudge file and the Kurucz line lists (Q-74 a2):
	   absent is recorded, a file that does not parse is an error at
	   read time, a file that parses gives the table as the core uses it -- */

static void testFudgeAndKurucz(void)
{
	char          bad[] = "test_readers_XXXXXX";
	int           nopen = openFds();
	char          buffer[KURUCZ_RECORD_LENGTH + 1];
	FudgeTable    ft;
	KuruczFile    kf;
	KuruczRecord *r;

	memset(&ft, 0, sizeof(ft));
	CHECK_OK(readFudgeTable(rh, MISSING, &ft));
	CHECK(!ft.file.present && ft.file.err == ENOENT && ft.fudge == NULL, "%s",
		  "fudge file missing: recorded as absent");

	CHECK_OK(readFudgeTable(rh, RH_SOURCE_DIR "/Atmos/opacity_fudge.input", &ft));
	CHECK(ft.file.present && ft.N >= 2 && ft.fudge[0][0] >= 0.0 && ft.fudge[2][ft.N - 1] >= 0.0, "%s",
		  "fudge file read: the factors, not the factors minus 1");
	free(ft.lambda);
	freeMatrix(rh, (void **) ft.fudge);

	writeFile(bad, "1\n500.0 0.0 0.0 0.0\n");
	expectError(readFudgeTable(rh, bad, &ft), RH_E_DATA, "readFudgeTable",
				"the number of wavelengths, at least 2", nopen, "fudge file with one wavelength");
	CHECK(!ft.file.present && ft.fudge == NULL, "%s", "malformed fudge file: not present");
	remove(bad);

	memset(buffer, 0, sizeof(buffer));
	memset(&kf, 0, sizeof(kf));
	CHECK_OK(readKuruczFile(rh, MISSING, buffer, &kf));
	CHECK(!kf.present && kf.err == ENOENT && kf.record == NULL && !strcmp(kf.path, MISSING), "%s",
		  "Kurucz line list missing: recorded as absent");
	free(kf.path);

	CHECK_OK(readKuruczFile(rh, RH_SOURCE_DIR "/Atoms/Kurucz/gf06302_1564.kur", buffer, &kf));
	r = kf.record;
	CHECK(kf.present && kf.N == 4 && r[0].pt_index == 26 && r[0].stage == 0 && r[0].Ei == 45595.083 &&
			  r[0].Ej == 29732.734 && r[0].Jj == 1.0 && r[0].lambda_air == 630.2494 && r[0].isotope == 0,
		  "Kurucz line list: %d records, first Ei %g Ej %g", kf.N, r[0].Ei, r[0].Ej);
	free(kf.path);
	free(kf.record);

	strcpy(bad, "test_readers_XXXXXX");
	writeFile(bad, "not a Kurucz record\n");
	expectError(readKuruczFile(rh, bad, buffer, &kf), RH_E_DATA, "readKuruczFile",
				"Unable to read input file", nopen, "Kurucz record too short");
	CHECK(!kf.present && kf.record == NULL, "%s", "malformed Kurucz list: not present");
	free(kf.path);
	remove(bad);
}

int main(void)
{
	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;

	writeFile(zeroList, "0\n");
	testReadAtom();
	testReadAtomCollisions();
	testReadAtomicModels();
	testReadMolecularModels();
	testReadLists();
	testReadAbundance();
	testBarklem();
	testFudgeAndKurucz();
	optionsFree(rh);
	remove(zeroList);

	return check_summary("test_readers");
}
