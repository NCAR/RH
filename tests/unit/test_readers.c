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
	   -- readAtomicModels: atoms.input that does not open, a model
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

	strcpy(rh->model.input.atoms_input, MISSING);
	expectError(readAtomicModels(rh), RH_E_DATA, "readAtomicModels",
				"Unable to open input file " MISSING, nopen, "atoms.input missing");

	/* --- A model atom file that does not open (getAtomID) -- -------- */

	writeFile(list, "1\n" MISSING " ACTIVE LTE_POPULATIONS\n");
	strcpy(rh->model.input.atoms_input, list);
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
	strcpy(rh->model.input.atoms_input, list);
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
	strcpy(rh->model.input.atoms_input, list);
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

	strcpy(rh->model.input.molecules_input, MISSING);
	expectError(readMolecularModels(rh), RH_E_DATA, "readMolecularModels",
				"Unable to open input file " MISSING, nopen, "molecules.input missing");

	/* --- A molecule file without its ID line: getMoleculeID closes
		   it --                                        -------------- */

	writeFile(empty, "# no ID\n");
	snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", empty);
	writeFile(list, text);
	strcpy(rh->model.input.molecules_input, list);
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
	strcpy(rh->model.input.molecules_input, list);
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
	strcpy(rh->model.input.molecules_input, list);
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
		strcpy(rh->model.input.molecules_input, list);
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

static void testReadAbundance(void)
{
	char abund[] = "test_readers_XXXXXX";
	int  nopen   = openFds();

	strcpy(rh->model.input.abund_input, MISSING);
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"Unable to open input file " MISSING, nopen, "abundance file missing");
	free(rh->model.elements);

	writeFile(abund, "H 12.00\nHE\n");
	strcpy(rh->model.input.abund_input, abund);
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"Unable to read input file", nopen, "abundance line with one item");
	free(rh->model.elements);
	remove(abund);

	strcpy(abund, "test_readers_XXXXXX");
	writeFile(abund, "H 12.00\n");
	strcpy(rh->model.input.abund_input, abund);
	strcpy(rh->model.input.pfData, MISSING);
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"for partition function data", nopen, "partition-function file missing");
	free(rh->model.elements);
	rh->model.elements = NULL;
	rh->model.Nelem    = 0;
	remove(abund);
}

int main(void)
{
	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;

	testReadAtom();
	testReadAtomCollisions();
	testReadAtomicModels();
	testReadMolecularModels();
	testReadAbundance();

	return check_summary("test_readers");
}
