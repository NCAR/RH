/* ------- file: -------------------------- test_readers.c ----------

	   The error paths of the readers of model atoms, molecules and
	   abundances (Q-57), in the process, so that LeakSanitizer also
	   checks the frees. Each failure returns its status with the
	   routine that recorded it, and closes the files the reader opened
	   (the lowest free file descriptor is the same before and after):

	   -- readAtom: a model atom file that does not open (RH_E_DATA,
		  with the path in the message, B-74), an element that is not
		  in the abundance table, a file that ends after its ID (the
		  failure of getLine, passed on); the atom's file is closed and
		  atom->fp_input is NULL;
	   -- readAtomicModels: atoms.input that does not open, a model
		  atom file that does not open (getAtomID), a first model that
		  is not hydrogen (RH_E_INPUT);
	   -- readMolecularModels: molecules.input that does not open, a
		  first molecule that is not H2 (RH_E_INPUT), a molecule with
		  charge 2 (readMolecule, RH_E_DATA);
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

/* --- The lowest free file descriptor: a reader that leaves a file
	   open moves it up --                             -------------- */

static int lowestFreeFd(void)
{
	int fd = open("/dev/null", O_RDONLY);

	if (fd >= 0) close(fd);
	return fd;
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
						const char *text, int fd0, const char *what)
{
	CHECK(got == code && Failed(rh) && rh->error.code == code,
		  "%s: status %d, recorded %d, want %d", what, (int) got,
		  (int) rh->error.code, (int) code);
	CHECK(rh->error.routine && !strcmp(rh->error.routine, routine),
		  "%s: routine %s, want %s", what, rh->error.routine, routine);
	CHECK(rh->error.message && strstr(rh->error.message, text),
		  "%s: message \"%s\" lacks \"%s\"", what, rh->error.message, text);
	CHECK(lowestFreeFd() == fd0, "%s: a file was left open", what);
	ClearError(rh);
}

static void testReadAtom(void)
{
	static Atom    atom;
	static Element hydrogen;
	char           noElement[] = "test_readers_XXXXXX", idOnly[] = "test_readers_XXXXXX";
	int            fd0 = lowestFreeFd();

	initAtom(&atom);
	expectError(readAtom(rh, &atom, MISSING), RH_E_DATA, "readAtom",
				"Unable to open input file " MISSING, fd0, "readAtom, missing file");
	CHECK(atom.fp_input == NULL, "readAtom, missing file: fp_input set");

	/* --- An element that is not in the table (none is) -- ---------- */

	rh->atmos.Nelem    = 0;
	rh->atmos.elements = NULL;
	writeFile(noElement, "XX\n");
	expectError(readAtom(rh, &atom, noElement), RH_E_DATA, "readAtom",
				"No matching element in periodic table", fd0, "readAtom, unknown element");
	CHECK(atom.fp_input == NULL, "readAtom, unknown element: fp_input not closed");

	/* --- Hydrogen with its abundance, and a file that ends after the
		   ID: the failure of getLine is passed on -- ---------------- */

	strcpy(hydrogen.ID, "H ");
	hydrogen.abundance_set = TRUE;
	hydrogen.abund         = 1.0;
	hydrogen.weight        = 1.008;
	rh->atmos.Nelem        = 1;
	rh->atmos.elements     = &hydrogen;
	writeFile(idOnly, "H\n");
	expectError(readAtom(rh, &atom, idOnly), RH_E_DATA, "getLine",
				"", fd0, "readAtom, file ends after the ID");
	CHECK(atom.fp_input == NULL, "readAtom, truncated: fp_input not closed");

	rh->atmos.Nelem    = 0;
	rh->atmos.elements = NULL;
	remove(noElement);
	remove(idOnly);
}

static void testReadAtomicModels(void)
{
	char list[] = "test_readers_XXXXXX", calcium[] = "test_readers_XXXXXX",
		 text[3 * MAX_LINE_SIZE];
	int fd0 = lowestFreeFd();

	strcpy(rh->input.atoms_input, MISSING);
	expectError(readAtomicModels(rh), RH_E_DATA, "readAtomicModels",
				"Unable to open input file " MISSING, fd0, "atoms.input missing");

	/* --- A model atom file that does not open (getAtomID) -- -------- */

	writeFile(list, "1\n" MISSING " ACTIVE LTE_POPULATIONS\n");
	strcpy(rh->input.atoms_input, list);
	expectError(readAtomicModels(rh), RH_E_DATA, "getAtomID",
				"Unable to open inputfile " MISSING, fd0, "atoms.input, model missing");
	free(rh->atmos.atoms);
	rh->atmos.atoms = NULL;
	remove(list);

	/* --- The first model is not hydrogen --           -------------- */

	writeFile(calcium, "CA\n");
	snprintf(text, sizeof(text), "1\n%s ACTIVE LTE_POPULATIONS\n", calcium);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	strcpy(rh->input.atoms_input, list);
	expectError(readAtomicModels(rh), RH_E_INPUT, "readAtomicModels",
				"First atomic model is not hydrogen: CA", fd0, "atoms.input, CA first");
	free(rh->atmos.atoms);
	rh->atmos.atoms = NULL;
	remove(list);
	remove(calcium);
}

static void testReadMolecularModels(void)
{
	char list[] = "test_readers_XXXXXX", co[] = "test_readers_XXXXXX",
		 h2[] = "test_readers_XXXXXX", text[3 * MAX_LINE_SIZE];
	int fd0   = lowestFreeFd();

	strcpy(rh->input.molecules_input, MISSING);
	expectError(readMolecularModels(rh), RH_E_DATA, "readMolecularModels",
				"Unable to open input file " MISSING, fd0, "molecules.input missing");

	/* --- The first molecule is not H2 --             -------------- */

	writeFile(co, "CO\n");
	snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", co);
	writeFile(list, text);
	strcpy(rh->input.molecules_input, list);
	expectError(readMolecularModels(rh), RH_E_INPUT, "readMolecularModels",
				"must be H2, not CO", fd0, "molecules.input, CO first");
	free(rh->atmos.molecules);
	rh->atmos.molecules = NULL;
	remove(list);

	/* --- H2 with charge 2: readMolecule fails and closes its file - - */

	writeFile(h2, "H2\n2\n");
	snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", h2);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	strcpy(rh->input.molecules_input, list);
	expectError(readMolecularModels(rh), RH_E_DATA, "readMolecule",
				"Only neutral or singly charged positive molecules allowed", fd0,
				"H2 with charge 2");
	free(rh->atmos.molecules);
	rh->atmos.molecules = NULL;
	remove(list);
	remove(co);
	remove(h2);
}

static void testReadAbundance(void)
{
	static Atmosphere atmos;
	char              abund[] = "test_readers_XXXXXX";
	int               fd0     = lowestFreeFd();

	strcpy(rh->input.abund_input, MISSING);
	expectError(readAbundance(rh, &atmos), RH_E_DATA, "readAbundance",
				"Unable to open input file " MISSING, fd0, "abundance file missing");
	free(atmos.elements);

	writeFile(abund, "H 12.00\nHE\n");
	strcpy(rh->input.abund_input, abund);
	expectError(readAbundance(rh, &atmos), RH_E_DATA, "readAbundance",
				"Unable to read input file", fd0, "abundance line with one item");
	free(atmos.elements);
	remove(abund);

	strcpy(abund, "test_readers_XXXXXX");
	writeFile(abund, "H 12.00\n");
	strcpy(rh->input.abund_input, abund);
	strcpy(rh->input.pfData, MISSING);
	expectError(readAbundance(rh, &atmos), RH_E_DATA, "readAbundance",
				"for partition function data", fd0, "partition-function file missing");
	free(atmos.elements);
	atmos.elements = NULL;
	remove(abund);
}

int main(void)
{
	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;

	testReadAtom();
	testReadAtomicModels();
	testReadMolecularModels();
	testReadAbundance();

	return check_summary("test_readers");
}
