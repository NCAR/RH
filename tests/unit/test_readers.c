/* ------- file: -------------------------- test_readers.c ----------

	   The error paths of the readers of model atoms, molecules and
	   abundances (Q-57), in the process, so that LeakSanitizer also
	   checks the frees. Each failure returns its status with the
	   routine that recorded it, and closes the files the reader opened:
	   the number of open file descriptors is the same before and after
	   (all of them are counted, so that a file left open by an inner
	   reader shows although the outer one closes its own list). Since
	   Q-74 b the program parses the atom and molecule files (rh_io:
	   parseAtomFile, parseMoleculeFile, parseMolecularLines,
	   parseCollisionData, rhReadSpecies) and the core builds from the
	   parsed records (buildAtom, buildMolecule, buildCollisionData,
	   readAtomicModels, readMolecularModels): parse-level errors come
	   from the parsers at read time, build-level errors from complete
	   minimal files:

	   -- parseAtomFile: an atom file that does not open (recorded as
		  absent, not an error), one that ends after its ID (getLine),
		  a bad line-shape string, a good active atom and its collision
		  records, the same file passive (no collision section parsed),
		  a collision record with an unknown keyword (readCollisionData,
		  RH_E_DATA, nothing kept);
	   -- buildAtom: an element that is not in the abundance table, an
		  active atom with its records (the levels in SI, the parsed
		  arrays adopted), a collision record that is not finite
		  (buildCollisionData);
	   -- readSpeciesLists (rh_io, Q-72 b1): the list files of the legacy
		  front end: a count line that is not a number, a line with two
		  items, a list shorter than its count, the fields as the core
		  read them (ACTIVE by substring, UNKNOWN, the fourth field), a
		  Kurucz list with comments, one that does not open;
	   -- readAtomicModels (from the lists): atoms.input that does not open,
		  a model atom file that does not open (at the top of the entry,
		  "Unable to open inputfile") and one without its ID line (the
		  parser's getLine), a first model that is not hydrogen
		  (RH_E_INPUT), a call without rhReadSpecies (RH_E_STATE);
	   -- the molecule files: parseMoleculeFile (absent, no ID line, a
		  molecule with charge 2, a good one with a line list that is
		  not there), parseMolecularLines (an unknown type, a
		  GOORVITCH94 line), readMolecularModels (molecules.input that
		  does not open, a molecule file that does not open, a first
		  molecule that is not H2, an element that is not in the table,
		  a line list that is not there: buildMolecule, a built H2);
	   -- NON_ICE: the bytes of molecules.out (rhReadSpecies), decoded
		  for the atmosphere (parseNonIce), applied (applyNonIce): the
		  round trip of writeMolecules, another atmosphere or set of
		  molecules, bytes after the last array, a file that is too
		  short, absent, not named;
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
#include "constant.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "check.h"
#include "legacyrestart.h"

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
	strcpy(rh->options->input.atoms_input, atoms);
	strcpy(rh->options->input.molecules_input, molecules);
	strcpy(rh->options->input.KuruczData, "none");
	return readSpeciesLists(rh);
}

/* --- The atom files, parsed by the program (parseAtomFile, rh_io) and
	   made into atoms by the core (buildAtom). Parse-level failures come
	   from the parser, build-level ones (the element table, ISUM, the
	   options) from complete minimal files -- ------------------------ */

/* --- A model atom file of two levels and no transitions, ID as given -- */

#define ATOM_HEAD(ID_)                                 \
	ID_ "\n"                                           \
		"2 0 0 0\n"                                    \
		"     0.000   2.00 'H I 1S 2SE          ' 0\n" \
		"109678.764   1.00 'H II                ' 1\n"

static void testParseAtom(void)
{
	char idOnly[] = "test_readers_XXXXXX", good[] = "test_readers_XXXXXX",
		 bad[] = "test_readers_XXXXXX", badShape[] = "test_readers_XXXXXX", text[1024];
	int        nopen = openFds();
	ParsedAtom pa;

	/* --- A file that cannot be opened is recorded as absent (rule R) -- */

	CHECK_OK(parseAtomFile(rh, MISSING, TRUE, &pa));
	CHECK(!pa.file.present && pa.file.err == ENOENT && !strcmp(pa.file.path, MISSING), "%s",
		  "atom file missing: recorded as absent, errno ENOENT, the path kept");
	CHECK(openFds() == nopen, "%s", "atom file missing: a file was left open");
	freeParsedAtom(rh, &pa);

	/* --- A file that ends after the ID: the failure of getLine, the
		   file closed, nothing kept -- ------------------------------- */

	writeFile(idOnly, "H\n");
	expectError(parseAtomFile(rh, idOnly, FALSE, &pa), RH_E_DATA, "getLine", "", nopen,
				"atom file ends after the ID");
	CHECK(pa.file.path == NULL && pa.E == NULL && pa.label == NULL, "%s", "malformed atom file: nothing kept");

	/* --- A line-shape string that is none of the four -- ----------- */

	snprintf(text, sizeof(text), "H\n3 1 0 0\n"
								 "     0.000   2.00 'H I 1S 2SE          ' 0\n"
								 "  82258.000   2.00 'H I 2P 2PO          ' 0\n"
								 " 109678.764   1.00 'H II                ' 1\n"
								 "2 1 0.5 BOGUS 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0 0\n");
	writeFile(badShape, text);
	expectError(parseAtomFile(rh, badShape, FALSE, &pa), RH_E_DATA, "readAtom",
				"Invalid value for line-shape string: BOGUS", nopen, "atom file with a bad line shape");

	/* --- A good active atom: what the file says (the energies still in
		   cm^-1), and its collision records -- ----------------------- */

	snprintf(text, sizeof(text), "%sTEMP 2 5000. 10000.\nCE 1 0 1e-16 2e-16\nEND\n", ATOM_HEAD("h"));
	writeFile(good, text);
	CHECK_OK(parseAtomFile(rh, good, TRUE, &pa));
	CHECK(pa.file.present && !strcmp(pa.ID, "H ") && pa.Nlevel == 2 && pa.Nline == 0 && pa.E[1] == 109678.764 &&
			  pa.stage[1] == 1 && !strncmp(pa.label[0], "H I 1S 2SE", 10),
		  "parsed atom: ID \"%s\", %d levels, E[1] %g", pa.ID, pa.Nlevel, pa.E[1]);
	CHECK(pa.coll.N == 1 && !strcmp(pa.coll.rec[0].keyword, "CE") && pa.coll.rec[0].table &&
			  pa.coll.rec[0].i1 == 1 && pa.coll.rec[0].i2 == 0 && pa.coll.rec[0].Nitem == 2 &&
			  pa.coll.rec[0].T[1] == 10000.0 && pa.coll.rec[0].coeff[1] == 2e-16,
		  "parsed atom: %d collision records, not the CE record of the file", pa.coll.N);
	freeParsedAtom(rh, &pa);

	/* --- The same file as a passive atom: the collision section is not
		   parsed (a bad record there is no matter) -- --------------- */

	CHECK_OK(parseAtomFile(rh, good, FALSE, &pa));
	CHECK(pa.file.present && pa.coll.N == 0, "%s", "passive atom: no collision records parsed");
	freeParsedAtom(rh, &pa);

	snprintf(text, sizeof(text), "%sTEMP 2 5000. 10000.\nCE 1 0 1e-16 2e-16\nBOGUS 1 0\nEND\n", ATOM_HEAD("H"));
	writeFile(bad, text);
	CHECK_OK(parseAtomFile(rh, bad, FALSE, &pa));
	freeParsedAtom(rh, &pa);
	expectError(parseAtomFile(rh, bad, TRUE, &pa), RH_E_DATA, "readCollisionData",
				"Unknown keyword: !BOGUS!", nopen, "atom file, unknown collision keyword");
	CHECK(pa.coll.N == 0 && pa.coll.rec == NULL, "parsed atom, unknown collision keyword: %d records kept",
		  pa.coll.N);

	remove(idOnly);
	remove(good);
	remove(bad);
	remove(badShape);
}

/* --- The counts of a model atom file and its COMPOSIT blocks (B-79):
	   fewer than two levels (the overlying-continuum test read the stages
	   before the array), negative counts (they reached malloc), a COMPOSIT
	   block whose count or component lines cannot be read -- ------- */

static void expectAtomError(const char *text, const char *message, int nopen, const char *what)
{
	char       path[] = "test_readers_XXXXXX";
	ParsedAtom pa;

	writeFile(path, text);
	expectError(parseAtomFile(rh, path, FALSE, &pa), RH_E_DATA, "readAtom", message, nopen, what);
	CHECK(pa.file.path == NULL && pa.E == NULL && pa.stage == NULL, "%s: something was kept", what);
	remove(path);
}

#define ATOM_LEVELS3                                \
	"     0.000   2.00 'H I 1S 2SE          ' 0\n"  \
	"  82258.000   2.00 'H I 2P 2PO          ' 0\n" \
	" 109678.764   1.00 'H II                ' 1\n"

static void testAtomCounts(void)
{
	int nopen = openFds();

	expectAtomError("H\n1 0 0 0\n     0.000   2.00 'H I 1S 2SE          ' 0\n",
					"has 1 level: at least two are needed", nopen, "Nlevel = 1");
	expectAtomError("H\n0 0 0 0\n", "has 0 levels: at least two are needed", nopen, "Nlevel = 0");
	expectAtomError("H\n-3 0 0 0\n", "has -3 levels: at least two are needed", nopen, "Nlevel = -3");
	expectAtomError("H\n3 -1 0 0\n" ATOM_LEVELS3, "must not be negative (read -1, 0, 0)", nopen, "Nline = -1");
	expectAtomError("H\n3 0 -2 0\n" ATOM_LEVELS3, "must not be negative (read 0, -2, 0)", nopen, "Ncont = -2");
	expectAtomError("H\n3 0 0 -5\n" ATOM_LEVELS3, "must not be negative (read 0, 0, -5)", nopen, "Nfixed = -5");
	expectAtomError("H\n3 1 0 0\n" ATOM_LEVELS3 "2 1 0.5 VOIGT 0 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0\n",
					"Line 0 of file", nopen, "line Nlambda = 0");
	expectAtomError("H\n3 0 1 0\n" ATOM_LEVELS3 "2 0 1e-21 -4 HYDROGENIC 91.0\n",
					"Continuum 0 of file", nopen, "continuum Nlambda = -4");

	/* --- COMPOSIT: no count, no component, an unreadable component -- */

	expectAtomError("H\n3 1 0 0\n" ATOM_LEVELS3 "2 1 0.5 COMPOSIT 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0\nx\n",
					"the COMPOSIT block must start with the number of components", nopen, "COMPOSIT, count unreadable");
	expectAtomError("H\n3 1 0 0\n" ATOM_LEVELS3 "2 1 0.5 COMPOSIT 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0\n0\n",
					"the COMPOSIT block must start with the number of components", nopen, "COMPOSIT, count 0");
	expectAtomError("H\n3 1 0 0\n" ATOM_LEVELS3 "2 1 0.5 COMPOSIT 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0\n2\n"
					"0.0 0.5\nabc\n",
					"component 1 of 2 of the COMPOSIT block needs a shift and a fraction", nopen,
					"COMPOSIT, component unreadable");
	expectAtomError("H\n3 1 0 0\n" ATOM_LEVELS3 "2 1 0.5 COMPOSIT 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0\n2\n"
					"0.0 0.5\n0.1\n",
					"component 1 of 2 of the COMPOSIT block needs a shift and a fraction", nopen,
					"COMPOSIT, component with one value");
}

/* --- Bound-free and fixed transitions with a level that is not one of
	   the atom's levels (B-143): buildAtom read E[j] and stage[j] there -- */

static void testTransitionLevels(void)
{
	char        path[]     = "test_readers_XXXXXX";
	int         nopen      = openFds();
	const char *cases[][2] = {
		{"H\n3 0 1 0\n" ATOM_LEVELS3 "5 0 1e-21 2 HYDROGENIC 91.0\n", "Continuum 0 of file"},
		{"H\n3 0 1 0\n" ATOM_LEVELS3 "2 -1 1e-21 2 HYDROGENIC 91.0\n", "level 2 or -1 is not one of the 3 levels"},
		{"H\n3 0 0 1\n" ATOM_LEVELS3 "3 0 1.0 5000.0 TRAD_ATMOSPHERIC\n", "Fixed transition 0 of file"},
		{"H\n3 0 0 1\n" ATOM_LEVELS3 "2 -2 1.0 5000.0 TRAD_ATMOSPHERIC\n", "level 2 or -2 is not one of the 3 levels"},
	};
	ParsedAtom pa;
	int        c;

	for (c = 0; c < 4; c++) {
		strcpy(path, "test_readers_XXXXXX");
		writeFile(path, cases[c][0]);
		expectError(parseAtomFile(rh, path, FALSE, &pa), RH_E_DATA, "readAtom", cases[c][1], nopen, cases[c][0]);
		remove(path);
	}
}

/* --- What freeAtom does not free (the free path is phase 4, Q-68):
	   the populations file name of an active atom, and the empty arrays
	   of lines and continua -- ------------------------------------ */

static void freeAtomRest(Atom *atom)
{
	free(atom->popsoutFile);
	if (atom->Nline == 0) free(atom->line);
	if (atom->Ncont == 0) free(atom->continuum);
}

static Element hydrogenElement(void)
{
	Element hydrogen;

	memset(&hydrogen, 0, sizeof(hydrogen));
	strcpy(hydrogen.ID, "H ");
	hydrogen.abundance_set = TRUE;
	hydrogen.abund         = 1.0;
	hydrogen.weight        = 1.008;
	return hydrogen;
}

/* --- buildAtom: the element table, an active atom with its
	   collision records, and a collision record that is not finite -- */

static void testBuildAtom(void)
{
	static Atom    atom;
	static Element hydrogen;
	static double  T[1] = {6000.0}, vturb[1] = {0.0}, nHtot[1] = {1.0e20};
	char           noElement[] = "test_readers_XXXXXX", good[] = "test_readers_XXXXXX",
		 nan[]       = "test_readers_XXXXXX", text[1024];
	int        nopen = openFds(), Nthreads = rh->run.Nthreads;
	ParsedAtom pa;

	/* --- An element that is not in the table (none is) -- ---------- */

	rh->model->Nelem    = 0;
	rh->model->elements = NULL;
	writeFile(noElement, ATOM_HEAD("XX"));
	CHECK_OK(parseAtomFile(rh, noElement, FALSE, &pa));
	initAtom(&atom);
	atom.index = 0; /* a solver record of globals.c (Q-66) */
	expectError(buildAtom(rh, &atom, &pa), RH_E_DATA, "buildAtom",
				"No matching element in periodic table", nopen, "buildAtom, unknown element");
	freeParsedAtom(rh, &pa);

	/* --- Hydrogen with its abundance: an active atom of two levels with
		   a collision section --------------------------------------- */

	hydrogen            = hydrogenElement();
	rh->model->Nelem    = 1;
	rh->model->elements = &hydrogen;
	rh->atmos->Nspace   = 1;
	rh->atmos->T        = T;
	rh->atmos->vturb    = vturb;
	rh->atmos->nHtot    = nHtot;
	rh->run.Nthreads    = 1;

	snprintf(text, sizeof(text), "%sTEMP 2 5000. 10000.\nCE 1 0 1e-16 2e-16\nEND\n", ATOM_HEAD("H"));
	writeFile(good, text);
	CHECK_OK(parseAtomFile(rh, good, TRUE, &pa));
	initAtom(&atom);
	atom.index  = 0;
	atom.active = TRUE;
	CHECK(buildAtom(rh, &atom, &pa) == RH_OK, "buildAtom, active: %s",
		  rh->error.message ? rh->error.message : "");
	CHECK(openFds() == nopen, "%s", "buildAtom, active: a file was left open");
	CHECK(!strcmp(atom.ID, "H ") && atom.Nlevel == 2 && atom.weight == 1.008 &&
			  atom.E[1] == 109678.764 * ((HPLANCK * CLIGHT) / CM_TO_M) && pa.E == NULL && pa.label == NULL,
		  "%s", "buildAtom: the levels in SI, adopted from the parsed atom");
	CHECK(atom.Ncoll == 1 && atom.coll != NULL && !strcmp(atom.coll[0].keyword, "CE") &&
			  atom.coll[0].i1 == 1 && atom.coll[0].i2 == 0 && atom.coll[0].Nitem == 2 &&
			  atom.coll[0].T[1] == 10000.0 && atom.coll[0].coeff[1] == 2e-16 && pa.coll.rec[0].coeff == NULL,
		  "buildAtom, active: %d records, not the CE record of the file", atom.Ncoll);
	freeParsedAtom(rh, &pa);
	freeAtom(rh, &atom);
	freeAtomRest(&atom);
	ClearError(rh);

	/* --- A collision record that is not finite is the builder's error:
		   the atom gets no records -- ------------------------------- */

	snprintf(text, sizeof(text), "%sTEMP 2 5000. 10000.\nCE 1 0 1e-16 nan\nEND\n", ATOM_HEAD("H"));
	writeFile(nan, text);
	CHECK_OK(parseAtomFile(rh, nan, TRUE, &pa));
	initAtom(&atom);
	atom.index  = 0;
	atom.active = TRUE;
	expectError(buildAtom(rh, &atom, &pa), RH_E_DATA, "buildCollisionData",
				"has a non-finite value", nopen, "buildAtom, non-finite collision record");
	CHECK(atom.Ncoll == 0 && atom.coll == NULL, "buildAtom, non-finite record: %d records kept", atom.Ncoll);
	freeParsedAtom(rh, &pa);
	freeAtom(rh, &atom);
	freeAtomRest(&atom);

	rh->model->Nelem    = 0;
	rh->model->elements = NULL;
	rh->atmos->Nspace   = 0;
	rh->atmos->T = rh->atmos->vturb = rh->atmos->nHtot = NULL;
	rh->run.Nthreads                                   = Nthreads;
	remove(noElement);
	remove(good);
	remove(nan);
}

/* --- Lines and the overlying continuum (B-78): a line whose level is
	   not one of the atom's levels is refused by the parser; the van der
	   Waals and the quadratic Stark broadening look for the first level
	   of a higher stage after the upper (lower) level, and buildAtom
	   refuses a line for which there is none, where the damping used to
	   read past the stages. Stages that are not monotone are fine when
	   the overlying level is there (the CI-VI atom) -- ------------- */

#define ATOM4(S0_, S1_, S2_, S3_, LINE_)                  \
	"H\n4 1 0 0\n"                                        \
	"     0.000   2.00 'H I 1S 2SE          ' " #S0_ "\n" \
	" 82258.000   2.00 'H I 2P 2PO          ' " #S1_ "\n" \
	" 90000.000   2.00 'H I 3S 2SE          ' " #S2_ "\n" \
	"109678.764   1.00 'H II                ' " #S3_ "\n" LINE_ "\n"

static rh_status buildPassive(const char *text, Atom *atom, ParsedAtom *pa)
{
	char path[] = "test_readers_XXXXXX";

	writeFile(path, text);
	if (parseAtomFile(rh, path, FALSE, pa) != RH_OK) {
		remove(path);
		return rh->error.code;
	}
	initAtom(atom);
	atom->index = 0;
	remove(path);
	return buildAtom(rh, atom, pa);
}

static void testLineOverlying(void)
{
	static Atom    atom;
	static Element hydrogen;
	static double  T[1] = {6000.0}, vturb[1] = {0.0}, nHtot[1] = {1.0e20};
	int            nopen = openFds();
	ParsedAtom     pa;
	char           text[1024];

	hydrogen            = hydrogenElement();
	rh->model->Nelem    = 1;
	rh->model->elements = &hydrogen;
	rh->atmos->Nspace   = 1;
	rh->atmos->T        = T;
	rh->atmos->vturb    = vturb;
	rh->atmos->nHtot    = nHtot;

#define VDW_LINE   "1 0 0.5 VOIGT 5 SYMM 2.0 4.0 UNSOLD 1.0 0.0 0.0 0.0 1e8 0.0"
#define STARK_LINE "1 0 0.5 VOIGT 5 SYMM 2.0 4.0 PARAMTR 0.0 0.0 0.0 0.0 1e8 1.0"

	/* --- A line level that is not one of the levels: the parser -- - */

	snprintf(text, sizeof(text), ATOM4(0, 0, 0, 1, "4 0 0.5 VOIGT 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0"));
	{
		char path[] = "test_readers_XXXXXX";
		writeFile(path, text);
		expectError(parseAtomFile(rh, path, FALSE, &pa), RH_E_DATA, "readAtom",
					"level 4 or 0 is not one of the 4 levels", nopen, "line with level 4 of 4");
		remove(path);
		snprintf(text, sizeof(text), ATOM4(0, 0, 0, 1, "1 -1 0.5 VOIGT 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0"));
		strcpy(path, "test_readers_XXXXXX");
		writeFile(path, text);
		expectError(parseAtomFile(rh, path, FALSE, &pa), RH_E_DATA, "readAtom",
					"level 1 or -1 is not one of the 4 levels", nopen, "line with level -1");
		remove(path);
	}

	/* --- van der Waals: the upper level has stage 3, nothing above it -- */

	snprintf(text, sizeof(text), ATOM4(1, 3, 1, 2, VDW_LINE));
	expectError(buildPassive(text, &atom, &pa), RH_E_DATA, "buildAtom",
				"van der Waals broadening needs a level of a higher ionization stage after the upper level 1 (stage 3)",
				nopen, "van der Waals, no overlying continuum");
	freeParsedAtom(rh, &pa);
	freeAtom(rh, &atom);
	freeAtomRest(&atom);

	/* --- the same line with PARAMTR broadening does not use it, and the
		   same line without the coefficients neither -- -------------- */

	snprintf(text, sizeof(text), ATOM4(1, 3, 1, 2, "1 0 0.5 VOIGT 5 SYMM 2.0 4.0 PARAMTR 1.0 0.0 0.0 0.0 1e8 0.0"));
	CHECK(buildPassive(text, &atom, &pa) == RH_OK, "PARAMTR line, stage 3: %s", rh->error.message ? rh->error.message : "");
	freeParsedAtom(rh, &pa);
	freeAtom(rh, &atom);
	freeAtomRest(&atom);

	/* --- Stark: the lower level has stage 3 -- --------------------- */

	snprintf(text, sizeof(text), ATOM4(3, 1, 1, 2, STARK_LINE));
	expectError(buildPassive(text, &atom, &pa), RH_E_DATA, "buildAtom",
				"Cannot find overlying continuum for the Stark broadening: no level of a higher ionization stage follows the lower level 0 (stage 3)",
				nopen, "Stark, no overlying continuum");
	freeParsedAtom(rh, &pa);
	freeAtom(rh, &atom);
	freeAtomRest(&atom);

	/* --- Stages that are not monotone, but with the overlying level
		   there, are accepted, with both broadenings -- ------------- */

	snprintf(text, sizeof(text), ATOM4(0, 1, 0, 1, "2 0 0.5 VOIGT 5 SYMM 2.0 4.0 UNSOLD 1.0 0.0 0.0 0.0 1e8 1.0"));
	CHECK(buildPassive(text, &atom, &pa) == RH_OK, "non-monotone stages, overlying level present: %s",
		  rh->error.message ? rh->error.message : "");
	CHECK(overlyingContinuum(&atom, 2) == 3 && overlyingContinuum(&atom, 0) == 1 && overlyingContinuum(&atom, 3) == -1,
		  "overlyingContinuum: %d %d %d", overlyingContinuum(&atom, 2), overlyingContinuum(&atom, 0),
		  overlyingContinuum(&atom, 3));
	freeParsedAtom(rh, &pa);
	freeAtom(rh, &atom);
	freeAtomRest(&atom);
	ClearError(rh);

	rh->model->Nelem    = 0;
	rh->model->elements = NULL;
	rh->atmos->Nspace   = 0;
	rh->atmos->T = rh->atmos->vturb = rh->atmos->nHtot = NULL;
}

/* --- readAtomicModels from the lists, with the files the program
	   parsed (rhReadSpecies): atoms.input that does not open, a model
	   atom file that does not open (rule R: the failure is at the top of
	   the entry, with the text getAtomID gave) and one without its ID line
	   (the parser's), a first model that is not hydrogen, a call without
	   rhReadSpecies (RH_E_STATE) -- ---------------------------------- */

static void testReadAtomicModels(void)
{
	char list[] = "test_readers_XXXXXX", calcium[] = "test_readers_XXXXXX",
		 empty[] = "test_readers_XXXXXX", text[3 * MAX_LINE_SIZE];
	int nopen    = openFds();

	expectError(lists(MISSING, zeroList), RH_E_DATA, "readAtomicModels",
				"Unable to open input file " MISSING, nopen, "atoms.input missing");

	/* --- A model atom file that does not open -- --------------------- */

	writeFile(list, "1\n" MISSING " ACTIVE LTE_POPULATIONS\n");
	CHECK_OK(lists(list, zeroList));
	expectError(readAtomicModels(rh), RH_E_STATE, "readAtomicModels",
				"were not read: call rhReadData", nopen, "atoms: rhReadSpecies not called");
	free(rh->model->atoms);
	rh->model->atoms = NULL;
	CHECK_OK(rhReadSpecies(rh));
	CHECK(rh->model->files.species.Natom == 1 && !rh->model->files.species.atom[0].file.present &&
			  rh->model->files.species.atom[0].file.err == ENOENT,
		  "%s", "atoms.input, model missing: recorded as absent");
	expectError(readAtomicModels(rh), RH_E_DATA, "readAtomicModels",
				"Unable to open inputfile " MISSING, nopen, "atoms.input, model missing");
	free(rh->model->atoms);
	rh->model->atoms = NULL;
	remove(list);

	/* --- A model atom file without its ID line: the parser's error
		   (getLine), at read time, the file closed -- --------------- */

	writeFile(empty, "# no ID\n");
	snprintf(text, sizeof(text), "1\n%s ACTIVE LTE_POPULATIONS\n", empty);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	CHECK_OK(lists(list, zeroList));
	expectError(rhReadSpecies(rh), RH_E_DATA, "getLine", "", nopen, "atoms.input, model without ID");
	freeModelFiles(rh);
	remove(list);
	remove(empty);

	/* --- The first model is not hydrogen (a complete file) -- ------- */

	/* --- A restart (STARTING_J = OLD_J) with an active atom that does not
		   start from old populations: the core no longer makes it so, the
		   legacy front end does (popsRestartForce, Q-77 a) -- ------- */

	writeFile(calcium, ATOM_HEAD("H ") "END\n"); /* no collisional data: the end of them */
	snprintf(text, sizeof(text), "1\n%s ACTIVE LTE_POPULATIONS\n", calcium);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	CHECK_OK(lists(list, zeroList));
	CHECK_OK(rhReadSpecies(rh));
	rh->options->input.startJ = OLD_J;
	expectError(readAtomicModels(rh), RH_E_INPUT, "readAtomicModels",
				"a restart (restart.j = true) starts it", nopen, "restart, active atom not from old populations");
	rh->options->input.startJ = NEW_J;
	free(rh->model->atoms);
	rh->model->atoms = NULL;
	freeModelFiles(rh);
	remove(list);
	remove(calcium);
	strcpy(list, "test_readers_XXXXXX");
	strcpy(calcium, "test_readers_XXXXXX");

	writeFile(calcium, ATOM_HEAD("CA"));
	snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", calcium);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	CHECK_OK(lists(list, zeroList));
	CHECK_OK(rhReadSpecies(rh));
	expectError(readAtomicModels(rh), RH_E_INPUT, "readAtomicModels",
				"First atomic model is not hydrogen: CA", nopen, "atoms.input, CA first");
	free(rh->model->atoms);
	rh->model->atoms = NULL;
	freeModelFiles(rh);
	remove(list);
	remove(calcium);
}

/* --- The molecule files: parsed by the program (parseMoleculeFile,
	   parseMolecularLines), made into molecules by buildMolecule from
	   readMolecularModels -- -------------------------------------- */

#define H2_HEAD "H2\n0\n2H\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n"

static void testParseMolecule(void)
{
	char h2[] = "test_readers_XXXXXX", empty[] = "test_readers_XXXXXX",
		 lines[] = "test_readers_XXXXXX", unknown[] = "test_readers_XXXXXX", text[3 * MAX_LINE_SIZE];
	int            nopen = openFds();
	ParsedMolecule pm;
	ParsedMolLines pl;

	CHECK_OK(parseMoleculeFile(rh, MISSING, &pm));
	CHECK(!pm.file.present && pm.file.err == ENOENT && !strcmp(pm.file.path, MISSING), "%s",
		  "molecule file missing: recorded as absent");
	freeParsedMolecule(&pm);

	writeFile(empty, "# no ID\n");
	expectError(parseMoleculeFile(rh, empty, &pm), RH_E_DATA, "getLine", "", nopen,
				"molecule file without ID");

	/* --- H2 with charge 2 -- ------------------------------------- */

	writeFile(h2, "H2\n2\n");
	expectError(parseMoleculeFile(rh, h2, &pm), RH_E_DATA, "readMolecule",
				"Only neutral or singly charged positive molecules allowed", nopen, "H2 with charge 2");

	/* --- A good molecule: its numbers (Ediss in J), the constituents,
		   the line list that is not there recorded as absent -- ------ */

	snprintf(text, sizeof(text), H2_HEAD "%s\n", MISSING);
	remove(h2);
	strcpy(h2, "test_readers_XXXXXX");
	writeFile(h2, text);
	CHECK_OK(parseMoleculeFile(rh, h2, &pm));
	CHECK(pm.file.present && !strcmp(pm.mol.ID, "H2") && pm.mol.Nelement == 1 && pm.mol.pt_count[0] == 2 &&
			  !strcmp(pm.element[0], "H ") && pm.mol.Nnuclei == 2 && pm.mol.fit == KURUCZ_85 &&
			  pm.mol.Tmax == 9.0e3 && pm.mol.Npf == 1 && pm.mol.pf_coef[0] == 0.5 && pm.mol.eqc_coef[0] == -46.0 &&
			  fabs(pm.mol.Ediss - 4.478 * EV) <= 1e-30,
		  "%s", "parsed molecule");
	CHECK(pm.Nlist == 1 && !pm.list[0].file.present && pm.list[0].file.err == ENOENT &&
			  !strcmp(pm.list[0].file.path, MISSING),
		  "%s", "molecule: the line list that is not there is recorded as absent");
	freeParsedMolecule(&pm);

	/* --- A line list of an unknown type; one that parses -- ---------- */

	writeFile(unknown, "1 BAD_TYPE GOORVITCH94\n");
	expectError(parseMolecularLines(rh, unknown, &pl), RH_E_DATA, "readMolecularLines",
				"Unknown molecular line type: BAD_TYPE", nopen, "line list of an unknown type");
	CHECK(pl.mrt == NULL && pl.file.path == NULL, "%s", "malformed line list: nothing kept");
	writeFile(lines, "1 VIBRATION_ROTATION GOORVITCH94\n11 4.0\n"
					 "2143.27 0.1 34.0 0.0 0.1 0.1 1 0 R 0 12\n");
	CHECK_OK(parseMolecularLines(rh, lines, &pl));
	CHECK(pl.file.present && pl.N == 1 && !strcmp(pl.type, "VIBRATION_ROTATION") && pl.mrt[0].vj == 1 &&
			  pl.mrt[0].vi == 0 && pl.mrt[0].gi == 1.0 && pl.mrt[0].gj == 3.0 && pl.mrt[0].Nlambda == 11 &&
			  pl.mrt[0].molecule == NULL && !pl.mrt[0].polarizable,
		  "%s", "parsed GOORVITCH94 line");
	free(pl.mrt);
	free(pl.file.path);

	remove(h2);
	remove(empty);
	remove(lines);
	remove(unknown);
}

static void testReadMolecularModels(void)
{
	static Element hydrogen;
	char           list[] = "test_readers_XXXXXX", co[] = "test_readers_XXXXXX",
		 h2[] = "test_readers_XXXXXX", lines[] = "test_readers_XXXXXX", text[3 * MAX_LINE_SIZE];
	int nopen = openFds();

	expectError(lists(zeroList, MISSING), RH_E_DATA, "readMolecularModels",
				"Unable to open input file " MISSING, nopen, "molecules.input missing");

	/* --- A molecule file that does not open, and the call without
		   rhReadSpecies -- ------------------------------------------- */

	writeFile(list, "1\n" MISSING " PASSIVE LTE_POPULATIONS\n");
	CHECK_OK(lists(zeroList, list));
	expectError(readMolecularModels(rh), RH_E_STATE, "readMolecularModels",
				"were not read: call rhReadData", nopen, "molecules: rhReadSpecies not called");
	free(rh->model->molecules);
	rh->model->molecules = NULL;
	CHECK_OK(rhReadSpecies(rh));
	expectError(readMolecularModels(rh), RH_E_DATA, "readMolecularModels",
				"Unable to open inputfile " MISSING, nopen, "molecules.input, model missing");
	free(rh->model->molecules);
	rh->model->molecules = NULL;
	remove(list);

	/* --- The first molecule is not H2 (a complete file) -- ---------- */

	writeFile(co, "CO\n0\nC,O\n11.09\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n");
	snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", co);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, text);
	CHECK_OK(lists(zeroList, list));
	CHECK_OK(rhReadSpecies(rh));
	expectError(readMolecularModels(rh), RH_E_INPUT, "readMolecularModels",
				"must be H2, not CO", nopen, "molecules.input, CO first");
	free(rh->model->molecules);
	rh->model->molecules = NULL;
	freeModelFiles(rh);
	remove(list);

	/* --- H2 whose hydrogen is not in the table (buildMolecule), then
		   with hydrogen: a line list that is not there is the builder's
		   error --------------------------------------------------- */

	strcpy(hydrogen.ID, "H ");
	hydrogen.abundance_set = TRUE;
	hydrogen.abund         = 1.0;
	hydrogen.weight        = 1.008;

	for (int k = 0; k < 3; k++) {
		if (k == 2) writeFile(lines, "1 VIBRATION_ROTATION GOORVITCH94\n5 4.0\n2143.27 0.1 34.0 0.0 0.1 0.1 1 0 R 0 12\n");
		snprintf(text, sizeof(text), H2_HEAD "%s\n", (k == 1) ? MISSING : lines);
		if (k == 0) snprintf(text, sizeof(text), H2_HEAD);
		strcpy(h2, "test_readers_XXXXXX");
		writeFile(h2, text);
		snprintf(text, sizeof(text), "1\n%s PASSIVE LTE_POPULATIONS\n", h2);
		strcpy(list, "test_readers_XXXXXX");
		writeFile(list, text);
		CHECK_OK(lists(zeroList, list));
		CHECK_OK(rhReadSpecies(rh));
		rh->model->Nelem    = (k == 0) ? 0 : 1;
		rh->model->elements = (k == 0) ? NULL : &hydrogen;
		if (k == 0) {
			expectError(readMolecularModels(rh), RH_E_DATA, "buildMolecule",
						"Could not find element H  of molecule H2", nopen, "H2, element not in the table");
		} else if (k == 1) {
			expectError(readMolecularModels(rh), RH_E_DATA, "buildMolecule",
						"Unable to open inputfile " MISSING, nopen, "H2, line list missing");
		} else {
			Molecule *m;

			CHECK(readMolecularModels(rh) == RH_OK, "H2 with its line list: %s",
				  rh->error.message ? rh->error.message : "");
			m = &rh->model->molecules[0];
			CHECK(m->Nrt == 1 && m->mrt[0].molecule == m && !m->mrt[0].polarizable && m->weight == 2 * 1.008 &&
					  rh->model->H2 == m && m->initial_solution == LTE_POPULATIONS && m->pt_index[0] == 0 &&
					  rh->model->molecules[0].Nelement == 1 && hydrogen.Nmolecule == 1 &&
					  rh->model->files.species.molecule[0].file.path == NULL,
				  "%s", "H2 built from the parsed molecule: lines, weight, aliases, the parse freed");
			free(hydrogen.mol_index);
			hydrogen.mol_index = NULL;
		}
		freeMolecule(rh, &rh->model->molecules[0]);
		free(rh->model->molecules);
		rh->model->molecules = NULL;
		freeModelFiles(rh);
		remove(list);
		remove(h2);
	}
	remove(lines);
	remove(co);
	rh->model->Nelem    = 0;
	rh->model->elements = NULL;
}

/* --- NON_ICE (B-105, Q-74 b): the program reads the bytes of the
	   file (rhReadSpecies), decodes them for the atmosphere (parseNonIce)
	   and the core applies them (applyNonIce). The file is the
	   core's own writeMolecules output: what was written is what is applied -- */

#define NI_NSPACE 3
#define NI_NMOL   2

static void testNonIce(void)
{
	static Molecule mol[NI_NMOL];
	static double   n[NI_NMOL][NI_NSPACE], nHmin[NI_NSPACE];
	char            file[]     = "test_readers_XXXXXX";
	int             nopen      = openFds(), m, k;
	double         *nHminSaved = rh->solver->nHmin;
	const NonIce   *ni         = &rh->solver->nonIce;
	FILE           *fp;

	/* --- A model of two molecules, written by writeMolecules -- ------ */

	free(rh->solver->species.molecules); /* readMolecularModels made records for its own list */
	rh->solver->species.molecules = (MoleculeState *) calloc(NI_NMOL, sizeof(MoleculeState));
	rh->solver->species.Nmolecule = NI_NMOL;
	rh->model->Nmolecule          = NI_NMOL;
	rh->model->molecules          = mol;
	rh->atmos->Nspace             = NI_NSPACE;
	rh->solver->nHmin             = nHmin;
	for (m = 0; m < NI_NMOL; m++) {
		snprintf(mol[m].ID, sizeof(mol[m].ID), "%s", (m == 0) ? "H2" : "CO");
		mol[m].index                  = m;
		mol[m].Nv                     = 2 + m;
		mol[m].NJ                     = 3;
		mol[m].Ediss                  = 4.5 * (m + 1);
		mol[m].Tmin                   = 1000.0 * (m + 1);
		mol[m].Tmax                   = 9000.0 * (m + 1);
		moleculeState(rh, &mol[m])->n = n[m];
		for (k = 0; k < NI_NSPACE; k++) n[m][k] = 1.0e10 * (m + 1) + 0.125 * k;
	}
	for (k = 0; k < NI_NSPACE; k++) nHmin[k] = 3.0e5 + 0.5 * k;
	writeFile(file, "");
	CHECK_OK(writeMolecules(rh, file));

	rhLegacyInstallHooks(rh); /* rh-convert's reader of molecules.out (legacyNonIce) */
	rh->options->input.NonICE = TRUE;
	snprintf(rh->options->input.nonIceFile, sizeof(rh->options->input.nonIceFile), "%s", file);
	CHECK_OK(rhReadSpecies(rh));
	CHECK(rh->model->files.species.nonIceFile.file.present && rh->model->files.species.nonIceFile.size > 0, "%s",
		  "NON_ICE file: the bytes are read");
	CHECK(!ni->parsed, "%s", "NON_ICE file: not decoded before the atmosphere");

	/* --- Not decoded for the atmosphere yet: the core's error -- ----- */

	expectError(applyNonIce(rh), RH_E_STATE, "applyNonIce", "was not decoded for the atmosphere", nopen,
				"NON_ICE, not decoded");

	/* --- Decoded: what the file holds; the identifier and the energy
		   table are dropped -- -------------------------------------- */

	CHECK_OK(parseNonIce(rh));
	CHECK(ni->parsed && ni->Nspace == NI_NSPACE && ni->Nmolecule == NI_NMOL && ni->mol[1].Nv == 3 &&
			  ni->mol[1].NJ == 3 && ni->mol[1].Ediss == 9.0 && ni->mol[1].Tmin == 2000.0 &&
			  ni->mol[1].Tmax == 18000.0 && ni->mol[1].n[2] == 2.0e10 + 0.25 && ni->mol[0].n[1] == 1.0e10 + 0.125 &&
			  ni->nHmin[2] == 3.0e5 + 1.0,
		  "%s", "NON_ICE file decoded: the values of the file");

	/* --- Applied: the populations and nHmin are those of the file; the
		   model's molecule data are not written (Q-85 a3), they are
		   what the file was written from -- ----------------------------- */

	for (m = 0; m < NI_NMOL; m++)
		for (k = 0; k < NI_NSPACE; k++) n[m][k] = 0.0;
	for (k = 0; k < NI_NSPACE; k++) nHmin[k] = 0.0;
	CHECK_OK(applyNonIce(rh));
	CHECK(mol[0].Nv == 2 && mol[0].NJ == 3 && mol[1].Nv == 3 && mol[1].Ediss == 9.0 && mol[0].Tmax == 9000.0 &&
			  n[0][1] == 1.0e10 + 0.125 && n[1][2] == 2.0e10 + 0.25 && nHmin[2] == 3.0e5 + 1.0,
		  "%s", "NON_ICE applied: the values of the file, round trip of writeMolecules");

	/* --- A file written from other molecule data is refused, and the
		   model is not changed: each of the five constants, the field
		   and the molecule named, the file too -- ---------------------- */

	{
		const char *what[5]  = {"Nv", "NJ", "Ediss", "Tmin", "Tmax"};
		double      keep[3]  = {mol[1].Ediss, mol[1].Tmin, mol[1].Tmax};
		int         keepi[2] = {mol[1].Nv, mol[1].NJ};
		char        text[64];

		for (k = 0; k < 5; k++) {
			mol[1].Nv    = keepi[0];
			mol[1].NJ    = keepi[1];
			mol[1].Ediss = keep[0];
			mol[1].Tmin  = keep[1];
			mol[1].Tmax  = keep[2];
			if (k == 0) mol[1].Nv += 1;
			if (k == 1) mol[1].NJ += 1;
			if (k == 2) mol[1].Ediss *= 1.0000000000000002; /* one ulp */
			if (k == 3) mol[1].Tmin += 1.0;
			if (k == 4) mol[1].Tmax -= 1.0;
			snprintf(text, sizeof(text), "molecule CO has %s = ", what[k]);
			expectError(applyNonIce(rh), RH_E_DATA, "applyNonIce", text, nopen, "NON_ICE, other molecule data");
			expectError(applyNonIce(rh), RH_E_DATA, "applyNonIce", file, nopen, "NON_ICE, the file is named");
			CHECK(mol[0].Nv == 2 && mol[0].Ediss == 4.5, "%s", "NON_ICE refused: the first molecule is not touched");
		}
		mol[1].Nv    = keepi[0];
		mol[1].NJ    = keepi[1];
		mol[1].Ediss = keep[0];
		mol[1].Tmin  = keep[1];
		mol[1].Tmax  = keep[2];
		CHECK_OK(applyNonIce(rh));
	}

	/* --- The file is for this atmosphere and this set of molecules -- */

	rh->atmos->Nspace = NI_NSPACE + 1;
	expectError(applyNonIce(rh), RH_E_DATA, "applyNonIce", "decoded for an atmosphere of 3 points", nopen,
				"NON_ICE, another atmosphere");
	rh->atmos->Nspace    = NI_NSPACE;
	rh->model->Nmolecule = 1;
	expectError(applyNonIce(rh), RH_E_DATA, "applyNonIce", "holds 2 molecules, the model has 1", nopen,
				"NON_ICE, another set of molecules");
	rh->model->Nmolecule = NI_NMOL;

	/* --- Bytes after the last array are ignored; a file that ends
		   early is an error of the decoder, not of the application -- */

	fp = fopen(file, "ab");
	CHECK(fp != NULL, "%s", "cannot append to the NON_ICE file");
	if (fp) {
		fwrite("trailing bytes!!", 1, 16, fp);
		fclose(fp);
	}
	CHECK_OK(rhReadSpecies(rh));
	CHECK_OK(parseNonIce(rh));
	CHECK(ni->parsed && ni->nHmin[2] == 3.0e5 + 1.0, "%s", "NON_ICE file with trailing bytes");
	CHECK(truncate(file, (off_t) rh->model->files.species.nonIceFile.size - 16 - 8) == 0, "%s", "truncate");
	CHECK_OK(rhReadSpecies(rh));
	expectError(parseNonIce(rh), RH_E_DATA, "readMolecules", "Unable to read from input file test_readers_", nopen,
				"NON_ICE file too short");
	CHECK(!ni->parsed && ni->mol == NULL, "%s", "NON_ICE file too short: nothing kept");

	/* --- Absent (rule R): recorded at read time, an error where the
		   background needs it, with the text of the old reader; not named -- */

	strcpy(rh->options->input.nonIceFile, MISSING);
	CHECK_OK(rhReadSpecies(rh));
	CHECK(!rh->model->files.species.nonIceFile.file.present && rh->model->files.species.nonIceFile.file.err == ENOENT, "%s",
		  "NON_ICE file missing: recorded as absent, errno ENOENT");
	CHECK_OK(parseNonIce(rh));
	expectError(applyNonIce(rh), RH_E_DATA, "applyNonIce", "Unable to open intput file " MISSING, nopen,
				"NON_ICE file missing");
	rh->options->input.nonIceFile[0] = '\0';
	CHECK_OK(rhReadSpecies(rh));
	expectError(applyNonIce(rh), RH_E_STATE, "applyNonIce", "none is named", nopen, "NON_ICE file not named");

	freeModelFiles(rh);
	rh->options->input.NonICE = FALSE;
	rh->model->Nmolecule      = 0;
	rh->model->molecules      = NULL;
	rh->atmos->Nspace         = 0;
	rh->solver->nHmin         = nHminSaved;
	free(rh->solver->species.molecules);
	rh->solver->species.molecules = NULL;
	rh->solver->species.Nmolecule = 0;
	remove(file);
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
				"Reached end of input file test_readers_", nopen,
				"atoms.input, fewer lines than the count");
	remove(list);

	/* --- The fields as the core read them --           -------------- */

	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, "# a\n4\n\nH.atom INACTIVE ZERO_RADIATION\nC.atom PASSIVE LTE_POPULATIONS pops.C.out\n"
					"O.atom PASSIVE whatever\nN.atom ACTIVE OLD_POPULATIONS pops.N.out extra\n");
	CHECK_OK(lists(list, zeroList));
	CHECK(rh->options->atoms.count == 4 && rh->options->molecules.count == 0 &&
			  !rh->options->kurucz.named,
		  "lists: %d atoms, %d molecules", rh->options->atoms.count, rh->options->molecules.count);
	if (rh->options->atoms.count == 4) {
		const SpeciesEntry *e = rh->options->atoms.entry;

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
	CHECK(rh->options->molecules.count == -2 && rh->options->molecules.entry == NULL,
		  "lists: molecule count %d", rh->options->molecules.count);
	remove(list);
	strcpy(list, "test_readers_XXXXXX");
	writeFile(list, "1\nH2.molecule PASSIVE ZERO_RADIATION\n");
	CHECK_OK(lists(zeroList, list));
	CHECK(rh->options->molecules.entry[0].initial == UNKNOWN,
		  "lists: ZERO_RADIATION is not an initial solution of a molecule");
	remove(list);

	/* --- The Kurucz list: a file named, comments and blank lines
		   skipped; a comment-only list is still named; one that does
		   not open is an error --                      -------------- */

	writeFile(kurucz, "# line lists\n\n  one.dat\n#two.dat\n\tthree.dat  \n");
	strcpy(rh->options->input.atoms_input, zeroList);
	strcpy(rh->options->input.molecules_input, zeroList);
	strcpy(rh->options->input.KuruczData, kurucz);
	CHECK_OK(readSpeciesLists(rh));
	CHECK(rh->options->kurucz.named && rh->options->kurucz.count == 2 &&
			  !strcmp(rh->options->kurucz.file[0], "one.dat") &&
			  !strcmp(rh->options->kurucz.file[1], "three.dat"),
		  "lists: Kurucz list: %d files", rh->options->kurucz.count);
	CHECK(rh->options->kurucz.count == 2 && !strcmp(rh->options->kurucz.line[0], "  one.dat\n") &&
			  !strcmp(rh->options->kurucz.line[1], "\tthree.dat  \n"),
		  "lists: Kurucz list: the raw lines are kept");
	remove(kurucz);
	strcpy(kurucz, "test_readers_XXXXXX");
	writeFile(kurucz, "# nothing\n");
	strcpy(rh->options->input.KuruczData, kurucz);
	CHECK_OK(readSpeciesLists(rh));
	CHECK(rh->options->kurucz.named && rh->options->kurucz.count == 0,
		  "lists: a comment-only Kurucz list is still named");
	remove(kurucz);
	strcpy(rh->options->input.KuruczData, MISSING);
	expectError(readSpeciesLists(rh), RH_E_DATA, "readKuruczLines",
				"Unable to open input file " MISSING, nopen, "Kurucz list missing");
	strcpy(rh->options->input.KuruczData, "none");
	CHECK_OK(readSpeciesLists(rh));
	CHECK(!rh->options->kurucz.named, "lists: KURUCZ_DATA = none is not named");
	optionsFree(rh->options);
}

static void testReadAbundance(void)
{
	char abund[] = "test_readers_XXXXXX";
	int  nopen   = openFds();

	/* --- The program reads the abundance file (rhReadModelFiles, Q-74
		   a2): one that cannot be opened is recorded as absent, and
		   readAbundance fails where it needs it -- ---------------- */

	strcpy(rh->options->input.abund_input, MISSING);
	CHECK_OK(rhReadModelFiles(rh));
	CHECK(!rh->model->files.abund.file.present && rh->model->files.abund.file.err == ENOENT, "%s",
		  "abundance file missing: recorded as absent, errno ENOENT");
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"Unable to open input file " MISSING, nopen, "abundance file missing");
	free(rh->model->elements);
	rh->model->elements = NULL;
	rh->model->Nelem    = 0;

	rh->options->input.abund_input[0] = '\0';
	CHECK_OK(rhReadModelFiles(rh));
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"No abundance file named (abundances.file)", nopen, "abundance file not named");
	free(rh->model->elements);
	rh->model->elements = NULL;
	rh->model->Nelem    = 0;

	/* --- A line without two items is an error at read time -- ----- */

	writeFile(abund, "H 12.00\nHE\n");
	strcpy(rh->options->input.abund_input, abund);
	expectError(rhReadModelFiles(rh), RH_E_DATA, "readAbundTable",
				"Unable to read input file", nopen, "abundance line with one item");
	CHECK(!rh->model->files.abund.file.present && rh->model->files.abund.N == 0, "%s",
		  "malformed abundance file: not present");
	remove(abund);

	strcpy(abund, "test_readers_XXXXXX");
	writeFile(abund, "H 12.00\n");
	strcpy(rh->options->input.abund_input, abund);
	/* --- rhReadData records a partition function file that cannot be
		   opened as absent (rule R of Q-74); readAbundance fails where it
		   needs it, with the message of the old reader -- --------- */

	strcpy(rh->options->input.pfData, MISSING);
	CHECK_OK(rhReadData(rh));
	CHECK(!rh->tables->pf.file.present && rh->tables->pf.file.err == ENOENT, "%s",
		  "pf file missing: recorded as absent, errno ENOENT");
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"Unable to open input file " MISSING " for partition function data", nopen,
				"partition-function file missing");
	free(rh->model->elements);
	rh->model->elements = NULL;
	rh->model->Nelem    = 0;

	/* --- Not named: the failure names the table and the key -- --- */

	rh->options->input.pfData[0] = '\0';
	CHECK_OK(rhReadData(rh));
	expectError(readAbundance(rh), RH_E_DATA, "readAbundance",
				"No Kurucz partition function table named (data.kurucz_pf)", nopen,
				"partition-function file not named");
	free(rh->model->elements);
	rh->model->elements = NULL;
	rh->model->Nelem    = 0;
	remove(abund);

	/* --- A file that opens and does not parse is an error at read
		   time -- ----------------------------------------------- */

	{
		char pf[] = "test_readers_XXXXXX";

		writeFile(pf, "not a partition function table, too short");
		strcpy(rh->options->input.pfData, pf);
		expectError(rhReadData(rh), RH_E_DATA, "readPartitionTable",
					"Unable to read partition function data from test_readers_", nopen,
					"partition-function file malformed");
		CHECK(!rh->tables->pf.file.present, "%s", "malformed pf file: not present");
		remove(pf);
	}

	/* --- Counts that size the arrays before the data are read (B-81):
		   a number of temperatures that is negative, below 2 or beyond what
		   the file holds, a number of stages that is negative or beyond
		   what is left, and a file that ends inside the table -- ----- */

	{
		static const unsigned char head[] = {0, 0, 0, 3,                      /* Npf = 3 */
											 0x40, 0x59, 0, 0, 0, 0, 0, 0,    /* T = 100 */
											 0x40, 0x69, 0x0, 0, 0, 0, 0, 0,  /* T = 200 */
											 0x40, 0x72, 0xc0, 0, 0, 0, 0, 0, /* T = 300 */
											 0, 0, 0, 1};                     /* the first element is number 1 */
		unsigned char              buf[sizeof(head) + 8 + 8 * 4];
		char                       pf[]      = "test_readers_XXXXXX";
		static const char         *what[]    = {"empty file", "Npf = -1", "Npf = 1", "Npf = 2^30",
												"Nstage = -3", "Nstage = 2^30", "Npf = 3, 2 temperatures in the file",
												"2 stages, no data"};
		static const char         *text[]    = {"the file ends before the number of temperatures",
												"the number of temperatures, -1, is below 2",
												"the number of temperatures, 1, is below 2",
												"the number of temperatures, 1073741824, is below 2 or needs more than the",
												"element 1 of 99 has -3 stages",
												"element 1 of 99 has 1073741824 stages",
												"the number of temperatures, 3, is below 2 or needs more than the 20 bytes",
												"element 1 of 99 has 2 stages, which is below 1 or needs more data than the 52 bytes"};
		static const unsigned char be[][4]   = {{0, 0, 0, 0}, {0xff, 0xff, 0xff, 0xff}, {0, 0, 0, 1}, {0x40, 0, 0, 0}};
		size_t                     Nbytes[8] = {0, 4, 4, 4, sizeof(head) + 4, sizeof(head) + 4, 4 + 8 * 2, sizeof(head) + 4 + 8 * 2};
		int                        c;

		for (c = 0; c < 8; c++) {
			memset(buf, 0, sizeof(buf));
			if (c == 1 || c == 2 || c == 3) memcpy(buf, be[c], 4);
			if (c >= 4) {
				memcpy(buf, head, sizeof(head));
				if (c == 4) memcpy(buf + sizeof(head), be[1], 4), buf[sizeof(head) + 3] = 0xfd; /* -3 */
				if (c == 5) memcpy(buf + sizeof(head), be[3], 4);
				if (c == 6) memcpy(buf, head, 4 + 8 * 2);
			}
			if (c == 7) memcpy(buf + sizeof(head), (const unsigned char[]) {0, 0, 0, 2}, 4); /* 2 stages, no data */
			strcpy(pf, "test_readers_XXXXXX");
			{
				int fd = mkstemp(pf);

				CHECK(fd >= 0 && write(fd, buf, Nbytes[c]) == (ssize_t) Nbytes[c], "cannot write %s", pf);
				close(fd);
			}
			strcpy(rh->options->input.pfData, pf);
			expectError(rhReadData(rh), RH_E_DATA, "readPartitionTable", text[c], nopen, what[c]);
			CHECK(!rh->tables->pf.file.present, "%s: the table is present", what[c]);
			remove(pf);
		}
	}

	/* --- The real table parses; the copies readAbundance makes are
		   its own, scaled; the table stays as read -- ------------ */

	strcpy(rh->options->input.pfData, RH_SOURCE_DIR "/Atoms/pf_Kurucz.input");
	CHECK_OK(rhReadData(rh));
	CHECK(rh->tables->pf.file.present && rh->tables->pf.Npf == 201 && rh->tables->pf.Nelem == 99,
		  "pf table: present %d, Npf %d, Nelem %d", rh->tables->pf.file.present, rh->tables->pf.Npf,
		  rh->tables->pf.Nelem);
	{
		double pf00 = rh->tables->pf.pf[0][0][0];

		strcpy(abund, "test_readers_XXXXXX");
		writeFile(abund, "# comment\nH 12.00\nhe 10.93\n\nHE 11.00\nXX 1.0\n");
		strcpy(rh->options->input.abund_input, abund);
		CHECK_OK(rhReadModelFiles(rh));
		CHECK(rh->model->files.abund.file.present && rh->model->files.abund.N == 4 &&
				  !strcmp(rh->model->files.abund.entry[0].ID, "H ") &&
				  !strcmp(rh->model->files.abund.entry[1].ID, "HE") &&
				  rh->model->files.abund.entry[2].value == 11.0,
			  "%s", "abundance entries: file order, upper case, padded");
		CHECK_OK(readAbundance(rh));
		CHECK(fabs(rh->model->elements[1].abund - 0.1) < 1e-15, "%s",
			  "the last entry for an element wins, on the DEX scale");
		CHECK(rh->tables->pf.pf[0][0][0] == pf00, "%s", "the partition table is not scaled");
		CHECK(rh->model->elements[0].pf[0][0] == log(pf00), "%s", "the copy is the log of the table");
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
	rh->tables->barklem[SP] = t;
	CHECK_OK(getBarklemTable(rh, SP, "test", &bs));
	CHECK(bs == &rh->tables->barklem[SP].bs, "%s", "getBarklemTable gives the table");

	writeFile(bad, "h1\nh2\nh3\n1.0 2.0\n");
	expectError(readBarklemTable(rh, PD, bad, &t), RH_E_DATA, "readBarklemTable",
				"Unable to read cross[0][2] from Barklem table test_readers_", nopen, "Barklem table truncated");
	CHECK(!t.file.present && t.bs.cross == NULL, "%s", "truncated Barklem table: not present, arrays freed");
	remove(bad);

	/* --- Absent where needed: named (the old text) and not named -- */

	snprintf(rh->tables->barklem[PD].file.path, sizeof(rh->tables->barklem[PD].file.path), "%s", MISSING);
	expectError(getBarklemTable(rh, PD, "test", &bs), RH_E_DATA, "test",
				"Unable to open input file " MISSING, nopen, "Barklem table named, absent");
	rh->tables->barklem[DF].file.path[0] = '\0';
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
	testParseAtom();
	testAtomCounts();
	testTransitionLevels();
	testBuildAtom();
	testLineOverlying();
	testReadAtomicModels();
	testParseMolecule();
	testReadMolecularModels();
	testNonIce();
	testReadLists();
	testReadAbundance();
	testBarklem();
	testFudgeAndKurucz();
	optionsFree(rh->options);
	remove(zeroList);

	return check_summary("test_readers");
}
