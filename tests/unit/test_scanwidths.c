/* ------- file: -------------------------- test_scanwidths.c ------

	   A token longer than the buffer it is read into is an error of
	   the readers of data files, not a stack overflow (B-95): the
	   tests give each reader of a fixed-size text field a token one
	   character over the limit (an error that names the file, the
	   field and the limit), one exactly at the limit (read as it
	   is), and run under AddressSanitizer in the sanitizer build,
	   where the unbounded sscanf of old is a stack-buffer-overflow.
	   Also: the shipped atom files and molecule files parse (every
	   field fits), and the labels of levels that the physics reads
	   with sscanf (determinate, determinate_abo) are not read
	   outside their words.

	   -- model atoms: the ID, the strings of a line (shape, symmetry,
		  van der Waals), the frequency dependence of a continuum, the
		  option of a fixed transition; molecules: the ID, an element
		  symbol, the type of the fit; molecular line lists: the type,
		  the format, the branch (two bytes: the one-letter branches of
		  the shipped CO data fill them); the abundance file; the
		  Kurucz line list (element code); the 1-D atmosphere (ID, depth
		  scale type); the Zeeman and Barklem label parsers; copyToken
	   --                                              -------------- */

#include <errno.h>
#include <string.h>
#include <stdlib.h>
#include <dirent.h>
#include <fcntl.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "atmosio.h"
#include "check.h"

#define MISSING "no_such_directory/no_such.file"

static int openFds(void)
{
	long max = sysconf(_SC_OPEN_MAX);
	int  fd, count = 0;

	if (max < 0 || max > 4096) max = 4096;
	for (fd = 0; fd < max; fd++)
		if (fcntl(fd, F_GETFD) != -1) count++;
	return count;
}

static void writeFile(char *path, const char *text)
{
	int fd = mkstemp(path);

	CHECK(fd >= 0, "cannot create %s", path);
	if (fd < 0) return;
	CHECK(write(fd, text, strlen(text)) == (ssize_t) strlen(text), "cannot write %s", path);
	close(fd);
}

/* --- The recorded error is code from routine, its message names the
	   file, the field and the limit; no file was left open -- ------ */

static void expectTooLong(rh_status got, const char *routine, const char *file, const char *field,
						  int limit, int nopen, const char *what)
{
	char limitText[64];

	snprintf(limitText, sizeof(limitText), "at most %d characters fit", limit);
	CHECK(got == RH_E_DATA && Failed(rh) && rh->error.code == RH_E_DATA, "%s: status %d, recorded %d", what, (int) got,
		  (int) rh->error.code);
	CHECK(rh->error.routine && !strcmp(rh->error.routine, routine), "%s: routine %s, want %s", what,
		  rh->error.routine, routine);
	CHECK(rh->error.message && strstr(rh->error.message, file) && strstr(rh->error.message, field) &&
			  strstr(rh->error.message, limitText) && strstr(rh->error.message, "too long"),
		  "%s: message \"%s\" lacks the file \"%s\", the field \"%s\" or the limit (%s)", what,
		  rh->error.message, file, field, limitText);
	CHECK(openFds() == nopen, "%s: a file was left open", what);
	ClearError(rh);
}

/* --- A string of n copies of c -- --------------------------------- */

static char *repeat(char c, int n)
{
	char *s = (char *) malloc(n + 1);

	memset(s, c, n);
	s[n] = '\0';
	return s;
}

/* --- copyToken itself -- ------------------------------------------ */

static void testCopyToken(void)
{
	char dest[4];

	CHECK_OK(copyToken(rh, "test", "f", "field", dest, sizeof(dest), "abc"));
	CHECK(!strcmp(dest, "abc"), "dest \"%s\"", dest);
	CHECK_OK(copyToken(rh, "test", "f", "field", dest, sizeof(dest), ""));
	CHECK(dest[0] == '\0', "%s", "empty token");
	dest[0] = 'x';
	expectTooLong(copyToken(rh, "test", "f.dat", "field", dest, sizeof(dest), "abcd"), "test", "f.dat", "field", 3,
				  openFds(), "copyToken, one over");
	CHECK(dest[0] == 'x', "%s", "copyToken: nothing is copied of a token that does not fit");
}

/* --- Atom files -- ------------------------------------------------ */

#define LEVELS_2                                   \
	"     0.000   2.00 'H I 1S 2SE          ' 0\n" \
	"109678.764   1.00 'H II                ' 1\n"

static void testAtom(void)
{
	char       path[] = "test_scanwidths_XXXXXX", text[2048];
	char      *s19 = repeat('A', 19), *s20 = repeat('A', 20);
	int        nopen = openFds();
	ParsedAtom pa;

	/* --- The ID: two characters; "HYD" is not an ID -- ------------- */

	writeFile(path, "HYD\n2 0 0 0\n" LEVELS_2);
	expectTooLong(parseAtomFile(rh, path, FALSE, &pa), "readAtom", path, "atom ID", 2, nopen, "atom ID of three characters");
	remove(path);

	/* --- The shape, symmetry and van der Waals strings of a line, at the
		   limit (19 characters: read, and refused by the check of the
		   value, not by the width) and one over (20) -- ----------- */

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H\n2 1 0 0\n" LEVELS_2 "2 1 0.5 %s 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0 0\n", s19);
	writeFile(path, text);
	CHECK(parseAtomFile(rh, path, FALSE, &pa) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "Invalid value for line-shape string"),
		  "shape of 19 characters: read whole, then refused as a value: %s", rh->error.message);
	ClearError(rh);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H\n2 1 0 0\n" LEVELS_2 "2 1 0.5 %s 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0 0\n", s20);
	writeFile(path, text);
	expectTooLong(parseAtomFile(rh, path, FALSE, &pa), "readAtom", path, "line-shape string", 19, nopen, "shape of 20");
	remove(path);

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H\n2 1 0 0\n" LEVELS_2 "2 1 0.5 VOIGT 5 %s 2.0 4.0 UNSOLD 0 0 0 0 1e8 0 0\n", s20);
	writeFile(path, text);
	expectTooLong(parseAtomFile(rh, path, FALSE, &pa), "readAtom", path, "line-symmetry string", 19, nopen,
				  "symmetry of 20");
	remove(path);

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H\n2 1 0 0\n" LEVELS_2 "2 1 0.5 VOIGT 5 SYMM 2.0 4.0 %s 0 0 0 0 1e8 0 0\n", s20);
	writeFile(path, text);
	expectTooLong(parseAtomFile(rh, path, FALSE, &pa), "readAtom", path, "van der Waals string", 19, nopen, "vdW of 20");
	remove(path);

	/* --- The frequency dependence of a continuum -- ---------------- */

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H\n2 0 1 0\n" LEVELS_2 "2 1 6.3e-22 0 %s 91.0\n", s20);
	writeFile(path, text);
	expectTooLong(parseAtomFile(rh, path, FALSE, &pa), "readAtom", path, "wavelength dependence string", 19, nopen,
				  "nuDep of 20");
	remove(path);

	/* --- The option of a fixed transition -- ----------------------- */

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H\n2 0 0 1\n" LEVELS_2 "2 1 1.0 5000.0 %s\n", s20);
	writeFile(path, text);
	expectTooLong(parseAtomFile(rh, path, FALSE, &pa), "readAtom", path, "option string of a fixed transition", 19,
				  nopen, "fixed option of 20");
	remove(path);

	/* --- A collision record that ends early is an error (the NULL of
		   strtok), not a crash -- ----------------------------------- */

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H\n2 0 0 0\n" LEVELS_2 "TEMP 2 5000. 10000.\nCE 1\nEND\n");
	writeFile(path, text);
	CHECK(parseAtomFile(rh, path, TRUE, &pa) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "collision record is cut short"),
		  "CE record without its second level: %s", rh->error.message);
	ClearError(rh);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	writeFile(path, "H\n2 0 0 0\n" LEVELS_2 "TEMP"); /* no newline: the record ends with its keyword */
	CHECK(parseAtomFile(rh, path, TRUE, &pa) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "collision record is cut short"),
		  "TEMP without a count: %s", rh->error.message);
	ClearError(rh);
	remove(path);
	CHECK(openFds() == nopen, "%s", "atom files: a file was left open");
	free(s19);
	free(s20);
}

/* --- Molecule files and molecular line lists -- ------------------ */

#define H2_BODY "0\n2H\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n"

static void testMolecule(void)
{
	char  path[] = "test_scanwidths_XXXXXX", text[2048];
	char *s10 = repeat('M', 10), *s11 = repeat('M', 11), *s15 = repeat('E', 15), *s16 = repeat('E', 16),
		 *f19 = repeat('K', 19), *f20 = repeat('K', 20), *t24 = repeat('T', 24), *t25 = repeat('T', 25),
		 *g14 = repeat('G', 14), *g15 = repeat('G', 15);
	int            nopen = openFds();
	ParsedMolecule pm;
	ParsedMolLines pl;

	/* --- The ID: ten characters are read, eleven are too long -- --- */

	snprintf(text, sizeof(text), "%s\n" H2_BODY, s10);
	writeFile(path, text);
	CHECK_OK(parseMoleculeFile(rh, path, &pm));
	CHECK(!strcmp(pm.mol.ID, s10), "molecule ID of ten characters: \"%s\"", pm.mol.ID);
	freeParsedMolecule(&pm);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "%s\n" H2_BODY, s11);
	writeFile(path, text);
	expectTooLong(parseMoleculeFile(rh, path, &pm), "readMolecule", path, "molecule ID", 10, nopen,
				  "molecule ID of eleven characters");
	remove(path);

	/* --- The element symbol, with or without a count -- ------------ */

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H2\n0\n2%s\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n", s15);
	writeFile(path, text);
	CHECK_OK(parseMoleculeFile(rh, path, &pm));
	CHECK(!strcmp(pm.element[0], s15), "element symbol of 15 characters: \"%s\"", pm.element[0]);
	freeParsedMolecule(&pm);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H2\n0\n2%s\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n", s16);
	writeFile(path, text);
	expectTooLong(parseMoleculeFile(rh, path, &pm), "readMolecule", path, "element symbol", 15, nopen,
				  "element symbol of 16 characters");
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H2\n0\n%s\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n", s16);
	writeFile(path, text);
	expectTooLong(parseMoleculeFile(rh, path, &pm), "readMolecule", path, "element symbol", 15, nopen,
				  "element symbol of 16 characters, no count");
	remove(path);

	/* --- The type of the fit: 19 characters are read (and refused as a
		   value), 20 are too long -- ------------------------------- */

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H2\n0\n2H\n4.478\n%s\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n", f19);
	writeFile(path, text);
	CHECK(parseMoleculeFile(rh, path, &pm) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "Unable to regognize keyword"),
		  "fit of 19 characters: read whole, then refused as a value: %s", rh->error.message);
	ClearError(rh);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H2\n0\n2H\n4.478\n%s\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n", f20);
	writeFile(path, text);
	expectTooLong(parseMoleculeFile(rh, path, &pm), "readMolecule", path, "fit type", 19, nopen, "fit of 20");
	remove(path);

	/* --- The partition function line with fewer numbers than its count,
		   and one without any: errors, not NULL passed to sscanf --- */

	strcpy(path, "test_scanwidths_XXXXXX");
	writeFile(path, "H2\n0\n2H\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n3 0.5\n1 -46.0\n");
	CHECK(parseMoleculeFile(rh, path, &pm) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "At checkpoint 6"),
		  "partition function with a coefficient missing: %s", rh->error.message);
	ClearError(rh);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	writeFile(path, "H2\n0\n2H\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n3 -46.0\n");
	CHECK(parseMoleculeFile(rh, path, &pm) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "At checkpoint 7"),
		  "equilibrium constant with a coefficient missing: %s", rh->error.message);
	ClearError(rh);
	remove(path);

	/* --- Line lists: the type (24 read, 25 too long), the format, the
		   branch (one letter; two do not fit) -- ------------------- */

	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "1 %s GOORVITCH94\n", t24);
	writeFile(path, text);
	CHECK(parseMolecularLines(rh, path, &pl) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "Unknown molecular line type"),
		  "type of 24 characters: read whole, then refused as a value: %s", rh->error.message);
	ClearError(rh);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "1 %s GOORVITCH94\n", t25);
	writeFile(path, text);
	expectTooLong(parseMolecularLines(rh, path, &pl), "readMolecularLines", path, "line list type", 24, nopen,
				  "type of 25");
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "1 VIBRATION_ROTATION %s\n", g14);
	writeFile(path, text);
	CHECK(parseMolecularLines(rh, path, &pl) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "Unknown molecular line format") == NULL,
		  "format of 14 characters is read whole (the line list then ends: getLine): %s", rh->error.message);
	ClearError(rh);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "1 VIBRATION_ROTATION %s\n", g15);
	writeFile(path, text);
	expectTooLong(parseMolecularLines(rh, path, &pl), "readMolecularLines", path, "line list format", 14, nopen,
				  "format of 15");
	remove(path);

	strcpy(path, "test_scanwidths_XXXXXX");
	writeFile(path, "1 VIBRATION_ROTATION GOORVITCH94\n11 4.0\n2143.27 0.1 34.0 0.0 0.1 0.1 1 0 R 0 12\n");
	CHECK_OK(parseMolecularLines(rh, path, &pl));
	CHECK(pl.N == 1 && pl.mrt[0].gj == 3.0, "%s", "the one-letter branch of the CO data fills its two bytes");
	free(pl.mrt);
	free(pl.file.path);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	writeFile(path, "1 VIBRATION_ROTATION GOORVITCH94\n11 4.0\n2143.27 0.1 34.0 0.0 0.1 0.1 1 0 RR 0 12\n");
	expectTooLong(parseMolecularLines(rh, path, &pl), "readMolecularLines", path, "branch", 1, nopen,
				  "branch of two characters");
	remove(path);
	CHECK(openFds() == nopen, "%s", "molecule files: a file was left open");

	free(s10);
	free(s11);
	free(s15);
	free(s16);
	free(f19);
	free(f20);
	free(t24);
	free(t25);
	free(g14);
	free(g15);
}

/* --- The abundance file, the Kurucz line list, the 1-D atmosphere -- */

static void free1D(Atmos1DData *d)
{
	AtmosData ad;

	memset(&ad, 0, sizeof(ad));
	ad.topology = ONE_D_PLANE;
	ad.u.d1     = *d;
	freeAtmosData(rh, &ad);
}

static void testFiles(void)
{
	char  path[] = "test_scanwidths_XXXXXX", text[2048], buffer[KURUCZ_RECORD_LENGTH + 1];
	char *s63 = repeat('X', 63), *s64 = repeat('X', 64), *s199 = repeat('I', 199), *s200 = repeat('I', 200),
		 *c6 = repeat('7', 6), *c7 = repeat('7', 7), *k20 = repeat('S', 20), *k21 = repeat('S', 21);
	int         nopen = openFds();
	AbundTable  ab;
	KuruczFile  kf;
	AtmosReader ctx;
	Atmos1DData d;

	/* --- The abundance file: an element symbol of 63 characters is read,
		   64 are too long -- ---------------------------------------- */

	snprintf(text, sizeof(text), "H 12.00\n%s 3.0\n", s63);
	writeFile(path, text);
	memset(&ab, 0, sizeof(ab));
	CHECK_OK(readAbundTable(rh, path, &ab));
	CHECK(ab.N == 2 && !strcmp(ab.entry[1].ID, s63), "%s", "abundance symbol of 63 characters");
	free(ab.entry);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "H 12.00\n%s 3.0\n", s64);
	writeFile(path, text);
	expectTooLong(readAbundTable(rh, path, &ab), "readAbundTable", path, "element symbol", 63, nopen,
				  "abundance symbol of 64");
	CHECK(ab.N == 0 && ab.entry == NULL, "%s", "abundance file too long a token: nothing kept");
	remove(path);

	/* --- The Kurucz line list: the element code of a record -- ----- */

	memset(buffer, 0, sizeof(buffer));
	memset(&kf, 0, sizeof(kf));
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "630.2494 -1.236 %s 45595.083\n", c6);
	writeFile(path, text);
	CHECK(readKuruczFile(rh, path, buffer, &kf) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, "too long") == NULL,
		  "element code of six characters is read whole (the record is short, checkNread): %s", rh->error.message);
	ClearError(rh);
	free(kf.path);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "630.2494 -1.236 %s 45595.083\n", c7);
	writeFile(path, text);
	expectTooLong(readKuruczFile(rh, path, buffer, &kf), "readKuruczFile", path, "element code", 6, nopen,
				  "element code of seven characters");
	CHECK(!kf.present && kf.record == NULL, "%s", "Kurucz list with a long element code: not present");
	free(kf.path);
	remove(path);

	/* --- The 1-D atmosphere: the ID (199 read, 200 too long) and the
		   depth scale type (20, 21) -- ------------------------------ */

	atmosReaderInit(&ctx);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "%s\nMass\n4.44\n1\n-4.0 9000.0 1.0e10 0.0 1.0\n", s199);
	writeFile(path, text);
	snprintf(rh->options->input.atmos_input, sizeof(rh->options->input.atmos_input), "%s", path);
	CHECK_OK(parseAtmos1D(rh, &ctx, &d));
	CHECK(!strcmp(d.ID, s199), "%s", "atmosphere ID of 199 characters");
	free1D(&d);
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "%s\nMass\n4.44\n1\n-4.0 9000.0 1.0e10 0.0 1.0\n", s200);
	writeFile(path, text);
	snprintf(rh->options->input.atmos_input, sizeof(rh->options->input.atmos_input), "%s", path);
	expectTooLong(parseAtmos1D(rh, &ctx, &d), "MULTIatmos", path, "atmosphere ID", 199, nopen, "atmosphere ID of 200");
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "TEST\n%s\n4.44\n1\n-4.0 9000.0 1.0e10 0.0 1.0\n", k21);
	writeFile(path, text);
	snprintf(rh->options->input.atmos_input, sizeof(rh->options->input.atmos_input), "%s", path);
	expectTooLong(parseAtmos1D(rh, &ctx, &d), "MULTIatmos", path, "depth scale type", 20, nopen,
				  "depth scale type of 21");
	remove(path);
	strcpy(path, "test_scanwidths_XXXXXX");
	snprintf(text, sizeof(text), "TEST\n%s\n4.44\n1\n-4.0 9000.0 1.0e10 0.0 1.0\n", k20);
	writeFile(path, text);
	snprintf(rh->options->input.atmos_input, sizeof(rh->options->input.atmos_input), "%s", path);
	CHECK_OK(parseAtmos1D(rh, &ctx, &d));
	CHECK(!strcmp(d.scaleStr, k20), "%s", "depth scale type of 20 characters");
	free1D(&d);
	remove(path);
	atmosReaderClose(&ctx);
	CHECK(openFds() == nopen, "%s", "a file was left open");

	free(s63);
	free(s64);
	free(s199);
	free(s200);
	free(c6);
	free(c7);
	free(k20);
	free(k21);
}

/* --- A token far over its limit (twice the limit, the limit and 30, 300 characters)
	   gives the same message as one that is one over: the width of the
	   scan never splits a token into the next field -- -------------- */

typedef enum { K_ATOM,
			   K_ABUND,
			   K_KURUCZ,
			   K_ATMOS,
			   K_MOLECULE,
			   K_LINES } FarKind;

static const struct {
	FarKind     kind;
	const char *routine, *field, *format; /* format: the file's text, %s is the token */
	int         limit;
} farCases[] = {
	{K_ATOM, "readAtom", "atom ID", "%s\n2 0 0 0\n" LEVELS_2, 2},
	{K_ATOM, "readAtom", "line-shape string", "H\n2 1 0 0\n" LEVELS_2 "2 1 0.5 %s 5 SYMM 2.0 4.0 UNSOLD 0 0 0 0 1e8 0 0\n", 19},
	{K_ATOM, "readAtom", "line-symmetry string", "H\n2 1 0 0\n" LEVELS_2 "2 1 0.5 VOIGT 5 %s 2.0 4.0 UNSOLD 0 0 0 0 1e8 0 0\n", 19},
	{K_ATOM, "readAtom", "van der Waals string", "H\n2 1 0 0\n" LEVELS_2 "2 1 0.5 VOIGT 5 SYMM 2.0 4.0 %s 0 0 0 0 1e8 0 0\n", 19},
	{K_ATOM, "readAtom", "wavelength dependence string", "H\n2 0 1 0\n" LEVELS_2 "2 1 6.3e-22 0 %s 91.0\n", 19},
	{K_ATOM, "readAtom", "option string of a fixed transition", "H\n2 0 0 1\n" LEVELS_2 "2 1 1.0 5000.0 %s\n", 19},
	{K_MOLECULE, "readMolecule", "molecule ID", "%s\n" H2_BODY, 10},
	{K_MOLECULE, "readMolecule", "element symbol", "H2\n0\n2%s\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n", 15},
	{K_MOLECULE, "readMolecule", "fit type", "H2\n0\n2H\n4.478\n%s\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n", 19},
	{K_LINES, "readMolecularLines", "line list type", "1 %s GOORVITCH94\n", 24},
	{K_LINES, "readMolecularLines", "line list format", "1 VIBRATION_ROTATION %s\n", 14},
	{K_LINES, "readMolecularLines", "branch", "1 VIBRATION_ROTATION GOORVITCH94\n11 4.0\n2143.27 0.1 34.0 0.0 0.1 0.1 1 0 %s 0 12\n", 1},
	{K_ABUND, "readAbundTable", "element symbol", "H 12.00\n%s 3.0\n", 63},
	{K_KURUCZ, "readKuruczFile", "element code", "630.2494 -1.236 %s 45595.083\n", 6},
	{K_ATMOS, "MULTIatmos", "atmosphere ID", "%s\nMass\n4.44\n1\n-4.0 9000.0 1.0e10 0.0 1.0\n", 199},
	{K_ATMOS, "MULTIatmos", "depth scale type", "TEST\n%s\n4.44\n1\n-4.0 9000.0 1.0e10 0.0 1.0\n", 20},
};

static void testFarOver(void)
{
	char        path[] = "test_scanwidths_XXXXXX", text[4096], what[160], buffer[KURUCZ_RECORD_LENGTH + 1];
	int         nopen  = openFds(), c, v;
	AtmosReader ctx;

	atmosReaderInit(&ctx);
	memset(buffer, 0, sizeof(buffer));
	for (c = 0; c < (int) (sizeof(farCases) / sizeof(farCases[0])); c++) {
		int sizes[3] = {2 * farCases[c].limit, farCases[c].limit + 30, 300};

		for (v = 0; v < 3; v++) {
			char     *token = repeat('Q', sizes[v]);
			rh_status st    = RH_OK;
			union {
				ParsedAtom     a;
				ParsedMolecule m;
				ParsedMolLines l;
				AbundTable     ab;
				KuruczFile     k;
				Atmos1DData    d;
			} u;

			snprintf(text, sizeof(text), farCases[c].format, token);
			snprintf(what, sizeof(what), "%s of %d characters", farCases[c].field, sizes[v]);
			strcpy(path, "test_scanwidths_XXXXXX");
			writeFile(path, text);
			memset(&u, 0, sizeof(u));
			switch (farCases[c].kind) {
			case K_ATOM: st = parseAtomFile(rh, path, FALSE, &u.a); break;
			case K_MOLECULE: st = parseMoleculeFile(rh, path, &u.m); break;
			case K_LINES: st = parseMolecularLines(rh, path, &u.l); break;
			case K_ABUND: st = readAbundTable(rh, path, &u.ab); break;
			case K_KURUCZ:
				st = readKuruczFile(rh, path, buffer, &u.k);
				free(u.k.path);
				break;
			case K_ATMOS:
				snprintf(rh->options->input.atmos_input, sizeof(rh->options->input.atmos_input), "%s", path);
				st = parseAtmos1D(rh, &ctx, &u.d);
				break;
			}
			expectTooLong(st, farCases[c].routine, path, farCases[c].field, farCases[c].limit, nopen, what);
			remove(path);
			free(token);
		}
	}
	atmosReaderClose(&ctx);
}

/* --- The list files: a file name that fills the line is read whole -- */

static void testLists(void)
{
	char list[] = "test_scanwidths_XXXXXX", zero[] = "test_scanwidths_XXXXXX", *name = repeat('n', 480), *text = (char *) malloc(2048);
	int  nopen = openFds();

	snprintf(text, 2048, "1\n%s ACTIVE LTE_POPULATIONS\n", name);
	writeFile(list, text);
	writeFile(zero, "0\n");
	strcpy(rh->options->input.atoms_input, list);
	strcpy(rh->options->input.molecules_input, zero);
	strcpy(rh->options->input.KuruczData, "none");
	CHECK_OK(readSpeciesLists(rh));
	CHECK(rh->options->atoms.count == 1 && !strcmp(rh->options->atoms.entry[0].file, name),
		  "%s", "a file name of 480 characters in the list of atoms");
	optionsFree(rh->options);
	remove(list);
	remove(zero);
	CHECK(openFds() == nopen, "%s", "a file was left open");
	free(name);
	free(text);
}

/* --- The labels read by the physics: words of any length up to the
	   label width -- ------------------------------------------------ */

static void testLabels(void)
{
	char   label[ATOM_LABEL_SIZE + 1];
	int    n, l;
	double S, J;
	int    L;

	/* --- Zeeman: a last word shorter than three characters, and a label
		   of one word, have no term: FALSE, not a read before the word -- */

	strcpy(label, "X I 2P PO");
	CHECK(!determinate(rh, label, 4.0, &n, &S, &L, &J), "%s", "determinate: last word of two characters");
	strcpy(label, "2PO");
	CHECK(!determinate(rh, label, 4.0, &n, &S, &L, &J), "%s", "determinate: a one-word label");
	strcpy(label, "H I 2P 2PO");
	CHECK(determinate(rh, label, 2.0, &n, &S, &L, &J) && n == 2 && L == 1 && S == 0.5, "%s",
		  "determinate: an ordinary label");

	/* --- Barklem: the configuration word is as long as the label allows
		   (the three-byte buffer of old overflowed here) -- ---------- */

	strcpy(label, "Fe 3d6(5D)4s 5DE");
	l = -2;
	CHECK(determinate_abo(rh, label, &l) && l == 2, "determinate_abo: a long configuration word (3d6(5D)4s), l = %d", l);
	strcpy(label, "AAAAAAAAAAAAAAAAAAAE");
	CHECK(!determinate_abo(rh, label, &l), "%s", "determinate_abo: a one-word label");
	strcpy(label, "X 4s2.3d6.4p2 3PO");
	(void) determinate_abo(rh, label, &l);

	/* --- Kurucz line list: a last word shorter than two characters has
		   no term to read: not determined, no read before the word --- */

	{
		RLK_level                level;
		bool_t                   determined = TRUE;
		static const char *const words[]    = {"A", "3", "[2P]", "7D"};
		int                      k;

		rh->options->input.RLK_explicit = FALSE;
		for (k = 0; k < 4; k++) {
			strcpy(label, words[k]);
			memset(&level, 0, sizeof(level));
			determined = TRUE;
			CHECK_OK(RLKdet_level(rh, label, &level, &determined));
			CHECK(determined == (k == 3), "RLKdet_level: label \"%s\" determined %d", label, (int) determined);
		}
	}
}

/* --- The shipped atom and molecule files parse: every field fits -- */

static int endsWith(const char *s, const char *suffix)
{
	size_t n = strlen(s), m = strlen(suffix);

	return n >= m && !strcmp(s + n - m, suffix);
}

static void testShipped(void)
{
	static const char *const dirs[2] = {"../../Atoms/", "../../Molecules/"};
	char                     here[1024], path[1024], run[1024];
	int                      d, nAtoms = 0, nMolecules = 0, lists = 0;
	struct dirent           *e;
	DIR                     *dir;

	/* --- The line lists of the molecule files are named relative to
		   a run directory of the examples -- ----------------------- */

	snprintf(run, sizeof(run), "%s/examples/rhf1d", RH_SOURCE_DIR);
	if (getcwd(here, sizeof(here)) == NULL || chdir(run) != 0) {
		CHECK(0, "cannot enter %s", run);
		return;
	}
	for (d = 0; d < 2; d++) {
		dir = opendir(dirs[d]);
		CHECK(dir != NULL, "cannot read %s", dirs[d]);
		if (dir == NULL) continue;
		while ((e = readdir(dir)) != NULL) {
			snprintf(path, sizeof(path), "%s%s", dirs[d], e->d_name);
			if (d == 0 && endsWith(e->d_name, ".atom")) {
				ParsedAtom pa;

				/* LiI and LiI_large do not parse at all (the levels, the overlying continuum: data that
				   were never fit to read), with any width */

				if (!strcmp(e->d_name, "LiI.atom") || !strcmp(e->d_name, "LiI_large.atom")) continue;
				rh_status st = parseAtomFile(rh, path, FALSE, &pa);

				CHECK(st == RH_OK && pa.file.present, "%s: %s", path, rh->error.message ? rh->error.message : "?");
				if (st == RH_OK) freeParsedAtom(rh, &pa);
				ClearError(rh);
				nAtoms++;
			} else if (d == 1 && endsWith(e->d_name, ".molecule")) {
				ParsedMolecule pm;
				rh_status      st = parseMoleculeFile(rh, path, &pm);
				int            k;

				CHECK(st == RH_OK && pm.file.present, "%s: %s", path, rh->error.message ? rh->error.message : "?");
				if (st == RH_OK) {
					/* the line lists that are there parse (HF's and TiO's are not in the tree) */
					for (k = 0; k < pm.Nlist; k++) lists += pm.list[k].file.present;
					freeParsedMolecule(&pm);
				}
				ClearError(rh);
				nMolecules++;
			}
		}
		closedir(dir);
	}
	CHECK(nAtoms >= 80 && nMolecules >= 19, "%d atom files, %d molecule files, %d line lists parsed", nAtoms,
		  nMolecules, lists);

	/* --- The line lists of CO (GOORVITCH94, one-letter branches) and CH
		   (MOLECULAR_ELECTRONIC) -- ---------------------------------- */

	for (d = 0; d < 2; d++) {
		static const char *const sub[2] = {"../../Molecules/CO/", "../../Molecules/CH/"};

		dir = opendir(sub[d]);
		CHECK(dir != NULL, "cannot read %s", sub[d]);
		if (dir == NULL) continue;
		while ((e = readdir(dir)) != NULL) {
			ParsedMolLines pl;
			rh_status      st;

			/* the CH lists without _12 have Zeeman columns that Hund's case does not read (not about widths) */

			if (e->d_name[0] == '.' || endsWith(e->d_name, ".zeeman")) continue;
			if (d == 1 && !endsWith(e->d_name, "_12.asc")) continue;
			snprintf(path, sizeof(path), "%s%s", sub[d], e->d_name);
			st = parseMolecularLines(rh, path, &pl);
			CHECK(st == RH_OK && pl.file.present && pl.N > 0, "%s: %s", path,
				  rh->error.message ? rh->error.message : "?");
			if (st == RH_OK) {
				free(pl.mrt);
				free(pl.file.path);
			}
			ClearError(rh);
			lists++;
		}
		closedir(dir);
	}
	CHECK(lists >= 5, "%d line lists parsed", lists);
	if (chdir(here) != 0) CHECK(0, "cannot return to %s", here);
}

int main(void)
{
	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;

	testCopyToken();
	testAtom();
	testMolecule();
	testFiles();
	testFarOver();
	testLists();
	testLabels();
	testShipped();
	optionsFree(rh->options);

	return check_summary("test_scanwidths");
}
