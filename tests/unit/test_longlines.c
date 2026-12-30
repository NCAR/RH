/* ------- file: -------------------------- test_longlines.c -------

	   A line longer than the line buffer of the readers is an error
	   that names the file, the line and the limit, not a line split
	   in two (B-106): getLineOrEOF and getLine, then every reader
	   that goes through them with such a line (keyword file, list
	   files, Kurucz list, ray.input, atom and molecule files with
	   their collision data and line lists, the abundance file, the
	   opacity fudge file, the 1-D atmosphere). A line has at most
	   MAX_LINE_SIZE - 1 = 511 characters, not counting the newline;
	   a comment line of any length is skipped whole; the last line of
	   a file needs no newline.
	   --                                              -------------- */

#include <errno.h>
#include <string.h>
#include <stdlib.h>
#include <fcntl.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "readkeywords.h"
#include "atmosio.h"
#include "check.h"

#define LIMIT (MAX_LINE_SIZE - 1)

/* the keyword table of the keyword reader (rh-convert's, F-24 Q-163) */
static LegacyKeywords keywords;

static int openFds(void)
{
	long max = sysconf(_SC_OPEN_MAX);
	int  fd, count = 0;

	if (max < 0 || max > 4096) max = 4096;
	for (fd = 0; fd < max; fd++)
		if (fcntl(fd, F_GETFD) != -1) count++;
	return count;
}

/* --- A file with the given text (a mkstemp template in path) -- --- */

static void writeFile(char *path, const char *text)
{
	int fd = mkstemp(path);

	CHECK(fd >= 0, "cannot create %s", path);
	if (fd < 0) return;
	CHECK(write(fd, text, strlen(text)) == (ssize_t) strlen(text), "cannot write %s", path);
	close(fd);
}

/* --- n copies of c, then the text -- ------------------------------ */

static char *spread(char c, int n, const char *tail)
{
	char *s = (char *) malloc(n + strlen(tail) + 1);

	memset(s, c, n);
	strcpy(s + n, tail);
	return s;
}

/* --- The recorded error: RH_E_DATA from routine, the message names
	   the file, "line N" and the limit; no file left open -- -------- */

static void expectLong(rh_status got, const char *routine, const char *file, int lineNo, int nopen,
					   const char *what)
{
	char lineText[32], limitText[32];

	snprintf(lineText, sizeof(lineText), "line %d:", lineNo);
	snprintf(limitText, sizeof(limitText), "longer than the %d characters", LIMIT);
	CHECK(got == RH_E_DATA && Failed(rh) && rh->error.code == RH_E_DATA, "%s: status %d, recorded %d", what,
		  (int) got, (int) rh->error.code);
	CHECK(rh->error.routine && !strcmp(rh->error.routine, routine), "%s: routine %s, want %s", what,
		  rh->error.routine, routine);
	CHECK(rh->error.message && strstr(rh->error.message, file) && strstr(rh->error.message, lineText) &&
			  strstr(rh->error.message, limitText),
		  "%s: message \"%s\" lacks the file \"%s\", \"%s\" or the limit", what, rh->error.message, file, lineText);
	CHECK(openFds() == nopen, "%s: a file was left open", what);
	ClearError(rh);
}

/* --- getLineOrEOF and getLine on a file of lines -- --------------- */

static FILE *openText(char *path, const char *text)
{
	writeFile(path, text);
	return fopen(path, "r");
}

static void testGetLine(void)
{
	char  path[] = "test_longlines_XXXXXX", line[MAX_LINE_SIZE];
	char *c600 = spread('c', 600, "\n"), *d600 = spread('d', 600, "\n"), *d511 = spread('d', LIMIT, "\n"),
		 *d512 = spread('d', LIMIT + 1, "\n"), *text;
	char *tail511, *tail512;
	FILE *fp;
	int   length, nopen = openFds();

	/* --- A comment of 600 characters is skipped, as are a comment of
		   511 or 512 characters and one of 5000: the next line is read -- */

	text = (char *) malloc(16000);
	snprintf(text, 16000, "#%s# 511\n#%.*s\n#%.*s\nfirst\n", c600, LIMIT - 1, d600, LIMIT, d600);
	fp = openText(path, text);
	CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
	CHECK(length == 6 && !strcmp(line, "first\n"), "comments of any length are skipped: read \"%.20s\" (%d)", line,
		  length);
	CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
	CHECK(length == EOF, "%s", "then the end of the file");
	fclose(fp);
	remove(path);

	/* --- A comment of 5000 characters at the end of the file, without
		   a newline, is skipped; the end of the file follows -- ------ */

	strcpy(path, "test_longlines_XXXXXX");
	{
		char *big = spread('#', 5000, "");

		fp = openText(path, big);
		free(big);
	}
	CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
	CHECK(length == EOF, "%s", "a long comment without a newline at the end of the file");
	fclose(fp);
	remove(path);

	/* --- A line of exactly 511 characters and a newline is fine; so is
		   one of 511 characters at the end of the file without a newline;
		   512 characters are an error either way -- ------------------ */

	strcpy(path, "test_longlines_XXXXXX");
	snprintf(text, 16000, "a\n%s", d511);
	fp = openText(path, text);
	CHECK_OK(getLine(rh, fp, path, "#", line));
	CHECK_OK(getLine(rh, fp, path, "#", line));
	CHECK(strlen(line) >= LIMIT && !strncmp(line, d511, LIMIT), "a line of %d characters and a newline: read whole (%zu)",
		  LIMIT, strlen(line));
	CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
	CHECK(length == EOF, "%s", "after the 511-character line, the end of the file (no empty line from its newline)");
	fclose(fp);
	remove(path);

	strcpy(path, "test_longlines_XXXXXX");
	tail511 = spread('t', LIMIT, "");
	fp      = openText(path, tail511);
	CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
	CHECK(length == LIMIT && !strcmp(line, tail511), "a line of %d characters without a newline at the end of the file: %d",
		  LIMIT, length);
	fclose(fp);
	remove(path);

	strcpy(path, "test_longlines_XXXXXX");
	tail512 = spread('t', LIMIT + 1, "");
	fp      = openText(path, tail512);
	expectLong(getLine(rh, fp, path, "#", line), "getLine", path, 1, nopen + 1, "512 characters without a newline");
	fclose(fp);
	remove(path);

	strcpy(path, "test_longlines_XXXXXX");
	snprintf(text, 16000, "x 1\n\n# a comment\n   \ny 2\n%s", d512);
	fp = openText(path, text);
	CHECK_OK(getLine(rh, fp, path, "#", line));
	CHECK_OK(getLine(rh, fp, path, "#", line));
	CHECK(!strcmp(line, "y 2\n"), "read \"%s\"", line);
	expectLong(getLine(rh, fp, path, "#", line), "getLine", path, 6, nopen + 1, "512 characters with a newline, line 6");
	fclose(fp);
	remove(path);

	/* --- 600 characters, not a comment: an error at the line that
		   holds it, after the comment lines and blank lines before -- */

	strcpy(path, "test_longlines_XXXXXX");
	snprintf(text, 16000, "# one\n\ntwo\n%s", d600);
	fp = openText(path, text);
	CHECK_OK(getLine(rh, fp, path, "#", line));
	expectLong(getLineOrEOF(rh, fp, path, "#", line, &length), "getLine", path, 4, nopen + 1, "600 characters, line 4");
	fclose(fp);
	remove(path);

	/* --- A line of white space only, however long, is a blank line: it is
		   skipped (as it was before B-106); with a character that is none
		   after 600 of them it is an error, at its own line number -- -- */

	{
		char *sp600 = spread(' ', 600, ""), *sp511 = spread('\t', LIMIT, "");

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 16000, "x 1\n%s\n%s\n%s\ny 2\n", sp600, sp511, sp600);
		fp = openText(path, text);
		CHECK_OK(getLine(rh, fp, path, "#", line));
		CHECK_OK(getLine(rh, fp, path, "#", line));
		CHECK(!strcmp(line, "y 2\n"), "white-space lines of 600 and 511 characters are skipped: read \"%s\"", line);
		CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
		CHECK(length == EOF, "%s", "then the end of the file");
		fclose(fp);
		remove(path);

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 16000, "x 1\n%s\n%sx\ny 2\n", sp600, sp600);
		fp = openText(path, text);
		CHECK_OK(getLine(rh, fp, path, "#", line));
		expectLong(getLine(rh, fp, path, "#", line), "getLine", path, 3, nopen + 1,
				   "600 blanks and a letter, line 3");
		fclose(fp);
		remove(path);

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 16000, "%s", sp600); /* at the end of the file, no newline */
		fp = openText(path, text);
		CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
		CHECK(length == EOF, "%s", "600 blanks at the end of the file without a newline");
		fclose(fp);
		remove(path);
		free(sp600);
		free(sp511);
	}

	/* --- CRLF: the CR counts toward the 511 (510 characters and CRLF are
		   read, 511 and CRLF are an error); an embedded NUL ends the
		   line for the caller, as before, and the next line is read -- -- */

	{
		char *e510 = spread('e', LIMIT - 1, "\r\nnext\n"), *e511 = spread('e', LIMIT, "\r\nnext\n");

		strcpy(path, "test_longlines_XXXXXX");
		fp = openText(path, e510);
		CHECK_OK(getLine(rh, fp, path, "#", line));
		CHECK(strlen(line) == LIMIT && line[LIMIT - 1] == '\r', "510 characters and CRLF are read: %zu", strlen(line));
		CHECK_OK(getLine(rh, fp, path, "#", line));
		CHECK(!strcmp(line, "next\n"), "then the next line: \"%s\"", line);
		fclose(fp);
		remove(path);
		strcpy(path, "test_longlines_XXXXXX");
		fp = openText(path, e511);
		expectLong(getLine(rh, fp, path, "#", line), "getLine", path, 1, nopen + 1,
				   "511 characters and CRLF");
		fclose(fp);
		remove(path);
		free(e510);
		free(e511);

		strcpy(path, "test_longlines_XXXXXX");
		{
			int        fd    = mkstemp(path);
			const char nul[] = "ab\0cd\nnext\n";

			CHECK(fd >= 0 && write(fd, nul, sizeof(nul) - 1) == (ssize_t) sizeof(nul) - 1, "%s", "write");
			close(fd);
		}
		fp = fopen(path, "r");
		CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
		CHECK(length == 2 && !strcmp(line, "ab"), "a NUL ends the line for the caller: \"%s\" (%d)", line, length);
		CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
		CHECK(!strcmp(line, "next\n"), "the next line follows: \"%s\"", line);
		fclose(fp);
		remove(path);
	}

	/* --- The end of the file that getLine must not reach names the file -- */

	strcpy(path, "test_longlines_XXXXXX");
	fp = openText(path, "only\n");
	CHECK_OK(getLine(rh, fp, path, "#", line));
	CHECK(getLine(rh, fp, path, "#", line) == RH_E_DATA && rh->error.message &&
			  strstr(rh->error.message, path) && strstr(rh->error.message, "Reached end of input file"),
		  "getLine at the end of the file names it: %s", rh->error.message);
	ClearError(rh);
	fclose(fp);
	remove(path);

	free(c600);
	free(d600);
	free(d511);
	free(d512);
	free(text);
	free(tail511);
	free(tail512);
}

/* --- Every reader with a line of 600 characters -- ---------------- */

#define LONG600 600

static void testReaders(void)
{
	char  path[] = "test_longlines_XXXXXX", zero[] = "test_longlines_XXXXXX", *text = (char *) malloc(8000), *x600 = spread('x', LONG600, "");
	int   nopen = openFds();
	FILE *fp;

	writeFile(zero, "0\n");

	/* --- The keyword file: a long value on line 2 -- --------------- */

	snprintf(text, 8000, "NRAYS = 3\nATMOS_FILE = %s\nI_SUM = 0\n", x600);
	writeFile(path, text);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	expectLong(readInputKeywords(rh, &keywords), "getLine", path, 2, nopen, "keyword file, a value of 600 characters");
	remove(path);

	/* --- A comment tail of 600 characters on a line of its own is
		   skipped (and the keywords around it are read) -- ---------- */

	strcpy(path, "test_longlines_XXXXXX");
	snprintf(text, 8000, "NRAYS = 3\n# %s\nNO_SUCH_KEYWORD = 1\n", x600);
	writeFile(path, text);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	{
		rh_status st = readInputKeywords(rh, &keywords);

		CHECK(!(Failed(rh) && rh->error.message && strstr(rh->error.message, "longer than")),
			  "keyword file, a comment of 600 characters is not an error: %s",
			  rh->error.message ? rh->error.message : "(none)");
		(void) st;
		ClearError(rh);
	}
	remove(path);

	/* --- The list files: atoms.input, molecules.input and the Kurucz
		   list -- --------------------------------------------------- */

	strcpy(path, "test_longlines_XXXXXX");
	snprintf(text, 8000, "1\n%s ACTIVE LTE_POPULATIONS\n", x600);
	writeFile(path, text);
	strcpy(rh->options->input.atoms_input, path);
	strcpy(rh->options->input.molecules_input, zero);
	strcpy(rh->options->input.KuruczData, "none");
	expectLong(readSpeciesLists(rh), "getLine", path, 2, nopen, "atoms.input, a line of 600 characters");
	remove(path);

	strcpy(path, "test_longlines_XXXXXX");
	snprintf(text, 8000, "1\n%s PASSIVE LTE_POPULATIONS\n", x600);
	writeFile(path, text);
	strcpy(rh->options->input.atoms_input, zero);
	strcpy(rh->options->input.molecules_input, path);
	expectLong(readSpeciesLists(rh), "getLine", path, 2, nopen, "molecules.input, a line of 600 characters");
	remove(path);

	strcpy(path, "test_longlines_XXXXXX");
	snprintf(text, 8000, "a.kur\n%s\n", x600);
	writeFile(path, text);
	strcpy(rh->options->input.atoms_input, zero);
	strcpy(rh->options->input.molecules_input, zero);
	strcpy(rh->options->input.KuruczData, path);
	expectLong(readSpeciesLists(rh), "getLine", path, 2, nopen, "Kurucz list, a line of 600 characters");
	remove(path);
	strcpy(rh->options->input.KuruczData, "none");
	optionsFree(rh->options);

	/* --- ray.input (in the working directory) -- ------------------- */

	snprintf(text, 8000, "# ray\n%s\n", x600);
	if ((fp = fopen("ray.input", "w")) != NULL) {
		fputs(text, fp);
		fclose(fp);
		rh->model->topology = ONE_D_PLANE;
		expectLong(readRayInput(rh), "getLine", "ray.input", 2, nopen, "ray.input, a line of 600 characters");
		remove("ray.input");
	} else
		CHECK(0, "%s", "cannot write ray.input");

	/* --- Atom files: a long line in the levels, and in the collision
		   section (the first line of it is the 14th, after the header) -- */

	{
		ParsedAtom pa;

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 8000, "H\n2 0 0 0\n     0.000   2.00 'H I 1S 2SE          ' 0\n%s\n", x600);
		writeFile(path, text);
		expectLong(parseAtomFile(rh, path, FALSE, &pa), "getLine", path, 4, nopen, "atom file, a long level line");
		remove(path);

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 8000,
				 "H\n2 0 0 0\n     0.000   2.00 'H I 1S 2SE          ' 0\n109678.764   1.00 'H II                ' 1\n"
				 "TEMP 2 5000. 10000.\nCE 1 0 1e-16 2e-16\n%s\nEND\n",
				 x600);
		writeFile(path, text);
		expectLong(parseAtomFile(rh, path, TRUE, &pa), "getLine", path, 7, nopen, "atom file, a long collision line");
		remove(path);

		/* --- A comment tail longer than the line in an atom file is skipped -- */

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 8000,
				 "# %s\nH\n2 0 0 0\n# %s\n     0.000   2.00 'H I 1S 2SE          ' 0\n"
				 "109678.764   1.00 'H II                ' 1\n",
				 x600, x600);
		writeFile(path, text);
		CHECK_OK(parseAtomFile(rh, path, FALSE, &pa));
		CHECK(pa.file.present && pa.Nlevel == 2, "%s", "atom file with comments of 600 characters parses");
		freeParsedAtom(rh, &pa);
		remove(path);
	}

	/* --- Molecule files and line lists -- -------------------------- */

	{
		ParsedMolecule pm;
		ParsedMolLines pl;

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 8000, "H2\n0\n2H\n4.478\nKURUCZ_85\n1.0E+3 9.0E+3\n1 0.5\n1 -46.0\n%s\n", x600);
		writeFile(path, text);
		expectLong(parseMoleculeFile(rh, path, &pm), "getLine", path, 9, nopen, "molecule file, a long line list name");
		remove(path);

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 8000, "1 VIBRATION_ROTATION GOORVITCH94\n11 4.0\n%s\n", x600);
		writeFile(path, text);
		expectLong(parseMolecularLines(rh, path, &pl), "getLine", path, 3, nopen, "line list, a long line");
		remove(path);
	}

	/* --- The abundance file and the opacity fudge file -- ---------- */

	{
		AbundTable ab;
		FudgeTable ft;

		memset(&ab, 0, sizeof(ab));
		memset(&ft, 0, sizeof(ft));
		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 8000, "H 12.00\n%s 3.0\n", x600);
		writeFile(path, text);
		expectLong(readAbundTable(rh, path, &ab), "getLine", path, 2, nopen, "abundance file, a long line");
		CHECK(ab.N == 0 && ab.entry == NULL, "%s", "abundance file with a long line: nothing kept");
		remove(path);

		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 8000, "2\n500.0 0.0 0.0 0.0\n%s\n", x600);
		writeFile(path, text);
		expectLong(readFudgeTable(rh, path, &ft), "getLine", path, 3, nopen, "fudge file, a long line");
		CHECK(!ft.file.present && ft.fudge == NULL, "%s", "fudge file with a long line: not present");
		remove(path);
	}

	/* --- The 1-D atmosphere: a long line in the depth points -- ----- */

	{
		AtmosReader ctx;
		Atmos1DData d;

		atmosReaderInit(&ctx);
		strcpy(path, "test_longlines_XXXXXX");
		snprintf(text, 8000, "TEST\nMass\n4.44\n2\n-4.0 9000.0 1.0e10 0.0 1.0\n%s\n", x600);
		writeFile(path, text);
		snprintf(rh->options->input.atmos_input, sizeof(rh->options->input.atmos_input), "%s", path);
		expectLong(parseAtmos1D(rh, &ctx, &d), "getLine", path, 6, nopen, "1-D atmosphere, a long depth line");
		remove(path);
		atmosReaderClose(&ctx);
	}

	remove(zero);
	free(text);
	free(x600);
}

int main(void)
{
	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;

	testGetLine();
	testReaders();
	optionsFree(rh->options);

	return check_summary("test_longlines");
}
