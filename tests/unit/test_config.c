/* ------- file: -------------------------- test_config.c -----------

	   The error paths of the configuration code (Q-56), in the process,
	   so that LeakSanitizer also checks that a failure closes and frees
	   what it holds:

	   -- getLine fails with RH_E_DATA at the end of the file (after
		  skipping comments and blank lines, as getLineOrEOF does, which
		  returns EOF there); checkNread fails when too few items were
		  read;
	   -- a keyword setter with a value outside its set returns
		  RH_E_INPUT (SOLVER, ANGLE_SET, S_INTERPOLATION), and a valid
		  one RH_OK with the value stored;
	   -- readInput and the options object: a line without a value, a
		  required keyword not set, a value its setter rejects and one
		  that does not fit return RH_E_INPUT;
	   -- readInput: a keyword file that cannot be opened returns
		  RH_E_DATA; one with the required keywords and an invalid
		  value returns the setter's RH_E_INPUT, one with a value that
		  a check of readInput rejects (NG_ORDER < 0) that of
		  readInput (and the file is closed).
	   --                                              -------------- */

#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "options.h"
#include "error.h"
#include "check.h"
#include "state.h"

/* --- A temporary file with the given text; its name in path -- ---- */

static FILE *tempFile(char *path, const char *text)
{
	int   fd = mkstemp(path);
	FILE *fp = (fd >= 0) ? fdopen(fd, "w+") : NULL;

	CHECK(fp != NULL, "cannot write %s", path);
	if (fp == NULL) return NULL;
	fputs(text, fp);
	rewind(fp);
	return fp;
}

/* --- The recorded error is code from routine; clears it -- --------- */

static void expectError(rh_status got, rh_status code, const char *routine,
						const char *what)
{
	CHECK(got == code && Failed(rh) && rh->error.code == code,
		  "%s: status %d, recorded %d, want %d", what, (int) got,
		  (int) rh->error.code, (int) code);
	CHECK(!strcmp(rh->error.routine, routine), "%s: routine %s, want %s", what,
		  rh->error.routine, routine);
	ClearError(rh);
}

static void testGetLine(void)
{
	char  path[] = "test_config_XXXXXX", line[MAX_LINE_SIZE];
	FILE *fp     = tempFile(path, "# comment\n\n   \nfirst line\n#\n");
	int   length = 0;

	if (fp == NULL) return;

	CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
	CHECK(length == (int) strlen("first line\n") && !strcmp(line, "first line\n"),
		  "getLineOrEOF: read \"%s\"", line);
	CHECK_OK(getLineOrEOF(rh, fp, path, "#", line, &length));
	CHECK(length == EOF, "getLineOrEOF: no EOF at the end");
	expectError(getLine(rh, fp, path, "#", line), RH_E_DATA, "getLine", "getLine at the end");
	rewind(fp);
	CHECK_OK(getLine(rh, fp, path, "#", line));
	CHECK(!strcmp(line, "first line\n"), "getLine: read \"%s\"", line);
	fclose(fp);
	remove(path);

	expectError(checkNread(rh, 3, 4, "readSomething", 7), RH_E_DATA, "readSomething",
				"checkNread, 3 of 4");
	CHECK_OK(checkNread(rh, 4, 4, "readSomething", 7));
}

static void testSetters(void)
{
	enum solver_type solver = SOLVER_NG;
	enum S_interpol  interpolation;
	AngleSet         angleSet;

	expectError(setsolver(rh, "NEWTON", &solver), RH_E_INPUT, "setsolver", "SOLVER = NEWTON");
	CHECK(solver == SOLVER_NG, "SOLVER changed by a rejected value");
	CHECK_OK(setsolver(rh, "NEWTON_KRYLOV", &solver));
	CHECK(solver == SOLVER_NEWTON_KRYLOV, "SOLVER = NEWTON_KRYLOV not stored");

	expectError(setAngleSet(rh, "SET_GL_0X4", &angleSet), RH_E_INPUT, "setAngleSet",
				"ANGLE_SET = SET_GL_0X4");
	expectError(setAngleSet(rh, "SET_C4", &angleSet), RH_E_INPUT, "setAngleSet",
				"ANGLE_SET = SET_C4");
	CHECK_OK(setAngleSet(rh, "SET_GL_2X3", &angleSet));
	CHECK(angleSet.set == SET_GL && angleSet.Ninclination == 2 && angleSet.Nazimuth == 3,
		  "ANGLE_SET = SET_GL_2X3 not stored");

	expectError(set_S_Interpolation(rh, "S_PARABOLIC", &interpolation), RH_E_INPUT,
				"set_S_Interpolation", "S_INTERPOLATION = S_PARABOLIC");
	CHECK_OK(set_S_Interpolation(rh, "S_BEZIER3", &interpolation));
	CHECK(interpolation == S_BEZIER3, "S_INTERPOLATION = S_BEZIER3 not stored");
}

/* --- The keywords that readInput requires, and NRAYS in 1-D -- ---- */

/* --- The list files that readInput reads after the keywords (Q-72 b1,
	   readSpeciesLists): one with count 0, written by main -- ------ */

#define ZERO_LIST "test_config_zero.list"

#define REQUIRED                                                               \
	"ATMOS_FILE = a\nABUND_FILE = b\nATOMS_FILE = " ZERO_LIST "\n"             \
	"MOLECULES_FILE = " ZERO_LIST "\nI_SUM = 0\nN_MAX_ITER = 10\nJ_FILE = J\n" \
	"BACKGROUND_FILE = bg\nSTARTING_J = NEW_J\n"                               \
	"KURUCZ_PF_DATA = pf\nVMICRO_CHAR = 2.0\nNRAYS = 3\n"

/* --- The keyword file's lines (readInput) and the options object
	   (optionsSet, optionsFinish, Q-71) -- -------------------------- */

static void testReadValues(void)
{
	char  path[32];
	FILE *fp;

	/* --- A line without a value --                    -------------- */

	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, "NRAYS\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", path);
	expectError(readInput(rh), RH_E_INPUT, "readValues", "readInput, a line without a value");
	remove(path);

	/* --- A required keyword not set --                -------------- */

	optionsInit(rh);
	CHECK_OK(optionsSet(rh, "SOLVER", "ANDERSON"));
	expectError(optionsFinish(rh), RH_E_INPUT, "readValues",
				"optionsFinish, a required keyword not set");

	/* --- A value its setter rejects --                -------------- */

	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, REQUIRED "SOLVER = FOO\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", path);
	expectError(readInput(rh), RH_E_INPUT, "setsolver", "readInput, SOLVER = FOO");
	remove(path);

	/* --- A commented-out line is not read --          -------------- */

	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, REQUIRED "ITER_LIMIT = 1.0E-3\n# SOLVER = FOO\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", path);
	CHECK_OK(readInput(rh));
	CHECK(rh->model->rays.Nrays == 3 && rh->options->input.solver == SOLVER_ANDERSON,
		  "readInput: NRAYS = %d, SOLVER = %d", rh->model->rays.Nrays,
		  (int) rh->options->input.solver);
	remove(path);

	/* --- optionsSet: an unknown keyword is a warning, a value that does
		   not fit an error --                          -------------- */

	{
		char longValue[MAX_VALUE_LENGTH + 8];

		optionsInit(rh);
		CHECK_OK(optionsSet(rh, "NO_SUCH_KEYWORD", "1"));
		memset(longValue, 'x', sizeof(longValue) - 1);
		longValue[sizeof(longValue) - 1] = '\0';
		expectError(optionsSet(rh, "ATMOS_FILE", longValue), RH_E_INPUT, "optionsSet",
					"optionsSet, a value too long");
	}
}

static void testReadInput(void)
{
	char  path[] = "test_config_XXXXXX", path2[] = "test_config_XXXXXX";
	FILE *fp;

	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s",
			 "/nonexistent/keyword.input");
	expectError(readInput(rh), RH_E_DATA, "readInput", "readInput, missing keyword file");

	if ((fp = tempFile(path, REQUIRED "S_INTERPOLATION = S_PARABOLIC\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", path);
	expectError(readInput(rh), RH_E_INPUT, "set_S_Interpolation",
				"readInput, S_INTERPOLATION = S_PARABOLIC");
	remove(path);

	if ((fp = tempFile(path2, REQUIRED "NG_ORDER = -1\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", path2);
	CHECK(readInput(rh) == RH_E_INPUT && rh->error.message &&
			  strstr(rh->error.message, "NG_ORDER") != NULL,
		  "readInput, NG_ORDER = -1: %s", rh->error.message ? rh->error.message : "no error");
	expectError(RH_E_INPUT, RH_E_INPUT, "readInput", "readInput, NG_ORDER = -1");
	remove(path2);
}

/* --- readInput reads the list files the keywords name into the lists
	   of the options (Q-72 b1), and --show-keywords does not -- ----- */

static void testLists(void)
{
	char  list[] = "test_config_XXXXXX", kw[] = "test_config_XXXXXX", text[512];
	FILE *fp;

	if ((fp = tempFile(list, "1\nH.atom PASSIVE LTE_POPULATIONS\n")) == NULL) return;
	fclose(fp);
	snprintf(text, sizeof(text), "%sATOMS_FILE = %s\nITER_LIMIT = 1.0E-3\n", REQUIRED, list);
	if ((fp = tempFile(kw, text)) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", kw);
	CHECK_OK(readInput(rh));
	CHECK(rh->options->atoms.count == 1 && !strcmp(rh->options->atoms.entry[0].file, "H.atom") &&
			  !rh->options->atoms.entry[0].active && rh->options->molecules.count == 0,
		  "readInput: atoms.input not in the options (%d atoms)", rh->options->atoms.count);
	rh->commandline.showkeywords = TRUE;
	CHECK_OK(readInput(rh));
	rh->commandline.showkeywords = FALSE;
	CHECK(rh->options->atoms.count == 0 && rh->options->atoms.entry == NULL,
		  "--show-keywords read the list files");
	optionsFree(rh->options);
	remove(list);
	remove(kw);
	ClearError(rh);
}

/* --- The options object: the length limit of a value (159 characters
	   fit, 160 do not), a second optionsInit/readInput on the same rh
	   starts afresh, and the table points into this rh -- --------- */

static const Keyword *findKeyword(const char *name)
{
	int n;

	for (n = 0; n < rh->options->Nkeyword; n++)
		if (!strcmp(rh->options->keyword[n].keyword, name)) return &rh->options->keyword[n];
	return NULL;
}

static void testOptionsObject(void)
{
	char           value[MAX_VALUE_LENGTH + 1], path[] = "test_config_XXXXXX";
	const Keyword *k;
	FILE          *fp;

	optionsInit(rh);
	memset(value, 'x', MAX_VALUE_LENGTH);
	value[MAX_VALUE_LENGTH - 1] = '\0';
	CHECK_OK(optionsSet(rh, "ATMOS_FILE", value));
	CHECK(strlen(findKeyword("ATMOS_FILE")->value) == MAX_VALUE_LENGTH - 1,
		  "optionsSet: a value of %d characters is not stored whole", MAX_VALUE_LENGTH - 1);
	value[MAX_VALUE_LENGTH - 1] = 'x';
	value[MAX_VALUE_LENGTH]     = '\0';
	expectError(optionsSet(rh, "ATMOS_FILE", value), RH_E_INPUT, "optionsSet",
				"optionsSet, a value of 160 characters");

	/* --- A second optionsInit resets the flags and the values -- --- */

	CHECK(findKeyword("ATMOS_FILE")->set, "ATMOS_FILE not set after optionsSet");
	CHECK_OK(optionsSet(rh, "SOLVER", "NG"));
	optionsInit(rh);
	CHECK(!findKeyword("ATMOS_FILE")->set && findKeyword("ATMOS_FILE")->value[0] == '\0' &&
			  !findKeyword("SOLVER")->set && !strcmp(findKeyword("SOLVER")->value, "ANDERSON"),
		  "optionsInit does not reset the table");

	/* --- Likewise readInput on the same rh: the keyword that the first
		   file set is unset in the second --               ------- */

	if ((fp = tempFile(path, REQUIRED "ITER_LIMIT = 1.0E-3\nN_MAX_SCATTER = 7\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", path);
	CHECK_OK(readInput(rh));
	CHECK(findKeyword("N_MAX_SCATTER")->set, "N_MAX_SCATTER not set by the first file");
	CHECK_OK(readInput(rh));
	CHECK(findKeyword("N_MAX_SCATTER")->set, "N_MAX_SCATTER not set by the second read of the same file");
	remove(path);
	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, REQUIRED "ITER_LIMIT = 1.0E-3\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", path);
	CHECK_OK(readInput(rh));
	CHECK(!findKeyword("N_MAX_SCATTER")->set && !strcmp(findKeyword("N_MAX_SCATTER")->value, "5"),
		  "readInput: N_MAX_SCATTER of the first file is left in the second");
	remove(path);

	/* --- The targets are offsets into the options -- ---------------- */

	k = findKeyword("ITER_LIMIT");
	CHECK(k != NULL && k->offset == offsetof(Options, input.iterLimit) &&
			  keywordTarget(rh->options, k) == &rh->options->input.iterLimit,
		  "ITER_LIMIT does not point into the options");
	k = findKeyword("ATMOS_FILE");
	CHECK(k != NULL && k->offset == offsetof(Options, input.atmos_input) &&
			  keywordTarget(rh->options, k) == rh->options->input.atmos_input,
		  "ATMOS_FILE does not point into the options");
	k = findKeyword("N_THREADS");
	CHECK(k != NULL && keywordTarget(rh->options, k) == &rh->options->input.Nthreads,
		  "N_THREADS does not point into the options");
	k = findKeyword("PRINT_CPU");
	CHECK(k != NULL, "PRINT_CPU is not a keyword (it stays, as a no-op that warns, Q-79)");

	/* --- optionsCopy is a deep copy that is valid where it lies (Q-85) --- */

	{
		Options *copy = (Options *) calloc(1, sizeof(Options));
		int      n;

		rh->options->atoms.count         = 1;
		rh->options->atoms.entry         = (SpeciesEntry *) calloc(1, sizeof(SpeciesEntry));
		rh->options->atoms.entry[0].file = strdup("H.atom");
		optionsCopy(copy, rh->options);
		CHECK(copy->finished && copy->Nkeyword == rh->options->Nkeyword &&
				  copy->input.iterLimit == rh->options->input.iterLimit,
			  "optionsCopy: the values are not those of the source");
		CHECK(copy->atoms.count == 1 && copy->atoms.entry != rh->options->atoms.entry &&
				  copy->atoms.entry[0].file != rh->options->atoms.entry[0].file &&
				  !strcmp(copy->atoms.entry[0].file, "H.atom"),
			  "optionsCopy: the species list is not a deep copy");
		for (n = 0; n < copy->Nkeyword; n++)
			CHECK(keywordTarget(copy, &copy->keyword[n]) != keywordTarget(rh->options, &rh->options->keyword[n]),
				  "optionsCopy: the target of %s is the source's", copy->keyword[n].keyword);
		optionsFree(copy);
		free(copy);
		optionsFree(rh->options);
	}
	ClearError(rh);
}

/* --- --show-keywords: readInput prints the keyword table to stderr and
	   returns RH_OK; the program ends after it (Q-60: it used to end
	   the process inside readInput) --               -------------- */

static void testShowKeywords(void)
{
	char      path[] = "test_config_XXXXXX", text[4096] = "";
	FILE     *fp, *capture;
	int       saved;
	size_t    n;
	rh_status status;

	if ((fp = tempFile(path, REQUIRED "ITER_LIMIT = 1.0E-3\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.keyword_input, sizeof(rh->commandline.keyword_input), "%s", path);
	if ((capture = tmpfile()) == NULL) {
		CHECK(0, "no temporary file for stderr");
		remove(path);
		return;
	}
	fflush(stderr);
	saved = dup(STDERR_FILENO);
	dup2(fileno(capture), STDERR_FILENO);

	rh->commandline.showkeywords = TRUE;
	status                       = readInput(rh);
	rh->commandline.showkeywords = FALSE;

	fflush(stderr);
	dup2(saved, STDERR_FILENO);
	close(saved);
	rewind(capture);
	n       = fread(text, 1, sizeof(text) - 1, capture);
	text[n] = '\0';
	fclose(capture);
	remove(path);

	CHECK(status == RH_OK && !Failed(rh), "--show-keywords: readInput returned %d (%s: %s)", (int) status,
		  rh->error.routine ? rh->error.routine : "", rh->error.message ? rh->error.message : "");
	CHECK(strstr(text, "KEYWORD") && strstr(text, "ATMOS_FILE") && strstr(text, "(KEYWORD_REQUIRED)"),
		  "--show-keywords: no keyword table on stderr:\n%s", text);
	ClearError(rh);
}

/* --- A state that no reader set up runs serially: rhStateCreate gives one
	   thread, not zero (Q-79 b: nspect % Nthreads in fillgamma.c and
	   opacity.c divided by zero) -- ------------------------------------ */

static void testFreshThreads(void)
{
	RHState *fresh = rhStateCreate(ONE_D_PLANE, NULL, NULL);

	CHECK(fresh->run.Nthreads == 1, "rhStateCreate: Nthreads is %d", fresh->run.Nthreads);
	rhStateDestroy(fresh);
	CHECK(rh->run.Nthreads >= 0, "the test state has a thread count");
}

int main(void)
{
	testFreshThreads();
	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;

	{
		FILE *fp = fopen(ZERO_LIST, "w");

		CHECK(fp != NULL, "cannot write " ZERO_LIST);
		if (fp != NULL) {
			fputs("0\n", fp);
			fclose(fp);
		}
	}
	testGetLine();
	testSetters();
	testReadValues();
	testReadInput();
	testOptionsObject();
	testLists();
	testShowKeywords();
	optionsFree(rh->options);
	remove(ZERO_LIST);

	return check_summary("test_config");
}
