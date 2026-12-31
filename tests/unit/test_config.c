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
		  readInput (and the file is closed);
	   -- the defaults of optionsInit, which are code (F-24, Q-162: the
		  TOML reader runs no setter), are what the setters make of the
		  default strings of the keyword table; the targets of the keys
		  (tomlkeys.c) have the size their type says;
	   -- optionsDerive: formal_solution.source is "bezier2_path"
		  (derived) in 2-D and 3-D when not set, "bezier3" in 1-D and
		  the sphere, and a value given wins (N-94).
	   --                                              -------------- */

#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <fcntl.h>
#include <signal.h>
#include <sys/wait.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "options.h"
#include "readkeywords.h"
#include "legacykeywords.h"
#include "error.h"
#include "check.h"
#include "state.h"
#include "tomlkeys.h"

/* --- The keyword table of the keyword reader (rh-convert's, F-24 Q-163) -- */

static LegacyKeywords lk;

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

/* --- solverTomlName (the banner) is the TOML value of solver.method (Q-168) -- */

static void testSolverTomlName(void)
{
	int s;

	for (s = SOLVER_NG; s <= SOLVER_NEWTON_KRYLOV; s++) {
		const EnumVal *e = tomlEnumByCode(&tomlKeys[KEY_SOLVER_METHOD], s);

		CHECK(e != NULL && !strcmp(solverTomlName((enum solver_type) s), e->toml),
			  "solverTomlName(%d) is not the TOML value of solver.method", s);
	}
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
	   (legacySet, legacyFinish, Q-71) -- ---------------------------- */

static void testReadValues(void)
{
	char  path[32];
	FILE *fp;

	/* --- A line without a value --                    -------------- */

	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, "NRAYS\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	expectError(readInputKeywords(rh, &lk), RH_E_INPUT, "readValues", "readInput, a line without a value");
	remove(path);

	/* --- A required keyword not set --                -------------- */

	optionsInit(rh);
	legacyKeywordsInit(&lk);
	CHECK_OK(legacySet(rh, &lk, "SOLVER", "ANDERSON"));
	expectError(legacyFinish(rh, &lk), RH_E_INPUT, "readValues",
				"legacyFinish, a required keyword not set");

	/* --- A value its setter rejects --                -------------- */

	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, REQUIRED "SOLVER = FOO\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	expectError(readInputKeywords(rh, &lk), RH_E_INPUT, "setsolver", "readInput, SOLVER = FOO");
	remove(path);

	/* --- A LAMBDA_REF that is NaN passed the test for a value that is
		   not positive, and a model with no other wavelength then had
		   one at 0 (B-93) --                           -------------- */

	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, REQUIRED "LAMBDA_REF = nan\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	CHECK(readInputKeywords(rh, &lk) == RH_E_INPUT && rh->error.message != NULL && strstr(rh->error.message, "LAMBDA_REF") != NULL,
		  "readInput, LAMBDA_REF = nan: status or message wrong (\"%s\")",
		  rh->error.message ? rh->error.message : "");
	expectError(RH_E_INPUT, RH_E_INPUT, "readInput", "readInput, LAMBDA_REF = nan");
	remove(path);

	/* --- A commented-out line is not read --          -------------- */

	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, REQUIRED "ITER_LIMIT = 1.0E-3\n# SOLVER = FOO\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	CHECK_OK(readInputKeywords(rh, &lk));
	CHECK(rh->model->rays.Nrays == 3 && rh->options->input.solver == SOLVER_ANDERSON,
		  "readInput: NRAYS = %d, SOLVER = %d", rh->model->rays.Nrays,
		  (int) rh->options->input.solver);
	remove(path);

	/* --- legacySet: an unknown keyword is a warning, a value that does
		   not fit an error --                          -------------- */

	{
		char longValue[MAX_VALUE_LENGTH + 8];

		optionsInit(rh);
		legacyKeywordsInit(&lk);
		CHECK_OK(legacySet(rh, &lk, "NO_SUCH_KEYWORD", "1"));
		memset(longValue, 'x', sizeof(longValue) - 1);
		longValue[sizeof(longValue) - 1] = '\0';
		expectError(legacySet(rh, &lk, "ATMOS_FILE", longValue), RH_E_INPUT, "optionsSet",
					"legacySet, a value too long");
	}
}

static void testReadInput(void)
{
	char  path[] = "test_config_XXXXXX", path2[] = "test_config_XXXXXX";
	FILE *fp;

	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s",
			 "/nonexistent/keyword.input");
	expectError(readInputKeywords(rh, &lk), RH_E_DATA, "readInput", "readInput, missing keyword file");

	if ((fp = tempFile(path, REQUIRED "S_INTERPOLATION = S_PARABOLIC\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	expectError(readInputKeywords(rh, &lk), RH_E_INPUT, "set_S_Interpolation",
				"readInput, S_INTERPOLATION = S_PARABOLIC");
	remove(path);

	if ((fp = tempFile(path2, REQUIRED "NG_ORDER = -1\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path2);
	CHECK(readInputKeywords(rh, &lk) == RH_E_INPUT && rh->error.message &&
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
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", kw);
	CHECK_OK(readInputKeywords(rh, &lk));
	CHECK(rh->options->atoms.count == 1 && !strcmp(rh->options->atoms.entry[0].file, "H.atom") &&
			  !rh->options->atoms.entry[0].active && rh->options->molecules.count == 0,
		  "readInput: atoms.input not in the options (%d atoms)", rh->options->atoms.count);
	rh->commandline.showkeywords = TRUE;
	CHECK_OK(readInputKeywords(rh, &lk));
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
	return legacyFind(&lk, name);
}

/* --- optionsCopy (Q-85): a source that owns everything a copy must
	   copy; the copy is deep (every pointer differs, the contents are
	   equal), patching it leaves the source alone, and freeing both is clean (ASan) -- */

static void fillSpecies(SpeciesList *l, const char *base, int Nentry)
{
	int n;

	l->count = Nentry;
	l->entry = (SpeciesEntry *) calloc((size_t) Nentry, sizeof(SpeciesEntry));
	for (n = 0; n < Nentry; n++) {
		char          buf[64];
		SpeciesEntry *e = &l->entry[n];

		snprintf(buf, sizeof(buf), "%s%d.atom", base, n);
		e->file = strdup(buf);
		snprintf(buf, sizeof(buf), "%s%d.pops", base, n);
		e->populations_file = strdup(buf);
		snprintf(buf, sizeof(buf), "%s%d.rates", base, n);
		e->radrate_file = strdup(buf);
		e->active       = (n == 0);
		e->initial      = OLD_POPULATIONS;
	}
}

static int *makeIndices(int N, int first)
{
	int *w = (int *) malloc((size_t) N * sizeof(int)), n;

	for (n = 0; n < N; n++) w[n] = first + n;
	return w;
}

static void freeSource(Options *src)
{
	optionsFree(src);
	free(src);
}

static bool_t sameText(const char *a, const char *b)
{
	return a != NULL && b != NULL && a != b && !strcmp(a, b);
}

static bool_t sameSpecies(const SpeciesList *c, const SpeciesList *s)
{
	int n;

	if (c->count != s->count || c->entry == s->entry) return FALSE;
	for (n = 0; n < s->count; n++) {
		const SpeciesEntry *ce = &c->entry[n], *se = &s->entry[n];

		if (!sameText(ce->file, se->file) || !sameText(ce->populations_file, se->populations_file) ||
			!sameText(ce->radrate_file, se->radrate_file) || ce->active != se->active || ce->initial != se->initial)
			return FALSE;
	}
	return TRUE;
}

static bool_t sameRays(const Options *c, const Options *s)
{
	int n;

	if (c->ray.wave_index == s->ray.wave_index || c->ray.Nspect != s->ray.Nspect ||
		memcmp(c->ray.wave_index, s->ray.wave_index, (size_t) s->ray.Nspect * sizeof(int)))
		return FALSE;
	if (c->outputRays.count != s->outputRays.count || c->outputRays.entry == s->outputRays.entry) return FALSE;
	for (n = 0; n < s->outputRays.count; n++) {
		const RayOptions *cr = &c->outputRays.entry[n], *sr = &s->outputRays.entry[n];

		if (cr->wave_index == sr->wave_index || cr->Nspect != sr->Nspect ||
			memcmp(cr->wave_index, sr->wave_index, (size_t) sr->Nspect * sizeof(int)))
			return FALSE;
	}
	return TRUE;
}

static bool_t sameKurucz(const Options *c, const Options *s)
{
	int n;

	if (c->kurucz.count != s->kurucz.count || c->kurucz.file == s->kurucz.file || c->kurucz.line == s->kurucz.line)
		return FALSE;
	for (n = 0; n < s->kurucz.count; n++)
		if (!sameText(c->kurucz.file[n], s->kurucz.file[n]) || !sameText(c->kurucz.line[n], s->kurucz.line[n])) return FALSE;
	return TRUE;
}

static void testOptionsCopy(void)
{
	Options *src  = (Options *) calloc(1, sizeof(Options));
	Options *copy = (Options *) calloc(1, sizeof(Options));
	int      n;

	*src = *rh->options;                        /* the finished options as readInput left them */
	memset(&src->atoms, 0, sizeof(src->atoms)); /* the lists are the source's own, not rh's */
	memset(&src->molecules, 0, sizeof(src->molecules));
	memset(&src->kurucz, 0, sizeof(src->kurucz));
	memset(&src->outputRays, 0, sizeof(src->outputRays));
	src->ray.wave_index = NULL;
	fillSpecies(&src->atoms, "A", 2);
	fillSpecies(&src->molecules, "M", 2);
	src->kurucz.named     = TRUE;
	src->kurucz.count     = 2;
	src->kurucz.file      = (char **) calloc(2, sizeof(char *));
	src->kurucz.line      = (char **) calloc(2, sizeof(char *));
	src->kurucz.file[0]   = strdup("lines1.kur");
	src->kurucz.file[1]   = strdup("lines2.kur");
	src->kurucz.line[0]   = strdup(" lines1.kur  ! first\n");
	src->kurucz.line[1]   = strdup(" lines2.kur  ! second\n");
	src->ray.Nspect       = 3;
	src->ray.wave_index   = makeIndices(3, 5);
	src->outputRays.count = 2;
	src->outputRays.entry = (RayOptions *) calloc(2, sizeof(RayOptions));
	for (n = 0; n < 2; n++) {
		src->outputRays.entry[n].Nspect     = 2 + n;
		src->outputRays.entry[n].wave_index = makeIndices(2 + n, 10 * n);
		src->outputRays.entry[n].muz        = 0.5 + 0.25 * n;
	}
	CHECK(src->finished, "the source of the optionsCopy test is not finished");

	/* --- The deep copy -- ------------------------------------------- */

	CHECK_OK(optionsCopy(rh, copy, src));
	CHECK(copy->finished && copy->input.iterLimit == src->input.iterLimit &&
			  copy->outputRays.entry[1].muz == src->outputRays.entry[1].muz,
		  "optionsCopy: the values are not those of the source");
	CHECK(sameSpecies(&copy->atoms, &src->atoms), "optionsCopy: the atoms are not a deep copy");
	CHECK(sameSpecies(&copy->molecules, &src->molecules), "optionsCopy: the molecules are not a deep copy");
	CHECK(sameKurucz(copy, src), "optionsCopy: the Kurucz list is not a deep copy");
	CHECK(sameRays(copy, src), "optionsCopy: the rays are not a deep copy");

	/* --- The keyword table holds offsets: the target of each keyword lies in either object -- */

	for (n = 0; n < lk.Nkeyword; n++) {
		const char *tc = (const char *) keywordTarget(copy, &lk.keyword[n]);
		const char *ts = (const char *) keywordTarget(src, &lk.keyword[n]);

		CHECK(tc >= (const char *) copy && tc < (const char *) (copy + 1) && ts >= (const char *) src &&
				  ts < (const char *) (src + 1),
			  "optionsCopy: the target of %s is not inside its object", lk.keyword[n].keyword);
	}

	/* --- Patching the copy leaves the source alone -- --------------- */

	free(copy->atoms.entry[1].file);
	copy->atoms.entry[1].file = strdup("patched.atom");
	copy->ray.wave_index[1]   = 99;
	free(copy->outputRays.entry[0].wave_index);
	copy->outputRays.entry[0].wave_index = makeIndices(1, 77);
	copy->outputRays.entry[0].Nspect     = 1;
	free(copy->kurucz.file[1]);
	copy->kurucz.file[1] = strdup("patched.kur");
	copy->input.iterLimit += 1.0;
	CHECK(!strcmp(src->atoms.entry[1].file, "A1.atom") &&
			  src->ray.wave_index[1] == 6 && src->outputRays.entry[0].Nspect == 2 &&
			  src->outputRays.entry[0].wave_index[0] == 0 && !strcmp(src->kurucz.file[1], "lines2.kur") &&
			  src->input.iterLimit == rh->options->input.iterLimit,
		  "optionsCopy: patching the copy changed the source");
	optionsFree(copy);
	free(copy);
	copy = (Options *) calloc(1, sizeof(Options));

	/* --- A copy into an object that holds a list: that is freed first (LeakSanitizer) -- */

	CHECK_OK(optionsCopy(rh, copy, src));
	CHECK(sameSpecies(&copy->atoms, &src->atoms), "optionsCopy into a filled object: not a deep copy");

	/* --- Freeing the copy, then the source, is clean (the san build's unit tests check it) -- */

	optionsFree(copy);
	free(copy);
	freeSource(src);

	/* --- The order of the calls on an Options object (Q-87 a): optionsApply and optionsApplyState
		   on an unfinished one, and a second optionsFinish, are RH_E_STATE (they were RH_ASSERT) -- */

	rh->options->finished = FALSE;
	expectError(optionsApply(rh), RH_E_STATE, "optionsApply", "optionsApply on unfinished options");
	expectError(optionsApplyState(rh), RH_E_STATE, "optionsApplyState", "optionsApplyState on unfinished options");
	rh->options->finished = TRUE;
	CHECK_OK(optionsApplyState(rh));
	expectError(optionsFinish(rh), RH_E_STATE, "readInput", "a second optionsFinish");
	expectError(legacyFinish(rh, &lk), RH_E_STATE, "readInput", "a legacyFinish after optionsFinish");
}

static void testOptionsObject(void)
{
	char           value[MAX_VALUE_LENGTH + 1], path[] = "test_config_XXXXXX";
	const Keyword *k;
	FILE          *fp;

	optionsInit(rh);
	legacyKeywordsInit(&lk);
	memset(value, 'x', MAX_VALUE_LENGTH);
	value[MAX_VALUE_LENGTH - 1] = '\0';
	CHECK_OK(legacySet(rh, &lk, "ATMOS_FILE", value));
	CHECK(strlen(findKeyword("ATMOS_FILE")->value) == MAX_VALUE_LENGTH - 1,
		  "legacySet: a value of %d characters is not stored whole", MAX_VALUE_LENGTH - 1);
	value[MAX_VALUE_LENGTH - 1] = 'x';
	value[MAX_VALUE_LENGTH]     = '\0';
	expectError(legacySet(rh, &lk, "ATMOS_FILE", value), RH_E_INPUT, "optionsSet",
				"legacySet, a value of 160 characters");

	/* --- A second legacyKeywordsInit resets the flags and the values -- */

	CHECK(findKeyword("ATMOS_FILE")->set, "ATMOS_FILE not set after legacySet");
	CHECK_OK(legacySet(rh, &lk, "SOLVER", "NG"));
	legacyKeywordsInit(&lk);
	CHECK(!findKeyword("ATMOS_FILE")->set && findKeyword("ATMOS_FILE")->value[0] == '\0' &&
			  !findKeyword("SOLVER")->set && !strcmp(findKeyword("SOLVER")->value, "ANDERSON"),
		  "legacyKeywordsInit does not reset the table");

	/* --- Likewise readInput on the same rh: the keyword that the first
		   file set is unset in the second --               ------- */

	if ((fp = tempFile(path, REQUIRED "ITER_LIMIT = 1.0E-3\nN_MAX_SCATTER = 7\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	CHECK_OK(readInputKeywords(rh, &lk));
	CHECK(findKeyword("N_MAX_SCATTER")->set, "N_MAX_SCATTER not set by the first file");
	CHECK_OK(readInputKeywords(rh, &lk));
	CHECK(findKeyword("N_MAX_SCATTER")->set, "N_MAX_SCATTER not set by the second read of the same file");
	remove(path);
	strcpy(path, "test_config_XXXXXX");
	if ((fp = tempFile(path, REQUIRED "ITER_LIMIT = 1.0E-3\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	CHECK_OK(readInputKeywords(rh, &lk));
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

	testOptionsCopy();

	ClearError(rh);
}

/* --- --show-keywords: readInput prints the keyword table to stderr and
	   returns RH_OK; the program ends after it (Q-60: it used to end
	   the process inside readInput) --               -------------- */

/* --- The typed defaults against the setters, keyword by keyword: the
	   setter run on the default string of an optional keyword leaves the
	   options object as optionsInit made it, byte for byte -- --------- */

static void testTypedDefaults(void)
{
	Options *init = (Options *) malloc(sizeof(Options));
	Options *set  = (Options *) malloc(sizeof(Options));
	int      n, k;

	CHECK(init != NULL && set != NULL, "no memory");
	if (init == NULL || set == NULL) {
		free(init);
		free(set);
		return;
	}
	optionsInit(rh);
	legacyKeywordsInit(&lk);
	memcpy(init, rh->options, sizeof(Options));
	for (n = 0; n < lk.Nkeyword; n++) {
		Keyword *kw = &lk.keyword[n];

		if (kw->type == KEYWORD_REQUIRED) continue;
		memcpy(set, init, sizeof(Options));
		CHECK_OK(kw->setValue(rh, kw->value, keywordTarget(set, kw)));
		CHECK(!memcmp(set, init, sizeof(Options)), "the default of %s (\"%s\") is not the value optionsInit gives it",
			  kw->keyword, kw->value);
	}

	/* --- The targets of the keys -- -------------------------------- */

	for (k = 0; k < tomlNkeys; k++) {
		const KeyDef *kd   = &tomlKeys[k];
		size_t        want = (kd->type == K_FLOAT) ? sizeof(double) : (kd->type == K_STRING) ? MAX_VALUE_LENGTH
																							 : sizeof(int);

		CHECK(kd->key != NULL, "tomlKeys[%d] (enum OptionKey) has no row", k);
		if (kd->key == NULL || kd->size == 0) continue;
		CHECK(kd->type != K_STRLIST && kd->type != K_INTLIST, "%s: a list has no target", kd->key);
		CHECK(kd->size == want && kd->offset + kd->size <= sizeof(Options), "%s: the target is %zu bytes, the type says %zu",
			  kd->key, kd->size, want);
	}
	free(init);
	free(set);
}

static void testShowKeywords(void)
{
	char      path[] = "test_config_XXXXXX", text[4096] = "";
	FILE     *fp, *capture;
	int       saved;
	size_t    n;
	rh_status status;

	if ((fp = tempFile(path, REQUIRED "ITER_LIMIT = 1.0E-3\n")) == NULL) return;
	fclose(fp);
	snprintf(rh->commandline.inputFile, sizeof(rh->commandline.inputFile), "%s", path);
	if ((capture = tmpfile()) == NULL) {
		CHECK(0, "no temporary file for stderr");
		remove(path);
		return;
	}
	fflush(stderr);
	saved = dup(STDERR_FILENO);
	dup2(fileno(capture), STDERR_FILENO);

	rh->commandline.showkeywords = TRUE;
	status                       = readInputKeywords(rh, &lk);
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

/* --- The default of formal_solution.source by geometry (N-94):
	   optionsDerive makes it "bezier2_path" (KEY_DERIVED) in 2-D and 3-D
	   when the key is not set, keeps "bezier3" in 1-D and the sphere,
	   and a value given wins in every geometry -- ------------------- */

static void testDerivedSource(void)
{
	static const enum Topology   topology[] = {ONE_D_PLANE, TWO_D_PLANE, SPHERICAL_SYMMETRIC, THREE_D_PLANE};
	static const enum S_interpol given[]    = {S_BEZIER3, S_LINEAR};
	int                          t, g;

	for (t = 0; t < (int) (sizeof(topology) / sizeof(topology[0])); t++) {
		const bool_t multiD = (topology[t] == TWO_D_PLANE || topology[t] == THREE_D_PLANE);
		RHState     *st     = NULL;

		CHECK_OK(rhStateCreate(topology[t], NULL, NULL, &st));
		if (st == NULL) continue;
		optionsInit(st);
		CHECK_OK(optionsDerive(st->options, topology[t]));
		CHECK(st->options->input.S_interpolation == (multiD ? S_BEZIER2_PATH : S_BEZIER3),
			  "topology %d: the default source is %d", (int) topology[t], (int) st->options->input.S_interpolation);
		CHECK(st->options->keySet[KEY_FORMAL_SOLUTION_SOURCE] == (multiD ? KEY_DERIVED : KEY_UNSET),
			  "topology %d: the source key is marked %d", (int) topology[t],
			  (int) st->options->keySet[KEY_FORMAL_SOLUTION_SOURCE]);
		for (g = 0; g < (int) (sizeof(given) / sizeof(given[0])); g++) {
			optionsInit(st);
			st->options->input.S_interpolation              = given[g];
			st->options->keySet[KEY_FORMAL_SOLUTION_SOURCE] = KEY_SET;
			CHECK_OK(optionsDerive(st->options, topology[t]));
			CHECK(st->options->input.S_interpolation == given[g] &&
					  st->options->keySet[KEY_FORMAL_SOLUTION_SOURCE] == KEY_SET,
				  "topology %d: the source given (%d) became %d", (int) topology[t], (int) given[g],
				  (int) st->options->input.S_interpolation);
		}
		rhStateDestroy(st);
	}
}

/* --- A state that no reader set up runs serially: rhStateCreate gives one
	   thread, not zero (Q-79 b: nspect % Nthreads in fillgamma.c and
	   opacity.c divided by zero) -- ------------------------------------ */

static void testFreshThreads(void)
{
	RHState *fresh = NULL;

	CHECK_OK(rhStateCreate(ONE_D_PLANE, NULL, NULL, &fresh));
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
	testSolverTomlName();
	testSetters();
	testReadValues();
	testReadInput();
	testOptionsObject();
	testLists();
	testShowKeywords();
	testTypedDefaults();
	testDerivedSource();
	optionsFree(rh->options);
	remove(ZERO_LIST);

	return check_summary("test_config");
}
