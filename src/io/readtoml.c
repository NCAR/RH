/* ------- file: -------------------------- readtoml.c ---------------

	   The TOML front end (Q-72 b2, library rh_io): reads a
	   configuration file (docs/CONFIG.md) into rh->options, with the
	   parser tomlc17
	   (third_party/tomlc17).

	   The reader owns the validation of a TOML file. It walks the
	   document, rejects unknown tables and keys (naming them and the
	   keys the table has), checks the types and the values of the
	   enumerations, and makes every check of CONFIG.md section 5 itself
	   (the kept checks of optionsFinish, the new ones, the geometry and
	   solver-method rules, the lists), with messages in TOML terms:
	   the keys and values of the file, with the line they are on. All
	   the problems it finds in a stage are reported together, one
	   error. Only a file with no problem goes on: the values go into
	   the fields of the options directly (F-24, Q-162; apply): a
	   simple key to its target (tomlkeys.c), the others by the code of
	   their family, which also makes the values that legacy requires
	   and TOML does not have (solver.i_sum = -1, the background file,
	   the data paths from data.dir, ...); every key of the document is
	   marked given in Options.keySet, a value made for a key that is not
	   there derived. optionsFinish then makes what follows from the
	   values (optionsDerive). For a valid document it neither warns nor
	   fails: anything it said would be a bug of this file. The legacy checks of a keyword
	   file are rh-convert's (F-24, Q-163); tests/unit/test_roundtrip.c
	   checks that the two front ends make the same options.

	   Interim rules, until the later steps of the library track
	   land (docs/CONFIG.md, the notes of Q-73 to Q-79):
	   -- the keys of those steps (tomlLater in tomlkeys.c) are unknown
		  keys; run.geometry and run.mode exist, optional, and must be
		  the geometry and the mode of the program (the old programs),
		  or settle them (rh, Q-73 b: the program has read them with
		  readRunTable before the state exists); [ray] (Q-73 c) is for
		  run.mode = "ray" and nothing else, which also needs
		  restart.state_file and restart.j = true; its values go into rh->options->ray, with the
		  third cosine derived and the ranges checked;
	   -- the background is in memory unless storage.background.store =
		  "file" (Q-75: the file, its reuse and ray.background_file need
		  the file store, and ray mode with the memory store and
		  chemistry.solve_ne = "iteration" is refused); behaviour the
		  later steps change stays legacy behaviour: restart.state_file
		  is read, and J goes to state.h5 with output.j (Q-100), which is optional
		  (Q-78 c); PRD weights and Imu are in files, STOP_RH is polled;
	   -- chemistry.non_ice = true needs chemistry.non_ice_file (the
		  state.h5 of a previous run, its /molecules, B-105; Q-74 b, Q-100), and the file
		  is an error without it;
	   -- a key that is absent has the default of optionsInit, except
		  solver.i_sum, which is -1, and the paths of [data], which are
		  made from data.dir (the installed data directory if the file
		  has none, datapaths.c);
	   -- the exact-ID checks of the atom and molecule lists
		  (CONFIG.md 5.3) stay with the model readers, with the
		  substring tests they have, for both front ends until
		  phase 6.

	   --------------------------                      ----------RH-- */

#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atmos.h"
#include "anderson.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "tomlc17.h"
#include "tomlkeys.h"
#include "datapaths.h"

/* --- The one-ray sets of 1-D, the sets of 2-D and 3-D -- ---------- */

static const char *const sets1D[] = {"gauss_legendre", "vertical", "gauss_lobatto", "eddington", NULL};
static const char *const setsMD[] = {"a2", "a4", "a6", "a8", "b4", "b6", "b8", "vertical", "gl", NULL};

/* --- A species entry of the file -- ------------------------------- */

typedef struct {
	const char         *file, *populations_file, *radrate_file;
	bool_t              active;
	enum solution       initial;
	const toml_datum_t *at;
} SpeciesTmp;

typedef struct {
	RHState      *rh;
	const char   *file;
	toml_result_t res;
	unsigned      geom;
	bool_t        columns; /* run.geometry = "columns" (Q-89): plane_1d for each column of a cube */
	int           method;  /* MET_ */
	const char   *methodName;

	const toml_datum_t **val;          /* per key of tomlKeys (enum OptionKey): where it is in the document */
	bool_t              *tablePresent; /* per table of tomlTables */
	const toml_datum_t  *atomsAt, *moleculesAt, *raysAt;
	SpeciesTmp          *atoms, *molecules;
	int                  Natoms, Nmolecules;
	RayOptions          *rays; /* [[output.rays]], checked (readOutputRays) */
	int                  Nrays;
	const toml_datum_t  *raysFirst; /* where the first entry is */

	char  *errors; /* the problems found, one per line */
	size_t errorsLen;
	int    Nerrors;
	bool_t nomem; /* the list of problems could not grow: the status is RH_E_NOMEM (recorded by RH_REALLOC) */
} Doc;

/* --- Function prototypes --                          -------------- */

static void problem(Doc *D, const toml_datum_t *at, const char *fmt, ...)
	__attribute__((format(printf, 3, 4)));

/* ------- begin -------------------------- problem.c --------------- */

static void problem(Doc *D, const toml_datum_t *at, const char *fmt, ...)
{
	char    text[2 * MAX_MESSAGE_LENGTH], where[MAX_LINE_SIZE + 32];
	va_list ap;
	size_t  n;

	if (at != NULL && at->lineno > 0)
		snprintf(where, sizeof(where), "%s:%d: ", D->file, at->lineno);
	else
		snprintf(where, sizeof(where), "%s: ", D->file);

	va_start(ap, fmt);
	vsnprintf(text, sizeof(text), fmt, ap);
	va_end(ap);

	n = strlen(where) + strlen(text) + 4;
	if (RH_REALLOC(D->rh, D->errors, D->errorsLen + n) != RH_OK) {
		D->nomem = TRUE;
		D->Nerrors++; /* the checks that follow stop where they would have */
		return;
	}
	D->errorsLen += (size_t) sprintf(D->errors + D->errorsLen, "\n  %s%s", where, text);
	D->Nerrors++;
}
/* ------- end ---------------------------- problem.c --------------- */

/* ------- begin -------------------------- names ------------------- */

static const char *geomName(unsigned mask)
{
	/* --- String literals: the name is used twice in a message -- ---- */

	switch (mask & (G1 | G2 | G3)) {
	case G1: return "plane_1d";
	case G2: return "plane_2d";
	case G3: return "plane_3d";
	case G1 | G2: return "plane_1d and plane_2d";
	case G1 | G3: return "plane_1d and plane_3d";
	case G2 | G3: return "plane_2d and plane_3d";
	case G1 | G2 | G3: return "plane_1d, plane_2d and plane_3d";
	default: return "no geometry";
	}
}

static const char *typeName(const toml_datum_t *d)
{
	switch (d->type) {
	case TOML_STRING: return "a string";
	case TOML_INT64: return "an integer";
	case TOML_FP64: return "a float";
	case TOML_BOOLEAN: return "a boolean";
	case TOML_ARRAY: return "an array";
	case TOML_TABLE: return "a table";
	default: return "a date or time";
	}
}

static const char *kindName(KType type)
{
	switch (type) {
	case K_BOOL: return "a boolean (true or false)";
	case K_INT: return "an integer";
	case K_FLOAT: return "a number";
	case K_STRING: return "a string";
	case K_ENUM: return "a string";
	case K_STRLIST: return "an array of strings";
	default: return "an array of integers";
	}
}

/* The text of the allowed values of an enumeration: "a", "b" and "c" */
static void listEnum(char *out, size_t size, const EnumVal *e)
{
	size_t n = 0;

	out[0] = '\0';
	for (; e->toml; e++) {
		const char *sep = (n == 0) ? "" : ((e[1].toml) ? ", " : " and ");

		n += (size_t) snprintf(out + n, size - n, "%s\"%s\"", sep, e->toml);
	}
}

static void listStrings(char *out, size_t size, const char *const *s)
{
	size_t n = 0;

	out[0] = '\0';
	for (; *s; s++) {
		const char *sep = (n == 0) ? "" : ((s[1]) ? ", " : " and ");

		n += (size_t) snprintf(out + n, size - n, "%s\"%s\"", sep, *s);
	}
}
/* ------- end ---------------------------- names ------------------- */

/* ------- begin -------------------------- lookups ----------------- */

static const toml_datum_t *get(const Doc *D, const char *key)
{
	int k = tomlKeyIndex(key);

	if (k < 0) {
		fprintf(stderr, "readtoml.c: no key %s in tomlKeys\n", key);
		abort();
	}
	return D->val[k];
}

static double number(const toml_datum_t *d)
{
	return (d->type == TOML_INT64) ? (double) d->u.int64 : d->u.fp64;
}

static int intOf(const toml_datum_t *d)
{
	return (int) d->u.int64;
}

static bool_t isTrue(const Doc *D, const char *key)
{
	const toml_datum_t *d = get(D, key);

	return d != NULL && d->u.boolean;
}

static const char *stringOf(const Doc *D, const char *key, const char *dflt)
{
	const toml_datum_t *d = get(D, key);

	return (d != NULL) ? d->u.s : dflt;
}

static int integerOf(const Doc *D, const char *key, int dflt)
{
	const toml_datum_t *d = get(D, key);

	return (d != NULL) ? intOf(d) : dflt;
}

/* The value of an enumeration key whose TOML string is s (convert has
   checked that there is one) */
static const EnumVal *enumOf(const KeyDef *kd, const char *s)
{
	const EnumVal *e;

	for (e = kd->enums; e->toml != NULL; e++)
		if (!strcmp(e->toml, s)) return e;
	fprintf(stderr, "readtoml.c: %s = \"%s\" is no value of the key\n", kd->key, s);
	abort();
}
/* ------- end ---------------------------- lookups ----------------- */

/* ------- begin -------------------------- parentOf ---------------- */

/* The table a full name is in: the name up to its last dot ("" at the top) */
static void parentOf(const char *full, char *parent, size_t size)
{
	const char *dot = strrchr(full, '.');
	size_t      n   = (dot) ? (size_t) (dot - full) : 0;

	if (n >= size) n = size - 1;
	memcpy(parent, full, n);
	parent[n] = '\0';
}

static bool_t isLater(const char *full)
{
	const LaterDef *l;

	for (l = tomlLater; l->key; l++) {
		size_t n = strlen(l->key);

		if (!strncmp(full, l->key, n) && (full[n] == '\0' || full[n] == '.')) return TRUE;
	}
	return FALSE;
}

static const char *laterStep(const char *full)
{
	const LaterDef *l;

	for (l = tomlLater; l->key; l++) {
		size_t n = strlen(l->key);

		if (!strncmp(full, l->key, n) && (full[n] == '\0' || full[n] == '.')) return l->step;
	}
	return "";
}

/* "the keys of [solver] are a, b and c, and its tables anderson, ..." */
static void allowedIn(const char *path, char *out, size_t size)
{
	char   parent[MAX_LINE_SIZE];
	size_t n = 0;
	int    k, Nkey = 0, Ntab = 0;

	out[0] = '\0';
	for (k = 0; k < tomlNkeys; k++) {
		parentOf(tomlKeys[k].key, parent, sizeof(parent));
		if (!strcmp(parent, path)) Nkey++;
	}
	if (!strcmp(path, "species")) Nkey += 2;
	for (k = 0; k < tomlNtables; k++) {
		parentOf(tomlTables[k].name, parent, sizeof(parent));
		if (!strcmp(parent, path) && strcmp(tomlTables[k].name, "species")) Ntab++;
	}
	if (path[0])
		n += (size_t) snprintf(out + n, size - n, "the keys of [%s] are ", path);
	else
		n += (size_t) snprintf(out + n, size - n, "the tables are ");
	if (!strcmp(path, "species")) {
		n += (size_t) snprintf(out + n, size - n, "atoms and molecules");
	} else {
		int i = 0;

		for (k = 0; k < tomlNkeys; k++) {
			parentOf(tomlKeys[k].key, parent, sizeof(parent));
			if (strcmp(parent, path)) continue;
			n += (size_t) snprintf(out + n, size - n, "%s%s", (i++) ? ", " : "",
								   tomlKeys[k].key + (path[0] ? strlen(path) + 1 : 0));
		}
		if (Nkey == 0 && path[0]) n += (size_t) snprintf(out + n, size - n, "(none)");
		if (Ntab > 0) {
			int j = 0;

			if (path[0]) n += (size_t) snprintf(out + n, size - n, "; the tables in it are ");
			for (k = 0; k < tomlNtables; k++) {
				parentOf(tomlTables[k].name, parent, sizeof(parent));
				if (strcmp(parent, path) || !strcmp(tomlTables[k].name, "species")) continue;
				n += (size_t) snprintf(out + n, size - n, "%s%s", (j++) ? ", " : "",
									   tomlTables[k].name + (path[0] ? strlen(path) + 1 : 0));
			}
		}
		if (!path[0]) n += (size_t) snprintf(out + n, size - n, ", species");
	}
}
/* ------- end ---------------------------- parentOf ---------------- */

/* ------- begin -------------------------- walk -------------------- */

/* The keys of [output] that Q-99 replaced */

static const char *removedOutput(const char *full)
{
	static const char *const removed[][2] = {
		{"output.atmos_file", "atmos.out is always written, under that name"},
		{"output.geometry_file", "geometry.out is always written, under that name"},
		{"output.spectrum_file", "spectrum.out is always written, under that name"},
		{"output.opacity_file", "output.opacity = true writes opacity.out"},
		{"output.j_file", "output.j = true writes J.dat (the directory is output.dir)"},
		{"output.jgas_file", "output.jgas = true writes Jgas.dat (the directory is output.dir)"},
		{"output.brs", "output.background = true writes brs.out"},
		{"output.molecules", "molecules.out is always written"},
		{"restart.j_file", "use restart.state_file (the state.h5 of the earlier run) and restart.j = true"},
		{"restart.jgas_file", "use restart.state_file (the state.h5 of the earlier run) and restart.jgas = true"}};
	size_t n;

	for (n = 0; n < sizeof(removed) / sizeof(removed[0]); n++)
		if (!strcmp(full, removed[n][0])) return removed[n][1];
	return NULL;
}

static void unknown(Doc *D, const toml_datum_t *d, const char *path, const char *full)
{
	char        allowed[2 * MAX_LINE_SIZE];
	const char *gone = removedOutput(full);

	allowedIn(path, allowed, sizeof(allowed));
	if (gone != NULL)
		problem(D, d, "key \"%s\" has been removed: %s; %s", full, gone, allowed);
	else if (isLater(full))
		problem(D, d, "unknown %s \"%s\": it belongs to %s of the library track, which has not"
					  " landed (docs/CONFIG.md); %s",
				(d->type == TOML_TABLE) ? "table" : "key", full, laterStep(full), allowed);
	else
		problem(D, d, "unknown %s \"%s\"; %s", (d->type == TOML_TABLE) ? "table" : "key", full,
				allowed);
}

/* The table tab at path: every table and key it has is a table or key of
   the schema, found in tomlTables and tomlKeys; the species arrays and
   the leaves are recorded -- ---------------------------------------- */

static void walk(Doc *D, const toml_datum_t *tab, const char *path)
{
	int i, t, k;

	for (i = 0; i < tab->u.tab.size; i++) {
		const char         *name = tab->u.tab.key[i];
		const toml_datum_t *d    = &tab->u.tab.value[i];
		char                full[MAX_LINE_SIZE];

		snprintf(full, sizeof(full), "%s%s%s", path, path[0] ? "." : "", name);

		if (!strcmp(full, "species.atoms")) {
			D->atomsAt = d;
			continue;
		}
		if (!strcmp(full, "species.molecules")) {
			D->moleculesAt = d;
			continue;
		}
		if (!strcmp(full, "output.rays")) {
			D->raysAt = d;
			continue;
		}
		if (tomlTable(full) != NULL) {
			if (d->type != TOML_TABLE) {
				problem(D, d, "\"%s\" is a table, not %s", full, typeName(d));
				continue;
			}
			for (t = 0; t < tomlNtables; t++)
				if (!strcmp(tomlTables[t].name, full)) D->tablePresent[t] = TRUE;
			walk(D, d, full);
			continue;
		}
		if ((k = tomlKeyIndex(full)) >= 0) {
			D->val[k] = d;
			continue;
		}
		unknown(D, d, path, full);
	}
}
/* ------- end ---------------------------- walk -------------------- */

/* ------- begin -------------------------- convert ----------------- */

/* The type and the value of the key k; a problem sets D->val[k] to
   NULL, so that the checks that follow do not read it -- --------- */

static void convert(Doc *D, int k)
{
	const KeyDef       *kd = &tomlKeys[k];
	const toml_datum_t *d  = D->val[k];
	const EnumVal      *e;
	char                list[MAX_LINE_SIZE];

	switch (kd->type) {
	case K_BOOL:
		if (d->type != TOML_BOOLEAN) goto wrongType;
		return;
	case K_INT:
		if (d->type != TOML_INT64) goto wrongType;
		if (d->u.int64 < INT_MIN || d->u.int64 > INT_MAX) {
			problem(D, d, "%s = %lld does not fit an integer of the program", kd->key,
					(long long) d->u.int64);
			goto bad;
		}
		return;
	case K_FLOAT:
		if (d->type != TOML_INT64 && d->type != TOML_FP64) goto wrongType;
		if (!isfinite(number(d))) {
			problem(D, d, "%s must be a finite number", kd->key);
			goto bad;
		}
		return;
	case K_STRING:
		if (d->type != TOML_STRING) goto wrongType;
		if (strlen(d->u.s) >= MAX_VALUE_LENGTH) {
			problem(D, d, "%s is longer than %d characters, which the input structures hold (B-89)",
					kd->key, MAX_VALUE_LENGTH - 1);
			goto bad;
		}
		if (d->u.s[0] == '\0') {
			problem(D, d, "%s is an empty string: give a path, or omit the key", kd->key);
			goto bad;
		}
		if ((kd->flags & KF_ABSENT_NONE) && !strcmp(d->u.s, "none")) {
			problem(D, d, "%s = \"none\": omit the key for none", kd->key);
			goto bad;
		}
		return;
	case K_ENUM:
		if (d->type != TOML_STRING) goto wrongType;
		for (e = kd->enums; e->toml; e++)
			if (!strcmp(e->toml, d->u.s)) return;
		listEnum(list, sizeof(list), kd->enums);
		if (!strcmp(kd->key, "formal_solution.source") && !strcmp(d->u.s, "parabolic"))
			problem(D, d, "%s = \"parabolic\" has been removed: the quadratic interpolation is not"
						  " monotonic and makes the iteration unstable in dynamic atmospheres. Use"
						  " \"bezier3\" (monotonic, higher order) or \"linear\"",
					kd->key);
		else
			problem(D, d, "%s = \"%s\" is not one of %s", kd->key, d->u.s, list);
		goto bad;
	case K_INTLIST: {
		int i;

		if (d->type != TOML_ARRAY) goto wrongType;
		for (i = 0; i < d->u.arr.size; i++)
			if (d->u.arr.elem[i].type != TOML_INT64) {
				problem(D, &d->u.arr.elem[i], "%s must be an array of integers, not of %s", kd->key,
						typeName(&d->u.arr.elem[i]));
				goto bad;
			} else if (d->u.arr.elem[i].u.int64 < INT_MIN || d->u.arr.elem[i].u.int64 > INT_MAX) {
				problem(D, &d->u.arr.elem[i], "%s[%d] = %lld does not fit an integer of the program", kd->key,
						i + 1, (long long) d->u.arr.elem[i].u.int64);
				goto bad;
			}
		return;
	}
	case K_STRLIST: {
		int i;

		if (d->type != TOML_ARRAY) goto wrongType;
		for (i = 0; i < d->u.arr.size; i++)
			if (d->u.arr.elem[i].type != TOML_STRING) {
				problem(D, &d->u.arr.elem[i], "%s must be an array of strings, not of %s", kd->key,
						typeName(&d->u.arr.elem[i]));
				goto bad;
			} else if (d->u.arr.elem[i].u.s[0] == '\0') {
				problem(D, &d->u.arr.elem[i], "%s[%d] is an empty string: give a path", kd->key, i + 1);
				goto bad;
			}
		return;
	}
	}
wrongType:
	problem(D, d, "%s must be %s, not %s", kd->key, kindName(kd->type), typeName(d));
bad:
	D->val[k] = NULL;
}
/* ------- end ---------------------------- convert ----------------- */

/* ------- begin -------------------------- readSpecies ------------- */

static const char *const speciesKeys[] = {"file", "active", "initial", NULL};
static const char *const atomKeys[]    = {"file", "active", "initial", NULL};

/* One of the arrays of species.atoms or species.molecules: tables, with
   file (required), active and initial; the rules that need no model
   file (CONFIG.md 5.3, 5.2). The populations and rates of an earlier
   run are read from restart.state_file (Q-100): populations_file and
   radrate_file are refused -- ------------------------------------ */

RH_NODISCARD static rh_status readSpecies(Doc *D, const toml_datum_t *arr, bool_t isAtom, SpeciesTmp **list, int *count)
{
	const char *what = isAtom ? "species.atoms" : "species.molecules";
	int         n, i;
	char        keys[MAX_LINE_SIZE];

	*list  = NULL;
	*count = 0;
	if (arr == NULL) return RH_OK;
	if (arr->type != TOML_ARRAY) {
		problem(D, arr, "%s must be an array of tables, not %s", what, typeName(arr));
		return RH_OK;
	}
	RH_TRY(RH_CALLOC(D->rh, *list, arr->u.arr.size + 1));

	for (n = 0; n < arr->u.arr.size; n++) {
		const toml_datum_t *e     = &arr->u.arr.elem[n];
		SpeciesTmp         *s     = &(*list)[n];
		const toml_datum_t *dFile = NULL, *dActive = NULL, *dInitial = NULL;

		s->at      = e;
		s->initial = LTE_POPULATIONS;
		if (e->type != TOML_TABLE) {
			problem(D, e, "%s[%d] must be a table such as { file = \"X.atom\" }, not %s", what, n + 1,
					typeName(e));
			continue;
		}
		for (i = 0; i < e->u.tab.size; i++) {
			const char         *name = e->u.tab.key[i];
			const toml_datum_t *v    = &e->u.tab.value[i];

			if (!strcmp(name, "file"))
				dFile = v;
			else if (!strcmp(name, "active"))
				dActive = v;
			else if (!strcmp(name, "initial"))
				dInitial = v;
			else if (!strcmp(name, "populations_file") || (isAtom && !strcmp(name, "radrate_file")))
				problem(D, v, "%s[%d].%s has been removed: the populations%s of an earlier run are read from the state.h5 named"
							  " by restart.state_file; give initial = \"old_populations\" and restart.state_file",
						what, n + 1, name, isAtom ? " and radiative rates" : "");
			else {
				listStrings(keys, sizeof(keys), isAtom ? atomKeys : speciesKeys);
				problem(D, v, "unknown key \"%s\" in %s[%d]; the keys of an entry are %s", name, what, n + 1, keys);
			}
		}
		if (dFile == NULL)
			problem(D, e, "%s[%d] has no file", what, n + 1);
		else if (dFile->type != TOML_STRING)
			problem(D, dFile, "%s[%d].file must be a string, not %s", what, n + 1, typeName(dFile));
		else if (dFile->u.s[0] == '\0')
			problem(D, dFile, "%s[%d].file is an empty string: give a path", what, n + 1);
		else
			s->file = dFile->u.s;

		if (dActive != NULL) {
			if (dActive->type != TOML_BOOLEAN)
				problem(D, dActive, "%s[%d].active must be a boolean, not %s", what, n + 1, typeName(dActive));
			else
				s->active = dActive->u.boolean;
		}
		if (dInitial != NULL) {
			const char *v = (dInitial->type == TOML_STRING) ? dInitial->u.s : NULL;

			if (v == NULL)
				problem(D, dInitial, "%s[%d].initial must be a string, not %s", what, n + 1, typeName(dInitial));
			else if (!strcmp(v, "lte"))
				s->initial = LTE_POPULATIONS;
			else if (!strcmp(v, "old_populations"))
				s->initial = OLD_POPULATIONS;
			else if (isAtom && !strcmp(v, "zero_radiation"))
				s->initial = ZERO_RADIATION;
			else
				problem(D, dInitial, "%s[%d].initial = \"%s\" is not one of %s", what, n + 1, v,
						isAtom ? "\"lte\", \"zero_radiation\" and \"old_populations\""
							   : "\"lte\" and \"old_populations\" (molecules have no \"zero_radiation\")");
		}
		if (s->initial == OLD_POPULATIONS && get(D, "restart.state_file") == NULL)
			problem(D, e, "%s[%d] (%s) has initial = \"old_populations\" and the run names no restart.state_file (the state.h5 of the"
						  " earlier run that the populations are read from)",
					what, n + 1, s->file ? s->file : "?");
		if (isAtom && s->initial == ZERO_RADIATION && !s->active)
			problem(D, e, "%s[%d] (%s): initial = \"zero_radiation\" is for active atoms only (active = true)."
						  " A passive atom keeps its populations: \"lte\", or \"old_populations\" with a"
						  " restart.state_file",
					what, n + 1, s->file ? s->file : "?");
	}
	*count = arr->u.arr.size;
	return RH_OK;
}
/* ------- end ---------------------------- readSpecies ------------- */

/* ------- begin -------------------------- readOutputRays ---------- */

static bool_t rayTablePresent(const Doc *D)
{
	int t;

	for (t = 0; t < tomlNtables; t++)
		if (!strcmp(tomlTables[t].name, "ray")) return D->tablePresent[t];
	return FALSE;
}

static const char *const rayEntryKeys[] = {"mux", "muy", "muz", "wavelengths", "ascii_table", "name", NULL};

/* [[output.rays]] (Q-80 b): an array of tables, one direction each, with
   the keys of [ray] (the direction per geometry, wavelengths, ascii_table
   in 1-D) and name. The rules of the direction are those of ray.input
   (rayCosineFaults); the file names are checked against each other and the
   outputs of the run (rayNameProblem). Run mode and ray mode only; not with
   [ray] -- ------------------------------------------------------ */

static void rayEntryProblem(Doc *D, const toml_datum_t *at, int n, const char *key, const char *fmt, ...)
	__attribute__((format(printf, 5, 6)));

static void rayEntryProblem(Doc *D, const toml_datum_t *at, int n, const char *key, const char *fmt, ...)
{
	char    text[MAX_LINE_SIZE];
	va_list ap;

	va_start(ap, fmt);
	vsnprintf(text, sizeof(text), fmt, ap);
	va_end(ap);
	problem(D, at, "output.rays[%d].%s %s", n + 1, key, text);
}

RH_NODISCARD static rh_status readOutputRays(Doc *D)
{
	const toml_datum_t *arr  = D->raysAt;
	const int           mode = D->rh->commandline.mode;
	const char *const   what = "output.rays";
	char                keys[MAX_LINE_SIZE];
	const char         *configured[8];
	int                 n, i, m;

	if (arr == NULL) return RH_OK;
	if (arr->type != TOML_ARRAY) {
		problem(D, arr, "%s must be an array of tables, not %s", what, typeName(arr));
		return RH_OK;
	}
	if (arr->u.arr.size == 0) {
		problem(D, arr, "%s is an empty array: omit it for no rays", what);
		return RH_OK;
	}
	if (mode == RUN_MODE_GCHECK) {
		problem(D, arr, "[[output.rays]] is for run.mode = \"run\" and \"ray\" (this run's mode is \"gcheck\")");
		return RH_OK;
	}
	if (rayTablePresent(D))
		problem(D, arr, "[ray] and [[output.rays]] are both given: [ray] is the one direction of a ray run, [[output.rays]]"
						" the directions of a run (or several of a ray run): give one of them");

	RH_TRY(RH_CALLOC(D->rh, D->rays, arr->u.arr.size));
	D->Nrays     = arr->u.arr.size;
	D->raysFirst = &arr->u.arr.elem[0];

	{
		/* --- The outputs the configuration names: the HDF5 files, and
			   J.dat, Jgas.dat and opacity.out when asked for (the XDR files
			   that are always written are in the fixed list of
			   rayNameProblem) -- ------------------------------------- */

		static const char *const h5key[4]  = {"output.result_file", "output.state_file", "output.diagnostics_file",
											  "output.rays_file"};
		static const char *const h5dflt[4] = {"result.h5", "state.h5", "diagnostics.h5", "rays.h5"};
		int                      c         = 0;

		for (m = 0; m < 4; m++)
			if (strcmp(stringOf(D, h5key[m], h5dflt[m]), "none") != 0) configured[c++] = stringOf(D, h5key[m], h5dflt[m]);
		if (isTrue(D, "output.j")) configured[c++] = "J.dat";
		if (isTrue(D, "output.jgas")) configured[c++] = "Jgas.dat";
		if (isTrue(D, "output.opacity")) configured[c++] = "opacity.out";
		configured[c] = NULL;
	}

	for (n = 0; n < D->Nrays; n++) {
		const toml_datum_t *e    = &arr->u.arr.elem[n];
		RayOptions         *r    = &D->rays[n];
		const toml_datum_t *dMux = NULL, *dMuy = NULL, *dMuz = NULL, *dWaves = NULL, *dAscii = NULL, *dName = NULL;

		if (e->type != TOML_TABLE) {
			problem(D, e, "%s[%d] must be a table such as { muz = 0.5 }, not %s", what, n + 1, typeName(e));
			continue;
		}
		for (i = 0; i < e->u.tab.size; i++) {
			const char         *name = e->u.tab.key[i];
			const toml_datum_t *v    = &e->u.tab.value[i];

			if (!strcmp(name, "mux"))
				dMux = v;
			else if (!strcmp(name, "muy"))
				dMuy = v;
			else if (!strcmp(name, "muz"))
				dMuz = v;
			else if (!strcmp(name, "wavelengths"))
				dWaves = v;
			else if (!strcmp(name, "ascii_table"))
				dAscii = v;
			else if (!strcmp(name, "name"))
				dName = v;
			else {
				listStrings(keys, sizeof(keys), rayEntryKeys);
				problem(D, v, "unknown key \"%s\" in %s[%d]; the keys of an entry are %s", name, what, n + 1, keys);
			}
		}

		/* --- The direction: the keys of the geometry, as ray.* -- ---- */

		{
			struct {
				const char         *key;
				const toml_datum_t *d;
				unsigned            geom;
				double             *to;
			} dir[]   = {{"mux", dMux, G2 | G3, &r->mux}, {"muy", dMuy, G3, &r->muy}, {"muz", dMuz, G1 | G2, &r->muz}};
			bool_t ok = TRUE;

			for (m = 0; m < 3; m++) {
				if (dir[m].d == NULL) {
					if (D->geom & dir[m].geom) {
						rayEntryProblem(D, e, n, dir[m].key, "is required in %s", geomName(D->geom));
						ok = FALSE;
					}
					continue;
				}
				if (!(dir[m].geom & D->geom)) {
					rayEntryProblem(D, dir[m].d, n, dir[m].key, "is for %s only (this program is for %s)",
									geomName(dir[m].geom), geomName(D->geom));
					ok = FALSE;
				} else if (dir[m].d->type != TOML_INT64 && dir[m].d->type != TOML_FP64) {
					rayEntryProblem(D, dir[m].d, n, dir[m].key, "must be a number, not %s", typeName(dir[m].d));
					ok = FALSE;
				} else if (!isfinite(number(dir[m].d))) {
					rayEntryProblem(D, dir[m].d, n, dir[m].key, "must be a finite number");
					ok = FALSE;
				} else
					*dir[m].to = number(dir[m].d);
			}
			if (ok) {
				double   sumsq;
				unsigned faults = rayCosineFaults(D->rh->model->topology, r, &sumsq);

				if (faults & RAY_FAULT_MUX)
					rayEntryProblem(D, dMux, n, "mux", "= %g does not lie in the interval (-1, 1)", r->mux);
				if (faults & RAY_FAULT_MUY)
					rayEntryProblem(D, dMuy, n, "muy", "= %g does not lie in the interval (-1, 1)", r->muy);
				if (faults & RAY_FAULT_MUZ)
					rayEntryProblem(D, dMuz, n, "muz", "= %g does not lie in the interval (0, 1]", r->muz);
				if (faults & RAY_FAULT_SUMSQ) {
					if (D->geom == G2)
						problem(D, dMux,
								"output.rays[%d]: mux = %.12g and muz = %.12g are inconsistent: mux^2 + muz^2 = %.12g exceeds 1",
								n + 1, r->mux, r->muz, sumsq);
					else
						problem(D, dMux,
								"output.rays[%d]: mux = %.12g and muy = %.12g leave no upward component: mux^2 + muy^2 ="
								" %.12g is not below 1",
								n + 1, r->mux, r->muy, sumsq);
				}
				if (!faults) rayDeriveCosines(D->rh->model->topology, r);
			}
		}

		/* --- The wavelengths, ascii_table and the name -- ----------- */

		if (dWaves != NULL) {
			if (dWaves->type != TOML_ARRAY)
				rayEntryProblem(D, dWaves, n, "wavelengths", "must be an array of integers, not %s", typeName(dWaves));
			else {
				bool_t ok = TRUE;

				for (i = 0; i < dWaves->u.arr.size; i++) {
					const toml_datum_t *w = &dWaves->u.arr.elem[i];

					if (w->type != TOML_INT64 || w->u.int64 < INT_MIN || w->u.int64 > INT_MAX) {
						rayEntryProblem(D, w, n, "wavelengths", "must be an array of integers (as ray.wavelengths)");
						ok = FALSE;
						break;
					}
				}
				if (ok) {
					r->wavelengthsInFile = TRUE;
					r->Nspect            = dWaves->u.arr.size;
					if (r->Nspect > 0) {
						RH_TRY(RH_MALLOC(D->rh, r->wave_index, r->Nspect));
						for (i = 0; i < r->Nspect; i++) r->wave_index[i] = intOf(&dWaves->u.arr.elem[i]);
					}
				}
			}
		}
		if (dAscii != NULL) {
			if (!(D->geom & G1))
				rayEntryProblem(D, dAscii, n, "ascii_table", "is for %s only (this program is for %s)", geomName(G1),
								geomName(D->geom));
			else if (dAscii->type != TOML_BOOLEAN)
				rayEntryProblem(D, dAscii, n, "ascii_table", "must be a boolean (true or false), not %s", typeName(dAscii));
			else {
				r->asciiInFile = TRUE;
				r->ascii_table = dAscii->u.boolean;
			}
		}
		if (dName != NULL) {
			if (dName->type != TOML_STRING)
				rayEntryProblem(D, dName, n, "name", "must be a string, not %s", typeName(dName));
			else {
				const char *bad = rayNameProblem(dName->u.s, configured, strcmp(stringOf(D, "output.rays_file", "rays.h5"), "none") != 0);

				if (bad != NULL)
					rayEntryProblem(D, dName, n, "name", "= \"%s\" %s", dName->u.s, bad);
				else {
					snprintf(r->name, sizeof(r->name), "%s", dName->u.s);
					for (m = 0; m < n; m++)
						if (!strcmp(D->rays[m].name, r->name))
							rayEntryProblem(D, dName, n, "name", "= \"%s\" is the name of output.rays[%d] as well",
											r->name, m + 1);
				}
			}
		}
		r->read = TRUE;
	}
	return RH_OK;
}
/* ------- end ---------------------------- readOutputRays ---------- */

/* ------- begin -------------------------- checkAngles ------------- */

static int indexOfString(const char *const *list, const char *s)
{
	int n;

	for (n = 0; list[n]; n++)
		if (!strcmp(list[n], s)) return n;
	return -1;
}

static void checkAngles(Doc *D)
{
	const toml_datum_t *dSet = get(D, "angles.set"), *dRays = get(D, "angles.n_rays"),
					   *dInc = get(D, "angles.n_inclination"), *dAz = get(D, "angles.n_azimuth");
	const char *set = (dSet) ? dSet->u.s : NULL;
	char        list[MAX_LINE_SIZE];

	if (D->geom == G1) {
		/* --- 1-D: the quadrature is Gauss-Legendre unless set -- ---- */

		if (set == NULL) set = "gauss_legendre";
		if (indexOfString(sets1D, set) < 0) {
			if (indexOfString(setsMD, set) >= 0)
				problem(D, dSet, "angles.set = \"%s\" is a set for 2-D and 3-D; plane_1d has Gauss-Legendre"
								 " with angles.n_rays, \"vertical\", \"gauss_lobatto\" and \"eddington\"",
						set);
			else {
				listStrings(list, sizeof(list), sets1D);
				problem(D, dSet, "angles.set = \"%s\" is not one of %s in plane_1d", set, list);
			}
			return;
		}
		if (!strcmp(set, "vertical") || !strcmp(set, "eddington")) {
			if (dRays != NULL)
				problem(D, dRays, "angles.n_rays is not used with angles.set = \"%s\" (one ray, fixed)", set);
		} else {
			if (dRays == NULL)
				problem(D, dSet, "angles.n_rays is required with angles.set = \"%s\" (the number of rays)",
						set);
			else if (!strcmp(set, "gauss_lobatto")) {
				if (intOf(dRays) != NRO_GLOB_4 && intOf(dRays) != NRO_GLOB_6)
					problem(D, dRays, "angles.n_rays must be %d or %d for angles.set = \"gauss_lobatto\"",
							NRO_GLOB_4, NRO_GLOB_6);
			} else if (intOf(dRays) <= 0)
				problem(D, dRays, "angles.n_rays = %d must be larger than 0", intOf(dRays));
		}
		return;
	}

	/* --- 2-D and 3-D: a set is required; the number of rays follows
		   from it -- ------------------------------------------------ */

	if (set == NULL) {
		problem(D, NULL, "angles.set is required in %s", geomName(D->geom));
		return;
	}
	if (!strcmp(set, "eddington")) {
		problem(D, dSet, "angles.set = \"eddington\" is available in 1-D plane geometry only (Q-41): use another"
						 " angle set, or run the columns one by one in 1-D");
		return;
	}
	if (indexOfString(setsMD, set) < 0) {
		if (indexOfString(sets1D, set) >= 0)
			problem(D, dSet, "angles.set = \"%s\" is a set for plane_1d; %s has %s", set,
					geomName(D->geom), "\"a2\" ... \"b8\", \"vertical\" and \"gl\"");
		else {
			listStrings(list, sizeof(list), setsMD);
			problem(D, dSet, "angles.set = \"%s\" is not one of %s in %s", set, list, geomName(D->geom));
		}
		return;
	}
	if (!strcmp(set, "gl")) {
		if (dInc == NULL || dAz == NULL)
			problem(D, dSet, "angles.set = \"gl\" needs angles.n_inclination and angles.n_azimuth");
		if (dInc != NULL && (intOf(dInc) < 1 || intOf(dInc) > NMAXINCLINATION))
			problem(D, dInc, "angles.n_inclination = %d must be in 1 .. %d", intOf(dInc), NMAXINCLINATION);
		if (dAz != NULL && (intOf(dAz) < 1 || intOf(dAz) > NMAXAZIMUTH))
			problem(D, dAz, "angles.n_azimuth = %d must be in 1 .. %d", intOf(dAz), NMAXAZIMUTH);
	} else {
		if (dInc != NULL) problem(D, dInc, "angles.n_inclination is used only with angles.set = \"gl\"");
		if (dAz != NULL) problem(D, dAz, "angles.n_azimuth is used only with angles.set = \"gl\"");
	}
}
/* ------- end ---------------------------- checkAngles ------------- */

/* ------- begin -------------------------- checkFullPrdRays -------- */

/* prd.angle_dependence = "full" in 2-D and 3-D sums the redistribution
   over the other rays (RII_2D and RII_3D return 0 for two equal
   directions), so the vertical set, one ray, gives 0/0 in
   prdAngleIntegrateRange (B-121). Every other set has at least two rays
   (gl: 2 n_inclination n_azimuth in 2-D, 4 in 3-D). Ray mode replaces the
   quadrature by its ray, so the set does not matter there -- ------- */

static void checkFullPrdRays(Doc *D)
{
	const toml_datum_t *dPrd = get(D, "prd.angle_dependence"), *dSet = get(D, "angles.set");

	if (D->geom == G1 || dPrd == NULL || strcmp(dPrd->u.s, "full") != 0) return;
	if (dSet == NULL || strcmp(dSet->u.s, "vertical") != 0) return;
	if (D->rh->commandline.mode == RUN_MODE_RAY) return;
	problem(D, dSet,
			"angles.set = \"vertical\" is one ray, and prd.angle_dependence = \"full\" in %s integrates the"
			" redistribution over the other rays: use an angle set with more rays (for example \"gl\" or \"a4\"),"
			" or prd.angle_dependence = \"averaged\" or \"approximate\"",
			geomName(D->geom));
}
/* ------- end ---------------------------- checkFullPrdRays -------- */

/* ------- begin -------------------------- checkSolver ------------- */

/* The checks of the solver, its limits and its sub-tables (CONFIG.md
   5.1 rows 10, 19 to 29, 31 to 34) -- ------------------------------- */

static void rangeConflict(Doc *D, int *Nconflict, const toml_datum_t *d, const char *fmt, ...)
	__attribute__((format(printf, 4, 5)));

static void rangeConflict(Doc *D, int *Nconflict, const toml_datum_t *d, const char *fmt, ...)
{
	char    text[MAX_MESSAGE_LENGTH];
	va_list ap;

	va_start(ap, fmt);
	vsnprintf(text, sizeof(text), fmt, ap);
	va_end(ap);
	problem(D, d, "%s", text);
	(*Nconflict)++;
}

static void checkSolver(Doc *D)
{
	const toml_datum_t *dIter = get(D, "solver.iter_limit"), *dErr = get(D, "solver.error_limit");
	int                 Nconflict = 0;
	const toml_datum_t *d;
	bool_t              G    = (D->method & (MET_NG | MET_FIXED)) != 0; /* iterates G with Ng */
	const char         *name = D->methodName;

	/* --- The limits: iter_limit tests the residual of the populations,
		   error_limit the estimated error (anderson and newton_krylov
		   only); every solver needs iter_limit, except that anderson and
		   newton_krylov take error_limit alone -- ------------------- */

	if (dErr != NULL) {
		if (D->method & (MET_NG | MET_FIXED))
			problem(D, dErr, "solver.error_limit is set, but solver.method = \"%s\" has no error estimate:"
							 " use \"anderson\" or \"newton_krylov\", or remove the key and use iter_limit",
					name);
		else if (!(number(dErr) > 0.0))
			problem(D, dErr, "solver.error_limit = %g must be positive", number(dErr));
	}
	if (dIter != NULL && !(number(dIter) > 0.0))
		problem(D, dIter, "solver.iter_limit = %g must be positive", number(dIter));
	if (dIter == NULL && dErr == NULL) {
		if (D->method & (MET_ANDERSON | MET_NEWTON))
			problem(D, NULL, "solver.method = \"%s\": set solver.iter_limit (the residual of the populations),"
							 " solver.error_limit (their estimated error, and that of rho, ne and J), or both",
					name);
		else
			problem(D, NULL, "solver.iter_limit is required with solver.method = \"%s\"", name);
	}

	/* --- Ng orders and delays are counts, and Ng acceleration is
		   applied every period iterations (B-45) -- ---------------- */

	if (G) {
		int order = integerOf(D, "solver.ng.order", 0);

		if ((d = get(D, "solver.ng.order")) && order < 0)
			problem(D, d, "solver.ng.order = %d must be at least 0", order);
		if ((d = get(D, "solver.ng.delay")) && intOf(d) < 0)
			problem(D, d, "solver.ng.delay = %d must be at least 0", intOf(d));
		if ((d = get(D, "solver.ng.period")) && order > 0 && intOf(d) < 1)
			problem(D, d, "solver.ng.period = %d must be at least 1 when solver.ng.order > 0", intOf(d));
	}
	if (D->method & MET_NG) {
		int order = integerOf(D, "solver.ng.prd.ng_order", 0);

		if ((d = get(D, "solver.ng.prd.ng_order")) && order < 0)
			problem(D, d, "solver.ng.prd.ng_order = %d must be at least 0", order);
		if ((d = get(D, "solver.ng.prd.ng_delay")) && intOf(d) < 0)
			problem(D, d, "solver.ng.prd.ng_delay = %d must be at least 0", intOf(d));
		if ((d = get(D, "solver.ng.prd.ng_period")) && order > 0 && intOf(d) < 1)
			problem(D, d, "solver.ng.prd.ng_period = %d must be at least 1 when solver.ng.prd.ng_order > 0",
					intOf(d));
	}

	/* --- The ranges of the settings of anderson and newton_krylov
		   (one message each, counted as conflicts) -- --------------- */

	if (D->method & MET_ANDERSON) {
		if ((d = get(D, "solver.anderson.depth")) && (intOf(d) < 0 || intOf(d) > 50))
			rangeConflict(D, &Nconflict, d, "solver.anderson.depth = %d is out of range (0 .. 50)", intOf(d));
		if ((d = get(D, "solver.anderson.delay")) && intOf(d) < 0)
			rangeConflict(D, &Nconflict, d, "solver.anderson.delay = %d is out of range (>= 0)", intOf(d));
		if ((d = get(D, "solver.anderson.cond_max")) && !(number(d) > 1.0))
			rangeConflict(D, &Nconflict, d, "solver.anderson.cond_max = %g is out of range (> 1)", number(d));
		if ((d = get(D, "solver.anderson.safeguard")) && !(number(d) >= 0.0))
			rangeConflict(D, &Nconflict, d, "solver.anderson.safeguard = %g is out of range (>= 0, 0 = off)",
						  number(d));
		if ((d = get(D, "solver.anderson.safeguard_window")) &&
			(intOf(d) < 1 || intOf(d) > ANDERSON_WINDOW_MAX))
			rangeConflict(D, &Nconflict, d, "solver.anderson.safeguard_window = %d is out of range (1 .. %d)",
						  intOf(d), ANDERSON_WINDOW_MAX);
	}
	if (D->method & MET_NEWTON) {
		if ((d = get(D, "solver.newton.noise")) && !(number(d) > 0.0 && number(d) < 1.0))
			rangeConflict(D, &Nconflict, d, "solver.newton.noise = %g is out of range (0 .. 1)", number(d));
		if ((d = get(D, "solver.newton.krylov_max")) && (intOf(d) < 1 || intOf(d) > 200))
			rangeConflict(D, &Nconflict, d, "solver.newton.krylov_max = %d is out of range (1 .. 200)", intOf(d));
		if ((d = get(D, "solver.newton.eta_max")) && !(number(d) > 0.0 && number(d) < 1.0))
			rangeConflict(D, &Nconflict, d, "solver.newton.eta_max = %g is out of range (0 .. 1)", number(d));
	}

	/* --- What only the Ng solver does: hydrostatic equilibrium, and
		   the background that is recomputed from the state -- -------- */

	if ((d = get(D, "atmosphere.hydrostatic")) != NULL && d->u.boolean && !(D->method & MET_NG))
		rangeConflict(D, &Nconflict, d,
					  "atmosphere.hydrostatic = true changes the atmosphere between iterations: use"
					  " solver.method = \"ng\" (now \"%s\") or hydrostatic = false",
					  name);
	if (!strcmp(stringOf(D, "chemistry.solve_ne", "none"), "iteration") && !(D->method & MET_NG)) {
		if ((d = get(D, "storage.background.reuse")) != NULL && d->u.boolean)
			rangeConflict(D, &Nconflict, d,
						  "solver.method = \"%s\" with chemistry.solve_ne = \"iteration\" recomputes the"
						  " background from the state: use \"ng\" or storage.background.reuse = false",
						  name);
		if ((d = get(D, "chemistry.non_ice")) != NULL && d->u.boolean)
			rangeConflict(D, &Nconflict, d,
						  "solver.method = \"%s\" with chemistry.solve_ne = \"iteration\" computes the"
						  " chemical equilibrium from the state: use \"ng\" or chemistry.non_ice = false",
						  name);
		if ((d = get(D, "storage.background.double_precision")) != NULL && !d->u.boolean)
			rangeConflict(D, &Nconflict, d,
						  "solver.method = \"%s\" with chemistry.solve_ne = \"iteration\" has ne in the"
						  " state, and the background must then be stored in double: set"
						  " storage.background.double_precision = true or leave it out",
						  name);
	}
	if (Nconflict > 0)
		problem(D, NULL, "solver.method = \"%s\": %d setting%s conflict%s with it; see the messages above."
						 " docs/SOLVER.md describes the solvers and their keys",
				name, Nconflict, (Nconflict > 1) ? "s" : "", (Nconflict > 1) ? "" : "s");
}
/* ------- end ---------------------------- checkSolver ------------- */

/* ------- begin -------------------------- checkRunTable ----------- */

static const char *const runGeometryNames[] = {"plane_1d", "plane_2d", "plane_3d", "columns", NULL};
static const char *const runModeNames[]     = {"run", "gcheck", "ray", NULL};

/* The values of run.geometry and run.mode: names of the schema (rh settles
   which geometry and mode the run has, run.c) -- ----------------- */

static void checkRunTable(Doc *D)
{
	const toml_datum_t *d;
	char                list[MAX_LINE_SIZE];
	int                 i;

	if ((d = get(D, "run.geometry")) != NULL) {
		i = indexOfString(runGeometryNames, d->u.s);
		if (i < 0) {
			listStrings(list, sizeof(list), runGeometryNames);
			problem(D, d, "run.geometry = \"%s\" is not one of %s", d->u.s, list);
		}
	}
	if ((d = get(D, "run.mode")) != NULL) {
		i = indexOfString(runModeNames, d->u.s);
		if (i < 0) {
			listStrings(list, sizeof(list), runModeNames);
			problem(D, d, "run.mode = \"%s\" is not one of %s", d->u.s, list);
		}
	}
}
/* ------- end ---------------------------- checkRunTable ----------- */

/* ------- begin -------------------------- checkRay ---------------- */

/* ray mode starts from the J and the populations of the main run, which are in its state.h5 */

static void rayNeedsRestart(Doc *D)
{
	if (get(D, "restart.state_file") == NULL || !isTrue(D, "restart.j"))
		problem(D, NULL, "run.mode = \"ray\" needs restart.state_file and restart.j = true: ray mode starts from the state.h5 of an earlier run");
}

/* [ray] is the table of ray mode and of nothing else; in ray mode it
   has the direction of its geometry (keys of another geometry were
   reported with the other geometry-only keys) and the ranges of
   ray.input (CONFIG.md 5.3): 1-D muz in (0, 1]; 2-D mux in (-1, 1),
   muz in (0, 1], mux^2 + muz^2 at most 1 + MU_SUMSQ_TOL; 3-D mux and
   muy in (-1, 1), mux^2 + muy^2 below 1 (B-34). The indices of
   ray.wavelengths are checked against the wavelength grid when it is
   made (ray.c) -- ---------------------------------------------- */

static void checkRay(Doc *D)
{
	const toml_datum_t *first = NULL, *mux = get(D, "ray.mux"), *muy = get(D, "ray.muy"),
					   *muz = get(D, "ray.muz");
	bool_t rayMode          = (D->rh->commandline.mode == RUN_MODE_RAY);
	int    n;

	for (n = 0; n < tomlNkeys && first == NULL; n++)
		if (!strncmp(tomlKeys[n].key, "ray.", 4)) first = D->val[n];

	if (!rayMode) {
		if (rayTablePresent(D))
			problem(D, first, "[ray] is for run.mode = \"ray\" (this run's mode is \"%s\")",
					runModeNames[D->rh->commandline.mode]);
		return;
	}

	if (D->raysAt != NULL) {
		/* --- The directions are in [[output.rays]] (readOutputRays) -- */

		rayNeedsRestart(D);
		return;
	}
	if (D->geom & (G1 | G2) && muz == NULL)
		problem(D, NULL, "ray.muz is required in ray mode in %s", geomName(D->geom));
	if (D->geom & (G2 | G3) && mux == NULL)
		problem(D, NULL, "ray.mux is required in ray mode in %s", geomName(D->geom));
	if (D->geom & G3 && muy == NULL) problem(D, NULL, "ray.muy is required in ray mode in plane_3d");

	/* --- The ranges: the rules of ray.input (rayCosineFaults) -- ---- */

	if ((muz != NULL || !(D->geom & (G1 | G2))) && (mux != NULL || !(D->geom & (G2 | G3))) &&
		(muy != NULL || !(D->geom & G3))) {
		RayOptions ray;
		double     sumsq;
		unsigned   faults;

		memset(&ray, 0, sizeof(ray));
		if (muz != NULL) ray.muz = number(muz);
		if (mux != NULL) ray.mux = number(mux);
		if (muy != NULL) ray.muy = number(muy);
		faults = rayCosineFaults(D->rh->model->topology, &ray, &sumsq);
		if (faults & RAY_FAULT_MUZ) problem(D, muz, "ray.muz = %g does not lie in the interval (0, 1]", ray.muz);
		if (faults & RAY_FAULT_MUX) problem(D, mux, "ray.mux = %g does not lie in the interval (-1, 1)", ray.mux);
		if (faults & RAY_FAULT_MUY) problem(D, muy, "ray.muy = %g does not lie in the interval (-1, 1)", ray.muy);
		if (faults & RAY_FAULT_SUMSQ) {
			if (D->geom == G2)
				problem(D, mux,
						"ray.mux = %.12g and ray.muz = %.12g are inconsistent: mux^2 + muz^2 = %.12g exceeds 1",
						ray.mux, ray.muz, sumsq);
			else
				problem(D, mux,
						"ray.mux = %.12g and ray.muy = %.12g leave no upward component: mux^2 + muy^2 = %.12g is not"
						" below 1",
						ray.mux, ray.muy, sumsq);
		}
	}
	rayNeedsRestart(D);
}
/* ------- end ---------------------------- checkRay ---------------- */

/* ------- begin -------------------------- checkColumns -------------- */

/* The geometry "columns" (Q-89): [columns] and output.columns_file belong to it and to nothing else; its
   values; what it does not do in part 1 (the stores and the analysis files are in memory and off, the field
   and the boundary radiation are the cube's) is refused, naming the key -- --------------------- */

static void checkColumns(Doc *D)
{
	const toml_datum_t *d;
	int                 n;

	if (!D->columns) {
		for (n = 0; n < tomlNkeys; n++)
			if (D->val[n] != NULL && (!strncmp(tomlKeys[n].key, "columns.", 8) || !strcmp(tomlKeys[n].key, "output.columns_file")))
				problem(D, D->val[n], "%s is for the geometry \"columns\" only (run.geometry = \"columns\"; this run is %s)",
						tomlKeys[n].key, geomName(D->geom));
		return;
	}
	if (D->rh->commandline.mode != RUN_MODE_RUN)
		problem(D, NULL, "the geometry \"columns\" has run mode \"run\" only (run.mode = \"gcheck\" and \"ray\" are not available for a cube)");
	if ((d = get(D, "columns.snapshot")) != NULL && intOf(d) < 0) problem(D, d, "columns.snapshot = %d must be at least 0", intOf(d));
	{
		static const char *const axis[2] = {"x", "y"};
		int                      a;

		for (a = 0; a < 2; a++) {
			char start[32], end[32], step[32];

			snprintf(start, sizeof start, "columns.%s_start", axis[a]);
			snprintf(end, sizeof end, "columns.%s_end", axis[a]);
			snprintf(step, sizeof step, "columns.%s_step", axis[a]);
			if ((d = get(D, start)) != NULL && intOf(d) < 0) problem(D, d, "%s = %d must be at least 0", start, intOf(d));
			if ((d = get(D, step)) != NULL && intOf(d) < 1) problem(D, d, "%s = %d must be at least 1", step, intOf(d));
			if ((d = get(D, end)) != NULL && intOf(d) < 1)
				problem(D, d, "%s = %d must be at least 1 (the end is exclusive, as Python's range; leave it out for all)", end, intOf(d));
			if (get(D, end) != NULL && intOf(get(D, end)) <= integerOf(D, start, 0))
				problem(D, get(D, end), "%s = %d is not above %s = %d: no column", end, intOf(get(D, end)), start, integerOf(D, start, 0));
		}
	}
	if ((d = get(D, "columns.gravity")) != NULL && !(number(d) > 0.0 && number(d) < 12.0))
		problem(D, d, "columns.gravity = %g is log10 of g in cm s^-2 (the default 4.44 is 27 400 cm s^-2)", number(d));
	if ((d = get(D, "columns.vturb_multiplier")) != NULL && !(number(d) >= 0.0))
		problem(D, d, "columns.vturb_multiplier = %g must be at least 0", number(d));
	if ((d = get(D, "columns.write_populations")) != NULL && d->u.boolean)
		problem(D, d, "columns.write_populations = true: the populations of the columns are not written yet");
	if ((d = get(D, "columns.precision")) != NULL && strcmp(d->u.s, "single") && strcmp(d->u.s, "double"))
		problem(D, d, "columns.precision = \"%s\" is not one of \"single\" and \"double\"", d->u.s);
	if ((d = get(D, "columns.max_failures")) != NULL && intOf(d) < 0)
		problem(D, d, "columns.max_failures = %d must be at least 0 (0: no limit)", intOf(d));

	/* --- Memory stores, no analysis files: a column run writes columns.h5 and stats.toml -- */

	{
		static const char *const store[] = {"storage.background.store", "storage.prd_weights.store", "storage.imu.store", NULL};

		for (n = 0; store[n] != NULL; n++)
			if ((d = get(D, store[n])) != NULL && !strcmp(d->u.s, "file"))
				problem(D, d, "%s = \"file\": the geometry \"columns\" keeps the stores in memory (a file store belongs to one run, not to a"
							  " sequence of columns)",
						store[n]);
	}
	{
		static const char *const off[] = {"output.j", "output.jgas", "output.opacity", "output.radrate",
										  "output.collrate", "output.damping", "output.metals", "output.background", NULL};

		for (n = 0; off[n] != NULL; n++)
			if (isTrue(D, off[n]))
				problem(D, get(D, off[n]), "%s = true: the geometry \"columns\" writes no analysis or restart file (only columns.h5 and stats.toml)", off[n]);
	}
	{
		static const char *const none[] = {"restart.state_file", "restart.j", "restart.jgas", "restart.imu_file",
										   "atmosphere.itop_file", NULL};

		for (n = 0; none[n] != NULL; n++)
			if ((d = get(D, none[n])) != NULL && !(d->type == TOML_BOOLEAN && !d->u.boolean))
				problem(D, d, "%s: not available in the geometry \"columns\" (every column starts cold, and the top has no radiation)", none[n]);
	}
	if (isTrue(D, "atmosphere.hydrostatic"))
		problem(D, get(D, "atmosphere.hydrostatic"), "atmosphere.hydrostatic = true: the cube has a height scale and no column mass");
	if (isTrue(D, "chemistry.non_ice"))
		problem(D, get(D, "chemistry.non_ice"), "chemistry.non_ice = true: the molecular concentrations of one earlier run do not fit the columns of a cube");
	if (D->raysAt != NULL) problem(D, D->raysAt, "[[output.rays]]: not available in the geometry \"columns\" (the spectrum at every ray of the model is in columns.h5)");
}
/* ------- end ---------------------------- checkColumns -------------- */

/* ------- begin -------------------------- checkCheckpoint ---------- */

/* [checkpoint] and rh --restart (Q-113): checkpoints are for a run of plane_1d, plane_2d or plane_3d of the three G
   solvers; the table is refused in the other modes, with solver.method = "ng" (and so with hydrostatic
   equilibrium; wishlist F-22) and prd.angle_dependence = "full". restart.* is allowed with it: a run that starts from
   an earlier run's state.h5 can be checkpointed, and on --restart the checkpoint supersedes the restart files.
   --restart asks the same of the configuration. A conflict stops here, naming both keys -- ---------------- */

static void checkCheckpoint(Doc *D)
{
	const toml_datum_t *d;
	char                what[64];
	bool_t              table = FALSE;
	int                 n, t;

	for (t = 0; t < tomlNtables; t++)
		if (!strcmp(tomlTables[t].name, "checkpoint") && D->tablePresent[t]) table = TRUE;
	for (n = 0; n < tomlNkeys; n++)
		if (D->val[n] != NULL && !strncmp(tomlKeys[n].key, "checkpoint.", 11)) table = TRUE;
	if (!table && !D->rh->commandline.restart) return;
	snprintf(what, sizeof what, "%s", table ? "[checkpoint]" : "--restart");

	if (table && (D->columns || D->rh->commandline.mode != RUN_MODE_RUN)) {
		if (D->columns)
			problem(D, NULL, "[checkpoint] is for runs of plane_1d, plane_2d and plane_3d: the geometry \"columns\" resumes per column (columns.rerun)");
		else
			problem(D, NULL, "[checkpoint] is for run mode only (the mode is ray or gcheck)");
	}
	if (D->method & MET_NG)
		problem(D, get(D, "solver.method"),
				"%s with solver.method = \"ng\": a checkpoint holds the state of the anderson, newton_krylov and fixed_point solvers (ng is not"
				" available: wishlist F-22)",
				what);
	if (isTrue(D, "atmosphere.hydrostatic"))
		problem(D, get(D, "atmosphere.hydrostatic"), "%s with atmosphere.hydrostatic = true: not available (hydrostatic equilibrium is for solver.method = \"ng\"; wishlist F-22)", what);
	if ((d = get(D, "prd.angle_dependence")) != NULL && !strcmp(d->u.s, "full"))
		problem(D, d, "%s with prd.angle_dependence = \"full\": not available (the angle-dependent intensities are not in a checkpoint)", what);
	if ((d = get(D, "checkpoint.every_iterations")) != NULL && intOf(d) < 0)
		problem(D, d, "checkpoint.every_iterations = %d must be at least 0 (0: no periodic checkpoint)", intOf(d));
	{
		static const char *const lv[2] = {"checkpoint.level", "checkpoint.level_on_stop"};

		for (n = 0; n < 2; n++)
			if ((d = get(D, lv[n])) != NULL && strcmp(d->u.s, "exact") != 0 && strcmp(d->u.s, "compact") != 0)
				problem(D, d, "%s = \"%s\" must be \"exact\" or \"compact\"", lv[n], d->u.s);
	}
	if ((d = get(D, "checkpoint.file")) != NULL) {
		if (d->u.s[0] == '\0' || !strcmp(d->u.s, "none"))
			problem(D, d, "checkpoint.file = \"%s\": give a file name", d->u.s);
		else if (strchr(d->u.s, '/') != NULL)
			problem(D, d, "checkpoint.file = \"%s\" has a '/': the file goes to output.dir, give a name without a path", d->u.s);
		else {
			static const char *const h5key[5]  = {"output.result_file", "output.state_file", "output.diagnostics_file", "output.rays_file", "output.columns_file"};
			static const char *const h5dflt[5] = {"result.h5", "state.h5", "diagnostics.h5", "rays.h5", "columns.h5"};

			for (n = 0; n < 5; n++)
				if (!strcmp(d->u.s, stringOf(D, h5key[n], h5dflt[n])))
					problem(D, d, "checkpoint.file and %s are both \"%s\": the files must differ", h5key[n], d->u.s);
		}
	}
}
/* ------- end ---------------------------- checkCheckpoint ---------- */

/* ------- begin -------------------------- checkDepthCut ------------ */

/* atmosphere.depth_cut.t_max (Q-171) and atmosphere.depth_refine.* (Q-172): the values, and (columns geometry only) the
   starts that read depth-indexed data of an earlier run (populations, J, Jgas, I(mu) or the molecular concentrations
   of files): refused, naming both keys; every column has a grid of its own, and files come across grids with Q-106.
   (rh --restart is refused in the columns geometry whatever the keys are.) In the 1-D geometry they are not refused (Q-173): the files and the checkpoint are read on the grid of
   the run, as set after the cut and the refinement, and the checks they have (the number of depth points, the
   atmosphere hash of state.h5, the provenance of a checkpoint) apply as for any run; columns.warm_start is not
   refused either (the chain moves by column mass). (The keys of 2-D and 3-D are refused as any key of another
   geometry: checkRest) -- ---------------- */

static void checkDepthRefine(Doc *D)
{
	const toml_datum_t *en = get(D, "atmosphere.depth_refine.enabled"), *pts = get(D, "atmosphere.depth_refine.points"), *tau = get(D, "atmosphere.depth_refine.tau_max"),
					   *tw = get(D, "atmosphere.depth_refine.t_weight");

	if (pts != NULL && intOf(pts) != 0 && (intOf(pts) < 3 || intOf(pts) > 100000))
		problem(D, pts, "atmosphere.depth_refine.points = %d is the number of depth points of the refined grid: it must be 3 to 100000 (or 0 for as many as the atmosphere has after a cut)", intOf(pts));
	if (tau != NULL && !(isfinite(number(tau)) && number(tau) > 0.0))
		problem(D, tau, "atmosphere.depth_refine.tau_max = %g is an optical depth at 500 nm: it must be finite and above 0", number(tau));
	if (tw != NULL && !(isfinite(number(tw)) && number(tw) > 0.0))
		problem(D, tw, "atmosphere.depth_refine.t_weight = %g is the factor of the temperature term of the measure: it must be finite and above 0", number(tw));
	if ((en == NULL || !isTrue(D, "atmosphere.depth_refine.enabled")) && (pts != NULL || tau != NULL || tw != NULL))
		problem(D, (pts != NULL) ? pts : (tau != NULL) ? tau
													   : tw,
				"%s is set, but the refinement is not enabled: set atmosphere.depth_refine.enabled = true, or remove the key",
				(pts != NULL) ? "atmosphere.depth_refine.points" : (tau != NULL) ? "atmosphere.depth_refine.tau_max"
																				 : "atmosphere.depth_refine.t_weight");
}

/* the keys that change the depth grid and are set, as "a", "b" or "a and b"; NULL when none */

static const char *depthGridKeys(Doc *D, const toml_datum_t **at)
{
	bool_t cut = get(D, "atmosphere.depth_cut.t_max") != NULL, refine = isTrue(D, "atmosphere.depth_refine.enabled");

	*at = cut ? get(D, "atmosphere.depth_cut.t_max") : get(D, "atmosphere.depth_refine.enabled");
	if (cut && refine) return "atmosphere.depth_cut.t_max and atmosphere.depth_refine.enabled";
	if (cut) return "atmosphere.depth_cut.t_max";
	return refine ? "atmosphere.depth_refine.enabled" : NULL;
}

static void checkDepthCut(Doc *D)
{
	const toml_datum_t *cut     = get(D, "atmosphere.depth_cut.t_max"), *d;
	static const char   later[] = "not available with a depth cut or refinement in the columns geometry, where every column has its own depth grid (Q-106)";
	const char         *keys;
	int                 n;

	if (cut != NULL && !(isfinite(number(cut)) && number(cut) > 0.0))
		problem(D, cut, "atmosphere.depth_cut.t_max = %g is a temperature in K: it must be finite and above 0", number(cut));
	checkDepthRefine(D);
	if ((keys = depthGridKeys(D, &d)) == NULL || !D->columns) return;
	{
		static const char *const file[] = {"restart.state_file", "restart.j", "restart.jgas", "restart.imu_file", "chemistry.non_ice_file", NULL};

		for (n = 0; file[n] != NULL; n++)
			if (get(D, file[n]) != NULL && !(get(D, file[n])->type == TOML_BOOLEAN && !get(D, file[n])->u.boolean))
				problem(D, get(D, file[n]),
						"%s with %s: the populations, J or concentrations of an earlier run are on the depth points of the atmosphere as read: %s",
						file[n], keys, later);
	}
	for (n = 0; n < D->Natoms; n++)
		if (D->atoms[n].initial == OLD_POPULATIONS)
			problem(D, D->atoms[n].at, "initial = \"old_populations\" with %s: the populations of an earlier run are on the depth points of the atmosphere as read: %s", keys, later);
	for (n = 0; n < D->Nmolecules; n++)
		if (D->molecules[n].initial == OLD_POPULATIONS)
			problem(D, D->molecules[n].at, "initial = \"old_populations\" with %s: the populations of an earlier run are on the depth points of the atmosphere as read: %s", keys, later);
}
/* ------- end ---------------------------- checkDepthCut ------------ */

/* ------- begin -------------------------- checkRest --------------- */

/* The other checks of the file: the geometry rules, the physics keys,
   the polarization, the background, the required keys and the interim
   rules -- ---------------------------------------------------------- */

static void checkPrdFactors(Doc *D)
{
	const toml_datum_t *d;

	if ((d = get(D, "prd.damping")) != NULL && !(number(d) > 0.0 && number(d) <= 1.0))
		problem(D, d, "prd.damping = %g should be in (0, 1]", number(d));
	if ((d = get(D, "prd.rebuild_factor")) != NULL && !(number(d) >= 0.0 && isfinite(number(d))))
		problem(D, d, "prd.rebuild_factor = %g should be a finite number of at least 0", number(d));
	if ((d = get(D, "prd.angle_switch")) != NULL && !(number(d) >= 0.0 && isfinite(number(d))))
		problem(D, d, "prd.angle_switch = %g should be a finite number of at least 0", number(d));
}

static void checkRest(Doc *D)
{
	const toml_datum_t *d, *dField;
	bool_t              hasField;
	int                 n;

	/* --- run.geometry and run.mode: the program's, or settled by rh -- ------ */

	checkRunTable(D);

	/* --- gcheck checks the map G of the fixed-point solver -- -------- */

	if (D->rh->commandline.mode == RUN_MODE_GCHECK && !(D->method & MET_FIXED))
		problem(D, get(D, "solver.method"),
				"gcheck mode checks the map G of solver.method = \"fixed_point\" (now \"%s\"): set"
				" solver.method = \"fixed_point\", with the settings it requires",
				D->methodName);

	/* --- Keys of one geometry only (they are errors in the others) - */

	for (n = 0; n < tomlNkeys; n++) {
		const KeyDef *kd = &tomlKeys[n];

		if (D->val[n] != NULL && kd->geom != 0 && !(kd->geom & D->geom))
			problem(D, D->val[n], "%s is for %s only (this program is for %s)", kd->key, geomName(kd->geom),
					geomName(D->geom));
	}

	checkAngles(D);
	checkFullPrdRays(D);
	checkRay(D);

	if ((d = get(D, "wavelengths.reference_nm")) != NULL) {
		if (D->geom == G1 && !(number(d) > 0.0))
			problem(D, d, "wavelengths.reference_nm = %g should be larger than 0.0 in plane_1d (the conversion"
						  " of the depth scale uses it)",
					number(d));
		else if (D->geom != G1 && number(d) < 0.0)
			problem(D, d, "wavelengths.reference_nm = %g should be larger than or equal to 0.0", number(d));
	}

	/* --- Counts and limits that need no other key (CONFIG.md 3) -- --- */

	if ((d = get(D, "run.threads")) != NULL && intOf(d) < 1)
		problem(D, d, "run.threads = %d must be at least 1", intOf(d));
	if ((d = get(D, "solver.n_max_iter")) != NULL && intOf(d) < 0)
		problem(D, d, "solver.n_max_iter = %d must be at least 0", intOf(d));
	if ((d = get(D, "prd.n_max_iter")) != NULL && intOf(d) < 0)
		problem(D, d, "prd.n_max_iter = %d must be at least 0 (0: all lines CRD)", intOf(d));
	if ((d = get(D, "solver.i_sum")) != NULL && intOf(d) < -1)
		problem(D, d, "solver.i_sum = %d must be -1 (the row with the largest population) or a level index"
					  " of every active atom",
				intOf(d));
	if ((d = get(D, "solver.ng.collisional_relaxation.n_step")) != NULL && intOf(d) < 0)
		problem(D, d, "solver.ng.collisional_relaxation.n_step = %d must be at least 0", intOf(d));

	checkPrdFactors(D);

	/* --- Polarization (rows 13 to 16) -- ---------------------------- */

	dField   = get(D, "polarization.field_file");
	hasField = (dField != NULL);
	{
		const char         *mode  = stringOf(D, "polarization.mode", "none");
		const toml_datum_t *dB    = get(D, "polarization.b_char_tesla");
		const toml_datum_t *dMode = get(D, "polarization.mode");

		if (D->columns && hasField)
			problem(D, dField, "polarization.field_file in the geometry \"columns\": the magnetic field is that of the cube"
							   " (has_B = 1; polarization.mode says whether it is used)");
		else if (hasField) {
			if (!strcmp(mode, "none"))
				problem(D, dMode ? dMode : dField,
						"polarization.mode is \"none\", but polarization.field_file is given: set"
						" polarization.mode to \"field_free\" or \"full_stokes\" when doing polarization"
						" calculations");
			if (dB == NULL || number(dB) == 0.0)
				Warning(D->rh, "readConfigToml",
						"%s: polarization.b_char_tesla is not set or zero, with a magnetic field file: the"
						" wavelength grids of the line profiles do not take account of Zeeman splitting",
						D->file);
		} else if (D->columns) {
			/* (the cube holds the field: it is used when polarization.mode is not "none", and
				the run says so at the start when the cube has none) */
		} else {
			if (dB != NULL)
				problem(D, dB, "polarization.b_char_tesla is set, but no magnetic field is read"
							   " (polarization.field_file is not set)");
			if ((d = get(D, "polarization.field_format")) != NULL)
				problem(D, d, "polarization.field_format is set, but no magnetic field is read"
							  " (polarization.field_file is not set)");
			if (strcmp(mode, "none") && !isTrue(D, "polarization.background_polarization"))
				problem(D, dMode, "polarization.mode = \"%s\" without a magnetic field file needs"
								  " polarization.background_polarization = true",
						mode);
		}
	}

	/* --- Hydrostatic equilibrium is for 1-D plane parallel only -- -- */

	if ((d = get(D, "atmosphere.hydrostatic")) != NULL && d->u.boolean && D->geom != G1)
		problem(D, d, "atmosphere.hydrostatic = true: hydrostatic equilibrium can only be calculated in"
					  " plane_1d (this program is for %s)",
				geomName(D->geom));

	/* --- Background scattering at each wavelength (row 23) -- ------- */

	{
		const toml_datum_t *dIter = get(D, "background.scattering.iter_limit");
		int                 nIter = integerOf(D, "background.scattering.n_max_iter", 50);

		if ((d = get(D, "background.scattering.n_max_scatter")) && intOf(d) < 0)
			problem(D, d, "background.scattering.n_max_scatter = %d should be at least 0", intOf(d));
		if ((d = get(D, "background.scattering.n_max_iter")) && intOf(d) < 0)
			problem(D, d, "background.scattering.n_max_iter = %d should be at least 0 (0 = lambda iteration)",
					intOf(d));
		if ((d = get(D, "background.scattering.anderson_depth")) && (intOf(d) < 0 || intOf(d) > 50))
			problem(D, d, "background.scattering.anderson_depth = %d should be in 0 .. 50", intOf(d));
		if (dIter != NULL && nIter > 0 && !(number(dIter) > 0.0))
			problem(D, dIter, "background.scattering.iter_limit = %g should be larger than 0 when"
							  " background.scattering.n_max_iter > 0",
					number(dIter));
		if ((d = get(D, "background.scattering.linear_albedo")) && !(number(d) >= 0.0))
			problem(D, d, "background.scattering.linear_albedo = %g should be at least 0 (>= 1 = never)",
					number(d));
		if ((d = get(D, "background.scattering.linear_tau")) && !(number(d) >= 0.0))
			problem(D, d, "background.scattering.linear_tau = %g should be at least 0", number(d));
	}

	checkSolver(D);
	checkColumns(D);
	checkCheckpoint(D);
	checkDepthCut(D);

	/* --- The required keys (Q-72 b interim rules for the last two) -- */

	{
		static const char *const required[] = {"atmosphere.file", "abundances.file", "lines.vmicro_kms",
											   "solver.n_max_iter", NULL};

		for (n = 0; required[n]; n++)
			if (get(D, required[n]) == NULL) problem(D, NULL, "the key %s is required", required[n]);
	}

	/* --- [storage.background]: the store is "memory" (the default) or
		   "file"; the file, its reuse and the file of the ray belong to
		   the file store (Q-75) -- ---------------------------------- */

	{
		const toml_datum_t *dStore = get(D, "storage.background.store");
		const char         *store  = stringOf(D, "storage.background.store", "memory");

		if (dStore != NULL && strcmp(store, "memory") && strcmp(store, "file"))
			problem(D, dStore, "storage.background.store = \"%s\" should be \"memory\" or \"file\"", store);
		else if (!strcmp(store, "memory")) {
			if ((d = get(D, "storage.background.file")) != NULL)
				problem(D, d, "storage.background.file needs storage.background.store = \"file\": the memory store"
							  " has no file");
			if ((d = get(D, "storage.background.reuse")) != NULL)
				problem(D, d, "storage.background.reuse needs storage.background.store = \"file\": in memory there"
							  " is nothing to reuse");
			if ((d = get(D, "ray.background_file")) != NULL)
				problem(D, d, "ray.background_file needs storage.background.store = \"file\": the memory store"
							  " has no file");
		}
	}

	/* --- [storage.prd_weights]: "memory" (the default) or "file", one
		   scratch file per line (Q-76) -- ------------------------------ */

	{
		const toml_datum_t *dStore = get(D, "storage.prd_weights.store");
		const char         *store  = stringOf(D, "storage.prd_weights.store", "memory");

		if (dStore != NULL && strcmp(store, "memory") && strcmp(store, "file"))
			problem(D, dStore, "storage.prd_weights.store = \"%s\" should be \"memory\" or \"file\"", store);
	}

	/* --- [storage.imu]: the specific intensities of angle-dependent PRD
		   (prd.angle_dependence = "full"), "memory" (the default) or
		   "file". A restart with the memory store has the program fill the
		   store from the file of the earlier run (Q-77 b) -- ---------- */

	{
		const toml_datum_t *dStore = get(D, "storage.imu.store");
		const char         *store  = stringOf(D, "storage.imu.store", "memory");

		if (dStore != NULL && strcmp(store, "memory") && strcmp(store, "file"))
			problem(D, dStore, "storage.imu.store = \"%s\" should be \"memory\" or \"file\"", store);
	}

	/* --- Restart and the other interim rules -- --------------------- */

	if (isTrue(D, "restart.j")) {
		for (n = 0; n < D->Natoms; n++)
			if (D->atoms[n].active && D->atoms[n].initial != OLD_POPULATIONS)
				problem(D, D->atoms[n].at,
						"restart.j is true, so every active atom must have initial = \"old_populations\""
						" (read from restart.state_file); %s does not",
						D->atoms[n].file ? D->atoms[n].file : "an active atom");
	}
	if (!isTrue(D, "restart.j") && (d = get(D, "restart.imu_file")) != NULL)
		problem(D, d, "restart.imu_file is the angle-dependent intensities of the J of an earlier run and needs"
					  " restart.j = true");
	if ((d = get(D, "restart.imu_file")) != NULL && d->u.s[0] == '\0')
		problem(D, d, "restart.imu_file is an empty string: give a path");
	if ((d = get(D, "restart.state_file")) != NULL && d->u.s[0] == '\0')
		problem(D, d, "restart.state_file is an empty string: give a path");
	if ((d = get(D, "restart.state_file")) != NULL && !strcmp(d->u.s, "none"))
		problem(D, d, "restart.state_file = \"none\": name the state.h5 of the earlier run, or leave the key out");
	if (get(D, "restart.state_file") == NULL) {
		if (isTrue(D, "restart.j"))
			problem(D, get(D, "restart.j"), "restart.j = true needs restart.state_file (the state.h5 of the earlier run, written with output.j = true)");
		if (isTrue(D, "restart.jgas"))
			problem(D, get(D, "restart.jgas"),
					"restart.jgas = true needs restart.state_file (the state.h5 of the earlier run, written with output.jgas = true)");
	} else {
		bool_t takes = isTrue(D, "restart.j") || isTrue(D, "restart.jgas");

		for (n = 0; n < D->Natoms; n++) takes = takes || D->atoms[n].initial == OLD_POPULATIONS;
		for (n = 0; n < D->Nmolecules; n++) takes = takes || D->molecules[n].initial == OLD_POPULATIONS;
		if (!takes)
			problem(D, get(D, "restart.state_file"),
					"restart.state_file is not used: nothing restarts from it (restart.j or restart.jgas is true, or an atom or molecule has"
					" initial = \"old_populations\")");
	}

	/* --- The HDF5 files of [output] (Q-99): a name in output.dir or "none",
		   not the same file twice -- ------------------------------- */

	{
		static const char *const h5key[4]  = {"output.result_file", "output.state_file", "output.diagnostics_file",
											  "output.rays_file"};
		static const char *const h5dflt[4] = {"result.h5", "state.h5", "diagnostics.h5", "rays.h5"};
		int                      a, b;

		for (a = 0; a < 4; a++) {
			if ((d = get(D, h5key[a])) != NULL && strchr(d->u.s, '/') != NULL)
				problem(D, d, "%s = \"%s\" has a '/': the file goes to output.dir, give a name without a path",
						h5key[a], d->u.s);
			for (b = 0; b < a; b++) {
				const char *na = stringOf(D, h5key[a], h5dflt[a]), *nb = stringOf(D, h5key[b], h5dflt[b]);

				if (strcmp(na, "none") && !strcmp(na, nb))
					problem(D, (get(D, h5key[a]) != NULL) ? get(D, h5key[a]) : get(D, h5key[b]),
							"%s and %s are both \"%s\": the files must differ", h5key[b], h5key[a], na);
			}
		}
	}

	/* --- output.columns_file (Q-89): a name like the four, not the same as one of them -- */

	if (D->columns) {
		const char *nc = stringOf(D, "output.columns_file", "columns.h5");
		int         a;

		if ((d = get(D, "output.columns_file")) != NULL && strchr(d->u.s, '/') != NULL)
			problem(D, d, "output.columns_file = \"%s\" has a '/': the file goes to output.dir, give a name without a path",
					d->u.s);
		if (!strcmp(nc, "none"))
			problem(D, get(D, "output.columns_file"), "output.columns_file = \"none\": the columns geometry writes the columns file and nothing else");
		else
			for (a = 0; a < 4; a++) {
				static const char *const h5key[4]  = {"output.result_file", "output.state_file", "output.diagnostics_file",
													  "output.rays_file"};
				static const char *const h5dflt[4] = {"result.h5", "state.h5", "diagnostics.h5", "rays.h5"};

				if (!strcmp(nc, stringOf(D, h5key[a], h5dflt[a])))
					problem(D, (get(D, "output.columns_file") != NULL) ? get(D, "output.columns_file") : get(D, h5key[a]),
							"output.columns_file and %s are both \"%s\": the files must differ", h5key[a], nc);
			}
	}

	/* --- [data]: a path made from data.dir must fit the structures --- */

	{
		const toml_datum_t *dd  = get(D, "data.dir");
		const char         *dir = (dd != NULL) ? dd->u.s : dataDefaultDir();
		char                path[MAX_VALUE_LENGTH];

		for (n = 0; n < DATA_NPATHS; n++)
			if (get(D, dataPaths[n].key) == NULL && !dataJoin(dir, dataPaths[n].name, path))
				problem(D, dd,
						"%s is not given and \"%s/%s\" is longer than %d characters, which the input"
						" structures hold: give it, or a shorter data.dir",
						dataPaths[n].key, dir, dataPaths[n].name, MAX_VALUE_LENGTH - 1);
	}
	/* --- NON_ICE reads the molecular concentrations of a previous run
		   (B-105): the file is named, and only then -- -------------- */

	{
		const toml_datum_t *dn = get(D, "chemistry.non_ice"), *df = get(D, "chemistry.non_ice_file");

		if (dn != NULL && dn->u.boolean && df == NULL)
			problem(D, dn, "chemistry.non_ice = true needs chemistry.non_ice_file (the molecular"
						   " concentrations of a previous run, B-105)");
		if (df != NULL && !(dn != NULL && dn->u.boolean))
			problem(D, df, "chemistry.non_ice_file needs chemistry.non_ice = true");
		if (df != NULL && !strcmp(df->u.s, "none"))
			problem(D, df, "chemistry.non_ice_file = \"none\": name the file, or leave the key out with"
						   " chemistry.non_ice = false");
	}

	if (D->Natoms == 0) problem(D, D->atomsAt, "species.atoms must have at least one entry (hydrogen first)");
	if (D->Nmolecules == 0)
		problem(D, D->moleculesAt, "species.molecules must have at least one entry (H2 first)");
}
/* ------- end ---------------------------- checkRest --------------- */

/* ------- begin -------------------------- apply ------------------- */

/* The document is valid: its values go into the options, each to its
   field (F-24, Q-162: no keyword table, no setter). The simple keys by
   their target (applySimple), the others by the family they belong to,
   each with the defaults that differ from those of optionsInit; every
   key of the document is marked given (keySet), a value the reader
   makes for a key that is not there is marked derived (--show-config).
   What optionsDerive makes of the values follows (optionsFinish) -- */

static char *copyString(const char *s)
{
	char *copy = (char *) mallocOrAbort(strlen(s) + 1);

	strcpy(copy, s);
	return copy;
}

static void setText(char *field, const char *text)
{
	snprintf(field, MAX_VALUE_LENGTH, "%s", text);
}

static void derive(Doc *D, enum OptionKey key)
{
	D->rh->options->keySet[key] = KEY_DERIVED;
}

static bool_t has(const Doc *D, enum OptionKey key)
{
	return D->val[key] != NULL;
}

RH_NODISCARD static rh_status fillList(RHState *rh, SpeciesList *list, const SpeciesTmp *tmp, int count, const char *stateFile)
{
	int n;

	list->count = 0;
	list->entry = NULL;
	RH_TRY(RH_CALLOC(rh, list->entry, count));
	list->count = count;
	for (n = 0; n < count; n++) {
		list->entry[n].file    = copyString(tmp[n].file);
		list->entry[n].active  = tmp[n].active;
		list->entry[n].initial = tmp[n].initial;

		/* --- The populations of an earlier run are those of restart.state_file (Q-100): the entry carries its name,
			   which is what says "from a file" to the readers and the messages. The rates are not named (the
			   state file has them) -- ------------------------------------------------------------------- */

		list->entry[n].populations_file = (tmp[n].initial == OLD_POPULATIONS && stateFile != NULL) ? copyString(stateFile) : NULL;
		list->entry[n].radrate_file     = NULL;
	}
	return RH_OK;
}

/* --- Every key of the document is given; a simple key's value goes to
	   its target (an enumeration as its code) -- -------------------- */

static void applySimple(Doc *D)
{
	Options *o = D->rh->options;
	int      k;

	for (k = 0; k < tomlNkeys; k++) {
		const toml_datum_t *d  = D->val[k];
		const KeyDef       *kd = &tomlKeys[k];
		void               *t;

		if (d == NULL) continue;
		o->keySet[k] = KEY_SET;
		if ((t = tomlKeyTarget(o, kd)) == NULL) continue;
		switch (kd->type) {
		case K_BOOL: {
			bool_t v = (d->u.boolean) ? TRUE : FALSE;

			memcpy(t, &v, sizeof(v));
			break;
		}
		case K_INT: {
			int v = intOf(d);

			memcpy(t, &v, sizeof(v));
			break;
		}
		case K_FLOAT: {
			double v = number(d);

			memcpy(t, &v, sizeof(v));
			break;
		}
		case K_STRING: snprintf((char *) t, kd->size, "%s", d->u.s); break;
		case K_ENUM: {
			const EnumVal *e = enumOf(kd, d->u.s);

			memcpy(t, &e->code, sizeof(e->code));
			break;
		}
		default: break; /* (the lists have no target) */
		}
	}
}

/* --- [run]: the stop file (run.geometry and run.mode are the program's,
	   which has read them, readRunTable). solver.i_sum not in the file is
	   -1 (the last iteration's sum; legacy requires I_SUM) -- --------- */

static void applyRun(Doc *D)
{
	setText(D->rh->options->stopFile, stringOf(D, "run.stop_file", ""));
	if (!has(D, KEY_SOLVER_I_SUM)) {
		D->rh->options->input.isum = -1;
		derive(D, KEY_SOLVER_I_SUM);
	}
}

/* --- [angles]: the angle set and the number of rays. 1-D: Gauss-Legendre
	   (the angle set NO_SET) or Gauss-Lobatto with angles.n_rays, the
	   vertical and Eddington sets with one ray; 2-D and 3-D: the set, and
	   its counts for "gl" -- --------------------------------------- */

static void applyAngles(Doc *D)
{
	static const enum angleset codeMD[] = {SET_A2, SET_A4, SET_A6, SET_A8, SET_B4, SET_B6, SET_B8, SET_VERTICAL, SET_GL};
	InputData                 *in       = &D->rh->options->input;
	const char                *set      = stringOf(D, "angles.set", (D->geom == G1) ? "gauss_legendre" : "");

	initAngleSet(&in->angleSet);
	if (D->geom == G1) {
		if (!strcmp(set, "gauss_legendre") || !strcmp(set, "gauss_lobatto")) {
			if (!strcmp(set, "gauss_lobatto")) in->angleSet.set = SET_GAUSS_LOBATTO;
			in->Nrays = integerOf(D, "angles.n_rays", 0);
		} else {
			in->angleSet.set = (!strcmp(set, "vertical")) ? SET_VERTICAL : SET_EDDINGTON;
			in->Nrays        = 1;
			derive(D, KEY_ANGLES_N_RAYS);
		}
	} else {
		in->angleSet.set = codeMD[indexOfString(setsMD, set)];
		if (in->angleSet.set == SET_GL) {
			in->angleSet.Ninclination = integerOf(D, "angles.n_inclination", 0);
			in->angleSet.Nazimuth     = integerOf(D, "angles.n_azimuth", 0);
		}
	}
}

/* --- [output] (Q-78 c, Q-99): the directory in front of every output
	   name, the files that are on request (J.dat, Jgas.dat, opacity.out,
	   the rates, the analysis files: the legacy names) and the HDF5
	   files, named or "none" (empty). atmos.out, geometry.out,
	   spectrum.out and molecules.out are always written, under the
	   legacy defaults -- ------------------------------------------- */

static void applyOutput(Doc *D)
{
	static const char *const key[4]   = {"output.result_file", "output.state_file", "output.diagnostics_file", "output.rays_file"};
	static const char *const dflt[4]  = {"result.h5", "state.h5", "diagnostics.h5", "rays.h5"};
	Options                 *o        = D->rh->options;
	InputData               *in       = &o->input;
	char *const              field[4] = {in->resultFile, in->stateFile, in->diagnosticsFile, in->raysFile};
	int                      k;

	if (isTrue(D, "output.radrate")) setText(in->radrateFile, "radrate.out");
	if (isTrue(D, "output.collrate")) setText(in->collrateFile, "collrate.out");
	if (isTrue(D, "output.opacity")) setText(in->opac_output, "opacity.out");
	if (isTrue(D, "output.damping")) setText(in->dampingFile, "damping.out");
	setText(in->outputDir, stringOf(D, "output.dir", ""));
	setText(in->JgasFile, isTrue(D, "output.jgas") ? "Jgas.dat" : "");
	setText(in->JFile, isTrue(D, "output.j") ? "J.dat" : "");
	for (k = 0; k < 4; k++) {
		const char *name = stringOf(D, key[k], dflt[k]);

		setText(field[k], strcmp(name, "none") ? name : "");
	}
	in->outputMetals    = isTrue(D, "output.metals");
	in->outputMolecules = TRUE;
	in->outputBRS       = isTrue(D, "output.background");
	o->outputStats      = isTrue(D, "output.stats");
}

/* --- [storage] (Q-75, Q-76, Q-98): the directory of the scratch files
	   (default output.dir), the stores (default memory), the name of the
	   background file (background.dat, which legacy requires) -- ----- */

static void applyStorage(Doc *D)
{
	InputData *in = &D->rh->options->input;

	setText(in->storageDir, stringOf(D, "storage.dir", stringOf(D, "output.dir", "")));
	in->background_store = (!strcmp(stringOf(D, "storage.background.store", "memory"), "file")) ? BG_STORE_FILE : BG_STORE_MEMORY;
	in->prd_store        = (!strcmp(stringOf(D, "storage.prd_weights.store", "memory"), "file")) ? PRD_STORE_FILE : PRD_STORE_MEMORY;
	in->imu_store        = (!strcmp(stringOf(D, "storage.imu.store", "memory"), "file")) ? IMU_STORE_FILE : IMU_STORE_MEMORY;
	if (!has(D, KEY_STORAGE_BACKGROUND_FILE)) {
		setText(in->background_File, "background.dat");
		derive(D, KEY_STORAGE_BACKGROUND_FILE);
	}
}

/* --- [restart] (Q-77 c, Q-100): J is read from restart.state_file
	   (restart.j); the Imu and Jgas of the earlier run are named or not
	   asked for (Jgas: B-104, a TOML run reads no file that merely is in
	   the directory) -- -------------------------------------------- */

static void applyRestart(Doc *D)
{
	InputData  *in    = &D->rh->options->input;
	const char *state = stringOf(D, "restart.state_file", "");

	in->startJ = isTrue(D, "restart.j") ? OLD_J : NEW_J;
	setText(in->stateRestartFile, state);
	setText(in->JRestartFile, isTrue(D, "restart.j") ? state : "");
	setText(in->ImuRestartFile, stringOf(D, "restart.imu_file", ""));
	setText(in->JgasRestartFile, isTrue(D, "restart.jgas") ? state : "");
}

/* --- polarization.field_format: XDR or the native byte order of the
	   field file (the code of the enumeration is the flag) -- -------- */

static void applyPolarization(Doc *D)
{
	if (has(D, KEY_POLARIZATION_FIELD_FORMAT))
		D->rh->options->input.xdr_endian = enumOf(&tomlKeys[KEY_POLARIZATION_FIELD_FORMAT], D->val[KEY_POLARIZATION_FIELD_FORMAT]->u.s)->code;
}

/* --- [checkpoint] (Q-113, Q-115): present when the table or one of its
	   keys is in the file; level_on_stop defaults to level -- ------- */

static void applyCheckpoint(Doc *D)
{
	CheckpointOptions *ck = &D->rh->options->checkpoint;
	int                n;

	ck->present = FALSE;
	for (n = 0; n < tomlNkeys; n++)
		if (D->val[n] != NULL && !strncmp(tomlKeys[n].key, "checkpoint.", 11)) ck->present = TRUE;
	for (n = 0; n < tomlNtables; n++)
		if (!strcmp(tomlTables[n].name, "checkpoint") && D->tablePresent[n]) ck->present = TRUE;
	ck->everyIterations = integerOf(D, "checkpoint.every_iterations", 0);
	snprintf(ck->file, sizeof(ck->file), "%s", stringOf(D, "checkpoint.file", "checkpoint.h5"));
	ck->level       = !strcmp(stringOf(D, "checkpoint.level", "exact"), "compact");
	ck->levelOnStop = has(D, KEY_CHECKPOINT_LEVEL_ON_STOP) ? !strcmp(stringOf(D, "checkpoint.level_on_stop", "exact"), "compact") : ck->level;
}

/* --- [columns] and output.columns_file of the geometry "columns" (Q-89) -- */

static void applyColumns(Doc *D)
{
	ColumnsOptions     *co = &D->rh->options->columns;
	const toml_datum_t *d;

	if (!D->columns) return;
	co->snapshot         = integerOf(D, "columns.snapshot", 0);
	co->xStart           = integerOf(D, "columns.x_start", 0);
	co->xEnd             = integerOf(D, "columns.x_end", -1);
	co->xStep            = integerOf(D, "columns.x_step", 1);
	co->yStart           = integerOf(D, "columns.y_start", 0);
	co->yEnd             = integerOf(D, "columns.y_end", -1);
	co->yStep            = integerOf(D, "columns.y_step", 1);
	co->gravity          = ((d = get(D, "columns.gravity")) != NULL) ? number(d) : 4.44;
	co->vturbMultiplier  = ((d = get(D, "columns.vturb_multiplier")) != NULL) ? number(d) : 1.0;
	co->warmStart        = isTrue(D, "columns.warm_start");
	co->singlePrecision  = !strcmp(stringOf(D, "columns.precision", "single"), "single");
	co->writePopulations = isTrue(D, "columns.write_populations");
	co->maxFailures      = integerOf(D, "columns.max_failures", 0);
	co->rerun            = isTrue(D, "columns.rerun");
	setText(D->rh->options->input.columnsFile, stringOf(D, "output.columns_file", "columns.h5"));

	/* --- The field is the cube's: a name that is no file (the columns
		   geometry never reads it) -- --------------------------------- */

	if (strcmp(stringOf(D, "polarization.mode", "none"), "none") != 0) {
		setText(D->rh->options->input.Stokes_input, "<cube>");
		derive(D, KEY_POLARIZATION_FIELD_FILE);
	}
}

/* --- [ray] of ray mode (Q-73 c), when [[output.rays]] does not give the
	   directions -- ------------------------------------------------ */

RH_NODISCARD static rh_status applyRay(Doc *D)
{
	RHState            *rh  = D->rh;
	RayOptions         *ray = &rh->options->ray;
	const toml_datum_t *d;

	if (rh->commandline.mode != RUN_MODE_RAY || D->raysAt != NULL) return RH_OK;
	if ((d = get(D, "ray.muz")) != NULL) ray->muz = number(d);
	if ((d = get(D, "ray.mux")) != NULL) ray->mux = number(d);
	if ((d = get(D, "ray.muy")) != NULL) ray->muy = number(d);
	rayDeriveCosines(rh->model->topology, ray);
	if ((d = get(D, "ray.wavelengths")) != NULL) {
		int n;

		ray->wavelengthsInFile = TRUE;
		ray->Nspect            = 0;
		if (d->u.arr.size > 0) {
			RH_TRY(RH_MALLOC(rh, ray->wave_index, d->u.arr.size));
			ray->Nspect = d->u.arr.size;
			for (n = 0; n < ray->Nspect; n++) ray->wave_index[n] = intOf(&d->u.arr.elem[n]);
		}
	}
	ray->asciiInFile = has(D, KEY_RAY_ASCII_TABLE);
	ray->ascii_table = isTrue(D, "ray.ascii_table");
	ray->read        = TRUE;
	return RH_OK;
}

/* --- [data] (Q-74 a): the directory of the tables (the compiled-in
	   default if the file has none), and every table path that the file
	   does not name made from it (derived) -- ---------------------- */

static void applyData(Doc *D)
{
	RHState            *rh  = D->rh;
	const toml_datum_t *d   = get(D, "data.dir");
	const char         *dir = (d != NULL) ? d->u.s : dataDefaultDir();
	int                 n;

	setText(rh->options->data.dir, dir);
	for (n = 0; n < DATA_NPATHS; n++) {
		const DataPath *p = &dataPaths[n];
		int             k = tomlKeyIndex(p->key);

		if (D->val[k] != NULL) {
			if (p->barklem >= 0) setText(dataPathField(rh, p), D->val[k]->u.s);
		} else {
			(void) dataJoin(dir, p->name, dataPathField(rh, p)); /* it fits: checkRest */
			derive(D, (enum OptionKey) k);
		}
	}
}

/* --- chemistry.non_ice_file (B-105): the state.h5 whose molecules
	   NON_ICE reads -- --------------------------------------------- */

static void applyChemistry(Doc *D)
{
	if (has(D, KEY_CHEMISTRY_NON_ICE_FILE)) setText(D->rh->options->input.nonIceFile, D->val[KEY_CHEMISTRY_NON_ICE_FILE]->u.s);
}

/* --- [species], [[output.rays]] and background.kurucz.line_lists: the
	   options own the lists from here. ATOMS_FILE and MOLECULES_FILE,
	   which legacy requires, name the arrays -- -------------------- */

RH_NODISCARD static rh_status applyLists(Doc *D)
{
	RHState            *rh = D->rh;
	Options            *o  = rh->options;
	const toml_datum_t *d;
	const char         *stateFile = has(D, KEY_RESTART_STATE_FILE) ? stringOf(D, "restart.state_file", "") : NULL;

	o->outputRays.entry = D->rays;
	o->outputRays.count = D->Nrays;
	D->rays             = NULL;

	setText(o->input.atoms_input, "species.atoms");
	setText(o->input.molecules_input, "species.molecules");
	RH_TRY(fillList(rh, &o->atoms, D->atoms, D->Natoms, stateFile));
	RH_TRY(fillList(rh, &o->molecules, D->molecules, D->Nmolecules, stateFile));
	if ((d = get(D, "background.kurucz.line_lists")) != NULL && d->u.arr.size > 0) {
		int n;

		o->kurucz.named = TRUE;
		RH_TRY(RH_CALLOC(rh, o->kurucz.file, d->u.arr.size));
		o->kurucz.count = d->u.arr.size;
		for (n = 0; n < d->u.arr.size; n++) o->kurucz.file[n] = copyString(d->u.arr.elem[n].u.s);
	}
	return RH_OK;
}

static rh_status apply(Doc *D)
{
	applySimple(D);
	applyRun(D);
	applyAngles(D);
	applyOutput(D);
	applyStorage(D);
	applyRestart(D);
	applyPolarization(D);
	applyCheckpoint(D);
	applyColumns(D);
	RH_TRY(applyRay(D));
	applyData(D);
	applyChemistry(D);
	return applyLists(D);
}
/* ------- end ---------------------------- apply ------------------- */

/* ------- begin -------------------------- readConfigToml.c -------- */

static rh_status failWith(Doc *D, const char *what)
{
	if (D->nomem) return RH_E_NOMEM; /* recorded by problem() */
	return Fail(D->rh, RH_E_INPUT, "readConfigToml", "%s: %s (%d problem%s):%s", D->file, what, D->Nerrors,
				(D->Nerrors > 1) ? "s" : "", D->errors);
}

/* The parsed document res (which this takes over and frees) under the
   name file: the checks and the options -- ------------------------- */

static rh_status readDocument(RHState *rh, const char *file, toml_result_t res)
{
	Doc       D;
	rh_status status = RH_OK;
	int       k, t;

	memset(&D, 0, sizeof(D));
	D.rh   = rh;
	D.file = file;
	D.res  = res;
	switch (rh->model->topology) {
	case TWO_D_PLANE: D.geom = G2; break;
	case THREE_D_PLANE: D.geom = G3; break;
	default: D.geom = G1; break;
	}
	D.columns = rh->commandline.columns;

	D.val          = (const toml_datum_t **) callocOrAbort(tomlNkeys, sizeof(*D.val));
	D.tablePresent = (bool_t *) callocOrAbort(tomlNtables, sizeof(bool_t));

	/* --- Stage 1: the tables and keys, their types and values -- --- */

	walk(&D, &D.res.toptab, "");
	if (D.val[KEY_SOLVER_METHOD] != NULL) convert(&D, KEY_SOLVER_METHOD);
	D.method     = MET_ANDERSON;
	D.methodName = "anderson";
	if (D.val[KEY_SOLVER_METHOD] != NULL) {
		const EnumVal *e = enumOf(&tomlKeys[KEY_SOLVER_METHOD], D.val[KEY_SOLVER_METHOD]->u.s);

		D.methodName = e->toml;
		D.method     = (e->code == SOLVER_NG)              ? MET_NG
					   : (e->code == SOLVER_FIXED_POINT)   ? MET_FIXED
					   : (e->code == SOLVER_NEWTON_KRYLOV) ? MET_NEWTON
														   : MET_ANDERSON;
	}
	for (t = 0; t < tomlNtables; t++) {
		const TableDef *td = &tomlTables[t];

		if (D.tablePresent[t] && td->methods != 0 && !(td->methods & D.method))
			problem(&D, NULL, "[%s] is only for solver.method = %s; solver.method is \"%s\"", td->name,
					(td->methods == (MET_NG | MET_FIXED)) ? "\"ng\" or \"fixed_point\""
					: (td->methods == MET_ANDERSON)       ? "\"anderson\""
					: (td->methods == MET_NEWTON)         ? "\"newton_krylov\""
														  : "\"ng\"",
					D.methodName);
	}
	for (k = 0; k < tomlNkeys; k++) {
		char parent[MAX_LINE_SIZE];

		if (D.val[k] == NULL || !strcmp(tomlKeys[k].key, "solver.method")) continue;
		parentOf(tomlKeys[k].key, parent, sizeof(parent));
		{
			const TableDef *td = tomlTable(parent);

			/* a key of a table of another solver: the table was reported */
			if (td && td->methods != 0 && !(td->methods & D.method)) {
				D.val[k] = NULL;
				continue;
			}
		}
		convert(&D, k);
	}
	RH_TRY_GOTO(status, done, readSpecies(&D, D.atomsAt, TRUE, &D.atoms, &D.Natoms));
	RH_TRY_GOTO(status, done, readSpecies(&D, D.moleculesAt, FALSE, &D.molecules, &D.Nmolecules));
	RH_TRY_GOTO(status, done, readOutputRays(&D));
	if (D.Nerrors > 0) {
		status = failWith(&D, "invalid configuration");
		goto done;
	}

	/* --- Stage 2: the rules of CONFIG.md section 5 -- ----------------- */

	checkRest(&D);
	if (D.Nerrors > 0) {
		status = failWith(&D, "invalid configuration");
		goto done;
	}

	/* --- The values into the options; what follows from them
		   (optionsDerive, in optionsFinish) -- ------------------------- */

	if ((status = apply(&D)) != RH_OK) goto done;
	status = optionsFinish(rh);

done:
	free(D.errors);
	free(D.atoms);
	free(D.molecules);
	if (D.rays != NULL) {
		for (k = 0; k < D.Nrays; k++) free(D.rays[k].wave_index); /* (the options own them once apply ran) */
		free(D.rays);
	}
	free(D.val);
	free(D.tablePresent);
	toml_free(D.res);
	return status;
}

/* --- The functions that open the file (readConfigToml, readRunTable): not in librh.so (RH_NO_FILES, Q-146), which
	   reads a TOML document from the text the client gives (readConfigTomlText below) -- ---- */

#ifndef RH_NO_FILES

/* --- A file that is not TOML: rh reads no keyword file (Q-123), and says what to do when the file looks like one. The
	   file is looked at only now that the parse has failed, never to choose how to read it: its first line that is
	   neither empty nor a comment is KEYWORD = value, the keyword in capitals (the keys of the TOML schema are in
	   lower case, and a keyword file has at least one value, such as a file name or TRUE, that TOML cannot parse) -- ---- */

static bool_t looksLikeKeywordFile(const char *file)
{
	FILE  *fp = fopen(file, "r");
	char   line[MAX_LINE_SIZE];
	bool_t looks = FALSE;

	if (fp == NULL) return FALSE;
	while (fgets(line, sizeof(line), fp) != NULL) {
		const char *c = line + strspn(line, " \t\r\n");

		if (*c == '\0' || *c == '#') continue;
		if (*c >= 'A' && *c <= 'Z') {
			c += strspn(c, "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_");
			c += strspn(c, " \t");
			looks = (*c == '=');
		}
		break;
	}
	fclose(fp);
	return looks;
}

static rh_status failNotToml(RHState *rh, const char *routine, const char *file, const char *errmsg)
{
	if (looksLikeKeywordFile(file))
		return Fail(rh, RH_E_INPUT, routine,
					"%s: not valid TOML: %s\n"
					"This looks like a keyword.input file, which rh no longer reads: convert it to a TOML configuration with"
					" rh-convert (rh-convert --geometry=plane_1d|plane_2d|plane_3d -i %s -o run.toml)",
					file, errmsg, file);
	return Fail(rh, RH_E_INPUT, routine, "%s: not valid TOML: %s", file, errmsg);
}

rh_status readConfigToml(RHState *rh)
{
	const char   *file = rh->commandline.inputFile;
	FILE         *fp;
	toml_result_t res;

	optionsInit(rh);

	/* --- Open and parse --                              -------------- */

	if ((fp = fopen(file, "r")) == NULL)
		return Fail(rh, RH_E_DATA, "readConfigToml", "Unable to open inputfile %s", file);
	fclose(fp);

	res = toml_parse_file_ex(file);
	if (!res.ok) {
		rh_status status = failNotToml(rh, "readConfigToml", file, res.errmsg);

		toml_free(res);
		return status;
	}
	return readDocument(rh, file, res);
}

/* ------- begin -------------------------- readRunTable ------------ */

/* run.geometry and run.mode of the TOML file, for the one program (rh),
   which needs them before the state exists: parse the file as readConfigToml
   does (the same message for a file that is not TOML), read the two keys
   with the reader's checks of their type and value (a problem is
   reported as the reader reports it, "invalid configuration"), and leave
   everything else to readConfigToml. A key not in the file is not set in
   *run; rh is used only to record the error -- --------------------- */

rh_status readRunTable(RHState *rh, const char *file, RunTable *run)
{
	const char   *what = "readConfigToml";
	FILE         *fp;
	toml_result_t res;
	Doc           D;
	rh_status     status = RH_OK;
	int           k, i;

	memset(run, 0, sizeof(*run));
	if ((fp = fopen(file, "r")) == NULL) return Fail(rh, RH_E_DATA, what, "Unable to open inputfile %s", file);
	fclose(fp);

	res = toml_parse_file_ex(file);
	if (!res.ok) {
		status = failNotToml(rh, what, file, res.errmsg);
		toml_free(res);
		return status;
	}
	memset(&D, 0, sizeof(D));
	D.rh   = rh;
	D.file = file;
	D.res  = res;
	D.val  = (const toml_datum_t **) callocOrAbort(tomlNkeys, sizeof(*D.val));

	/* --- A [run] that is not a table is reported as the reader does -- */

	for (i = 0; i < D.res.toptab.u.tab.size; i++) {
		const toml_datum_t *t = &D.res.toptab.u.tab.value[i];
		int                 j;

		if (strcmp(D.res.toptab.u.tab.key[i], "run")) continue;
		if (t->type != TOML_TABLE) {
			problem(&D, t, "\"run\" is a table, not %s", typeName(t));
			continue;
		}
		for (j = 0; j < t->u.tab.size; j++) {
			char full[MAX_LINE_SIZE];

			snprintf(full, sizeof(full), "run.%s", t->u.tab.key[j]);
			if (!strcmp(full, "run.geometry") || !strcmp(full, "run.mode"))
				D.val[tomlKeyIndex(full)] = &t->u.tab.value[j];
		}
	}
	for (k = 0; k < tomlNkeys; k++)
		if (D.val[k] != NULL) convert(&D, k);
	checkRunTable(&D);
	if (D.Nerrors > 0) {
		status = failWith(&D, "invalid configuration");
	} else {
		const toml_datum_t *d;

		if ((d = get(&D, "run.geometry")) != NULL) {
			run->hasGeometry = TRUE;
			i                = indexOfString(runGeometryNames, d->u.s);
			run->geometry    = (i == 0 || i == 3) ? ONE_D_PLANE : (i == 1) ? TWO_D_PLANE
																		   : THREE_D_PLANE;
			run->columns     = (i == 3);
		}
		if ((d = get(&D, "run.mode")) != NULL) {
			run->hasMode = TRUE;
			run->mode    = (enum RunMode) indexOfString(runModeNames, d->u.s);
		}
	}
	free(D.errors);
	free(D.val);
	toml_free(D.res);
	return status;
}
/* ------- end ---------------------------- readRunTable ------------ */

#endif /* RH_NO_FILES */

/* A document in memory (text, length bytes) named name in the messages:
   what the converter (convert.c) checks its output with -- ---------- */

rh_status readConfigTomlText(RHState *rh, const char *name, const char *text, size_t length)
{
	toml_result_t res;

	optionsInit(rh);

	res = toml_parse(text, (int) length);
	if (!res.ok) {
		rh_status status = Fail(rh, RH_E_INPUT, "readConfigToml", "%s: not valid TOML: %s", name, res.errmsg);

		toml_free(res);
		return status;
	}
	return readDocument(rh, name, res);
}
/* ------- end ---------------------------- readConfigToml.c -------- */
