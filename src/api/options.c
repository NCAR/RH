/* ------- file: -------------------------- options.c ---------------

	   rh_options (Q-87 b): the options of the library, a TOML
	   document held in memory as a list of (dotted key, TOML literal)
	   entries. rh_options_set puts one entry in, and refuses a key that
	   the configuration (the table of keys of rh_io, tomlkeys.c) does
	   not have; rh_options_load_toml merges a document key by key. At
	   rh_model_create (and rh_tables_create_from_files) the entries are
	   written as a document of dotted keys and read by the reader of the
	   TOML file (readConfigTomlText), which makes all its other checks.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "api.h"
#include "tomlkeys.h"
#include "tomlc17.h"

/* ------- begin -------------------------- keys.c ---------------- */

/* --- The keys of the configuration: the table of the reader, and the
	   two lists of species, which are arrays, not keys of the table -- */

static int knownKey(const char *key)
{
	return tomlKeyIndex(key) >= 0 || !strcmp(key, "species.atoms") || !strcmp(key, "species.molecules");
}

/* --- Keys of the configuration that name a file the library does not read
	   (the atmosphere comes as a descriptor, a library solver has no stop file
	   or scratch directory): refused, not ignored -- ----------------- */

static const char *ignoredKey(const char *key)
{
	static const char *const names[] = {"atmosphere.file", "atmosphere.itop_file", "polarization.field_file", "run.stop_file",
										"storage.dir"};
	size_t                   i;

	for (i = 0; i < sizeof names / sizeof *names; i++)
		if (!strcmp(key, names[i])) return names[i];
	return NULL;
}

static int knownTable(const char *name)
{
	return tomlTable(name) != NULL;
}

static char *copyString(const char *s)
{
	size_t n = strlen(s) + 1;
	char  *p = (char *) malloc(n);

	if (p != NULL) memcpy(p, s, n);
	return p;
}
/* ------- end ---------------------------- keys.c ---------------- */

/* ------- begin -------------------------- entries.c ------------- */

static rh_status putEntry(rh_options *opt, const char *key, const char *literal)
{
	int   i;
	char *lit = copyString(literal);

	if (lit == NULL) return RH_E_NOMEM;
	for (i = 0; i < opt->n; i++)
		if (!strcmp(opt->e[i].key, key)) {
			free(opt->e[i].literal);
			opt->e[i].literal = lit;
			return RH_OK;
		}
	if (opt->n == opt->cap) {
		int       cap = (opt->cap == 0) ? 32 : 2 * opt->cap;
		ApiEntry *e   = (ApiEntry *) realloc(opt->e, (size_t) cap * sizeof(ApiEntry));

		if (e == NULL) {
			free(lit);
			return RH_E_NOMEM;
		}
		opt->e   = e;
		opt->cap = cap;
	}
	opt->e[opt->n].key     = copyString(key);
	opt->e[opt->n].literal = lit;
	if (opt->e[opt->n].key == NULL) {
		free(lit);
		return RH_E_NOMEM;
	}
	opt->n++;
	return RH_OK;
}

static void freeEntries(rh_options *opt)
{
	int i;

	for (i = 0; i < opt->n; i++) {
		free(opt->e[i].key);
		free(opt->e[i].literal);
	}
	free(opt->e);
	opt->e = NULL;
	opt->n = opt->cap = 0;
}

const char *apiOptionsFind(const rh_options *opt, const char *key)
{
	int i;

	for (i = 0; i < opt->n; i++)
		if (!strcmp(opt->e[i].key, key)) return opt->e[i].literal;
	return NULL;
}

char *apiOptionsText(const rh_options *opt, size_t *length)
{
	size_t size = 1;
	int    i;
	char  *text, *p;

	for (i = 0; i < opt->n; i++) size += strlen(opt->e[i].key) + strlen(opt->e[i].literal) + 4;
	if ((text = (char *) malloc(size)) == NULL) return NULL;
	for (p = text, i = 0; i < opt->n; i++) p += sprintf(p, "%s = %s\n", opt->e[i].key, opt->e[i].literal);
	*p = '\0';
	if (length != NULL) *length = (size_t) (p - text);
	return text;
}
/* ------- end ---------------------------- entries.c ------------- */

/* ------- begin -------------------------- serialize.c ----------- */

typedef struct {
	char  *s;
	size_t n, cap;
} Buf;

static int bufPut(Buf *b, const char *text)
{
	size_t n = strlen(text);

	if (b->n + n + 1 > b->cap) {
		size_t cap = (b->cap == 0) ? 256 : b->cap;
		char  *p;

		while (cap < b->n + n + 1) cap *= 2;
		if ((p = (char *) realloc(b->s, cap)) == NULL) return 0;
		b->s   = p;
		b->cap = cap;
	}
	memcpy(b->s + b->n, text, n + 1);
	b->n += n;
	return 1;
}

static int putString(Buf *b, const char *s, int len)
{
	int  i, ok = bufPut(b, "\"");
	char c[8];

	for (i = 0; i < len && ok; i++) {
		unsigned char u = (unsigned char) s[i];

		if (u == '"' || u == '\\')
			snprintf(c, sizeof c, "\\%c", u);
		else if (u < 0x20 || u == 0x7f)
			snprintf(c, sizeof c, "\\u%04x", u);
		else
			snprintf(c, sizeof c, "%c", u);
		ok = bufPut(b, c);
	}
	return ok && bufPut(b, "\"");
}

/* --- A datum as a TOML literal; 0 on failure, 2 if its type is not one
	   of the configuration (a date or a time) -- -------------------- */

static int serialize(Buf *b, const toml_datum_t *d)
{
	char text[64];
	int  i;

	switch (d->type) {
	case TOML_STRING: return putString(b, d->u.str.ptr, d->u.str.len);
	case TOML_INT64:
		snprintf(text, sizeof text, "%lld", (long long) d->u.int64);
		return bufPut(b, text);
	case TOML_FP64:
		if (isnan(d->u.fp64))
			return bufPut(b, "nan");
		else if (isinf(d->u.fp64))
			return bufPut(b, (d->u.fp64 < 0) ? "-inf" : "inf");
		snprintf(text, sizeof text, "%.17g", d->u.fp64);
		if (strpbrk(text, ".eE") == NULL) strcat(text, ".0");
		return bufPut(b, text);
	case TOML_BOOLEAN: return bufPut(b, d->u.boolean ? "true" : "false");
	case TOML_ARRAY:
		if (!bufPut(b, "[")) return 0;
		for (i = 0; i < d->u.arr.size; i++) {
			int r;

			if (i > 0 && !bufPut(b, ", ")) return 0;
			if ((r = serialize(b, &d->u.arr.elem[i])) != 1) return r;
		}
		return bufPut(b, "]");
	case TOML_TABLE:
		if (!bufPut(b, "{")) return 0;
		for (i = 0; i < d->u.tab.size; i++) {
			int r;

			if (i > 0 && !bufPut(b, ", ")) return 0;
			if (!putString(b, d->u.tab.key[i], d->u.tab.len[i]) || !bufPut(b, " = ")) return 0;
			if ((r = serialize(b, &d->u.tab.value[i])) != 1) return r;
		}
		return bufPut(b, "}");
	default: return 2;
	}
}
/* ------- end ---------------------------- serialize.c ----------- */

/* ------- begin -------------------------- rh_options.c ---------- */

rh_status rh_options_create(rh_options **opt, rh_error *err)
{
	if (opt == NULL) return apiFail(err, RH_E_INPUT, "rh_options_create", "opt is NULL");
	*opt = (rh_options *) calloc(1, sizeof(rh_options));
	if (*opt == NULL) return apiFail(err, RH_E_NOMEM, "rh_options_create", "no memory");
	return apiOk(err);
}

void rh_options_destroy(rh_options *opt)
{
	if (opt == NULL) return;
	freeEntries(opt);
	free(opt);
}

/* --- The literal is one TOML value: "x = literal" is a document of the
	   one key x -- ---------------------------------------------- */

static rh_status checkLiteral(const char *key, const char *literal, rh_error *err, const char *where)
{
	Buf           b = {0};
	toml_result_t res;
	int           ok;

	if (!bufPut(&b, "x = ") || !bufPut(&b, literal) || !bufPut(&b, "\n")) {
		free(b.s);
		return apiFail(err, RH_E_NOMEM, where, "no memory");
	}
	res = toml_parse(b.s, (int) b.n);
	free(b.s);
	if (!res.ok) {
		rh_status st = apiFail(err, RH_E_INPUT, where, "%s: the value is not a TOML literal: %s", key, res.errmsg);

		toml_free(res);
		return st;
	}
	ok = res.toptab.u.tab.size == 1 && res.toptab.u.tab.len[0] == 1 && res.toptab.u.tab.key[0][0] == 'x';
	if (ok) {
		Buf probe = {0};

		ok = serialize(&probe, &res.toptab.u.tab.value[0]) == 1; /* no date or time */
		free(probe.s);
	}
	toml_free(res);
	if (!ok) return apiFail(err, RH_E_INPUT, where, "%s: the value is not one TOML literal (a date or a time, or more than one value)", key);
	return RH_OK;
}

rh_status rh_options_set(rh_options *opt, const char *key, const char *literal, rh_error *err)
{
	const char *where = "rh_options_set";
	rh_status   status;

	if (opt == NULL || key == NULL || literal == NULL) return apiFail(err, RH_E_INPUT, where, "opt, key and literal must not be NULL");
	if (!knownKey(key)) return apiFail(err, RH_E_INPUT, where, "unknown key \"%s\" (the keys are those of docs/CONFIG.md)", key);
	if (ignoredKey(key) != NULL)
		return apiFail(err, RH_E_INPUT, where, "key \"%s\" names a file that the library does not read (the atmosphere comes as a descriptor)", key);
	{
		ApiLocale loc;

		apiLocaleEnter(&loc);
		status = checkLiteral(key, literal, err, where);
		apiLocaleLeave(&loc);
	}
	if (status != RH_OK) return status;
	if ((status = putEntry(opt, key, literal)) != RH_OK) return apiFail(err, status, where, "no memory");
	return apiOk(err);
}

/* --- A document into staging entries, its keys checked: recursion on
	   the tables of the configuration -- -------------------------- */

static rh_status walk(rh_options *stage, const char *prefix, const toml_datum_t *t, rh_error *err)
{
	const char *where = "rh_options_load_toml";
	int         i;

	for (i = 0; i < t->u.tab.size; i++) {
		char                full[256];
		Buf                 b = {0};
		int                 r;
		const toml_datum_t *v = &t->u.tab.value[i];

		if ((size_t) t->u.tab.len[i] + strlen(prefix) + 2 > sizeof full)
			return apiFail(err, RH_E_INPUT, where, "line %d: a key that is too long", v->lineno);
		snprintf(full, sizeof full, "%s%s%s", prefix, (prefix[0] != '\0') ? "." : "", t->u.tab.key[i]);
		if (v->type == TOML_TABLE && knownTable(full)) {
			rh_status st;

			if (strlen(full) + 2 > sizeof full) return apiFail(err, RH_E_INPUT, where, "a key that is too long");
			{
				char sub[256];

				snprintf(sub, sizeof sub, "%s", full);
				if ((st = walk(stage, sub, v, err)) != RH_OK) return st;
			}
			continue;
		}
		if (knownKey(full) && ignoredKey(full) != NULL)
			return apiFail(err, RH_E_INPUT, where, "line %d: key \"%s\" names a file that the library does not read (the atmosphere comes as a descriptor)",
						   v->lineno, full);
		if (!knownKey(full))
			return apiFail(err, RH_E_INPUT, where, "line %d: unknown %s \"%s\" (the keys are those of docs/CONFIG.md)", v->lineno,
						   (v->type == TOML_TABLE) ? "table" : "key", full);
		r = serialize(&b, v);
		if (r != 1) {
			free(b.s);
			return apiFail(err, (r == 2) ? RH_E_INPUT : RH_E_NOMEM, where, "line %d: %s", v->lineno,
						   (r == 2) ? "dates and times are not values of the configuration" : "no memory");
		}
		r = putEntry(stage, full, b.s);
		free(b.s);
		if (r != RH_OK) return apiFail(err, RH_E_NOMEM, where, "no memory");
	}
	return RH_OK;
}

static rh_status loadToml(rh_options *opt, const char *text, size_t len, rh_error *err)
{
	const char   *where = "rh_options_load_toml";
	rh_options    stage;
	toml_result_t res;
	rh_status     status;
	int           i;

	if (opt == NULL || (text == NULL && len > 0)) return apiFail(err, RH_E_INPUT, where, "opt and text must not be NULL");
	if (len > 100000000) return apiFail(err, RH_E_INPUT, where, "the document is too long");
	res = toml_parse(text == NULL ? "" : text, (int) len);
	if (!res.ok) {
		status = apiFail(err, RH_E_INPUT, where, "not valid TOML: %s", res.errmsg);
		toml_free(res);
		return status;
	}
	memset(&stage, 0, sizeof stage);
	status = walk(&stage, "", &res.toptab, err);
	toml_free(res);
	if (status == RH_OK) {
		/* --- Commit: a failure of memory here leaves some of the keys in; the document
			   is not atomic against that only -- ------------------- */

		for (i = 0; i < stage.n && status == RH_OK; i++)
			if (putEntry(opt, stage.e[i].key, stage.e[i].literal) != RH_OK) status = apiFail(err, RH_E_NOMEM, where, "no memory");
	}
	freeEntries(&stage);
	return (status == RH_OK) ? apiOk(err) : status;
}
rh_status rh_options_load_toml(rh_options *opt, const char *text, size_t len, rh_error *err)
{
	ApiLocale loc;
	rh_status status;

	apiLocaleEnter(&loc);
	status = loadToml(opt, text, len, err);
	apiLocaleLeave(&loc);
	return status;
}
/* ------- end ---------------------------- rh_options.c ---------- */
