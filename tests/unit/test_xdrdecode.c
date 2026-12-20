/* ------- file: -------------------------- test_xdrdecode.c --------

	   The own XDR decoder of the model inputs (xdrdecode.c, Q-147) against
	   libtirpc, value for value (bit for bit for doubles), on the files of
	   the three inputs that are XDR:
	   - the Kurucz partition functions (Atoms/pf_Kurucz.input),
	   - the wavelength tables (the .wave files of Atoms/wave_files),
	   - NON_ICE (molecules.out of a run: tests/unit/data/molecules_run.out,
		 written by the RH of a keyword run; Nspace is found as the one for
		 which the layout ends with the last byte),
	   the counted strings with every padding, the extreme numbers, and
	   truncated input (the same calls fail, the same count of numbers is
	   decoded before). This test links libtirpc; librh.so does not.
	   --                                              -------------- */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <dirent.h>
#include <limits.h>

#include "rh.h"
#include "xdr.h"
#include "atomweights.h"
#include "xdrdecode.h"
#include "check.h"

/* --- What a walk of a layout decodes: every number, in order -- --- */

typedef struct Trace {
	double *v;
	size_t  n, cap;
	int     calls, failedAt; /* the calls made; the call that failed, -1 if none */
} Trace;

static void put(Trace *t, double x)
{
	if (t->n == t->cap) {
		t->cap = t->cap ? 2 * t->cap : 1024;
		t->v   = (double *) realloc(t->v, t->cap * sizeof(double));
	}
	t->v[t->n++] = x;
}

/* --- The two decoders behind one set of calls -- ------------------ */

typedef struct Dec {
	int (*i)(void *, int *);
	int (*d)(void *, double *);
	int (*ds)(void *, double *, size_t);
	int (*s)(void *, char **);
	size_t (*pos)(void *);
	void *h;
} Dec;

static int tInt(void *h, int *v)
{
	return xdr_int((XDR *) h, v);
}
static int tDouble(void *h, double *v)
{
	return xdr_double((XDR *) h, v);
}
static int tDoubles(void *h, double *v, size_t n)
{
	return xdr_vector((XDR *) h, (char *) v, (unsigned) n, sizeof(double), (xdrproc_t) rh_xdr_double);
}
static int tString(void *h, char **s)
{
	return xdr_counted_string((XDR *) h, s);
}
static size_t tPos(void *h)
{
	return xdr_getpos((XDR *) h);
}

static int oInt(void *h, int *v)
{
	return rhXdrInt((RHXdr *) h, v);
}
static int oDouble(void *h, double *v)
{
	return rhXdrDouble((RHXdr *) h, v);
}
static int oDoubles(void *h, double *v, size_t n)
{
	return rhXdrDoubles((RHXdr *) h, v, n);
}
static int oString(void *h, char **s)
{
	return rhXdrCountedString((RHXdr *) h, s, NULL);
}
static size_t oPos(void *h)
{
	return rhXdrPos((RHXdr *) h);
}

static const Dec tirpcOps = {tInt, tDouble, tDoubles, tString, tPos, NULL};
static const Dec ownOps   = {oInt, oDouble, oDoubles, oString, oPos, NULL};

/* --- One call, recorded; a failed call ends the walk -- ----------- */

static int cInt(const Dec *d, Trace *t)
{
	int v = 0;

	t->calls++;
	if (!d->i(d->h, &v)) {
		t->failedAt = t->calls;
		return 0;
	}
	put(t, (double) v);
	return 1;
}

static int cDouble(const Dec *d, Trace *t)
{
	double v = 0.0;

	t->calls++;
	if (!d->d(d->h, &v)) {
		t->failedAt = t->calls;
		return 0;
	}
	put(t, v);
	return 1;
}

static int cDoubles(const Dec *d, Trace *t, size_t n)
{
	double *v = (double *) calloc(n ? n : 1, sizeof(double));
	size_t  k;

	t->calls++;
	if (!d->ds(d->h, v, n)) {
		t->failedAt = t->calls;
		free(v);
		return 0;
	}
	for (k = 0; k < n; k++) put(t, v[k]);
	free(v);
	return 1;
}

static int cString(const Dec *d, Trace *t)
{
	char  *s = NULL;
	size_t k;

	t->calls++;
	if (!d->s(d->h, &s)) {
		t->failedAt = t->calls;
		free(s); /* (libtirpc side: the buffer is allocated before the read fails) */
		return 0;
	}
	for (k = 0; s[k] != '\0'; k++) put(t, (double) (unsigned char) s[k]);
	put(t, -1.0); /* end of the string */
	free(s);
	return 1;
}

/* --- The layouts (readtables.c, readmodelfiles.c, readspecies.c) -- */

static void walkPf(const Dec *d, Trace *t, int Nelem)
{
	int Npf, pti, Nstage, n;

	if (!cInt(d, t) || t->n == 0) return;
	Npf = (int) t->v[t->n - 1];
	if (Npf < 2 || Npf > 100000 || !cDoubles(d, t, (size_t) Npf)) return;
	for (n = 0; n < Nelem; n++) {
		if (!cInt(d, t)) return;
		pti = (int) t->v[t->n - 1];
		(void) pti;
		if (!cInt(d, t)) return;
		Nstage = (int) t->v[t->n - 1];
		if (Nstage < 1 || Nstage > 1000) return;
		if (!cDoubles(d, t, (size_t) Nstage * (size_t) Npf) || !cDoubles(d, t, (size_t) Nstage)) return;
	}
}

static void walkWave(const Dec *d, Trace *t)
{
	int N;

	if (!cInt(d, t)) return;
	N = (int) t->v[t->n - 1];
	if (N < 0 || N > 100000000) return;
	cDoubles(d, t, (size_t) N);
}

static void walkNonIce(const Dec *d, Trace *t, int Nspace)
{
	int Nmol, m, Nv, NJ;

	if (!cInt(d, t)) return;
	Nmol = (int) t->v[t->n - 1];
	if (Nmol < 0 || Nmol > 10000) return;
	for (m = 0; m < Nmol; m++) {
		if (!cString(d, t) || !cInt(d, t)) return;
		Nv = (int) t->v[t->n - 1];
		if (!cInt(d, t)) return;
		NJ = (int) t->v[t->n - 1];
		if (!cDouble(d, t) || !cDouble(d, t) || !cDouble(d, t)) return;
		if (!cDoubles(d, t, (size_t) Nspace)) return;
		if (Nv > 0 && NJ > 0 && (!cDoubles(d, t, (size_t) Nv * (size_t) NJ))) return;
	}
	cDoubles(d, t, (size_t) Nspace);
}

typedef void (*Walk)(const Dec *, Trace *, int);

static void walkWaveW(const Dec *d, Trace *t, int n)
{
	(void) n;
	walkWave(d, t);
}

/* --- Both decoders on the bytes: the traces, the final positions -- */

static int same(const char *what, Walk walk, int arg, const unsigned char *bytes, size_t size, size_t *consumed)
{
	XDR   xdrs;
	RHXdr own;
	Dec   a = tirpcOps, b = ownOps;
	Trace ta = {0}, tb = {0};
	int   ok;

	xdrmem_create(&xdrs, (char *) bytes, (unsigned) size, XDR_DECODE);
	rhXdrInit(&own, bytes, size);
	a.h         = &xdrs;
	b.h         = &own;
	ta.failedAt = tb.failedAt = -1;
	walk(&a, &ta, arg);
	walk(&b, &tb, arg);
	/* (a vector that fails has been read in part by libtirpc: the position counts only when every call was ok) */
	ok = ta.failedAt == tb.failedAt && ta.n == tb.n && ta.calls == tb.calls && (ta.n == 0 || memcmp(ta.v, tb.v, ta.n * sizeof(double)) == 0) &&
		 (ta.failedAt != -1 || xdr_getpos(&xdrs) == rhXdrPos(&own));
	if (!ok)
		CHECK(0, "%s (%zu bytes): tirpc %zu numbers in %d calls (failed at %d, position %lu), own %zu in %d (failed at %d, position %zu)", what, size, ta.n,
			  ta.calls, ta.failedAt, (unsigned long) xdr_getpos(&xdrs), tb.n, tb.calls, tb.failedAt, rhXdrPos(&own));
	if (consumed != NULL) *consumed = rhXdrPos(&own);
	if (ok) check_count++; /* (a counted check) */
	xdr_destroy(&xdrs);
	free(ta.v);
	free(tb.v);
	return ta.failedAt == -1 && ok;
}

static unsigned char *slurp(const char *path, size_t *size)
{
	FILE          *fp = fopen(path, "rb");
	unsigned char *b;

	if (fp == NULL) return NULL;
	fseek(fp, 0, SEEK_END);
	*size = (size_t) ftell(fp);
	rewind(fp);
	b = (unsigned char *) malloc(*size + 1);
	if (fread(b, 1, *size, fp) != *size) {
		free(b);
		b = NULL;
	}
	fclose(fp);
	return b;
}

/* --- The file itself, and truncations of it -- -------------------- */

static void file(const char *what, const char *path, Walk walk, int arg, int mustFinish)
{
	size_t         size, consumed = 0, L;
	unsigned char *b = slurp(path, &size);
	int            ok;

	CHECK(b != NULL, "%s: cannot read %s", what, path);
	if (b == NULL) return;
	ok = same(what, walk, arg, b, size, &consumed);
	if (mustFinish) CHECK(ok && consumed == size, "%s: decoded %zu of %zu bytes, ok %d", what, consumed, size, ok);
	/* truncated: every length near the ends, and a spread of the others */
	for (L = 0; L < size && L < 40; L++) same(what, walk, arg, b, L, NULL);
	for (L = (size > 40 ? size - 40 : 0); L < size; L++) same(what, walk, arg, b, L, NULL);
	for (L = 41; L + 40 < size; L += size / 50 + 1) same(what, walk, arg, b, L, NULL);
	free(b);
}

/* --- NON_ICE: Nspace is the one for which the layout ends on the last byte (found with the own
	   decoder, then libtirpc must agree on every number) -- */

static void nonIce(const char *path)
{
	size_t         size;
	unsigned char *b = slurp(path, &size);
	int            Nspace, found = 0;

	CHECK(b != NULL, "cannot read %s", path);
	if (b == NULL) return;
	for (Nspace = 1; Nspace <= 20000; Nspace++) {
		RHXdr own;
		Dec   a = ownOps;
		Trace t = {0};

		rhXdrInit(&own, b, size);
		a.h        = &own;
		t.failedAt = -1;
		walkNonIce(&a, &t, Nspace);
		found = (t.failedAt == -1 && rhXdrPos(&own) == size);
		free(t.v);
		if (found) break;
	}
	CHECK(found, "%s: no Nspace makes the layout end on the last byte", path);
	free(b);
	if (found) file("NON_ICE", path, walkNonIce, Nspace, 1);
}

/* --- Numbers and strings written by libtirpc, read by the decoder -- */

static void roundTrip(void)
{
	static const int    ints[]    = {0, 1, -1, 255, 256, 65535, -65536, INT_MAX, INT_MIN, 123456789};
	static const double doubles[] = {0.0, -0.0, 1.0, -1.0, 3.141592653589793, 1e308, -1e-308, 4.9e-324, 2.2250738585072014e-308, 0.1, 1.0 / 3.0,
									 INFINITY, -INFINITY, NAN, 6.02214076e23, 1.0e-300};
	static const char  *strings[] = {"", "a", "ab", "abc", "abcd", "abcde", "CO", "H2O", "a longer molecule name with spaces, 31"};
	unsigned char       buf[4096];
	XDR                 enc;
	RHXdr               x;
	size_t              k;
	int                 v;
	double              d;
	char               *s;

	xdrmem_create(&enc, (char *) buf, sizeof buf, XDR_ENCODE);
	for (k = 0; k < sizeof ints / sizeof *ints; k++) {
		v = ints[k];
		CHECK(xdr_int(&enc, &v), "encode int");
	}
	for (k = 0; k < sizeof doubles / sizeof *doubles; k++) {
		d = doubles[k];
		CHECK(xdr_double(&enc, &d), "encode double");
	}
	for (k = 0; k < sizeof strings / sizeof *strings; k++) {
		s = (char *) strings[k];
		CHECK(xdr_counted_string(&enc, &s), "encode string");
	}
	rhXdrInit(&x, buf, xdr_getpos(&enc));
	for (k = 0; k < sizeof ints / sizeof *ints; k++) CHECK(rhXdrInt(&x, &v) && v == ints[k], "int %zu: %d vs %d", k, v, ints[k]);
	for (k = 0; k < sizeof doubles / sizeof *doubles; k++) {
		CHECK(rhXdrDouble(&x, &d) && memcmp(&d, &doubles[k], sizeof d) == 0, "double %zu: %.17g vs %.17g", k, d, doubles[k]);
	}
	for (k = 0; k < sizeof strings / sizeof *strings; k++) {
		size_t length = 99;

		CHECK(rhXdrCountedString(&x, &s, &length) && !strcmp(s, strings[k]) && length == strlen(strings[k]), "string %zu", k);
		free(s);
	}
	CHECK(rhXdrPos(&x) == xdr_getpos(&enc) && x.pos == x.size, "all %zu bytes read: %zu", xdr_getpos(&enc), rhXdrPos(&x));
	CHECK(!rhXdrInt(&x, &v) && !rhXdrDouble(&x, &d), "nothing left");
	xdr_destroy(&enc);

	/* a count above the short, a negative short, a string that is cut: refused, the position as it was */

	{
		static const unsigned char tooLong[]  = {0, 0, 0, 2, 0, 0, 0, 3, 'a', 'b', 'c', 0};
		static const unsigned char negative[] = {0xff, 0xff, 0xff, 0xff};
		static const unsigned char cut[]      = {0, 0, 0, 5, 0, 0, 0, 5, 'a', 'b', 'c'};

		rhXdrInit(&x, tooLong, sizeof tooLong);
		CHECK(!rhXdrCountedString(&x, &s, NULL) && s == NULL && x.pos == 0, "count above the length");
		rhXdrInit(&x, negative, sizeof negative);
		CHECK(!rhXdrCountedString(&x, &s, NULL) && x.pos == 0, "negative length");
		rhXdrInit(&x, cut, sizeof cut);
		CHECK(!rhXdrCountedString(&x, &s, NULL) && x.pos == 0, "string cut short");
	}
}

int main(void)
{
	char           path[1200];
	DIR           *dir;
	struct dirent *e;
	int            Nwave = 0;

	snprintf(path, sizeof path, "%s/Atoms/pf_Kurucz.input", RH_SOURCE_DIR);
	file("partition functions", path, walkPf, (int) (sizeof(atomweight) / sizeof(struct AtomWeight)), 1);

	snprintf(path, sizeof path, "%s/Atoms/wave_files", RH_SOURCE_DIR);
	dir = opendir(path);
	CHECK(dir != NULL, "no %s", path);
	while (dir != NULL && (e = readdir(dir)) != NULL) {
		size_t n = strlen(e->d_name);
		char   f[1500];

		if (n < 6 || strcmp(e->d_name + n - 5, ".wave") != 0) continue;
		snprintf(f, sizeof f, "%s/%s", path, e->d_name);
		file("wavelength table", f, walkWaveW, 0, 1);
		Nwave++;
	}
	if (dir != NULL) closedir(dir);
	CHECK(Nwave >= 3, "%d wavelength tables found", Nwave);

	snprintf(path, sizeof path, "%s/tests/unit/data/molecules_run.out", RH_SOURCE_DIR);
	nonIce(path);

	roundTrip();
	return check_summary("test_xdrdecode");
}
