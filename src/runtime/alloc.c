/* ------- file: -------------------------- alloc.c -----------------

	   Allocations that cannot fail quietly (Q-53). The library makes
	   about 600 allocation calls; before Q-53 a dozen tested the
	   result, and a failed allocation ended the run in a segmentation
	   fault. These helpers, used through the macros of alloc.h
	   (mallocOrAbort, callocOrAbort, reallocOrAbort, strdupOrAbort),
	   print the routine, the size and the expression of a failed
	   allocation to stderr and abort. Phase 4 of the library track
	   replaces them by allocations that return RH_E_NOMEM, together
	   with the owners of the data and their free paths. The
	   declarations are in alloc.h.
	   --                                              -------------- */

#include <errno.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <stdio.h>

#include "rh.h"
#include "error.h"
#include "alloc.h"

/* ------- begin -------------------------- outOfMemory.c ----------- */

void outOfMemory(const char *routineName, const char *format, ...)
{
	va_list ap;

	fflush(NULL);
	fprintf(stderr, "\a\n\n-OUT_OF_MEMORY in routine %s\n ", routineName);
	va_start(ap, format);
	vfprintf(stderr, format, ap);
	va_end(ap);
	fprintf(stderr, " \n Aborting.....\n");
	fflush(stderr);
	abort();
}
/* ------- end ---------------------------- outOfMemory.c ----------- */

/* ------- begin -------------------------- checkedMalloc.c --------- */

/* --- A zero size may give NULL: that is not a failure -- -------- */

void *checkedMalloc(size_t size, const char *routineName, const char *expression)
{
	void *p = malloc(size);

	if (p == NULL && size > 0)
		outOfMemory(routineName, "Could not allocate %zu bytes (%s)", size, expression);
	return p;
}

void *checkedCalloc(size_t n, size_t size, const char *routineName, const char *expression)
{
	void *p = calloc(n, size);

	if (p == NULL && n > 0 && size > 0)
		outOfMemory(routineName, "Could not allocate %zu x %zu bytes (%s)", n, size, expression);
	return p;
}

void *checkedRealloc(void *ptr, size_t size, const char *routineName, const char *expression)
{
	void *p = realloc(ptr, size);

	if (p == NULL && size > 0)
		outOfMemory(routineName, "Could not reallocate to %zu bytes (%s)", size, expression);
	return p;
}

char *checkedStrdup(const char *s, const char *routineName)
{
	char *p = strdup(s);

	if (p == NULL)
		outOfMemory(routineName, "Could not copy a string of %zu bytes", strlen(s) + 1);
	return p;
}
/* ------- end ---------------------------- checkedMalloc.c --------- */

/* ------- begin -------------------------- faults.c ---------------- */

/* --- Fault injection (Q-103), compiled in with RH_ALLOC_FAULTS (the
	   test builds). The counter is of the allocations that ask: the
	   Q-103 helpers and allocMatrix*. RH_ALLOC_FAIL_AT=N makes the N-th
	   of the process fail, once, and no later one, so that a retry in
	   the same process runs clean. RH_ALLOC_COUNT=1 prints the count at
	   exit, 2 also one line per allocation (routine, what, bytes).
	   The variables are read once -- ------------------------------- */

#ifdef RH_ALLOC_FAULTS

static pthread_once_t faultOnce = PTHREAD_ONCE_INIT;
static long           faultAt   = 0;
static int            faultMode = 0;
static atomic_long    faultCount;

static void faultReport(void)
{
	fprintf(stderr, "RH_ALLOC_COUNT: %ld\n", atomic_load(&faultCount));
}

static void faultInit(void)
{
	const char *v;

	if ((v = getenv("RH_ALLOC_FAIL_AT")) != NULL) faultAt = atol(v);
	if ((v = getenv("RH_ALLOC_COUNT")) != NULL) faultMode = atoi(v);
	if (faultMode > 0) atexit(faultReport);
}

int allocFaultHit(const char *routineName, const char *what, size_t bytes)
{
	long n;

	pthread_once(&faultOnce, faultInit);
	if (bytes == 0) return 0;
	n = atomic_fetch_add(&faultCount, 1) + 1;
	if (faultMode > 1) fprintf(stderr, "RH_ALLOC %ld %s %s %zu\n", n, routineName, what, bytes);
	return faultAt > 0 && n == faultAt;
}

#endif
/* ------- end ---------------------------- faults.c ---------------- */

/* ------- begin -------------------------- allocOrNomem.c ---------- */

/* --- The helpers that return: the byte count is n x size, checked for
	   overflow; a failure (or an injected one) is recorded as
	   RH_E_NOMEM with the routine, what and the bytes -- ---------- */

typedef enum { ALLOC_MALLOC,
			   ALLOC_CALLOC,
			   ALLOC_REALLOC } AllocKind;

static rh_status allocKind(RHState *rh, AllocKind kind, void *out, size_t n, size_t size,
						   const char *routineName, const char *what)
{
	void  *p = NULL, *old = NULL;
	size_t bytes = 0;

	if (kind == ALLOC_REALLOC) memcpy(&old, out, sizeof old);
	if (size != 0 && n > SIZE_MAX / size) {
		if (kind != ALLOC_REALLOC) memcpy(out, &p, sizeof p);
		return Fail(rh, RH_E_NOMEM, routineName, "%s: size overflow (%zu \xc3\x97 %zu)", what, n, size);
	}
	bytes = n * size;
	if (!allocFaultHit(routineName, what, bytes)) {
		if (kind == ALLOC_MALLOC)
			p = malloc(bytes);
		else if (kind == ALLOC_CALLOC)
			p = calloc(n, size);
		else
			p = realloc(old, bytes);
	}
	if (p == NULL && bytes > 0) {
		if (kind != ALLOC_REALLOC) memcpy(out, &p, sizeof p);
		return Fail(rh, RH_E_NOMEM, routineName, "%s: %zu bytes", what, bytes);
	}
	memcpy(out, &p, sizeof p);
	return RH_OK;
}

rh_status allocOrNomem(RHState *rh, void *out, size_t n, size_t size, const char *routineName, const char *what)
{
	return allocKind(rh, ALLOC_MALLOC, out, n, size, routineName, what);
}

rh_status callocOrNomem(RHState *rh, void *out, size_t n, size_t size, const char *routineName, const char *what)
{
	return allocKind(rh, ALLOC_CALLOC, out, n, size, routineName, what);
}

rh_status reallocOrNomem(RHState *rh, void *out, size_t n, size_t size, const char *routineName, const char *what)
{
	return allocKind(rh, ALLOC_REALLOC, out, n, size, routineName, what);
}

/* --- For code that has no state (the generic numerics, the store
	   entries that return bool_t): NULL and errno = ENOMEM, the caller
	   reports -- --------------------------------------------------- */

void *mallocOrNull(size_t size, const char *routineName, const char *what)
{
	void *p = NULL;

	if (!allocFaultHit(routineName, what, size)) p = malloc(size);
	if (p == NULL && size > 0) {
		errno = ENOMEM;
		return NULL;
	}
	return p;
}

void *callocOrNull(size_t n, size_t size, const char *routineName, const char *what)
{
	void *p = NULL;

	if (size != 0 && n > SIZE_MAX / size) {
		errno = ENOMEM;
		return NULL;
	}
	if (!allocFaultHit(routineName, what, n * size)) p = calloc(n, size);
	if (p == NULL && n > 0 && size > 0) {
		errno = ENOMEM;
		return NULL;
	}
	return p;
}
/* ------- end ---------------------------- allocOrNomem.c ---------- */
