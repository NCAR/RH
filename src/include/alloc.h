/* ------- file: -------------------------- alloc.h -----------------

	   Allocations that cannot fail quietly (alloc.c, Q-53): on a
	   failure they print the routine, the size and the expression, and
	   abort. Phase 4 of the library track replaces them by allocations
	   that return RH_E_NOMEM. A zero size that gives NULL is not a
	   failure. No RH types, so that the generic numerics (anderson.c,
	   newton.c) can use them; rh.h includes it for everything else.
	   --                                              -------------- */

#ifndef __ALLOC_H__
#define __ALLOC_H__

#include <stddef.h>

_Noreturn void outOfMemory(const char *routineName, const char *format, ...)
	__attribute__((format(printf, 2, 3)));
void *checkedMalloc(size_t size, const char *routineName, const char *expression);
void *checkedCalloc(size_t n, size_t size, const char *routineName, const char *expression);
void *checkedRealloc(void *ptr, size_t size, const char *routineName, const char *expression);
char *checkedStrdup(const char *s, const char *routineName);

/* --- Q-103: the allocations that return instead (problem-sized ones).
	   NULL-returning ones for code without an RHState (the generic
	   numerics), with errno = ENOMEM; the caller reports. A zero size
	   that gives NULL is not a failure. --                -------------- */

void *mallocOrNull(size_t size, const char *routineName, const char *what);
void *callocOrNull(size_t n, size_t size, const char *routineName, const char *what);

/* --- Test builds (RH_ALLOC_FAULTS): fault injection. Every
	   allocation of the Q-103 helpers asks here whether it should fail
	   (RH_ALLOC_FAIL_AT=N: the N-th of the process, once;
	   RH_ALLOC_COUNT=1 prints the count at exit, 2 also each one) -- */

#ifdef RH_ALLOC_FAULTS
int allocFaultHit(const char *routineName, const char *what, size_t bytes);
#else
#define allocFaultHit(routineName, what, bytes) ((void) (routineName), (void) (what), (void) (bytes), 0)
#endif

#define mallocOrAbort(size)       checkedMalloc((size), __func__, #size)
#define callocOrAbort(n, size)    checkedCalloc((n), (size), __func__, #n " x " #size)
#define reallocOrAbort(ptr, size) checkedRealloc((ptr), (size), __func__, #size)
#define strdupOrAbort(s)          checkedStrdup((s), __func__)

#endif /* !__ALLOC_H__ */

/* ------- end ---------------------------- alloc.h ----------------- */
