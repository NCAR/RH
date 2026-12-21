/* ------- file: -------------------------- alloc.h (test stub) -------

	   What interpitop.c takes from the library's alloc.h, for the unit
	   test that compiles interpitop.c alone (tests/unit/CMakeLists.txt
	   puts this directory first on the include path of that one source
	   file): the plain malloc.

	   --------------------------                      ----------RH-- */

#ifndef RH_TEST_ALLOC_H
#define RH_TEST_ALLOC_H

#include <stdlib.h>

static inline void *mallocOrNull(size_t size, const char *routineName, const char *what)
{
	(void) routineName;
	(void) what;
	return malloc(size);
}

#endif /* RH_TEST_ALLOC_H */
