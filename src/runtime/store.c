/* ------- file: -------------------------- store.c -------------------

	   The generic part of the store interface (store.h, Q-75): freeing
	   a store through its own close operation. The file store is
	   rh_io's (io/filestore.c), the memory store the core's
	   (runtime/memstore.c).

	   --------------------------                      ----------RH-- */

#include <stdlib.h>

#include "rh.h"
#include "store.h"

void storeDestroy(RHStore **st)
{
	if (*st == NULL) return;
	(*st)->ops->close(*st);
	free(*st);
	*st = NULL;
}
