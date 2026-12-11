/* ------- file: -------------------------- memstore.c ---------------

	   The memory store (Q-75 a2): the records of a store (store.h) in
	   memory, the store of the TOML front end by default. Each put
	   allocates a block of its own, contiguous, for the records it
	   puts, and enters it in a table indexed by the number of the first
	   record; so puts of different records need no lock (each writes its
	   own entry of the table, and the table is made before the threads
	   start), and get and map find a block by the number of the record
	   it started at, as the core reads them (backgroundIO reads the
	   blocks the way writeBackground wrote them: the same record number,
	   and as many records or fewer). A record that was never put is not
	   there: get fails and map is NULL, and the reader makes the error.

	   The values are what the file holds: float or double, the
	   emissivities scaled (the core converts, backgroundIO), so a
	   formal solution reads the same numbers whichever store the state
	   has. The order in which the threads put the blocks is as
	   run-dependent as the order of the records in the file, but a
	   record is addressed by its number, not by its place, so the values
	   by number do not depend on it.

	   begin_write makes the table for the largest number of records the
	   core will address and keeps it across the repeated Background() of
	   SOLVE_NE = ITERATION; it frees the blocks of the call before
	   (reset does the same). The size printed once, after the first
	   fill, is that of the blocks.

	   --------------------------                      ----------RH-- */

#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "alloc.h"
#include "error.h"
#include "background.h"
#include "store.h"
#include "state.h"

typedef struct {
	char        **block; /* [Nrecmax]: the block that starts at this record, or NULL */
	int          *nrec;  /* [Nrecmax]: the number of records in it */
	int           Nrecmax;
	atomic_ullong bytes; /* allocated by the puts since begin_write */
	bool_t        reported;
} MemStore;

static MemStore *memOf(const RHStore *st)
{
	return (MemStore *) st->impl;
}

static void memFree(MemStore *m)
{
	for (int r = 0; r < m->Nrecmax; r++) {
		free(m->block[r]);
		m->block[r] = NULL;
		m->nrec[r]  = 0;
	}
	atomic_store(&m->bytes, 0);
}

static void memSetFormat(RHStore *st, int bytes, int etaexp)
{
	st->bytes  = bytes;
	st->etaexp = etaexp;
}

static rh_status memBeginWrite(RHState *rh, RHStore *st, const char *path, int Nrecmax)
{
	MemStore *m = memOf(st);

	(void) path;
	memFree(m);
	if (Nrecmax > m->Nrecmax) {
		/* --- The table only grows: kept across the calls (a new
			   atmosphere with more wavelengths asks for more) -- ---- */

		char **block = (char **) realloc(m->block, (size_t) Nrecmax * sizeof(char *));
		int   *nrec;

		if (block == NULL) return Fail(rh, RH_E_NOMEM, "Background", "Out of memory");
		m->block = block;
		nrec     = (int *) realloc(m->nrec, (size_t) Nrecmax * sizeof(int));
		if (nrec == NULL) return Fail(rh, RH_E_NOMEM, "Background", "Out of memory");
		m->nrec = nrec;
		memset(m->block + m->Nrecmax, 0, (size_t) (Nrecmax - m->Nrecmax) * sizeof(char *));
		memset(m->nrec + m->Nrecmax, 0, (size_t) (Nrecmax - m->Nrecmax) * sizeof(int));
		m->Nrecmax = Nrecmax;
	}
	st->Nspace = rh->atmos->Nspace;
	return RH_OK;
}

static bool_t memPut(RHStore *st, int recno, const void *src, int nrec)
{
	MemStore *m     = memOf(st);
	size_t    count = (size_t) nrec * st->Nspace * st->bytes;
	char     *block;

	if (recno < 0 || nrec < 1 || recno > m->Nrecmax - nrec || m->block[recno] != NULL) return FALSE;
	if ((block = (char *) malloc(count)) == NULL) return FALSE;
	memcpy(block, src, count);
	m->block[recno] = block;
	m->nrec[recno]  = nrec;
	atomic_fetch_add(&m->bytes, count);
	return TRUE;
}

static rh_status memFinish(RHState *rh, RHStore *st)
{
	MemStore *m = memOf(st);

	/* --- The size, once: the first fill (a repeated Background()
		   makes the same blocks) -- --------------------------------- */

	if (!m->reported) {
		m->reported = TRUE;
		Message(rh, "\n-Background opacities kept in memory: %.1f MB\n\n",
				(double) atomic_load(&m->bytes) / 1048576.0);
	}
	return RH_OK;
}

static rh_status memSaveIndex(RHState *rh, RHStore *st)
{
	/* --- The index (brs.out) is the file store's: the memory store
		   has none to write (the analysis output "on request" is Q-78) */

	(void) rh;
	(void) st;
	return RH_OK;
}

static rh_status memAttachReuse(RHState *rh, RHStore *st, const char *path, const char *who, bool_t for_ray)
{
	(void) st;
	(void) path;
	(void) for_ray;
	return Fail(rh, RH_E_INPUT, who, "The background is kept in memory: there is no file of an earlier run to reuse");
}

static const void *memMap(RHStore *st, int recno, int nrec)
{
	const MemStore *m = memOf(st);

	if (recno < 0 || recno >= m->Nrecmax || m->block[recno] == NULL || nrec > m->nrec[recno]) return NULL;
	return m->block[recno];
}

static bool_t memGet(RHStore *st, int recno, void *dst, int nrec)
{
	const void *p = memMap(st, recno, nrec);

	if (p == NULL) return FALSE;
	memcpy(dst, p, (size_t) nrec * st->Nspace * st->bytes);
	return TRUE;
}

static void memReset(RHStore *st)
{
	memFree(memOf(st));
}

static void memClose(RHStore *st)
{
	MemStore *m = memOf(st);

	memFree(m);
	free(m->block);
	free(m->nrec);
	free(m);
	st->impl = NULL;
}

static const RHStoreOps memOps = {"memory", memSetFormat, memBeginWrite, memPut, memFinish, memSaveIndex,
								  memAttachReuse, memGet, memMap, memReset, memClose};

RHStore *memoryStoreCreate(void)
{
	RHStore *st = (RHStore *) callocOrAbort(1, sizeof(RHStore));

	st->ops    = &memOps;
	st->bytes  = sizeof(float);
	st->etaexp = BACKGR_ETA_EXP;
	st->impl   = callocOrAbort(1, sizeof(MemStore));
	return st;
}
