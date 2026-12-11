/* ------- file: -------------------------- blockstore.c --------------

	   The memory flavour of the block store (store.h, Q-76 b): the
	   weights of a PRD line's scattering integral in the process, a
	   block per location and subordinate line, allocated by the worker
	   that writes it (each worker writes only the entries of its own
	   locations, so there is no lock) and read by pointer. A block that
	   was never written is not there: reading it fails. The generic
	   destroy is here too; the file flavour is rh_io's
	   (io/prdfilestore.c).

	   begin makes the table (entries for Nsub x Nspace blocks) and
	   set_sizes copies the sizes of a subordinate line; finish, after
	   the call that filled the store, prints the size once per line
	   set. reset frees the blocks, as a failed first call and a new
	   atmosphere do.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "alloc.h"
#include "error.h"
#include "store.h"
#include "state.h"

typedef struct {
	RHBlockRange r;
	prdw_t     **block; /* of the subordinate line: the entries [sub * Nspace ...] */
	const long  *size;
} MemRange;

typedef struct {
	prdw_t **block; /* [Nsub * Nspace]: the block of the location, or NULL */
	long    *size;  /* [Nsub * Nspace]: its number of weights               */
	char     label[64];
} MemBlocks;

static MemBlocks *memOf(const RHBlockStore *st)
{
	return (MemBlocks *) st->impl;
}

static void memFree(RHBlockStore *st)
{
	MemBlocks *m = memOf(st);

	if (m->block != NULL)
		for (long i = 0; i < (long) st->Nsub * st->Nspace; i++) {
			free(m->block[i]);
			m->block[i] = NULL;
		}
}

static void memRelease(RHBlockStore *st)
{
	MemBlocks *m = memOf(st);

	memFree(st);
	free(m->block);
	free(m->size);
	m->block = NULL;
	m->size  = NULL;
}

static rh_status memBegin(RHState *rh, RHBlockStore *st, const char *who, const char *file, const char *label,
						  int Nsub, int Nspace)
{
	MemBlocks *m = memOf(st);

	(void) file;
	memRelease(st);
	st->Nsub   = Nsub;
	st->Nspace = Nspace;
	snprintf(m->label, sizeof(m->label), "%s", label);
	m->block = (prdw_t **) calloc((size_t) Nsub * Nspace, sizeof(prdw_t *));
	m->size  = (long *) calloc((size_t) Nsub * Nspace, sizeof(long));
	if (m->block == NULL || m->size == NULL) {
		memRelease(st);
		return Fail(rh, RH_E_NOMEM, who, "Out of memory");
	}
	return RH_OK;
}

static void memSetSizes(RHBlockStore *st, int sub, const long *size)
{
	memcpy(memOf(st)->size + (size_t) sub * st->Nspace, size, (size_t) st->Nspace * sizeof(long));
}

static rh_status memOpenRange(RHState *rh, RHBlockStore *st, int sub, int kbeg, int kend, bool_t write,
							  RHBlockRange **r)
{
	MemRange *c = (MemRange *) calloc(1, sizeof(MemRange));

	if (c == NULL) return Fail(rh, RH_E_NOMEM, "PRDScatter", "Out of memory");
	c->r.st    = st;
	c->r.sub   = sub;
	c->r.kbeg  = kbeg;
	c->r.kend  = kend;
	c->r.write = write;
	c->block   = memOf(st)->block + (size_t) sub * st->Nspace;
	c->size    = memOf(st)->size + (size_t) sub * st->Nspace;
	*r         = &c->r;
	return RH_OK;
}

static rh_status memBlock(RHState *rh, RHBlockRange *r, int k, const char *who, prdw_t **block)
{
	MemRange *c = (MemRange *) r;

	if (c->r.write) {
		if (c->block[k] == NULL && (c->block[k] = (prdw_t *) malloc(((size_t) c->size[k] + 1) * sizeof(prdw_t))) == NULL)
			return Fail(rh, RH_E_NOMEM, who, "Out of memory");
	} else if (c->block[k] == NULL) {
		return Fail(rh, RH_E_DATA, who, "No redistribution weights of location %d in the memory store (%s)", k,
					memOf(r->st)->label);
	}
	*block = c->block[k];
	return RH_OK;
}

static rh_status memCloseRange(RHState *rh, RHBlockRange **r, const char *who, bool_t flush)
{
	(void) rh;
	(void) who;
	(void) flush;
	free(*r);
	*r = NULL;
	return RH_OK;
}

static void memFinish(RHState *rh, RHBlockStore *st)
{
	const MemBlocks *m     = memOf(st);
	double           bytes = 0.0;

	for (long i = 0; i < (long) st->Nsub * st->Nspace; i++) bytes += (double) m->size[i] * sizeof(prdw_t);
	Message(rh, " %s kept in memory: %.1f MB\n", m->label, bytes / 1048576.0);
}

static void memReset(RHBlockStore *st)
{
	memFree(st);
}

static void memClose(RHBlockStore *st)
{
	memRelease(st);
	free(st->impl);
	st->impl = NULL;
}

static const RHBlockStoreOps memOps = {"memory", memBegin, memSetSizes, memOpenRange, memBlock,
									   memCloseRange, memFinish, memReset, memClose};

RHBlockStore *memoryBlockStoreCreate(void)
{
	RHBlockStore *st = (RHBlockStore *) callocOrAbort(1, sizeof(RHBlockStore));

	st->ops  = &memOps;
	st->impl = callocOrAbort(1, sizeof(MemBlocks));
	return st;
}

void blockStoreDestroy(RHBlockStore **st)
{
	if (*st == NULL) return;
	(*st)->ops->close(*st);
	free(*st);
	*st = NULL;
}
