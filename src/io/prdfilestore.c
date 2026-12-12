/* ------- file: -------------------------- prdfilestore.c -----------

	   The file flavour of the block store (store.h, Q-76 b): the
	   weights of a PRD line's scattering integral in one scratch file
	   per line, PRD_<ID>_<j>-<i>.dat, in rh_io: the program makes it
	   (rhAttachStores) and the core reaches it through the function
	   pointers of the interface. Moved from scatter.c, unchanged: the
	   subordinate lines one after the other, within each the blocks of
	   the locations in order, floats, the file opened "w+" (made and
	   truncated) at the first call of the atmosphere.

	   A worker reads or writes its range of locations through windows
	   of several MB (PRD_IO_WINDOW), with one buffer kept for the range:
	   large requests are what the disk and the OS cache handle well.
	   With one small block per location, runs whose weight files did not
	   stay in the cache became limited by disk latency. The offsets are
	   made from the sizes that set_sizes is given (a running sum, from
	   the end of the previous subordinate line).

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "alloc.h"
#include "error.h"
#include "store.h"
#include "state.h"
#include "scratchfile.h"
#include "outputpath.h"

#define PRD_IO_WINDOW (2 * 1024 * 1024)

typedef struct {
	int           fd;
	char          name[MAX_LINE_SIZE]; /* file name, for messages */
	long         *size;                /* [Nsub * Nspace] number of weights in each location's block */
	off_t        *kstart;              /* [Nsub * Nspace] byte offset of each location's block        */
	off_t         end;                 /* the end of the last subordinate line set */
	off_t         base;                /* where the blocks start: 0, or the size of the header of a TOML run's file (Q-98) */
	bool_t        headed;
	ScratchHeader hdr;
} FileBlocks;

typedef struct {
	RHBlockRange r;
	int          fd;
	char        *name;
	const long  *blocksize;
	const off_t *kstart;
	int          kwin_start, kwin_end;
	size_t       cap;
	prdw_t      *win;
} FileRange;

static FileBlocks *fileOf(const RHBlockStore *st)
{
	return (FileBlocks *) st->impl;
}

static bool_t blockFileIO(int fd, prdw_t *buf, size_t Nvalue, off_t offset, bool_t write_it)
{
	char   *p    = (char *) buf;
	size_t  left = Nvalue * sizeof(prdw_t);
	ssize_t n;

	while (left > 0) {

		/* --- A single call may not take more than INT_MAX bytes on
			   some systems, and may be interrupted --     -------------- */

		size_t chunk = (left < (size_t) 1 << 30) ? left : (size_t) 1 << 30;

		n = (write_it) ? pwrite(fd, p, chunk, offset) : pread(fd, p, chunk, offset);
		if (n < 0 && errno == EINTR) continue;
		if (n <= 0) return FALSE;
		p += n;
		offset += n;
		left -= n;
	}
	return TRUE;
}

static void fileRelease(RHBlockStore *st)
{
	FileBlocks *f = fileOf(st);

	if (f->fd >= 0) close(f->fd);
	f->fd = -1;
	free(f->size);
	free(f->kstart);
	f->size   = NULL;
	f->kstart = NULL;
	f->end    = 0;
	f->base   = 0;
	f->headed = FALSE;
	scratchHeaderFree(&f->hdr);
}

static rh_status fileBegin(RHState *rh, RHBlockStore *st, const char *who, const char *file, const char *label,
						   int Nsub, int Nspace)
{
	FileBlocks *f = fileOf(st);
	char        full[OUTPUT_PATH_LENGTH];

	(void) label;
	fileRelease(st);

	/* --- A TOML run: in storage.dir, with a header (Q-98) -- ------- */

	f->headed = rh->options->toml;
	if (f->headed) {
		RH_TRY(rhStoragePath(rh, who, file, full, sizeof full));
		file = full;
	}
	snprintf(f->name, sizeof(f->name), "%s", file);
	if ((f->fd = open(file, O_RDWR | O_CREAT | O_TRUNC, 0666)) < 0)
		return Fail(rh, RH_E_DATA, who, "Unable to open temporary file %s", file);
	if (f->headed) {
		rh_status status;

		scratchHeaderInit(&f->hdr, SCRATCH_PRD_WEIGHTS, sizeof(prdw_t), 0);
		f->hdr.Nspace   = (uint32_t) Nspace;
		f->hdr.reccount = 0;
		f->base         = (off_t) f->hdr.headersize;
		if ((status = scratchHeaderWrite(rh, who, f->fd, file, &f->hdr)) != RH_OK) {
			fileRelease(st);
			return status;
		}
	}
	st->Nsub   = Nsub;
	st->Nspace = Nspace;
	f->size    = (long *) calloc((size_t) Nsub * Nspace, sizeof(long));
	f->kstart  = (off_t *) calloc((size_t) Nsub * Nspace, sizeof(off_t));
	if (f->size == NULL || f->kstart == NULL) {
		fileRelease(st);
		return Fail(rh, RH_E_NOMEM, who, "Out of memory");
	}
	return RH_OK;
}

/* --- Block offsets in the file from the block sizes, a running
	   sum from the end of the subordinate line before -- --------- */

static void fileSetSizes(RHBlockStore *st, int sub, const long *size)
{
	FileBlocks *f       = fileOf(st);
	long       *mysize  = f->size + (size_t) sub * st->Nspace;
	off_t      *mystart = f->kstart + (size_t) sub * st->Nspace;
	off_t       offset  = (sub == 0) ? f->base : f->end;

	memcpy(mysize, size, (size_t) st->Nspace * sizeof(long));
	for (int k = 0; k < st->Nspace; k++) {
		mystart[k] = offset;
		offset += mysize[k] * sizeof(prdw_t);
	}
	f->end = offset;
}

static rh_status fileOpenRange(RHState *rh, RHBlockStore *st, int sub, int kbeg, int kend, bool_t write,
							   RHBlockRange **r)
{
	FileBlocks *f = fileOf(st);
	FileRange  *w = (FileRange *) calloc(1, sizeof(FileRange));

	if (w == NULL) return Fail(rh, RH_E_NOMEM, "PRDScatter", "Out of memory");
	w->r.st       = st;
	w->r.sub      = sub;
	w->r.kbeg     = kbeg;
	w->r.kend     = kend;
	w->r.write    = write;
	w->fd         = f->fd;
	w->name       = f->name;
	w->blocksize  = f->size + (size_t) sub * st->Nspace;
	w->kstart     = f->kstart + (size_t) sub * st->Nspace;
	w->kwin_start = w->kwin_end = kbeg;
	*r                          = &w->r;
	return RH_OK;
}

static rh_status windowFlush(RHState *rh, FileRange *w, const char *who)
{
	size_t N;

	if (!w->r.write || w->kwin_end <= w->kwin_start) return RH_OK;
	N = (w->kstart[w->kwin_end - 1] - w->kstart[w->kwin_start]) / sizeof(prdw_t) +
		w->blocksize[w->kwin_end - 1];
	if (!blockFileIO(w->fd, w->win, N, w->kstart[w->kwin_start], TRUE)) {
		return Fail(rh, RH_E_DATA, who, "Unable to write the redistribution weights of locations %d to %d"
										" to %s",
					w->kwin_start, w->kwin_end - 1, w->name);
	}
	return RH_OK;
}

/* --- The weights of location k: starts a new window (writing the
	   finished one first, or reading the next one) when needed -- --- */

static rh_status fileBlock(RHState *rh, RHBlockRange *r, int k, const char *who, prdw_t **block)
{
	FileRange *w = (FileRange *) r;
	size_t     bytes, N;
	prdw_t    *win;

	if (k == w->kwin_end) {
		RH_TRY(windowFlush(rh, w, who));
		w->kwin_start = k;
		bytes         = 0;
		w->kwin_end   = k;
		while (w->kwin_end < w->r.kend &&
			   (w->kwin_end == k ||
				bytes + w->blocksize[w->kwin_end] * sizeof(prdw_t) <= PRD_IO_WINDOW)) {
			bytes += w->blocksize[w->kwin_end] * sizeof(prdw_t);
			w->kwin_end++;
		}
		N = (w->kstart[w->kwin_end - 1] - w->kstart[k]) / sizeof(prdw_t) +
			w->blocksize[w->kwin_end - 1];

		/* --- One buffer per worker, sized for a full window and kept:
			   growing it window by window, with sizes that differ a
			   little each time, made the allocator hold on to several
			   windows' worth of freed blocks. --        -------------- */

		if (N > w->cap) {
			w->cap = MAX(N, PRD_IO_WINDOW / sizeof(prdw_t));
			win    = (prdw_t *) realloc(w->win, w->cap * sizeof(prdw_t));
			if (win == NULL) return Fail(rh, RH_E_NOMEM, who, "Out of memory");
			w->win = win;
		}
		if (!w->r.write && !blockFileIO(w->fd, w->win, N, w->kstart[k], FALSE)) {
			return Fail(rh, RH_E_DATA, who, "Unable to read the redistribution weights of locations %d to %d"
											" from %s",
						k, w->kwin_end - 1, w->name);
		}
	}
	*block = w->win + (w->kstart[k] - w->kstart[w->kwin_start]) / sizeof(prdw_t);
	return RH_OK;
}

static rh_status fileCloseRange(RHState *rh, RHBlockRange **r, const char *who, bool_t flush)
{
	FileRange *w      = (FileRange *) *r;
	rh_status  status = RH_OK;

	if (w == NULL) return RH_OK;
	if (flush) status = windowFlush(rh, w, who);
	free(w->win);
	free(w);
	*r = NULL;
	return status;
}

static void fileFinish(RHState *rh, RHBlockStore *st)
{
	FileBlocks *f = fileOf(st);

	(void) rh;

	/* --- A headed file gets the number of its weights: the file is
		   finished (a failure to write it is not a failure of the run:
		   the file is not read again) -- ------------------------- */

	if (f->headed && f->fd >= 0 && f->end > f->base) { /* no sizes set: no weights, no count */
		f->hdr.reccount = (uint64_t) ((f->end - f->base) / (off_t) sizeof(prdw_t));
		(void) scratchHeaderSetCount(f->fd, f->hdr.reccount);
	}
}

static void fileReset(RHBlockStore *st)
{
	fileRelease(st);
}

static void fileClose(RHBlockStore *st)
{
	fileRelease(st);
	free(st->impl);
	st->impl = NULL;
}

static const RHBlockStoreOps fileOps = {"file", fileBegin, fileSetSizes, fileOpenRange, fileBlock,
										fileCloseRange, fileFinish, fileReset, fileClose};

RHBlockStore *fileBlockStoreCreate(void)
{
	RHBlockStore *st = (RHBlockStore *) callocOrAbort(1, sizeof(RHBlockStore));
	FileBlocks   *f  = (FileBlocks *) callocOrAbort(1, sizeof(FileBlocks));

	f->fd    = -1;
	st->ops  = &fileOps;
	st->impl = f;
	return st;
}
