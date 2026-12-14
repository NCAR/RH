/* ------- file: -------------------------- filestore.c -------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 17:12:25 2024 --

	   --------------------------                      ----------RH-- */

/* --- The file store of the background (Q-75 b): the implementation of
	   the store interface (store.h) that keeps the records in a file,
	   with the index beside it (brs_xdr.c). It is in rh_io: the
	   program makes it (rhAttachStores) and hands it to the state, which
	   reaches it through the function pointers of the interface; the core
	   never calls this file. Moved from readj.c, unchanged but for the
	   copy of the slice-wise pread and pwrite below. --  -------------- */

#include <errno.h>
#include <fcntl.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <string.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "constant.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "scratchfile.h"
#include "outputpath.h"

#define PWRITE_SLICE 1073741824

/* ------- begin -------------------------- fullIO.c ---------------- */

static size_t fullIO(int fd, char *buf, size_t count, off_t offset, bool_t write_it)
{
	/* --- Transfer count bytes, in pieces of at most PWRITE_SLICE, and
		   retry partial transfers and interrupted calls. Returns count
		   on success and 0 on failure, with errno set --  ------------ */

	size_t  left = count, chunk;
	ssize_t n;

	while (left > 0) {
		chunk = MIN(left, (size_t) PWRITE_SLICE);
		n     = (write_it) ? pwrite(fd, buf, chunk, offset) : pread(fd, buf, chunk, offset);
		if (n < 0 && errno == EINTR) continue;
		if (n <= 0) {
			if (n == 0) errno = EIO; /* unexpected end of file */
			return 0;
		}
		buf += n;
		offset += n;
		left -= n;
	}
	return count;
}

static size_t pread_rh(int fd, const void *buffer, size_t count, off_t offset)
{
	return fullIO(fd, (char *) buffer, count, offset, FALSE);
}

size_t preadFull(int fd, void *buffer, size_t count, off_t offset)
{
	return pread_rh(fd, buffer, count, offset);
}

static size_t pwrite_rh(int fd, const void *buffer, size_t count, off_t offset)
{
	return fullIO(fd, (char *) buffer, count, offset, TRUE);
}
/* ------- end ---------------------------- fullIO.c ---------------- */

/* ------- begin -------------------------- fileStore.c ----------- */

/* --- The file store of the background (Q-75 a1): the records in a
	   file of bytes-per-value values, record r at offset
	   r x Nspace x bytes (today's background.dat), and the index beside
	   it (brs.out, brs_xdr.c). The state owns it (rh->solver->background
	   .store): its descriptor and its mapping are fields of the store,
	   not of the process (B-110).

	   The file is mapped read-only once it is written or opened (P-18).
	   The formal solution reads the background of every wavelength, and
	   in a moving atmosphere of every ray and direction, in every
	   sweep: with pread that is a system call and a copy into a buffer
	   (allocated for each read) per record block, 6 % of the time of
	   the formal solution on a 1-D Bifrost column. The mapping takes
	   the pages from the page cache (or /dev/shm), which hold them
	   anyway, so it needs no memory of its own. Reads fall back to
	   pread if the file cannot be mapped --          -------------- */

typedef struct {
	int         fd; /* -1: no file */
	const char *map;
	size_t      maplen;

	/* --- The headed flavour (Q-98): the header as written or read, and
		   the blocks: first[b] and nrec[b] as the layout has them, off[b]
		   the byte offset of block b in the file. A record number is
		   found in its block by bisection -- ---------------------- */

	ScratchHeader    hdr;
	ScratchHashCache hashes; /* of the input files, for the life of the store (the files do not change) */
	int              Nblock;
	int             *first, *nrec;
	off_t           *off;
	off_t            end; /* the size of the file, the end of the last block */
} FileStore;

static FileStore *fileOf(const RHStore *st)
{
	return (FileStore *) st->impl;
}

static void fileUnmap(FileStore *f)
{
	/* --- Before the file is written again or closed -- ------------ */

	if (f->map != NULL) {
		munmap((void *) f->map, f->maplen);
		f->map    = NULL;
		f->maplen = 0;
	}
}

static void fileMap(RHState *rh, FileStore *f)
{
	struct stat st;
	void       *p;

	fileUnmap(f);
	if (fstat(f->fd, &st) != 0 || st.st_size <= 0) return;

	p = mmap(NULL, (size_t) st.st_size, PROT_READ, MAP_SHARED, f->fd, 0);
	if (p == MAP_FAILED) {
		Warning(rh, "mapBackground", "Cannot map the background file (%s); reading it with pread",
				RH_STRERROR(errno));
		return;
	}
	f->map    = (const char *) p;
	f->maplen = (size_t) st.st_size;
}

static void blocksFree(FileStore *f)
{
	free(f->first);
	free(f->nrec);
	free(f->off);
	f->first = f->nrec = NULL;
	f->off             = NULL;
	f->Nblock          = 0;
	f->end             = 0;
}

static void fileReset(RHStore *st)
{
	FileStore *f = fileOf(st);

	fileUnmap(f);
	if (f->fd >= 0) close(f->fd);
	f->fd = -1;
	blocksFree(f);
	scratchHeaderFree(&f->hdr);
}

/* --- The byte offset of the records recno .. recno + nrec - 1 of a
	   headed file: they lie in one block, found by bisection; -1 if
	   they do not (a request the layout does not have) -- --------- */

static off_t headedOffset(const RHStore *st, int recno, int nrec)
{
	const FileStore *f  = fileOf(st);
	int              lo = 0, hi = f->Nblock - 1;

	while (lo < hi) {
		int mid = (lo + hi + 1) / 2;

		if (f->first[mid] <= recno)
			lo = mid;
		else
			hi = mid - 1;
	}
	if (f->Nblock == 0 || recno < f->first[lo] || (long long) recno + nrec > (long long) f->first[lo] + f->nrec[lo]) return -1;
	return f->off[lo] + (off_t) (recno - f->first[lo]) * st->Nspace * st->bytes;
}

/* --- The blocks of a layout at their byte offsets: a block of 64 KiB
	   or more starts on a 4 KiB boundary, a smaller one follows the
	   previous (the header is a multiple of 4 KiB) -- ------------ */

static void blocksFromLayout(const RHStore *st, FileStore *f, const RHBackgroundLayout *lay, size_t headersize)
{
	off_t  pos      = (off_t) headersize;
	size_t recbytes = (size_t) st->Nspace * st->bytes;
	int    b;

	blocksFree(f);
	f->Nblock = lay->Nblock;
	f->first  = (int *) mallocOrAbort((size_t) (lay->Nblock + 1) * sizeof(int));
	f->nrec   = (int *) mallocOrAbort((size_t) (lay->Nblock + 1) * sizeof(int));
	f->off    = (off_t *) mallocOrAbort((size_t) (lay->Nblock + 1) * sizeof(off_t));
	for (b = 0; b < lay->Nblock; b++) {
		size_t bytes = (size_t) lay->nrec[b] * recbytes;

		if (bytes >= SCRATCH_BIG_BLOCK) pos = (pos + SCRATCH_ALIGN - 1) / SCRATCH_ALIGN * SCRATCH_ALIGN;
		f->first[b] = lay->first[b];
		f->nrec[b]  = lay->nrec[b];
		f->off[b]   = pos;
		pos += (off_t) bytes;
	}
	f->end = pos;
}

static void fileClose(RHStore *st)
{
	fileReset(st);
	scratchHashCacheFree(&fileOf(st)->hashes);
	free(st->impl);
	st->impl = NULL;
}

static void fileSetFormat(RHStore *st, int bytes, int etaexp)
{
	st->bytes  = bytes;
	st->etaexp = etaexp;
}

static rh_status fileBeginWrite(RHState *rh, RHStore *st, const char *path, int Nrecmax)
{
	const char routineName[] = "Background";

	FileStore *f = fileOf(st);
	rh_status  status;
	char       full[OUTPUT_PATH_LENGTH];

	(void) Nrecmax;
	fileReset(st);
	st->Nspace = rh->atmos->Nspace;
	RH_TRY(rhStoragePath(rh, routineName, path, full, sizeof full));
	path = full;
	if ((f->fd = open(path, O_RDWR | O_CREAT | O_TRUNC, PERMISSIONS)) == -1)
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	if (!st->headed) return RH_OK;

	/* --- Headed (Q-98): the header first, with a record count of 0 until
		   the records are all there (finish), and the file at its final
		   size, so that the padding between the blocks is zero and the
		   bytes do not depend on the order the workers put the
		   records in -- --------------------------------------------- */

	if (st->layout == NULL) {
		fileReset(st);
		return Fail(rh, RH_E_INTERNAL, routineName, "A headed background store needs the layout of the records");
	}
	scratchHeaderInit(&f->hdr, SCRATCH_BACKGROUND, st->bytes, st->layout->Nspect);
	f->hdr.etaexp   = st->etaexp;
	f->hdr.recsize  = (uint64_t) st->Nspace * (uint64_t) st->bytes;
	f->hdr.reccount = 0;
	for (int n = 0; n < st->layout->Nspect; n++)
		f->hdr.fl[n] = (uint8_t) ((st->layout->fl[n].hasline ? 1 : 0) | (st->layout->fl[n].ispolarized ? 2 : 0));
	if ((status = scratchBackgroundProvenance(rh, routineName, &f->hdr, &f->hashes)) != RH_OK) {
		fileReset(st);
		return status;
	}
	blocksFromLayout(st, f, st->layout, f->hdr.headersize);
	if (ftruncate(f->fd, f->end) != 0 ||
		(status = scratchHeaderWrite(rh, routineName, f->fd, path, &f->hdr)) != RH_OK) {
		if (status == RH_OK) status = Fail(rh, RH_E_DATA, routineName, "Unable to size output file %s (%s)", path, RH_STRERROR(errno));
		fileReset(st);
		return status;
	}
	return RH_OK;
}

static rh_status fileFinish(RHState *rh, RHStore *st)
{
	FileStore *f = fileOf(st);

	if (st->headed && f->fd >= 0) {
		rh_status status;

		f->hdr.reccount = st->layout != NULL ? (uint64_t) st->layout->Nrec : 0;
		if ((status = scratchHeaderWrite(rh, "Background", f->fd, "the background file", &f->hdr)) != RH_OK) return status;
	}
	fileMap(rh, f);
	return RH_OK;
}

static rh_status fileSaveIndex(RHState *rh, RHStore *st)
{
	if (st->headed) return RH_OK; /* the flags are in the header, the record numbers follow from them */
	return writeBRS(rh);
}

/* --- The file of an earlier run, headed: the header says what it is,
	   what it was made from and which wavelengths have lines; the table
	   of record numbers follows from the flags (backgroundLayout), as
	   brs.out held it before -- ------------------------------------ */

static rh_status attachHeaded(RHState *rh, RHStore *st, const char *path, const char *who, bool_t for_ray)
{
	FileStore         *f = fileOf(st);
	ScratchHeader      run;
	RHBackgroundLayout lay = {0};
	struct stat        sb;
	rh_status          status;
	long long          Nlayout;
	int                Nspect = rh->model->spectrum.Nspect, n, Nrecno;

	if ((status = scratchHeaderRead(rh, who, f->fd, path, &f->hdr)) != RH_OK) return status;
	scratchHeaderInit(&run, SCRATCH_BACKGROUND, 4, Nspect);
	if ((status = scratchBackgroundProvenance(rh, who, &run, &f->hashes)) == RH_OK)
		status = scratchBackgroundCheck(rh, who, path, &f->hdr, &run, for_ray);
	scratchHeaderFree(&run);
	if (status != RH_OK) return status;

	st->bytes  = (int) f->hdr.valuesize;
	st->etaexp = f->hdr.etaexp;
	if (st->bytes == (int) sizeof(double) && st->etaexp != 0)
		return Fail(rh, RH_E_DATA, who, "Unknown format of the background file %s: %d bytes per value, emissivity scale 2^%d",
					path, st->bytes, st->etaexp);

	/* --- The flags, and from them the record numbers -- ----------- */

	free(rh->solver->background.backgrflags);
	free(rh->solver->background.backgrrecno);
	Nrecno                             = (rh->atmos->moving || rh->atmos->Stokes) ? 2 * Nspect * rh->model->rays.Nrays : Nspect;
	rh->solver->background.backgrflags = (flags *) mallocOrAbort((size_t) Nspect * sizeof(flags));
	rh->solver->background.backgrrecno = (int *) mallocOrAbort((size_t) Nrecno * sizeof(int));
	for (n = 0; n < Nspect; n++) {
		rh->solver->background.backgrflags[n].hasline     = (f->hdr.fl[n] & 1) ? TRUE : FALSE;
		rh->solver->background.backgrflags[n].ispolarized = (f->hdr.fl[n] & 2) ? TRUE : FALSE;
	}
	if ((status = backgroundLayout(rh, rh->solver->background.backgrflags, rh->solver->background.backgrrecno, &lay)) != RH_OK)
		return status;
	blocksFromLayout(st, f, &lay, f->hdr.headersize);
	Nlayout = lay.Nrec;
	backgroundLayoutFree(&lay);
	if (Nlayout != (long long) f->hdr.reccount || fstat(f->fd, &sb) != 0 || sb.st_size != f->end)
		return Fail(rh, RH_E_DATA, who,
					"%s is inconsistent: the flags in its header need %lld records in %lld bytes, the header says %llu records"
					" and the file has %lld bytes. It is damaged or truncated: do not reuse it",
					path, Nlayout, (long long) f->end, (unsigned long long) f->hdr.reccount,
					(fstat(f->fd, &sb) == 0) ? (long long) sb.st_size : -1LL);
	return RH_OK;
}

static rh_status fileAttachReuse(RHState *rh, RHStore *st, const char *path, const char *who, bool_t for_ray)
{
	FileStore *f = fileOf(st);
	rh_status  status;
	char       full[OUTPUT_PATH_LENGTH];

	fileReset(st);
	st->Nspace = rh->atmos->Nspace;
	if (st->headed) { /* the scratch files of a TOML run are in storage.dir */
		RH_TRY(rhStoragePath(rh, who, path, full, sizeof full));
		path = full;
	}
	if ((f->fd = open(path, O_RDONLY, 0)) == -1)
		return Fail(rh, RH_E_DATA, who, "Unable to open input file %s", path);
	if (st->headed) {
		if ((status = attachHeaded(rh, st, path, who, for_ray)) != RH_OK) {
			fileReset(st);
			return status;
		}
		fileMap(rh, f);
		return RH_OK;
	}
	if ((status = readBRS(rh, who, path, for_ray)) != RH_OK) {
		fileReset(st);
		return status;
	}
	fileMap(rh, f);
	return RH_OK;
}

static off_t recordOffset(const RHStore *st, int recno, int nrec)
{
	return st->headed ? headedOffset(st, recno, nrec) : (off_t) recno * st->Nspace * st->bytes;
}

static bool_t filePut(RHStore *st, int recno, const void *src, int nrec)
{
	size_t count  = (size_t) nrec * st->Nspace * st->bytes;
	off_t  offset = recordOffset(st, recno, nrec);

	return offset >= 0 && pwrite_rh(fileOf(st)->fd, src, count, offset) == count;
}

static bool_t fileGet(RHStore *st, int recno, void *dst, int nrec)
{
	size_t count  = (size_t) nrec * st->Nspace * st->bytes;
	off_t  offset = recordOffset(st, recno, nrec);

	return offset >= 0 && pread_rh(fileOf(st)->fd, dst, count, offset) == count;
}

static const void *fileMapRecords(RHStore *st, int recno, int nrec)
{
	const FileStore *f      = fileOf(st);
	size_t           count  = (size_t) nrec * st->Nspace * st->bytes;
	off_t            offset = recordOffset(st, recno, nrec);

	if (f->map == NULL || offset < 0 || (size_t) offset + count > f->maplen) return NULL;
	return f->map + offset;
}

static const RHStoreOps fileOps = {"file",
								   fileSetFormat,
								   fileBeginWrite,
								   filePut,
								   fileFinish,
								   fileSaveIndex,
								   fileAttachReuse,
								   fileGet,
								   fileMapRecords,
								   fileReset,
								   fileClose};

RHStore *fileStoreCreate(void)
{
	RHStore   *st = (RHStore *) callocOrAbort(1, sizeof(RHStore));
	FileStore *f  = (FileStore *) callocOrAbort(1, sizeof(FileStore));

	f->fd      = -1;
	st->ops    = &fileOps;
	st->bytes  = sizeof(float);
	st->etaexp = BACKGR_ETA_EXP;
	st->impl   = f;
	return st;
}

RHStore *fileStoreFromFd(RHState *rh, int fd)
{
	RHStore *st = fileStoreCreate();

	fileOf(st)->fd = fd;
	st->Nspace     = rh->atmos->Nspace;
	return st;
}

int fileStoreFd(const RHStore *st)
{
	return fileOf(st)->fd;
}

rh_status rhAttachStores(RHState *rh)
{
	/* --- The program's side of the store policy: the file store, for
		   a state that keeps the background in a file; the memory store
		   is the core's (backgroundEnsureStore) -- ----------------- */

	if (rh->options->input.background_store == BG_STORE_FILE && rh->solver->background.store == NULL) {
		rh->solver->background.store         = fileStoreCreate();
		rh->solver->background.store->headed = rh->options->toml; /* Q-98: the TOML run's files have a header */
	}
	rh->solver->factories.prd_weights = fileBlockStoreCreate; /* Q-76 b: made when a line asks for it */
	rh->solver->factories.imu         = fileImuStoreCreate;   /* Q-76 c: the same for the Imu */
	return RH_OK;
}
/* ------- end ---------------------------- fileStore.c ----------- */
