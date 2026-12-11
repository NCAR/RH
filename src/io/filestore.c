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
				strerror(errno));
		return;
	}
	f->map    = (const char *) p;
	f->maplen = (size_t) st.st_size;
}

static void fileReset(RHStore *st)
{
	FileStore *f = fileOf(st);

	fileUnmap(f);
	if (f->fd >= 0) close(f->fd);
	f->fd = -1;
}

static void fileClose(RHStore *st)
{
	fileReset(st);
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
	FileStore *f = fileOf(st);

	(void) Nrecmax;
	fileReset(st);
	st->Nspace = rh->atmos->Nspace;
	if ((f->fd = open(path, O_RDWR | O_CREAT | O_TRUNC, PERMISSIONS)) == -1)
		return Fail(rh, RH_E_DATA, "Background", "Unable to open output file %s", path);
	return RH_OK;
}

static rh_status fileFinish(RHState *rh, RHStore *st)
{
	fileMap(rh, fileOf(st));
	return RH_OK;
}

static rh_status fileSaveIndex(RHState *rh, RHStore *st)
{
	(void) st;
	return writeBRS(rh);
}

static rh_status fileAttachReuse(RHState *rh, RHStore *st, const char *path, const char *who, bool_t for_ray)
{
	FileStore *f = fileOf(st);
	rh_status  status;

	fileReset(st);
	st->Nspace = rh->atmos->Nspace;
	if ((f->fd = open(path, O_RDONLY, 0)) == -1)
		return Fail(rh, RH_E_DATA, who, "Unable to open input file %s", path);
	if ((status = readBRS(rh, who, path, for_ray)) != RH_OK) {
		fileReset(st);
		return status;
	}
	fileMap(rh, f);
	return RH_OK;
}

static bool_t filePut(RHStore *st, int recno, const void *src, int nrec)
{
	size_t count  = (size_t) nrec * st->Nspace * st->bytes;
	off_t  offset = (off_t) recno * st->Nspace * st->bytes;

	return pwrite_rh(fileOf(st)->fd, src, count, offset) == count;
}

static bool_t fileGet(RHStore *st, int recno, void *dst, int nrec)
{
	size_t count  = (size_t) nrec * st->Nspace * st->bytes;
	off_t  offset = (off_t) recno * st->Nspace * st->bytes;

	return pread_rh(fileOf(st)->fd, dst, count, offset) == count;
}

static const void *fileMapRecords(RHStore *st, int recno, int nrec)
{
	const FileStore *f      = fileOf(st);
	size_t           count  = (size_t) nrec * st->Nspace * st->bytes;
	off_t            offset = (off_t) recno * st->Nspace * st->bytes;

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

	if (rh->options->input.background_store == BG_STORE_FILE && rh->solver->background.store == NULL)
		rh->solver->background.store = fileStoreCreate();
	rh->solver->factories.prd_weights = fileBlockStoreCreate; /* Q-76 b: made when a line asks for it */
	rh->solver->factories.imu         = fileImuStoreCreate;   /* Q-76 c: the same for the Imu */
	return RH_OK;
}
/* ------- end ---------------------------- fileStore.c ----------- */
