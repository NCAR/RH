/* ------- file: -------------------------- imufilestore.c ----------

	   The file flavour of the Imu store (store.h, Q-76 c): the
	   specific intensities of angle-dependent PRD in Imu.dat, in rh_io:
	   the program makes it (rhAttachStores) and the core reaches it
	   through the function pointers of the interface. The code of
	   readImu and writeImu of readj.c moved here: a row of Nspace
	   doubles per record, at the record number's offset, pread and
	   pwrite in slices; opened as before: read-write and created for a
	   new run (no O_TRUNC: an older, longer file keeps its size and
	   tail), read-write or read-only for the file of an earlier run.

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <unistd.h>

#include "rh.h"
#include "alloc.h"
#include "error.h"
#include "store.h"
#include "state.h"

typedef struct {
	int    fd;
	size_t recordsize;
	long   Nrows;
} FileImu;

static FileImu *fileOf(const RHImuStore *st)
{
	return (FileImu *) st->impl;
}

/* --- One record, in slices of at most 1 GiB, restarted after a signal -- */

static bool_t recordIO(int fd, char *buf, size_t count, off_t offset, bool_t write_it)
{
	while (count > 0) {
		size_t  chunk = (count < ((size_t) 1 << 30)) ? count : ((size_t) 1 << 30);
		ssize_t n     = (write_it) ? pwrite(fd, buf, chunk, offset) : pread(fd, buf, chunk, offset);

		if (n < 0 && errno == EINTR) continue;
		if (n <= 0) return FALSE;
		buf += n;
		offset += n;
		count -= n;
	}
	return TRUE;
}

static void fileRelease(RHImuStore *st)
{
	FileImu *f = fileOf(st);

	if (f->fd >= 0) close(f->fd);
	f->fd = -1;
}

static bool_t fileOpen(RHState *rh, RHImuStore *st, const char *path, int mode, long Nrows, int Nspace)
{
	FileImu *f     = fileOf(st);
	int      oflag = (mode == IMU_OPEN_NEW) ? (O_RDWR | O_CREAT) : (mode == IMU_OPEN_UPDATE) ? O_RDWR
																							 : O_RDONLY;

	(void) rh;
	fileRelease(st);
	if ((f->fd = open(path, oflag, PERMISSIONS)) == -1) return FALSE;
	f->recordsize = (size_t) Nspace * sizeof(double);
	f->Nrows      = Nrows;
	return TRUE;
}

static bool_t filePut(RHImuStore *st, long recno, const double *src)
{
	FileImu *f = fileOf(st);

	return recordIO(f->fd, (char *) src, f->recordsize, (off_t) recno * f->recordsize, TRUE);
}

static bool_t fileGet(RHImuStore *st, long recno, double *dst)
{
	FileImu *f = fileOf(st);

	return recordIO(f->fd, (char *) dst, f->recordsize, (off_t) recno * f->recordsize, FALSE);
}

static void fileReset(RHImuStore *st)
{
	fileRelease(st);
}

static void fileClose(RHImuStore *st)
{
	fileRelease(st);
	free(st->impl);
	st->impl = NULL;
}

static const RHImuStoreOps fileOps = {"file", fileOpen, filePut, fileGet, fileReset, fileClose};

RHImuStore *fileImuStoreCreate(void)
{
	RHImuStore *st = (RHImuStore *) callocOrAbort(1, sizeof(RHImuStore));
	FileImu    *f  = (FileImu *) callocOrAbort(1, sizeof(FileImu));

	f->fd    = -1;
	st->ops  = &fileOps;
	st->impl = f;
	return st;
}
