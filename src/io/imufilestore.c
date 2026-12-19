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
#include <sys/stat.h>

#include "rh.h"
#include "alloc.h"
#include "error.h"
#include "store.h"
#include "state.h"
#include "inputs.h"
#include "scratchfile.h"
#include "outputpath.h"
#include "imufilestore.h"

typedef struct {
	int            fd;
	size_t         recordsize;
	long           Nrows;
	off_t          base;    /* where the rows start: 0, or the size of the header of a TOML run's file (Q-98) */
	unsigned char *seen;    /* [Nrows bits] the rows written since the file was created (a TOML run's) */
	long           nseen;   /* how many distinct rows are set in seen */
	bool_t         created; /* a TOML run made this file: its header says 0 rows until the store lets go of it (Q-98) */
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

	/* --- The rows are written in place, every iteration. The file is
		   complete once every row has been written at least once; the
		   count goes into the header when the store lets go of it (the run
		   ended, or the next solve reopens it), and only then. A run that
		   stopped in its first pass leaves 0, which the restart reader
		   refuses; one that stopped later leaves a file of rows of
		   different iterations -- ------------------------------------ */

	if (f->fd >= 0 && f->created && f->nseen == f->Nrows) (void) scratchHeaderSetCount(f->fd, (uint64_t) f->Nrows);
	f->created = FALSE;
	free(f->seen);
	f->seen  = NULL;
	f->nseen = 0;
	if (f->fd >= 0) close(f->fd);
	f->fd   = -1;
	f->base = 0;
}

/* ------- begin -------------------------- rhImuFileBase.c --------- */

const char *rhImuRowsHint(RHState *rh, char *buf, size_t size)
{
	PRDQuadrature q = prdIncoming(rh);

	buf[0] = '\0';
	if (rh->commandline.mode == RUN_MODE_RAY)
		snprintf(buf, size,
				 " (ray mode: the incoming directions of the angle-dependent PRD integral are the %d of the main run in"
				 " %s, so the Imu of that run has 2 x %d rows per PRD wavelength; %s is not that run's Imu file)",
				 q.N, rh->options->input.stateRestartFile, q.N, rh->options->input.ImuRestartFile);
	return buf;
}

rh_status rhImuFileBase(RHState *rh, const char *who, const char *path, int fd, long Nrows, int Nspace, off_t *base)
{
	ScratchHeader h;
	rh_status     status;
	char          hint[512];

	/* --- The Imu file of a keyword file run has no header and its rows
		   start at 0. A TOML run reads and writes headed files only: a
		   file without a header is refused, with a message that says
		   where it comes from (Q-98) -- ---------------------------- */

	*base = 0;
	if (!rh->options->toml) return RH_OK;
	if ((status = scratchHeaderRead(rh, who, fd, path, &h)) != RH_OK) return status;
	if (h.kind != SCRATCH_IMU)
		status = Fail(rh, RH_E_DATA, who, "%s is a scratch file of kind %u, not an Imu file", path, h.kind);
	else if (h.Nspace != (uint32_t) Nspace || h.recsize != (uint64_t) Nspace * sizeof(double))
		status = Fail(rh, RH_E_DATA, who,
					  "%s has rows of %llu bytes (%u points), this run has rows of %zu bytes (%d points)", path,
					  (unsigned long long) h.recsize, h.Nspace, (size_t) Nspace * sizeof(double), Nspace);
	else if (h.reccount == 0)
		status = Fail(rh, RH_E_DATA, who,
					  "%s has a record count of 0 in its header: the run that wrote it did not finish it. Do not use it", path);
	else if (Nrows >= 0 && h.reccount != (uint64_t) Nrows)
		status = Fail(rh, RH_E_DATA, who, "%s holds %llu rows, this run needs %ld%s", path, (unsigned long long) h.reccount,
					  Nrows, rhImuRowsHint(rh, hint, sizeof hint));
	*base = (off_t) h.headersize;
	scratchHeaderFree(&h);
	return status;
}
/* ------- end ---------------------------- rhImuFileBase.c --------- */

static bool_t fileOpen(RHState *rh, RHImuStore *st, const char *path, int mode, long Nrows, int Nspace)
{
	const char routineName[] = "Imu";

	FileImu *f     = fileOf(st);
	int      oflag = (mode == IMU_OPEN_NEW) ? (O_RDWR | O_CREAT) : (mode == IMU_OPEN_UPDATE) ? O_RDWR
																							 : O_RDONLY;
	bool_t   toml  = rh->options->toml;
	char     full[OUTPUT_PATH_LENGTH];

	fileRelease(st);

	/* --- A TOML run: a new file is in storage.dir. The rows follow the
		   header; a file of an earlier run must have one (rhImuFileBase:
		   the error is made there, the caller's is not recorded after
		   it). A new file is made and truncated, whatever is at the
		   path (nothing is reused there), like the PRD and background
		   files -- ------------------------------------------------ */

	if (toml && mode == IMU_OPEN_NEW) {
		if (rhStoragePath(rh, routineName, path, full, sizeof full) != RH_OK) return FALSE;
		path = full;
		oflag |= O_TRUNC;
	}
	if ((f->fd = open(path, oflag, PERMISSIONS)) == -1) return FALSE;
	f->recordsize = (size_t) Nspace * sizeof(double);
	f->Nrows      = Nrows;
	if (toml) {
		if (mode == IMU_OPEN_NEW) {
			ScratchHeader h;

			scratchHeaderInit(&h, SCRATCH_IMU, sizeof(double), 0);
			h.Nspace   = (uint32_t) Nspace;
			h.recsize  = f->recordsize;
			h.reccount = 0; /* the count is written when the store lets go of the file */
			if (scratchHeaderWrite(rh, routineName, f->fd, path, &h) != RH_OK) {
				fileRelease(st);
				return FALSE;
			}
			f->base    = (off_t) h.headersize;
			f->created = TRUE;
			f->seen    = (unsigned char *) callocOrAbort((size_t) (Nrows / 8 + 1), 1);
			scratchHeaderFree(&h);
		} else if (rhImuFileBase(rh, routineName, path, f->fd, Nrows, Nspace, &f->base) != RH_OK) {
			fileRelease(st);
			return FALSE;
		}
	}
	return TRUE;
}

static bool_t filePut(RHImuStore *st, long recno, const double *src)
{
	FileImu *f = fileOf(st);

	if (!recordIO(f->fd, (char *) src, f->recordsize, f->base + (off_t) recno * f->recordsize, TRUE)) return FALSE;
	if (f->seen != NULL && recno >= 0 && recno < f->Nrows) { /* (the workers write rows concurrently) */
		unsigned char bit = (unsigned char) (1u << (recno % 8));

		if (!(__atomic_fetch_or(&f->seen[recno / 8], bit, __ATOMIC_RELAXED) & bit)) __atomic_fetch_add(&f->nseen, 1, __ATOMIC_RELAXED);
	}
	return TRUE;
}

static bool_t fileGet(RHImuStore *st, long recno, double *dst)
{
	FileImu *f = fileOf(st);

	return recordIO(f->fd, (char *) dst, f->recordsize, f->base + (off_t) recno * f->recordsize, FALSE);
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
