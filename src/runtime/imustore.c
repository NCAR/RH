/* ------- file: -------------------------- imustore.c ---------------

	   The memory flavour of the Imu store (store.h, Q-76 c): the
	   specific intensities of angle-dependent PRD in one array of
	   Nrows rows of Nspace doubles, zero at the start, rows written by
	   the formal-solution workers (each its own) and read by the
	   calling thread. There is no earlier run's file to open: only
	   IMU_OPEN_NEW works. The size is printed once, at the first
	   open. The generic destroy is here too; the file flavour is
	   rh_io's (io/imufilestore.c).

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "alloc.h"
#include "error.h"
#include "store.h"
#include "state.h"

typedef struct {
	double *rows;
	long    Nrows;
	int     Nspace;
	bool_t  reported;
} MemImu;

static MemImu *memOf(const RHImuStore *st)
{
	return (MemImu *) st->impl;
}

static void memRelease(RHImuStore *st)
{
	MemImu *m = memOf(st);

	free(m->rows);
	m->rows  = NULL;
	m->Nrows = 0;
}

static bool_t memOpen(RHState *rh, RHImuStore *st, const char *path, int mode, long Nrows, int Nspace)
{
	MemImu *m = memOf(st);

	(void) path;
	memRelease(st);
	if (mode != IMU_OPEN_NEW) {
		errno = ENOENT; /* no file of an earlier run */
		return FALSE;
	}
	m->rows = (double *) callocOrNull((size_t) Nrows * Nspace + 1, sizeof(double), "memOpen", "Imu rows"); /* errno = ENOMEM on failure */
	if (m->rows == NULL) return FALSE;
	m->Nrows  = Nrows;
	m->Nspace = Nspace;
	if (!m->reported) {
		m->reported = TRUE;
		Message(rh, " Imu kept in memory: %.1f MB\n", (double) Nrows * Nspace * sizeof(double) / 1048576.0);
	}
	return TRUE;
}

static bool_t memPut(RHImuStore *st, long recno, const double *src)
{
	MemImu *m = memOf(st);

	if (recno < 0 || recno >= m->Nrows) {
		errno = ERANGE;
		return FALSE;
	}
	memcpy(m->rows + (size_t) recno * m->Nspace, src, (size_t) m->Nspace * sizeof(double));
	return TRUE;
}

static bool_t memGet(RHImuStore *st, long recno, double *dst)
{
	MemImu *m = memOf(st);

	if (recno < 0 || recno >= m->Nrows) {
		errno = ERANGE;
		return FALSE;
	}
	memcpy(dst, m->rows + (size_t) recno * m->Nspace, (size_t) m->Nspace * sizeof(double));
	return TRUE;
}

static void memReset(RHImuStore *st)
{
	memRelease(st);
}

static void memClose(RHImuStore *st)
{
	memRelease(st);
	free(st->impl);
	st->impl = NULL;
}

static const RHImuStoreOps memOps = {"memory", memOpen, memPut, memGet, memReset, memClose};

RHImuStore *memoryImuStoreCreate(void)
{
	RHImuStore *st = (RHImuStore *) callocOrAbort(1, sizeof(RHImuStore));

	st->ops  = &memOps;
	st->impl = callocOrAbort(1, sizeof(MemImu));
	return st;
}

void imuStoreDestroy(RHImuStore **st)
{
	if (*st == NULL) return;
	(*st)->ops->close(*st);
	free(*st);
	*st = NULL;
}
