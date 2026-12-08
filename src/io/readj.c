/* ------- file: -------------------------- readj.c -----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 17:12:25 2024 --

	   --------------------------                      ----------RH-- */

/* --- Routines to read and write angle-averaged mean intensity, the
	   profiles and the angle-dependent intensity, and the file store of
	   the background opacities and emissivities (Q-75: the background
	   goes through the store interface of store.h, whose file
	   implementation is here until Q-75 b moves it to rh_io). The
	   Jgas maths is in physics/jgas.c. --             -------------- */

/* --- Note: pread and pwrite are only able to deal with chunks
			 that are less than 2^31 - 1 bytes. The routines
			 pread_rh and pwrite_rh read/write chunks of PWRITE_SLICE
			 sequentially to overcome this. --         -------------- */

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
#include "prdh.h"
#include "state.h"

#define PWRITE_SLICE 1073741824

/* --- Function prototypes --                          -------------- */

size_t pwrite_rh(int fd, const void *buf, size_t count, off_t offset);
size_t pread_rh(int fd, const void *buf, size_t count, off_t offset);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- readJlambda.c ----------- */

rh_status readJlambda(RHState *rh, int nspect, double *J)
{
	const char routineName[] = "readJlambda";

	bool_t result = TRUE;
	size_t recordsize;
	off_t  offset;

	recordsize = rh->atmos.Nspace * sizeof(double);
	offset     = recordsize * nspect;

	result &= (pread_rh(rh->solver.radiation.fd_J, J, recordsize, offset) == recordsize);

	if (!result) {
		return Fail(rh, RH_E_DATA, routineName, "Error reading file: offset = %lld, recordsize = %zu (%s)",
					(long long) offset, recordsize, strerror(errno));
	}
	return RH_OK;
}
/* ------- end ---------------------------- readJlambda.c ----------- */

/* ------- begin -------------------------- writeJlambda.c ---------- */

rh_status writeJlambda(RHState *rh, int nspect, double *J)
{
	const char routineName[] = "writeJlambda";

	bool_t result = TRUE;
	size_t recordsize;
	off_t  offset;

	recordsize = rh->atmos.Nspace * sizeof(double);
	offset     = recordsize * nspect;

	result &= (pwrite_rh(rh->solver.radiation.fd_J, J, recordsize, offset) == recordsize);

	if (!result) {
		return Fail(rh, RH_E_DATA, routineName, "Error writing file: offset = %lld, recordsize = %zu (%s)",
					(long long) offset, recordsize, strerror(errno));
	}
	return RH_OK;
}
/* ------- end ---------------------------- writeJlambda.c ---------- */

/* ------- begin -------------------------- readJgas.c -------------- */

rh_status readJgas(RHState *rh, double **Jgas)
{
	const char routineName[] = "readJgas";

	rh_status result;
	size_t    recordsize;
	FILE     *fp;

	recordsize = (size_t) rh->atmos.Nspace * rh->model.spectrum.Nspect;
	if ((fp = fopen("Jgas.dat", "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Cannot open Jgas.dat for reading (%s)",
					strerror(errno));
	}
	if (fread(&(Jgas[0][0]), sizeof(double), recordsize, fp) != recordsize) {
		result = Fail(rh, RH_E_DATA, routineName, "Error reading Jgas.dat (%zu values expected)",
					  recordsize);
		fclose(fp);
		return result;
	}

	fclose(fp);
	return RH_OK;
}
/* ------- end ---------------------------- readJgas.c ------------- */

/* ------- begin -------------------------- writeJgas.c ------------ */

rh_status writeJgas(RHState *rh, double **Jgas)
{
	const char routineName[] = "writeJgas";

	rh_status result;
	size_t    recordsize;
	FILE     *fp;

	recordsize = (size_t) rh->atmos.Nspace * rh->model.spectrum.Nspect;
	if ((fp = fopen("Jgas.dat", "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Cannot open Jgas.dat for writing (%s)",
					strerror(errno));
	}
	if (fwrite(&(Jgas[0][0]), sizeof(double), recordsize, fp) != recordsize) {
		result = Fail(rh, RH_E_DATA, routineName, "Error writing Jgas.dat (%zu values expected)",
					  recordsize);
		fclose(fp);
		return result;
	}

	fclose(fp);
	return RH_OK;
}
/* ------- end ------------------------------- writeJgas.c ---------- */

/* ------- begin -------------------------- readJ20lambda.c --------- */

rh_status readJ20lambda(RHState *rh, int nspect, double *J20)
{
	const char routineName[] = "readJ20lambda";

	bool_t result = TRUE;
	size_t recordsize;
	off_t  offset;

	recordsize = rh->atmos.Nspace * sizeof(double);
	offset     = recordsize * nspect;

	result &= (pread_rh(rh->solver.radiation.fd_J20, J20,
						recordsize, offset) == recordsize);

	if (!result) {
		return Fail(rh, RH_E_DATA, routineName, "Error reading file: offset = %lld, recordsize = %zu (%s)",
					(long long) offset, recordsize, strerror(errno));
	}
	return RH_OK;
}
/* ------- end ---------------------------- readJ20lambda.c --------- */

/* ------- begin -------------------------- writeJ20lambda.c -------- */

rh_status writeJ20lambda(RHState *rh, int nspect, double *J20)
{
	const char routineName[] = "writeJ20lambda";

	bool_t result = TRUE;
	size_t recordsize;
	off_t  offset;

	recordsize = rh->atmos.Nspace * sizeof(double);
	offset     = recordsize * nspect;

	result &= (pwrite_rh(rh->solver.radiation.fd_J20, J20,
						 recordsize, offset) == recordsize);

	if (!result) {
		return Fail(rh, RH_E_DATA, routineName, "Error writing file: offset = %lld, recordsize = %zu (%s)",
					(long long) offset, recordsize, strerror(errno));
	}
	return RH_OK;
}
/* ------- end ---------------------------- writeJ20lambda.c -------- */

/* ------- begin -------------------------- readImu.c --------------- */

rh_status readImu(RHState *rh, int nspect, int mu, bool_t to_obs, double *I)
{
	const char routineName[] = "readImu";

	bool_t result = TRUE;
	int    index;
	size_t recordsize;
	off_t  offset;

	recordsize = rh->atmos.Nspace * sizeof(double);

	index  = rh->solver.radiation.PRDindex[nspect];
	offset = 2 * (index * rh->model.rays.Nrays + mu) * recordsize;
	if (to_obs) offset += recordsize;

	result &= (pread_rh(rh->solver.radiation.fd_Imu, I,
						recordsize, offset) == recordsize);

	if (!result) {
		return Fail(rh, RH_E_DATA, routineName, "Error reading file: offset = %lld, recordsize = %zu (%s)",
					(long long) offset, recordsize, strerror(errno));
	}
	return RH_OK;
}
/* ------- end ---------------------------- readImu.c --------------- */

/* ------- begin -------------------------- writeImu.c -------------- */

rh_status writeImu(RHState *rh, int nspect, int mu, bool_t to_obs, double *I)
{
	const char routineName[] = "writeImu";

	bool_t result = TRUE;
	int    index;
	size_t recordsize;
	off_t  offset;

	recordsize = rh->atmos.Nspace * sizeof(double);

	index  = rh->solver.radiation.PRDindex[nspect];
	offset = 2 * (index * rh->model.rays.Nrays + mu) * recordsize;
	if (to_obs) offset += recordsize;

	result &= (pwrite_rh(rh->solver.radiation.fd_Imu, I,
						 recordsize, offset) == recordsize);

	if (!result) {
		return Fail(rh, RH_E_DATA, routineName, "Error writing file: offset = %lld, recordsize = %zu (%s)",
					(long long) offset, recordsize, strerror(errno));
	}
	return RH_OK;
}
/* ------- end ---------------------------- writeImu.c -------------- */

/* ------- begin -------------------------- fileStore.c ----------- */

/* --- The file store of the background (Q-75 a1): the records in a
	   file of bytes-per-value values, record r at offset
	   r x Nspace x bytes (today's background.dat), and the index beside
	   it (brs.out, brs_xdr.c). The state owns it (rh->solver.background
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
	st->Nspace = rh->atmos.Nspace;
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

static rh_status fileAttachReuse(RHState *rh, RHStore *st, const char *path, const char *who)
{
	FileStore *f = fileOf(st);
	rh_status  status;

	fileReset(st);
	st->Nspace = rh->atmos.Nspace;
	if ((f->fd = open(path, O_RDONLY, 0)) == -1)
		return Fail(rh, RH_E_DATA, who, "Unable to open input file %s", path);
	if ((status = readBRS(rh)) != RH_OK) {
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
	st->Nspace     = rh->atmos.Nspace;
	return st;
}

int fileStoreFd(const RHStore *st)
{
	return fileOf(st)->fd;
}

void storeDestroy(RHStore **st)
{
	if (*st == NULL) return;
	(*st)->ops->close(*st);
	free(*st);
	*st = NULL;
}
/* ------- end ---------------------------- fileStore.c ----------- */

/* ------- begin -------------------------- backgroundIO.c ---------- */

static rh_status backgroundStore(RHState *rh, const char *who, RHStore **st)
{
	/* --- The store of the background (store.h); none yet is an error
		   of the caller --                              -------------- */

	*st = rh->solver.background.store;
	if (*st == NULL) return Fail(rh, RH_E_INTERNAL, who, "The background has no store");
	return RH_OK;
}

static rh_status backgroundBuffer(RHState *rh, float **buffer)
{
	/* --- Conversion buffer for backgroundIO, made when a transfer
		   needs one: the largest part of a block is 4 records (the
		   Stokes opacity or emissivity) -- ------------------------- */

	if (*buffer == NULL) {
		*buffer = (float *) malloc(4 * (size_t) rh->atmos.Nspace * sizeof(float));
		if (*buffer == NULL)
			return Fail(rh, RH_E_NOMEM, "backgroundBuffer", "Out of memory");
	}
	return RH_OK;
}

static rh_status backgroundIO(RHState *rh, RHStore *st, double *values, int Nrec, int recordno,
							  bool_t write_it, bool_t emissivity, float **buffer, bool_t *ok)
{
	const char routineName[] = "backgroundIO";

	size_t Nvalues = (size_t) Nrec * rh->atmos.Nspace, n;
	double scale   = 1.0, v;
	float *buf;

	/* --- Transfer Nrec records (of atmos.Nspace values each) starting
		   at record recordno of the store. Values are double in memory
		   and st->bytes wide in the store: float since M-1, so that the
		   file is half the size, double in files written by older
		   versions (read with OLD_BACKGROUND). The rounding to float
		   changes the background opacities by at most 6e-8 relative.

		   Emissivities in SI units go far below the smallest float
		   (1.2e-38) at short wavelengths and low temperatures (1e-50 in
		   FAL-C below 100 nm), and a zero emissivity can make J vanish.
		   They are stored multiplied by 2^st->etaexp (exact, a power of
		   two), which maps 1e-68 to the smallest float and leaves room
		   up to 2.7e8 before overflow. A value beyond the range of
		   float is an error rather than an infinity in the store.
		   *buffer holds at least Nrec records, made when needed
		   (backgroundBuffer). Whether the transfer succeeded goes to
		   *ok; a failure of another kind is the status.
		   --                                            -------------- */

	/* --- The records are sized by the store's Nspace and the buffer by
		   atmos.Nspace: they must agree -- ------------------------- */

	if (st->Nspace != rh->atmos.Nspace)
		return Fail(rh, RH_E_STATE, routineName,
					"The store has records of %d values, the atmosphere has %d points", st->Nspace,
					rh->atmos.Nspace);

	if (emissivity && st->etaexp != 0) scale = ldexp(1.0, st->etaexp);

	/* --- Read from the store's memory when it has the records there:
		   the same conversion as below, without the copy into buffer -- */

	if (!write_it && st->ops->map != NULL) {
		const void *p = st->ops->map(st, recordno, Nrec);

		if (p != NULL) {
			if (st->bytes == sizeof(double) && scale == 1.0) {
				memcpy(values, p, Nvalues * sizeof(double));
				*ok = TRUE;
				return RH_OK;
			} else if (st->bytes == sizeof(float)) {
				const float *src = (const float *) p;

				for (n = 0; n < Nvalues; n++) values[n] = src[n] / scale;
				*ok = TRUE;
				return RH_OK;
			}
		}
	}

	if (st->bytes == sizeof(double) && scale == 1.0) {
		if (write_it)
			*ok = st->ops->put(st, recordno, values, Nrec);
		else
			*ok = st->ops->get(st, recordno, values, Nrec);
		return RH_OK;
	}
	RH_ASSERT(rh, st->bytes == sizeof(float), routineName,
			  "Unknown format of the background file: %d bytes"
			  " per value, emissivity scale 2^%d",
			  st->bytes, st->etaexp);
	RH_TRY(backgroundBuffer(rh, buffer));
	buf = *buffer;
	if (write_it) {
		for (n = 0; n < Nvalues; n++) {
			v = values[n] * scale;
			if (fabs(v) > FLT_MAX && isfinite(v)) {
				return Fail(rh, RH_E_NUMERIC, routineName, "Background %s %.3e out of the range of"
														   " the (single-precision) background file",
							(emissivity) ? "emissivity" : "opacity", values[n]);
			}
			buf[n] = (float) v;
		}
		*ok = st->ops->put(st, recordno, buf, Nrec);
	} else {
		*ok = st->ops->get(st, recordno, buf, Nrec);
		if (*ok)
			for (n = 0; n < Nvalues; n++) values[n] = buf[n] / scale;
	}
	return RH_OK;
}
/* ------- end ---------------------------- backgroundIO.c ---------- */

/* ------- begin -------------------------- readBackground.c -------- */

rh_status readBackground(RHState *rh, int nspect, int mu, bool_t to_obs)
{
	const char routineName[] = "readBackground";

	int            recordno, NrecStokes, NskipStokes;
	bool_t         result = TRUE, done;
	float         *buffer = NULL;
	ActiveBuffers *ab;
	RHStore       *st;
	rh_status      status;

	RH_TRY(backgroundStore(rh, routineName, &st));

	/* --- Read background opacity, emissivity and scattering opacity
		   into ActiveSet structure as. This cannot be done sequentially
		   with relative offsets because the file may be read by
		   different threads at the same time. Therefore, we use absolute
		   offsets here and in writeBackground. --       -------------- */

	ab = &rh->solver.opacity.buf[nspect];

	if (rh->atmos.moving || rh->atmos.Stokes)
		recordno = rh->solver.background.backgrrecno[2 * (nspect * rh->model.rays.Nrays + mu) + to_obs];
	else
		recordno = rh->solver.background.backgrrecno[nspect];

	/* --- Read emissivity and opacity for Q, U, and V only if we are
		   solving explicitly for all four Stokes quantities, but always
		   skip the proper amount of records --           ------------- */

	NrecStokes = 1;
	if (rh->solver.background.backgrflags[nspect].ispolarized) {
		NskipStokes = 4;
		if (stokesMode(rh) == FULL_STOKES) NrecStokes = 4;
	} else
		NskipStokes = 1;

	/* --- Read background opacity --                    -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, st, ab->chi_c, NrecStokes, recordno, FALSE, FALSE, &buffer, &done));
	result &= done;
	recordno += NskipStokes;

	/* --- Read off-diagonal elements propagation matrix K -- --------- */

	if (rh->solver.background.backgrflags[nspect].ispolarized && rh->model.input.magneto_optical) {
		if (stokesMode(rh) == FULL_STOKES) {
			RH_TRY_GOTO(status, failed,
						backgroundIO(rh, st, ab->chip_c, 3, recordno, FALSE, FALSE, &buffer, &done));
			result &= done;
		}
		recordno += 3;
	}
	/* --- Read background emissivity --                 -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, st, ab->eta_c, NrecStokes, recordno, FALSE, TRUE, &buffer, &done));
	result &= done;
	recordno += NskipStokes;

	/* --- Read background scattering opacity --         -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, st, ab->sca_c, 1, recordno, FALSE, FALSE, &buffer, &done));
	result &= done;
	free(buffer);

	/* --- Fail if reading is unsuccessful --            -------------- */

	if (!result) return Fail(rh, RH_E_DATA, routineName, "Error reading file");
	return RH_OK;

failed:
	free(buffer);
	return status;
}
/* ------- end ---------------------------- readBackground.c -------- */

/* ------- begin -------------------------- backgroundRecords.c ----- */

int backgroundRecords(RHState *rh, int nspect)
{
	int NrecStokes, Nrec;

	/* --- Number of records (of atmos.Nspace values) that a block
		   of background data for wavelength nspect occupies: opacity,
		   possibly the off-diagonal elements of the propagation matrix,
		   emissivity, and scattering opacity. This is the one place that
		   defines the layout; writeBackground and the reservation of
		   record numbers in Background() both use it. --  ------------ */

	NrecStokes = (rh->solver.background.backgrflags[nspect].ispolarized) ? 4 : 1;

	Nrec = NrecStokes;
	if (rh->solver.background.backgrflags[nspect].ispolarized && rh->model.input.magneto_optical)
		Nrec += 3;
	Nrec += NrecStokes;
	Nrec += 1;

	return Nrec;
}
/* ------- end ---------------------------- backgroundRecords.c ----- */

/* ------- begin -------------------------- writeBackground.c ------- */

rh_status writeBackground(RHState *rh, int nspect, int mu, bool_t to_obs,
						  double *chi_c, double *eta_c, double *sca_c,
						  double *chip_c, int *Nwritten)
{
	const char routineName[] = "writeBackground";

	int       recordno, Nwrite, NrecStokes;
	bool_t    result = TRUE, done = TRUE;
	float    *buffer = NULL;
	RHStore  *st;
	rh_status status;

	RH_TRY(backgroundStore(rh, routineName, &st));

	/* --- Writes background opacity, emissivity, and scattering
		   opacity. Gives *Nwritten, the number of records written,
		   each of atmos.Nspace values (see backgroundIO) -- --------- */

	if (rh->atmos.moving || rh->atmos.Stokes)
		recordno = rh->solver.background.backgrrecno[2 * (nspect * rh->model.rays.Nrays + mu) + to_obs];
	else
		recordno = rh->solver.background.backgrrecno[nspect];

	if (rh->solver.background.backgrflags[nspect].ispolarized)
		NrecStokes = 4;
	else
		NrecStokes = 1;

	Nwrite = 0;

	/* --- Write background opacity --                   -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, st, chi_c, NrecStokes, recordno + Nwrite, TRUE, FALSE, &buffer, &done));
	result &= done;
	Nwrite += NrecStokes;

	/* --- Write off-diagonal elements of propagation matrix K -- ----- */

	if (rh->solver.background.backgrflags[nspect].ispolarized && rh->model.input.magneto_optical) {
		RH_TRY_GOTO(status, failed,
					backgroundIO(rh, st, chip_c, 3, recordno + Nwrite, TRUE, FALSE, &buffer, &done));
		result &= done;
		Nwrite += 3;
	}
	/* --- Write background emissivity --                -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, st, eta_c, NrecStokes, recordno + Nwrite, TRUE, TRUE, &buffer, &done));
	result &= done;
	Nwrite += NrecStokes;

	/* --- Write background scattering opacity --        -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, st, sca_c, 1, recordno + Nwrite, TRUE, FALSE, &buffer, &done));
	result &= done;
	Nwrite += 1;
	free(buffer);

	if (!result) {
		if (!strcmp(st->ops->name, "memory"))
			return Fail(rh, RH_E_DATA, routineName,
						"Background store full: records %d to %d could not be kept in memory (the table"
						" bound, a record put twice, or out of memory)",
						recordno, recordno + Nwrite - 1);
		return Fail(rh, RH_E_DATA, routineName, "Error writing file");
	}

	RH_ASSERT(rh, Nwrite == backgroundRecords(rh, nspect), routineName,
			  "Number of records written differs from backgroundRecords");

	/* --- Give the number of written records --         -------------- */

	*Nwritten = Nwrite;
	return RH_OK;

failed:
	free(buffer);
	return status;
}
/* ------- end ---------------------------- writeBackground.c ------- */

/* ------- begin -------------------------- readProfile.c ----------- */

rh_status readProfile(RHState *rh, AtomicLine *line, int lamu, float *phi)
{
	const char routineName[] = "readProfile";

	int    Nrecphi, NrecSkip;
	bool_t result = TRUE;
	size_t recordsize;
	off_t  offset;

	if (line->polarizable && (stokesMode(rh) > FIELD_FREE)) {
		if (rh->model.input.magneto_optical)
			NrecSkip = 7;
		else
			NrecSkip = 4;
	} else
		NrecSkip = 1;

	if (line->polarizable && stokesMode(rh) == FULL_STOKES) {
		if (rh->model.input.magneto_optical)
			Nrecphi = 7;
		else
			Nrecphi = 4;
	} else
		Nrecphi = 1;

	recordsize = Nrecphi * rh->atmos.Nspace * sizeof(float);
	offset     = NrecSkip * rh->atmos.Nspace * sizeof(float) * (off_t) lamu;

	result &= (pread_rh(lineState(rh, line)->fd_profile, phi, recordsize, offset) ==
			   recordsize);

	if (!result) return Fail(rh, RH_E_DATA, routineName, "Error reading file");
	return RH_OK;
}
/* ------- end ---------------------------- readProfile.c ----------- */

/* ------- begin -------------------------- writeProfile.c ---------- */

rh_status writeProfile(RHState *rh, AtomicLine *line, int lamu, float *phi)
{
	const char routineName[] = "writeProfile";

	int    Nrecphi;
	bool_t result = TRUE;
	size_t recordsize;
	off_t  offset;

	if (line->polarizable && (stokesMode(rh) > FIELD_FREE)) {
		if (rh->model.input.magneto_optical)
			Nrecphi = 7;
		else
			Nrecphi = 4;
	} else
		Nrecphi = 1;

	recordsize = Nrecphi * rh->atmos.Nspace * sizeof(float);
	offset     = recordsize * (off_t) lamu;

	result &= (pwrite_rh(lineState(rh, line)->fd_profile, phi, recordsize, offset) ==
			   recordsize);

	if (!result) return Fail(rh, RH_E_DATA, routineName, "Error writing file");
	return RH_OK;
}
/* ------- end ---------------------------- writeProfile.c ---------- */

/* ------- begin -------------------------- fullIO.c ---------------- */

static size_t fullIO(int fd, char *buf, size_t count, off_t offset,
					 bool_t write_it)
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
/* ------- end ---------------------------- fullIO.c ---------------- */

/* ------- begin -------------------------- pread_rh.c -------------- */

size_t pread_rh(int fd, const void *buffer, size_t count, off_t offset)
{
	return fullIO(fd, (char *) buffer, count, offset, FALSE);
}
/* ------- end ---------------------------- pread_rh.c -------------- */

/* ------- begin -------------------------- pwrite_rh.c ------------- */

size_t pwrite_rh(int fd, const void *buffer, size_t count, off_t offset)
{
	return fullIO(fd, (char *) buffer, count, offset, TRUE);
}
/* ------- end ---------------------------- pwrite_rh.c ------------- */
