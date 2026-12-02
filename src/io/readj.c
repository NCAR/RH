/* ------- file: -------------------------- readj.c -----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 17:12:25 2024 --

	   --------------------------                      ----------RH-- */

/* --- Routines to read and write angle-averaged mean intensity and
	   background opacities and emissivities. --       -------------- */

/* --- Note: pread and pwrite are only able to deal with chunks
			 that are less than 2^31 - 1 bytes. The routines
			 pread_rh and pwrite_rh read/write chunks of PWRITE_SLICE
			 sequentially to overcome this. --         -------------- */

#include <errno.h>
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

/* ------- begin -------------------------- mapBackground.c --------- */

/* --- The background file read-only mapped into memory (P-18). The
	   formal solution reads the background of every wavelength, and in
	   a moving atmosphere of every ray and direction, in every sweep:
	   with pread that is a system call and a copy into a buffer
	   (allocated for each read) per record block, 6 % of the time of
	   the formal solution on a 1-D Bifrost column. The mapping takes
	   the pages from the page cache (or /dev/shm), which hold them
	   anyway, so it needs no memory of its own. Reads fall back to
	   pread if the file cannot be mapped --          -------------- */

static const char *bg_map;
static size_t      bg_maplen;

void mapBackground(RHState *rh)
{
	struct stat st;
	void       *p;

	unmapBackground();
	if (fstat(rh->solver.background.fd_background, &st) != 0 || st.st_size <= 0) return;

	p = mmap(NULL, (size_t) st.st_size, PROT_READ, MAP_SHARED, rh->solver.background.fd_background, 0);
	if (p == MAP_FAILED) {
		Warning(rh, "mapBackground", "Cannot map the background file (%s); reading it with pread",
				strerror(errno));
		return;
	}
	bg_map    = (const char *) p;
	bg_maplen = (size_t) st.st_size;
}

void unmapBackground(void)
{
	/* --- Before the file is written again or closed -- ------------ */

	if (bg_map != NULL) {
		munmap((void *) bg_map, bg_maplen);
		bg_map    = NULL;
		bg_maplen = 0;
	}
}
/* ------- end ---------------------------- mapBackground.c --------- */

/* ------- begin -------------------------- backgroundIO.c ---------- */

static rh_status backgroundBuffer(RHState *rh, float **buffer)
{
	/* --- Conversion buffer for backgroundIO: the largest part of a
		   block is 4 records (the Stokes opacity or emissivity) -- -- */

	*buffer = NULL;
	if (rh->solver.background.backgrbytes == sizeof(float) && bg_map == NULL) {
		*buffer = (float *) malloc(4 * (size_t) rh->atmos.Nspace * sizeof(float));
		if (*buffer == NULL)
			return Fail(rh, RH_E_NOMEM, "backgroundBuffer", "Out of memory");
	}
	return RH_OK;
}

static rh_status backgroundIO(RHState *rh, double *values, int Nrec, off_t recordno,
							  bool_t write_it, bool_t emissivity, float *buffer, bool_t *ok)
{
	const char routineName[] = "backgroundIO";

	size_t Nvalues = (size_t) Nrec * rh->atmos.Nspace, n, count;
	off_t  offset;
	double scale = 1.0, v;

	/* --- Transfer Nrec records (of atmos.Nspace values each) starting
		   at record recordno of the background file. Values are double
		   in memory and atmos.backgrbytes wide on disk: float since M-1,
		   so that the file is half the size, double in files written
		   by older versions (read with OLD_BACKGROUND). The rounding to
		   float changes the background opacities by at most 6e-8
		   relative.

		   Emissivities in SI units go far below the smallest float
		   (1.2e-38) at short wavelengths and low temperatures (1e-50 in
		   FAL-C below 100 nm), and a zero emissivity can make J vanish.
		   They are stored multiplied by 2^atmos.backgretaexp (exact, a
		   power of two), which maps 1e-68 to the smallest float and
		   leaves room up to 2.7e8 before overflow. A value beyond the
		   range of float is an error rather than an infinity in the
		   file. buffer holds at least Nrec records (backgroundBuffer).
		   Whether the transfer succeeded goes to *ok; a failure of
		   another kind is the status.
		   --                                            -------------- */

	if (emissivity && rh->solver.background.backgretaexp != 0)
		scale = ldexp(1.0, rh->solver.background.backgretaexp);

	count  = Nvalues * rh->solver.background.backgrbytes;
	offset = recordno * (off_t) rh->atmos.Nspace * rh->solver.background.backgrbytes;

	/* --- Read from the mapped file: the same conversion as below,
		   without the copy into buffer --               -------------- */

	if (!write_it && bg_map != NULL) {
		if (offset < 0 || (size_t) offset + count > bg_maplen) {
			*ok = FALSE;
			return RH_OK;
		}
		if (rh->solver.background.backgrbytes == sizeof(double) && scale == 1.0) {
			memcpy(values, bg_map + offset, count);
			*ok = TRUE;
			return RH_OK;
		} else if (rh->solver.background.backgrbytes == sizeof(float)) {
			const float *src = (const float *) (bg_map + offset);

			for (n = 0; n < Nvalues; n++) values[n] = src[n] / scale;
			*ok = TRUE;
			return RH_OK;
		}
	}

	if (rh->solver.background.backgrbytes == sizeof(double) && scale == 1.0) {
		if (write_it)
			*ok = (pwrite_rh(rh->solver.background.fd_background, values, count, offset) == count);
		else
			*ok = (pread_rh(rh->solver.background.fd_background, values, count, offset) == count);
		return RH_OK;
	}
	RH_ASSERT(rh, rh->solver.background.backgrbytes == sizeof(float) && buffer != NULL, routineName,
			  "Unknown format of the background file: %d bytes"
			  " per value, emissivity scale 2^%d",
			  rh->solver.background.backgrbytes, rh->solver.background.backgretaexp);
	if (write_it) {
		for (n = 0; n < Nvalues; n++) {
			v = values[n] * scale;
			if (fabs(v) > FLT_MAX && isfinite(v)) {
				return Fail(rh, RH_E_NUMERIC, routineName, "Background %s %.3e out of the range of"
														   " the (single-precision) background file",
							(emissivity) ? "emissivity" : "opacity", values[n]);
			}
			buffer[n] = (float) v;
		}
		*ok = (pwrite_rh(rh->solver.background.fd_background, buffer, count, offset) == count);
	} else {
		*ok = (pread_rh(rh->solver.background.fd_background, buffer, count, offset) == count);
		if (*ok)
			for (n = 0; n < Nvalues; n++) values[n] = buffer[n] / scale;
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
	float         *buffer;
	ActiveBuffers *ab;
	rh_status      status;

	RH_TRY(backgroundBuffer(rh, &buffer));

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
				backgroundIO(rh, ab->chi_c, NrecStokes, recordno, FALSE, FALSE, buffer, &done));
	result &= done;
	recordno += NskipStokes;

	/* --- Read off-diagonal elements propagation matrix K -- --------- */

	if (rh->solver.background.backgrflags[nspect].ispolarized && rh->model.input.magneto_optical) {
		if (stokesMode(rh) == FULL_STOKES) {
			RH_TRY_GOTO(status, failed,
						backgroundIO(rh, ab->chip_c, 3, recordno, FALSE, FALSE, buffer, &done));
			result &= done;
		}
		recordno += 3;
	}
	/* --- Read background emissivity --                 -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, ab->eta_c, NrecStokes, recordno, FALSE, TRUE, buffer, &done));
	result &= done;
	recordno += NskipStokes;

	/* --- Read background scattering opacity --         -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, ab->sca_c, 1, recordno, FALSE, FALSE, buffer, &done));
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
	bool_t    result = TRUE, done;
	float    *buffer;
	rh_status status;

	RH_TRY(backgroundBuffer(rh, &buffer));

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
				backgroundIO(rh, chi_c, NrecStokes, recordno + Nwrite, TRUE, FALSE, buffer, &done));
	result &= done;
	Nwrite += NrecStokes;

	/* --- Write off-diagonal elements of propagation matrix K -- ----- */

	if (rh->solver.background.backgrflags[nspect].ispolarized && rh->model.input.magneto_optical) {
		RH_TRY_GOTO(status, failed,
					backgroundIO(rh, chip_c, 3, recordno + Nwrite, TRUE, FALSE, buffer, &done));
		result &= done;
		Nwrite += 3;
	}
	/* --- Write background emissivity --                -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, eta_c, NrecStokes, recordno + Nwrite, TRUE, TRUE, buffer, &done));
	result &= done;
	Nwrite += NrecStokes;

	/* --- Write background scattering opacity --        -------------- */

	RH_TRY_GOTO(status, failed,
				backgroundIO(rh, sca_c, 1, recordno + Nwrite, TRUE, FALSE, buffer, &done));
	result &= done;
	Nwrite += 1;
	free(buffer);

	if (!result)
		return Fail(rh, RH_E_DATA, routineName, "Error writing file");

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

/* ------- begin -------------------------- addJgas.c --------------- */

/* --- The gas-frame mean intensity Jgas of the hybrid PRD approximation
	   (PRD_ANGLE_APPROX). The formal solution of one wavelength adds its
	   intensity, shifted to the gas frame, to the rows of neighbouring
	   wavelengths, and with several threads neighbouring wavelengths are
	   solved at the same time. Each row therefore has a lock (T-4).
	   A ray's contributions are first summed in a buffer of the thread
	   (they fall in a narrow band of rows around its own wavelength) and
	   then added row by row: a few lock operations per ray instead of
	   one per point and coefficient. --               -------------- */

#define JGAS_MAXROWS 64 /* widest band that is buffered */

static __thread double      *jgas_buf;
static __thread char        *jgas_used;
static __thread int          jgas_bufrows;
static __thread PRDhBracket *jgas_br; /* brackets of one ray, PRDH_LIMIT_MEM */
static __thread int          jgas_brN;

void freeJgasLocks(RHState *rh)
{
	int nspect;

	if (rh->solver.radiation.Jgas_lock == NULL) return;
	for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
		pthread_mutex_destroy(&rh->solver.radiation.Jgas_lock[nspect]);
	free(rh->solver.radiation.Jgas_lock);
	rh->solver.radiation.Jgas_lock = NULL;
}

rh_status initJgasLocks(RHState *rh)
{
	int nspect;

	rh->solver.radiation.Jgas_lock =
		(pthread_mutex_t *) malloc(rh->model.spectrum.Nspect * sizeof(pthread_mutex_t));
	if (rh->solver.radiation.Jgas_lock == NULL)
		return Fail(rh, RH_E_NOMEM, "initJgasLocks", "Out of memory");
	for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
		pthread_mutex_init(&rh->solver.radiation.Jgas_lock[nspect], NULL);
	return RH_OK;
}

void freeJgasBuffer(void)
{
	/* --- Worker threads end after each formal solution of the
		   spectrum: free their buffers --               -------------- */

	free(jgas_buf);
	free(jgas_used);
	free(jgas_br);
	jgas_buf     = NULL;
	jgas_used    = NULL;
	jgas_br      = NULL;
	jgas_bufrows = 0;
	jgas_brN     = 0;
}

/* --- A PRD sub-iteration re-solves only the wavelengths with a PRD
	   line, but Jgas of those wavelengths also holds the contributions of
	   their neighbours without one (N-27). In a moving atmosphere the
	   contributions of the wavelengths without PRD line to the rows of
	   wavelengths with PRD line therefore go into their own array,
	   Jgas_fixed, which the sub-iterations leave alone: Jgas of a PRD
	   wavelength = Jgas_fixed + the contributions of the wavelengths with
	   PRD line. Jgas_fixed has a row only for the PRD wavelengths that a
	   wavelength without PRD line can reach (spectrum.PRDrow, see
	   initJgasRows). Everything else, and everything without
	   spectrum.Jgas_fixed, goes into Jgas. --            -------------- */

rh_status initJgasRows(RHState *rh, const char *isPRD)
{
	int         nspect, mu, k, Nrows = 0, moving = FALSE;
	long        n;
	double      vmax = 0.0, shift_lo, shift_hi;
	char       *reach;
	PRDhBracket lo, hi;

	/* --- PRDrow: -1 without PRD line; a row for a PRD wavelength that a
		   wavelength without PRD line can reach, -2 for one it cannot.
		   The shift of a ray at a location is 1 +- v_los / c; the points
		   a wavelength gives to run from r[0] to r[2] of its bracket, and
		   both ends do not decrease with the shift, so the range at the
		   smallest shift to the one at the largest holds all of them.
		   v_los is fixed in a run. --                   -------------- */

	free(rh->solver.radiation.PRDrow);
	if (rh->solver.radiation.Jgas_fixed != NULL) freeMatrix(rh, (void **) rh->solver.radiation.Jgas_fixed);
	rh->solver.radiation.Jgas_fixed = NULL;
	rh->solver.radiation.NJgasFixed = 0;
	rh->solver.radiation.PRDrow     = (int *) malloc(rh->model.spectrum.Nspect * sizeof(int));
	if (rh->solver.radiation.PRDrow == NULL) return Fail(rh, RH_E_NOMEM, "initJgasRows", "Out of memory");
	for (mu = 0; mu < rh->model.rays.Nrays; mu++)
		for (k = 0; k < rh->atmos.Nspace; k++)
			vmax = MAX(vmax, fabs(rh->solver.radiation.v_los[mu][k]));
	moving   = (vmax != 0.0);
	shift_lo = 1.0 - vmax / CLIGHT;
	shift_hi = 1.0 + vmax / CLIGHT;

	reach = (char *) calloc(rh->model.spectrum.Nspect, 1);
	if (reach == NULL) return Fail(rh, RH_E_NOMEM, "initJgasRows", "Out of memory");
	if (moving) {
		for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
			if (isPRD[nspect]) continue;
			prdhBracket(rh, nspect, shift_lo, &lo);
			prdhBracket(rh, nspect, shift_hi, &hi);
			for (n = lo.r[0]; n < hi.r[2]; n++) reach[n] = TRUE;
		}
	}
	for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
		if (!isPRD[nspect])
			rh->solver.radiation.PRDrow[nspect] = -1;
		else
			rh->solver.radiation.PRDrow[nspect] = reach[nspect] ? Nrows++ : -2;
	}
	free(reach);
	if (Nrows > 0) rh->solver.radiation.Jgas_fixed = matrix_double(rh, Nrows, rh->atmos.Nspace);
	rh->solver.radiation.NJgasFixed = Nrows;
	return RH_OK;
}

static rh_status jgasRow(RHState *rh, int src, int row, double **jrow)
{
	if (rh->solver.radiation.Jgas_fixed != NULL && rh->solver.radiation.PRDrow[src] == -1 && rh->solver.radiation.PRDrow[row] != -1) {
		if (rh->solver.radiation.PRDrow[row] == -2) {

			/* --- Called by worker threads, never with a lock held.
				   Only a floating-point edge in the shift could reach
				   it (an invariant of low confidence) -- -------- */

			return Fail(rh, RH_E_NUMERIC, "jgasRow",
						"Wavelength %d (%g nm) without PRD line gives to wavelength %d (%g nm) "
						"with PRD line, which the reach computed at the start excludes",
						src, rh->model.spectrum.lambda[src], row, rh->model.spectrum.lambda[row]);
		}
		*jrow = rh->solver.radiation.Jgas_fixed[rh->solver.radiation.PRDrow[row]];
		return RH_OK;
	}
	*jrow = rh->solver.radiation.Jgas[row];
	return RH_OK;
}

void beginJgas(RHState *rh, bool_t redistribute)
{
	int    nspect;
	size_t n = (size_t) rh->model.spectrum.Nspect * rh->atmos.Nspace;

	/* --- Before a formal solution of all wavelengths (redistribute ==
		   FALSE) Jgas and Jgas_fixed start at zero; before one of the PRD
		   wavelengths only, the rows of Jgas of the PRD wavelengths that
		   have one in Jgas_fixed start from it --       -------------- */

	memset(rh->solver.radiation.Jgas[0], 0, n * sizeof(double));
	if (rh->solver.radiation.Jgas_fixed == NULL) return;
	if (!redistribute) {
		memset(rh->solver.radiation.Jgas_fixed[0], 0, (size_t) rh->solver.radiation.NJgasFixed * rh->atmos.Nspace * sizeof(double));
		return;
	}
	for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
		if (rh->solver.radiation.PRDrow[nspect] >= 0)
			memcpy(rh->solver.radiation.Jgas[nspect], rh->solver.radiation.Jgas_fixed[rh->solver.radiation.PRDrow[nspect]],
				   rh->atmos.Nspace * sizeof(double));
}

void endJgas(RHState *rh, bool_t redistribute)
{
	int nspect, k;

	/* --- After a full solution add the part of the wavelengths without
		   PRD line to the rows of the PRD wavelengths --  -------------- */

	if (rh->solver.radiation.Jgas_fixed == NULL || redistribute) return;
	for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
		if (rh->solver.radiation.PRDrow[nspect] < 0) continue;
		for (k = 0; k < rh->atmos.Nspace; k++)
			rh->solver.radiation.Jgas[nspect][k] += rh->solver.radiation.Jgas_fixed[rh->solver.radiation.PRDrow[nspect]][k];
	}
}

static void addJgas(RHState *rh, double *row, int nspect, int k, double value)
{
	pthread_mutex_lock(&rh->solver.radiation.Jgas_lock[nspect]);
	row[k] += value;
	pthread_mutex_unlock(&rh->solver.radiation.Jgas_lock[nspect]);
}

rh_status addJgasRow(RHState *rh, int nspect, double wmu, double *I)
{
	int     k;
	double *row;

	RH_TRY(jgasRow(rh, nspect, nspect, &row));
	pthread_mutex_lock(&rh->solver.radiation.Jgas_lock[nspect]);
	for (k = 0; k < rh->atmos.Nspace; k++) row[k] += wmu * I[k];
	pthread_mutex_unlock(&rh->solver.radiation.Jgas_lock[nspect]);
	return RH_OK;
}
/* ------- end ---------------------------- addJgas.c --------------- */

/* ------- begin -------------------------- prdhIndex.c ------------- */

long prdhIndex(RHState *rh, int nspect, int mu, int to_obs, int k)
{
	/* --- Index of (wavelength, ray, direction, location) in the hybrid
		   PRD table spectrum.nc, in long arithmetic: the table has
		   2 Nrays Nspect Nspace entries (B-32) --         -------------- */

	return (((long) nspect * rh->model.rays.Nrays + mu) * 2 + to_obs) * rh->atmos.Nspace + k;
}
/* ------- end ---------------------------- prdhIndex.c ------------- */

/* ------- begin -------------------------- addJgasRay.c ------------ */

/* --- Grid points (a range per location) and weights of one ray: from
	   the table spectrum.nc, iprdh and cprdh, or, with PRDH_LIMIT_MEM,
	   from prdhBracket and prdhWeight, which the table holds (P-17) -- */

static inline long jgasFirst(RHState *rh, long lamuk0, int k)
{
	if (rh->model.input.prdh_limit_mem) return jgas_br[k].r[0];
	return (lamuk0 + k == 0) ? 0 : rh->solver.radiation.nc[lamuk0 + k - 1];
}

static inline long jgasLast(RHState *rh, long lamuk0, int k)
{
	if (rh->model.input.prdh_limit_mem) return jgas_br[k].r[2];
	return rh->solver.radiation.nc[lamuk0 + k];
}

static inline void jgasPoint(RHState *rh, int k, long n, int *idx, double *w)
{
	/* --- n runs from jgasFirst to jgasLast: a grid index with
		   PRDH_LIMIT_MEM, a position in the table otherwise -- ---- */

	if (rh->model.input.prdh_limit_mem) {
		*idx = (int) n;
		*w   = prdhWeight(rh, &jgas_br[k], n);
	} else {
		*idx = rh->solver.radiation.iprdh[n];
		*w   = rh->solver.radiation.cprdh[n];
	}
}

rh_status addJgasRay(RHState *rh, int nspect, int mu, int to_obs, double wmu, double *I)
{
	/* --- Add the intensity I of ray (nspect, mu, to_obs) to Jgas.
		   With and without PRDH_LIMIT_MEM the same points get the same
		   weights, added in the same order --           -------------- */

	int       Nspace = rh->atmos.Nspace, k, row, imin, imax, Nrow, idx;
	long int  lamuk0 = 0, n, n0, n1;
	double   *buf, *jrow, w;
	rh_status status;

	if (rh->model.input.prdh_limit_mem) {
		if (jgas_brN < Nspace) {
			free(jgas_br);
			jgas_br = (PRDhBracket *) malloc(Nspace * sizeof(PRDhBracket));
			if (jgas_br == NULL) {
				jgas_brN = 0;
				return Fail(rh, RH_E_NOMEM, "addJgasRay", "Out of memory");
			}
			jgas_brN = Nspace;
		}
		for (k = 0; k < Nspace; k++)
			prdhBracket(rh, nspect, prdhShift(rh, mu, to_obs, k), &jgas_br[k]);
	} else
		lamuk0 = prdhIndex(rh, nspect, mu, to_obs, 0);

	imin = INT_MAX;
	imax = -1;
	for (k = 0; k < Nspace; k++) {
		n0 = jgasFirst(rh, lamuk0, k);
		n1 = jgasLast(rh, lamuk0, k);
		for (n = n0; n < n1; n++) {
			jgasPoint(rh, k, n, &idx, &w);
			if (idx < imin) imin = idx;
			if (idx > imax) imax = idx;
		}
	}
	if (imax < 0) return RH_OK;
	Nrow = imax - imin + 1;

	/* --- A band wider than JGAS_MAXROWS (not seen in practice: the
		   widest in the test cases has 34 rows) is added point by
		   point, to bound the buffer --                 -------------- */

	if (Nrow > JGAS_MAXROWS) {

		/* --- The target row of each index is resolved on first use -- */

		double **rowp = (double **) callocOrAbort(Nrow, sizeof(double *));

		for (k = 0; k < Nspace; k++) {
			n1 = jgasLast(rh, lamuk0, k);
			for (n = jgasFirst(rh, lamuk0, k); n < n1; n++) {
				jgasPoint(rh, k, n, &idx, &w);
				if (rowp[idx - imin] == NULL) {
					status = jgasRow(rh, nspect, idx, &rowp[idx - imin]);
					if (status != RH_OK) {
						free(rowp);
						return status;
					}
				}
				addJgas(rh, rowp[idx - imin], idx, k, wmu * w * I[k]);
			}
		}
		free(rowp);
		return RH_OK;
	}

	if (Nrow > jgas_bufrows) {
		free(jgas_buf);
		free(jgas_used);
		jgas_buf  = (double *) malloc((size_t) Nrow * Nspace * sizeof(double));
		jgas_used = (char *) malloc(Nrow);
		if (jgas_buf == NULL || jgas_used == NULL) {
			free(jgas_buf);
			free(jgas_used);
			jgas_buf     = NULL;
			jgas_used    = NULL;
			jgas_bufrows = 0;
			return Fail(rh, RH_E_NOMEM, "addJgasRay", "Out of memory");
		}
		jgas_bufrows = Nrow;
	}
	memset(jgas_used, 0, Nrow);

	for (k = 0; k < Nspace; k++) {
		n1 = jgasLast(rh, lamuk0, k);
		for (n = jgasFirst(rh, lamuk0, k); n < n1; n++) {
			jgasPoint(rh, k, n, &idx, &w);
			row = idx - imin;
			if (!jgas_used[row]) {

				/* --- Zero a row when the ray first reaches it -- ---- */

				memset(jgas_buf + (size_t) row * Nspace, 0, Nspace * sizeof(double));
				jgas_used[row] = 1;
			}
			jgas_buf[(size_t) row * Nspace + k] += wmu * w * I[k];
		}
	}
	for (row = 0; row < Nrow; row++) {
		if (!jgas_used[row]) continue;
		buf = jgas_buf + (size_t) row * Nspace;

		RH_TRY(jgasRow(rh, nspect, imin + row, &jrow));
		pthread_mutex_lock(&rh->solver.radiation.Jgas_lock[imin + row]);
		for (k = 0; k < Nspace; k++) jrow[k] += buf[k];
		pthread_mutex_unlock(&rh->solver.radiation.Jgas_lock[imin + row]);
	}
	return RH_OK;
}
/* ------- end ---------------------------- addJgasRay.c ------------ */
