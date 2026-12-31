/* ------- file: -------------------------- writej.c ----------------

	   Writes the angle-averaged mean intensity J (J.dat, the file the
	   restart of STARTING_J = OLD_J reads) and the anisotropy J20 of
	   the polarized background, which writeSpectrum wrote with the
	   spectrum until Q-78 a. In rh_io: the program calls writeJ after
	   writeSpectrum. The files of an earlier run are read by the
	   program (io/restartfiles.c, Q-77 b).

	   --------------------------                      ----------RH-- */

/* --- Note: pwrite is only able to deal with chunks that are less
		 than 2^31 - 1 bytes. The routine pwrite_rh writes chunks of
		 PWRITE_SLICE sequentially to overcome this. -- ----------- */

#include <errno.h>
#include <fcntl.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "constant.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "outputpath.h"
#include "legacyrestart.h"

#define PWRITE_SLICE 1073741824

/* ------- begin -------------------------- fullIO.c ---------------- */

static size_t fullIO(int fd, char *buf, size_t count, off_t offset)
{
	/* --- Write count bytes, in pieces of at most PWRITE_SLICE, and
		   retry partial transfers and interrupted calls. Returns count
		   on success and 0 on failure, with errno set. (The reading
		   of the files of an earlier run is rh_io's, Q-77 b) -- ------ */

	size_t  left = count, chunk;
	ssize_t n;

	while (left > 0) {
		chunk = MIN(left, (size_t) PWRITE_SLICE);
		n     = pwrite(fd, buf, chunk, offset);
		if (n < 0 && errno == EINTR) continue;
		if (n <= 0) {
			if (n == 0) errno = EIO;
			return 0;
		}
		buf += n;
		offset += n;
		left -= n;
	}
	return count;
}
/* ------- end ---------------------------- fullIO.c ---------------- */

/* ------- begin -------------------------- pwrite_rh.c ------------- */

static size_t pwrite_rh(int fd, const void *buffer, size_t count, off_t offset)
{
	return fullIO(fd, (char *) buffer, count, offset);
}
/* ------- end ---------------------------- pwrite_rh.c ------------- */

/* ------- begin -------------------------- writeJlambda.c ---------- */

static rh_status writeJlambda(RHState *rh, int fd, int nspect, double *J)
{
	const char routineName[] = "writeJlambda";

	bool_t result = TRUE;
	size_t recordsize;
	off_t  offset;

	recordsize = rh->atmos->Nspace * sizeof(double);
	offset     = recordsize * nspect;

	result &= (pwrite_rh(fd, J, recordsize, offset) == recordsize);

	if (!result) {
		return Fail(rh, RH_E_DATA, routineName, "Error writing file: offset = %lld, recordsize = %zu (%s)",
					(long long) offset, recordsize, RH_STRERROR(errno));
	}
	return RH_OK;
}
/* ------- end ---------------------------- writeJlambda.c ---------- */

/* ------- begin -------------------------- writeJ20lambda.c -------- */

static rh_status writeJ20lambda(RHState *rh, int fd, int nspect, double *J20)
{
	const char routineName[] = "writeJ20lambda";

	bool_t result = TRUE;
	size_t recordsize;
	off_t  offset;

	recordsize = rh->atmos->Nspace * sizeof(double);
	offset     = recordsize * nspect;

	result &= (pwrite_rh(fd, J20, recordsize, offset) == recordsize);

	if (!result) {
		return Fail(rh, RH_E_DATA, routineName, "Error writing file: offset = %lld, recordsize = %zu (%s)",
					(long long) offset, recordsize, RH_STRERROR(errno));
	}
	return RH_OK;
}
/* ------- end ---------------------------- writeJ20lambda.c -------- */

/* ------- begin -------------------------- writeJ.c ---------------- */

rh_status writeJ(RHState *rh)
{
	const char   routineName[] = "writeSpectrum"; /* the routine of the message since before Q-78 */
	register int nspect;

	int       fd;
	char      path[OUTPUT_PATH_LENGTH], pathJ20[OUTPUT_PATH_LENGTH];
	rh_status status;

	/* --- Written with the spectrum: a run that writes no spectrum
		   writes no J either (SPECTRUM_OUTPUT = none) -- ------------- */

	if (!strcmp(rh->options->input.spectrum_output, "none")) return RH_OK;

	/* --- A TOML run asks for J with output.j -- ---------------- */

	if (rh->options->input.JFile[0] == '\0') return RH_OK;

	/* --- Write angle-averaged mean intensity to file -- ------------- */

	if (rh->solver->radiation.updateJ) {
		RH_TRY(rhOutputPath(rh, routineName, rh->options->input.JFile, path, sizeof(path)));
		if ((fd = open(path, O_WRONLY | O_CREAT, PERMISSIONS)) == -1) {
			return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
		}
		status = RH_OK;
		for (nspect = 0; nspect < rh->model->spectrum.Nspect && status == RH_OK; nspect++)
			status = writeJlambda(rh, fd, nspect, rh->solver->radiation.J[nspect]);

		close(fd);
		if (status != RH_OK) return status;

		/* --- Write the anisotropy J^2_0 in the z-direction -- --------- */

		if (rh->options->input.backgr_pol) {
			RH_TRY(legacyJ20Path(rh, routineName, path, pathJ20, sizeof(pathJ20)));
			if ((fd = open(pathJ20, O_WRONLY | O_CREAT, PERMISSIONS)) == -1) {
				return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", pathJ20);
			}
			for (nspect = 0; nspect < rh->model->spectrum.Nspect && status == RH_OK; nspect++)
				status = writeJ20lambda(rh, fd, nspect, rh->solver->radiation.J20[nspect]);

			close(fd);
			if (status != RH_OK) return status;
		}
		/* --- The mean intensity in the gas frame (Jgas.dat) is
			   written by the program after this (jgasWrite) -- ------- */
	}
	return RH_OK;
}
/* ------- end ---------------------------- writeJ.c ---------------- */
