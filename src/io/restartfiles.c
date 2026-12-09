/* ------- file: -------------------------- restartfiles.c ---------

	   The files of an earlier run that the program reads before the
	   core starts the solve (rh_io, Q-77 b): J.dat and J20.out (the
	   mean intensity, STARTING_J = OLD_J), Imu.dat into a memory store
	   (angle-dependent PRD), radrate.XX.out (the radiative rates of
	   the active atoms with PRD lines), and Jgas.dat (jgasfile.c). The
	   core adopts or copies what is attached to the state and opens
	   no file (initSolution, initScatter); the writers stay with the
	   core until Q-78.

	   rhReadRestart is called by the programs just before
	   initSolution, rhReadRadrateRestart between initSolution and
	   initScatter, as the core read the files there.

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "store.h"
#include "xdr.h"
#include "state.h"

/* ------- begin -------------------------- readJRestart.c ---------- */

static void closeFds(int *fd_J, int *fd_J20)
{
	if (*fd_J >= 0) close(*fd_J);
	if (*fd_J20 >= 0) close(*fd_J20);
	*fd_J = *fd_J20 = -1;
}

static rh_status readRecords(RHState *rh, int fd, double **J)
{
	/* --- Nspect records of Nspace doubles, as writeJlambda wrote them -- */

	size_t recordsize = (size_t) rh->atmos.Nspace * sizeof(double);
	off_t  offset;
	int    nspect;

	for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
		offset = (off_t) (recordsize * nspect);
		if (preadFull(fd, J[nspect], recordsize, offset) != recordsize)
			return Fail(rh, RH_E_DATA, "rhReadRestart", "Error reading file: offset = %lld, recordsize = %zu (%s)",
						(long long) offset, recordsize, strerror(errno));
	}
	return RH_OK;
}

static rh_status readJRestart(RHState *rh)
{
	const char routineName[] = "rhReadRestart";

	int         fd_J = -1, fd_J20 = -1, oflag;
	const char *permission;
	rh_status   status = RH_OK;

	freeMatrixClear(rh, (void ***) &rh->solver.radiation.J_restart);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.J20_restart);
	if (rh->model.input.startJ != OLD_J) return RH_OK;

	/* --- The permission initSolution opened the files with: read and
		   write for a run that rewrites them, so that a file that
		   could not be written fails at the start -- --------------- */

	if (rh->solver.radiation.updateJ) {
		permission = "r+";
		oflag      = O_RDWR;
	} else {
		permission = "r";
		oflag      = O_RDONLY;
	}
	if ((fd_J = open(rh->model.input.JFile, oflag)) == -1)
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s with permission %s",
					rh->model.input.JFile, permission);
	if (rh->model.input.backgr_pol && (fd_J20 = open(J20_DOT_OUT, oflag)) == -1) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s with permission %s", J20_DOT_OUT,
					  permission);
		goto done;
	}
	RH_TRY_GOTO(status, done,
				allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->atmos.Nspace, &rh->solver.radiation.J_restart));
	RH_TRY_GOTO(status, done, readRecords(rh, fd_J, rh->solver.radiation.J_restart));
	if (rh->model.input.backgr_pol) {
		RH_TRY_GOTO(status, done,
					allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->atmos.Nspace, &rh->solver.radiation.J20_restart));
		RH_TRY_GOTO(status, done, readRecords(rh, fd_J20, rh->solver.radiation.J20_restart));
	}
done:
	closeFds(&fd_J, &fd_J20);
	if (status != RH_OK) {
		freeMatrixClear(rh, (void ***) &rh->solver.radiation.J_restart);
		freeMatrixClear(rh, (void ***) &rh->solver.radiation.J20_restart);
	}
	return status;
}
/* ------- end ---------------------------- readJRestart.c ---------- */

/* ------- begin -------------------------- readImuRestart.c -------- */

static rh_status readImuRestart(RHState *rh)
{
	/* --- The Imu of an earlier run, for a memory store: the file store
		   opens the file itself (initSolution). The store is made and
		   opened here, filled row by row (the footprint is the whole
		   Imu anyway) and marked for initSolution, which skips its
		   reset and open. The file must have the size of the store -- */

	const char routineName[] = "rhReadRestart";

	RHImuStore *ist;
	struct stat st;
	long        Nrows, row;
	size_t      recordsize = (size_t) rh->atmos.Nspace * sizeof(double);
	double     *buffer;
	int         fd;
	rh_status   status = RH_OK;

	rh->solver.radiation.imu_restored = FALSE;
	if (rh->model.input.startJ != OLD_J || rh->model.NPRDactive <= 0 || rh->model.input.PRD_angle_dep != PRD_ANGLE_DEP ||
		rh->model.input.imu_store != IMU_STORE_MEMORY)
		return RH_OK;

	if (rh->solver.radiation.imu_store == NULL) rh->solver.radiation.imu_store = memoryImuStoreCreate();
	ist = rh->solver.radiation.imu_store;
	if (strcmp(ist->ops->name, "memory") != 0)
		return Fail(rh, RH_E_STATE, routineName, "The Imu store is a %s store, but storage.imu.store asks for memory",
					ist->ops->name);
	ist->ops->reset(ist);
	Nrows = imuRowCount(rh);

	if ((fd = open(IMU_FILENAME, O_RDONLY)) == -1)
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s with permission r", IMU_FILENAME);
	if (fstat(fd, &st) != 0) {
		status = Fail(rh, RH_E_DATA, routineName, "Error reading file: cannot get the size of %s (%s)", IMU_FILENAME,
					  strerror(errno));
		goto done;
	}
	if ((long long) st.st_size != (long long) Nrows * (long long) recordsize) {
		status = Fail(rh, RH_E_DATA, routineName,
					  "Error reading file: %s has %lld bytes, the memory store holds %ld rows of %zu bytes (%lld bytes)%s",
					  IMU_FILENAME, (long long) st.st_size, Nrows, recordsize, (long long) Nrows * (long long) recordsize,
					  (rh->commandline.mode == RUN_MODE_RAY) ? " (ray mode: the main run had more rays; B-114)" : "");
		goto done;
	}
	if (!ist->ops->open(rh, ist, IMU_FILENAME, IMU_OPEN_NEW, Nrows, rh->atmos.Nspace)) {
		status = Fail(rh, RH_E_NOMEM, routineName, "Unable to keep the Imu of %ld rows of %d values in memory", Nrows,
					  rh->atmos.Nspace);
		goto done;
	}
	buffer = (double *) mallocOrAbort(recordsize);
	for (row = 0; row < Nrows; row++) {
		if (preadFull(fd, buffer, recordsize, (off_t) ((size_t) row * recordsize)) != recordsize) {
			status = Fail(rh, RH_E_DATA, routineName, "Error reading file: offset = %lld, recordsize = %zu (%s)",
						  (long long) row * (long long) recordsize, recordsize, strerror(errno));
			break;
		}
		if (!ist->ops->put(ist, row, buffer)) {
			status = Fail(rh, RH_E_INTERNAL, routineName, "The Imu store refused row %ld", row);
			break;
		}
	}
	free(buffer);
	if (status == RH_OK) rh->solver.radiation.imu_restored = TRUE;
done:
	close(fd);
	if (status != RH_OK) ist->ops->reset(ist);
	return status;
}
/* ------- end ---------------------------- readImuRestart.c -------- */

/* ------- begin -------------------------- rhReadRestart.c --------- */

rh_status rhReadRestart(RHState *rh)
{
	/* --- In the order the core read them: Jgas (jgasReadRestart, which
		   the programs called by itself before), J and J20, the Imu -- */

	RH_TRY(jgasReadRestart(rh));
	RH_TRY(readJRestart(rh));
	return readImuRestart(rh);
}
/* ------- end ---------------------------- rhReadRestart.c --------- */

/* ------- begin -------------------------- readRadrateFile.c ------- */

rh_status readRadrateFile(RHState *rh, const char *file, size_t Nvalues, double **rates)
{
	/* --- The file xdr_radrate writes: Nvalues XDR doubles, no header,
		   no check beyond a short read -- ------------------------ */

	FILE  *fp;
	XDR    xdrs;
	bool_t ok;

	*rates = NULL;
	if ((fp = fopen(file, "r")) == NULL) return Fail(rh, RH_E_DATA, "readRadRate", "Unable to open input file %s", file);
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	*rates = (double *) mallocOrAbort((Nvalues > 0 ? Nvalues : 1) * sizeof(double));
	ok     = TRUE;
	for (size_t n = 0; n < Nvalues && ok; n += (size_t) rh->atmos.Nspace)
		ok = xdr_vector(&xdrs, (char *) (*rates + n), rh->atmos.Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
	xdr_destroy(&xdrs);
	fclose(fp);
	if (!ok) {
		free(*rates);
		*rates = NULL;
		return Fail(rh, RH_E_DATA, "readRadRate", "Unable to read from input file %s", file);
	}
	return RH_OK;
}

rh_status rhReadRadrateRestart(RHState *rh)
{
	/* --- The rates of each active atom that has them to restore
		   (radrateRestartNeeded), from radrate.XX.out as the core named
		   it. The next call replaces what an earlier one read -- ---- */

	char   ratesfile[15];
	Atom  *atom;
	int    n;
	size_t Nvalues;

	for (n = 0; n < rh->model.Natom; n++) {
		atom = &rh->model.atoms[n];
		free(atom->radrate_restart);
		atom->radrate_restart = NULL;
		if (!radrateRestartNeeded(rh, atom)) continue;
		sprintf(ratesfile, (atom->ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", atom->ID);
		Nvalues = 2 * ((size_t) atom->Nline + (size_t) atom->Ncont) * (size_t) rh->atmos.Nspace;
		RH_TRY(readRadrateFile(rh, ratesfile, Nvalues, &atom->radrate_restart));
	}
	return RH_OK;
}
/* ------- end ---------------------------- readRadrateFile.c ------- */
