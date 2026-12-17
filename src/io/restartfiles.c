/* ------- file: -------------------------- restartfiles.c ---------

	   The files of an earlier run that the program reads before the
	   core starts the solve (rh_io, Q-77 b): J.dat and J20.out (the
	   mean intensity, STARTING_J = OLD_J), Imu.dat into a memory store
	   (angle-dependent PRD), radrate.XX.out (the radiative rates of
	   the active atoms with PRD lines), and Jgas.dat (jgasfile.c). The
	   readers of the files of a keyword run (J.dat, J20.out, radrate.XX.out,
	   Jgas.dat) are in src/convert/legacyrestart.c (rh_convert, Q-120),
	   called by hook (species.h, RHReadHooks); a TOML run reads state.h5. The
	   core adopts or copies what is attached to the state and opens
	   no file (initSolution, initScatter); the writers stay with the
	   core until Q-78.

	   rhReadRestart and rhReadRadrateRestart are called by the
	   programs after rhSetAtmos and before rhInit (the rates are
	   copied into the solver's records by initScatter, which only
	   needs them there).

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
#include "species.h"
#include "state.h"
#include "imufilestore.h"

/* ------- begin -------------------------- readJRestart.c ---------- */

static rh_status readJRestart(RHState *rh)
{
	const char routineName[] = "rhReadRestart";

	releaseJRestart(rh);                  /* what a lent J (Q-80 a) only lets go of */
	rh->solver->radiation.J_lent = FALSE; /* the matrices attached below are this state's own */
	if (rh->options->input.startJ != OLD_J) return RH_OK;
	if (rh->options->toml) {
		/* --- A TOML run reads J (and J20) from the state.h5 of restart.state_file (Q-100) -- */

		if (rh->options->input.stateRestartFile[0] == '\0')
			return Fail(rh, RH_E_INPUT, routineName, "A restart (restart.j = true) needs the state file of the earlier run (restart.state_file)");
		return rhReadStateJ(rh);
	}
	if (rh->readHooks.legacyJ == NULL)
		return Fail(rh, RH_E_STATE, routineName, "The J files of a keyword run are read by the keyword reader (rh_convert)");
	return rh->readHooks.legacyJ(rh);
}
/* ------- end ---------------------------- readJRestart.c ---------- */

/* ------- begin -------------------------- checkImuRays.c --------- */

static rh_status checkImuRays(RHState *rh)
{
	/* --- Ray mode with full angle-dependent PRD (B-114): the main run
		   wrote its Imu at the rows 2 (PRDindex R + mu) + to_obs, R its
		   rays, but the ray run (Nrays = 1) reads 2 PRDindex + to_obs:
		   the wrong wavelength and ray for every PRD wavelength but the
		   first, silently. R follows from the size of the file; more than
		   one ray stops the run (N-78 is the proper treatment), for the
		   file store and the memory store alike, before anything reads
		   the file. A file that cannot be examined is left to the reader
		   that opens it -- ----------------------------------------- */

	const char routineName[] = "rhReadRestart";

	struct stat st;
	long        Nrows = imuRowCount(rh); /* Nrays = 1 here: 2 per PRD wavelength */
	long long   set   = (long long) Nrows * (long long) rh->atmos->Nspace * (long long) sizeof(double);

	if (rh->commandline.mode != RUN_MODE_RAY || Nrows == 0) return RH_OK;
	if (stat(rh->options->input.ImuRestartFile, &st) != 0) return RH_OK;
	{
		/* --- The rows of a TOML run's file follow its header (Q-98) -- */

		off_t     base = 0;
		int       fd   = open(rh->options->input.ImuRestartFile, O_RDONLY);
		rh_status status;

		if (fd >= 0) {
			status = rhImuFileBase(rh, routineName, rh->options->input.ImuRestartFile, fd, -1, rh->atmos->Nspace, &base);
			close(fd);
			if (status != RH_OK) return status;
		}
		st.st_size -= base;
	}
	if ((long long) st.st_size % set != 0 || st.st_size == 0)
		return Fail(rh, RH_E_DATA, routineName,
					"Error reading file: %s has %lld bytes, not a whole number of the %lld bytes that the Imu of one ray"
					" of this run takes (%ld rows of %zu bytes; ray mode, B-114)",
					rh->options->input.ImuRestartFile, (long long) st.st_size, set, Nrows,
					(size_t) rh->atmos->Nspace * sizeof(double));
	if ((long long) st.st_size / set > 1)
		return Fail(rh, RH_E_INPUT, routineName,
					"Ray mode with full angle-dependent PRD cannot use the Imu of a main run with %lld rays (%s); use a"
					" main run with one ray or prd.angle_dependence = \"averaged\"/\"approximate\" (B-114)",
					(long long) st.st_size / set, rh->options->input.ImuRestartFile);
	return RH_OK;
}
/* ------- end ---------------------------- checkImuRays.c --------- */

/* ------- begin -------------------------- readImuRestart.c -------- */

static rh_status readImuRestart(RHState *rh)
{
	/* --- The Imu of an earlier run, for a store that does not open the
		   restart file itself (imuRestartFills: a memory store, and the
		   file store of a run that writes another Imu.dat than the file it
		   restarts from, which stays untouched). The store is made and
		   opened here (memory: nothing named; file: a new Imu.dat), filled
		   row by row (the footprint of the memory store is the whole Imu
		   anyway) and marked for initSolution, which skips its reset and
		   open. The file must have the size of the store. The file store
		   of a restart under its own name opens the file itself
		   (initSolution) -- --------------------------------------------- */

	const char routineName[] = "rhReadRestart";

	RHImuStore *ist;
	struct stat st;
	bool_t      memory;
	long        Nrows, row;
	size_t      recordsize = (size_t) rh->atmos->Nspace * sizeof(double);
	double     *buffer;
	int         fd;
	off_t       base   = 0;
	rh_status   status = RH_OK;

	rh->solver->radiation.imu_restored = FALSE;
	if (rh->options->input.startJ != OLD_J || rh->model->NPRDactive <= 0 || rh->options->input.PRD_angle_dep != PRD_ANGLE_DEP)
		return RH_OK;
	if (rh->options->input.ImuRestartFile[0] == '\0')
		return Fail(rh, RH_E_INPUT, routineName,
					"A restart with prd.angle_dependence = \"full\" and active PRD lines needs the angle-dependent"
					" intensities of the earlier run (restart.imu_file)");
	RH_TRY(checkImuRays(rh));
	if (!imuRestartFills(rh)) return RH_OK; /* the file store opens it (initSolution) */

	memory = (rh->options->input.imu_store == IMU_STORE_MEMORY);
	if (rh->solver->radiation.imu_store == NULL) {
		if (memory)
			rh->solver->radiation.imu_store = memoryImuStoreCreate();
		else if (rh->solver->factories.imu != NULL)
			rh->solver->radiation.imu_store = rh->solver->factories.imu();
		else
			return Fail(rh, RH_E_STATE, routineName, "The Imu has no file store: the program makes it (rhAttachStores)");
	}
	ist = rh->solver->radiation.imu_store;
	if (strcmp(ist->ops->name, memory ? "memory" : "file") != 0)
		return Fail(rh, RH_E_STATE, routineName, "The Imu store is a %s store, but storage.imu.store asks for %s",
					ist->ops->name, memory ? "memory" : "file");
	ist->ops->reset(ist);
	Nrows = imuRowCount(rh);

	if ((fd = open(rh->options->input.ImuRestartFile, O_RDONLY)) == -1)
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s with permission r",
					rh->options->input.ImuRestartFile);
	if (fstat(fd, &st) != 0) {
		status = Fail(rh, RH_E_DATA, routineName, "Error reading file: cannot get the size of %s (%s)",
					  rh->options->input.ImuRestartFile, RH_STRERROR(errno));
		goto done;
	}
	RH_TRY_GOTO(status, done, rhImuFileBase(rh, routineName, rh->options->input.ImuRestartFile, fd, -1, rh->atmos->Nspace, &base));
	st.st_size -= base;
	if ((long long) st.st_size != (long long) Nrows * (long long) recordsize) {
		status = Fail(rh, RH_E_DATA, routineName,
					  "Error reading file: %s has %lld bytes, the %s store holds %ld rows of %zu bytes (%lld bytes)%s",
					  rh->options->input.ImuRestartFile, (long long) st.st_size, ist->ops->name, Nrows, recordsize,
					  (long long) Nrows * (long long) recordsize,
					  (rh->commandline.mode == RUN_MODE_RAY) ? " (ray mode: the main run had more rays; B-114)" : "");
		goto done;
	}
	if (!ist->ops->open(rh, ist, IMU_FILENAME, IMU_OPEN_NEW, Nrows, rh->atmos->Nspace)) {
		status = memory ? Fail(rh, RH_E_NOMEM, routineName, "Unable to keep the Imu of %ld rows of %d values in memory",
							   Nrows, rh->atmos->Nspace)
						: Fail(rh, RH_E_DATA, routineName, "Unable to open update file %s with permission w+", IMU_FILENAME);
		goto done;
	}
	buffer = (double *) mallocOrAbort(recordsize);
	for (row = 0; row < Nrows; row++) {
		if (preadFull(fd, buffer, recordsize, base + (off_t) ((size_t) row * recordsize)) != recordsize) {
			status = Fail(rh, RH_E_DATA, routineName, "Error reading file: offset = %lld, recordsize = %zu (%s)",
						  (long long) row * (long long) recordsize, recordsize, RH_STRERROR(errno));
			break;
		}
		if (!ist->ops->put(ist, row, buffer)) {
			status = Fail(rh, RH_E_INTERNAL, routineName, "The Imu store refused row %ld", row);
			break;
		}
	}
	free(buffer);
	if (status == RH_OK) rh->solver->radiation.imu_restored = TRUE;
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

rh_status rhReadRadrateRestart(RHState *rh)
{
	/* --- The rates of each active atom that has them to restore
		   (radrateRestartNeeded). A TOML run reads them from
		   restart.state_file (rhReadStateRates); the files radrate.XX.out
		   of a keyword run are read by the hook of rh->readHooks
		   (src/convert/legacyrestart.c). The next call replaces what an
		   earlier one read -- ------------------------------------------ */

	Atom *atom;
	int   n;

	if (!rh->options->toml) {
		if (rh->readHooks.legacyRadrate == NULL)
			return Fail(rh, RH_E_STATE, "rhReadRadrateRestart",
						"The radrate files of a keyword run are read by the keyword reader (rh_convert)");
		return rh->readHooks.legacyRadrate(rh);
	}
	if (rh->options->input.stateRestartFile[0] != '\0') return rhReadStateRates(rh); /* state.h5 (Q-100) */
	for (n = 0; n < rh->model->Natom; n++) {
		atom = &rh->model->atoms[n];
		free(atomState(rh, atom)->radrate_restart);
		atomState(rh, atom)->radrate_restart = NULL;
		if (!radrateRestartNeeded(rh, atom)) continue;

		/* --- A TOML run without restart.state_file has no rates to read:
			   an atom with PRD lines needs them -- ------------------- */

		if (atom->Nprd == 0) continue;
		return Fail(rh, RH_E_INPUT, "rhReadRadrateRestart",
					"A restart with active PRD lines needs the radiative rates of atom %s, which has PRD lines of"
					" its own: name the state file of the earlier run in restart.state_file",
					atom->ID);
	}
	return RH_OK;
}
/* ------- end ---------------------------- readRadrateFile.c ------- */
