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
#include "species.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"
#include "imufilestore.h"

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

	size_t recordsize = (size_t) rh->atmos->Nspace * sizeof(double);
	off_t  offset;
	int    nspect;

	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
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

	int         fd_J = -1, fd_J20 = -1, oflag_J, oflag_J20;
	const char *permission_J, *permission_J20;
	char        pathJ[OUTPUT_PATH_LENGTH], pathJ20[OUTPUT_PATH_LENGTH], writtenJ20[OUTPUT_PATH_LENGTH];
	bool_t      writesJ;
	rh_status   status = RH_OK;

	releaseJRestart(rh);                  /* what a lent J (Q-80 a) only lets go of */
	rh->solver->radiation.J_lent = FALSE; /* the matrices attached below are this state's own */
	if (rh->options->input.startJ != OLD_J) return RH_OK;
	if (rh->options->toml) {
		/* --- A TOML run reads J (and J20) from the state.h5 of restart.state_file (Q-100) -- */

		if (rh->options->input.stateRestartFile[0] == '\0')
			return Fail(rh, RH_E_INPUT, routineName, "A restart (restart.j = true) needs the state file of the earlier run (restart.state_file)");
		return rhReadStateJ(rh);
	}
	if (rh->options->input.JRestartFile[0] == '\0')
		return Fail(rh, RH_E_INPUT, routineName,
					"A restart (STARTING_J = OLD_J) needs the J file of the earlier run (restart.j_file)");

	/* --- The permission initSolution opened the files with: read and
		   write for a run that rewrites them, so that a file that
		   could not be written fails at the start. A J file that the run
		   does not write (restart.j_file is not the path J.dat of
		   output.j goes to, in output.dir) is only read; J20.out is read next to
		   the restart J file (rhJ20Path), and that one is opened for
		   writing only when it is the J20.out the run writes (next to
		   the output J file), as for J -- ----------------------------- */

	RH_TRY(rhJ20Path(rh, routineName, rh->options->input.JRestartFile, pathJ20, sizeof(pathJ20)));
	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.JFile, pathJ, sizeof(pathJ)));
	RH_TRY(rhJ20Path(rh, routineName, pathJ, writtenJ20, sizeof(writtenJ20)));
	writesJ = rh->solver->radiation.updateJ && rh->options->input.JFile[0] != '\0';
	if (writesJ && !strcmp(rh->options->input.JRestartFile, pathJ)) {
		permission_J = "r+";
		oflag_J      = O_RDWR;
	} else {
		permission_J = "r";
		oflag_J      = O_RDONLY;
	}
	if (writesJ && !strcmp(pathJ20, writtenJ20)) {
		permission_J20 = "r+";
		oflag_J20      = O_RDWR;
	} else {
		permission_J20 = "r";
		oflag_J20      = O_RDONLY;
	}
	if ((fd_J = open(rh->options->input.JRestartFile, oflag_J)) == -1)
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s with permission %s",
					rh->options->input.JRestartFile, permission_J);
	if (rh->options->input.backgr_pol && (fd_J20 = open(pathJ20, oflag_J20)) == -1) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s with permission %s", pathJ20,
					  permission_J20);
		goto done;
	}
	RH_TRY_GOTO(status, done,
				allocMatrixDouble(rh, rh->model->spectrum.Nspect, rh->atmos->Nspace, &rh->solver->radiation.J_restart));
	RH_TRY_GOTO(status, done, readRecords(rh, fd_J, rh->solver->radiation.J_restart));
	if (rh->options->input.backgr_pol) {
		RH_TRY_GOTO(status, done,
					allocMatrixDouble(rh, rh->model->spectrum.Nspect, rh->atmos->Nspace, &rh->solver->radiation.J20_restart));
		RH_TRY_GOTO(status, done, readRecords(rh, fd_J20, rh->solver->radiation.J20_restart));
	}
done:
	closeFds(&fd_J, &fd_J20);
	if (status != RH_OK) {
		freeMatrixClear(rh, (void ***) &rh->solver->radiation.J_restart);
		freeMatrixClear(rh, (void ***) &rh->solver->radiation.J20_restart);
	}
	return status;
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
					  rh->options->input.ImuRestartFile, strerror(errno));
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
						  (long long) row * (long long) recordsize, recordsize, strerror(errno));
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

/* ------- begin -------------------------- legacyRadrateFile.c ---- */

char *legacyRadrateFile(RHState *rh, const char *atomFile)
{
	/* --- radrate.<ID>.out of the atom file, as the legacy program names
		   the rates of an atom (writeRadRate): the atom ID is its first
		   token, which parseAtomFile reads (passive: no collision data).
		   NULL, with the error cleared, if the file cannot be parsed -- */

	ParsedAtom pa;
	char       name[32];
	char      *copy = NULL;

	if (parseAtomFile(rh, atomFile, FALSE, &pa) == RH_OK && pa.file.present) {
		snprintf(name, sizeof(name), (pa.ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", pa.ID);
		copy = (char *) mallocOrAbort(strlen(name) + 1);
		strcpy(copy, name);
	}
	ClearError(rh);
	freeParsedAtom(rh, &pa);
	return copy;
}

void legacyRadrateFiles(RHState *rh)
{
	/* --- For --show-config of a keyword file with STARTING_J = OLD_J:
		   the names the restart reads, in the list that is printed.
		   Not for a TOML configuration, which names its own -- -------- */

	int n;

	if (rh->options->toml || rh->options->input.startJ != OLD_J) return;
	for (n = 0; n < rh->options->atoms.count; n++) {
		SpeciesEntry *e = &rh->options->atoms.entry[n];

		if (e->active && e->radrate_file == NULL) e->radrate_file = legacyRadrateFile(rh, e->file);
	}
}
/* ------- end ---------------------------- legacyRadrateFile.c ---- */

/* ------- begin -------------------------- legacyRestartNames.c --- */

void legacyRestartNames(RHState *rh)
{
	/* --- The files of an earlier run, as the keyword file front end
		   names them: J_FILE (read and written), Imu.dat, and Jgas.dat
		   of the working directory, which it probes for (B-104). A TOML
		   configuration names them in [restart] -- ----------------- */

	snprintf(rh->options->input.JRestartFile, sizeof(rh->options->input.JRestartFile), "%s", rh->options->input.JFile);
	snprintf(rh->options->input.ImuRestartFile, sizeof(rh->options->input.ImuRestartFile), "%s", IMU_FILENAME);
	snprintf(rh->options->input.JgasRestartFile, sizeof(rh->options->input.JgasRestartFile), "%s", "Jgas.dat");
	rh->commandline.restartJgas = TRUE;
}
/* ------- end ---------------------------- legacyRestartNames.c --- */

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
	for (size_t n = 0; n < Nvalues && ok; n += (size_t) rh->atmos->Nspace)
		ok = xdr_vector(&xdrs, (char *) (*rates + n), rh->atmos->Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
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

	char        ratesfile[15];
	const char *file;
	Atom       *atom;
	int         n;
	size_t      Nvalues;

	if (rh->options->toml && rh->options->input.stateRestartFile[0] != '\0') return rhReadStateRates(rh); /* state.h5 (Q-100) */
	for (n = 0; n < rh->model->Natom; n++) {
		atom = &rh->model->atoms[n];
		free(atomState(rh, atom)->radrate_restart);
		atomState(rh, atom)->radrate_restart = NULL;
		if (!radrateRestartNeeded(rh, atom)) continue;

		/* --- The file the atom's entry names (radrate_file); the legacy
			   front end names radrate.XX.out. A TOML restart of an atom
			   with PRD lines must name it; another atom's rates are read
			   if named only (the core restores none for it, Q-77 c) -- */

		file = (n < rh->options->atoms.count) ? rh->options->atoms.entry[n].radrate_file : NULL;
		if (file == NULL && !rh->options->toml) {
			sprintf(ratesfile, (atom->ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", atom->ID);
			file = ratesfile;
		}
		if (file == NULL) {
			if (atom->Nprd == 0) continue;
			return Fail(rh, RH_E_INPUT, "rhReadRadrateRestart",
						"A restart with active PRD lines needs the radiative rates of atom %s, which has PRD lines of"
						" its own: name the file of the earlier run in radrate_file of its entry in species.atoms",
						atom->ID);
		}
		Nvalues = 2 * ((size_t) atom->Nline + (size_t) atom->Ncont) * (size_t) rh->atmos->Nspace;
		RH_TRY(readRadrateFile(rh, file, Nvalues, &atomState(rh, atom)->radrate_restart));
	}
	return RH_OK;
}
/* ------- end ---------------------------- readRadrateFile.c ------- */
