/* ------- file: -------------------------- legacyrestart.c ---------

	   The files of an earlier keyword run that a restart reads (src/convert,
	   library rh_convert, Q-120): the populations (pops.XX.out,
	   readPopsFile), J.dat and J20.out, Jgas.dat (readJgas) and
	   radrate.XX.out (readRadrateFile), headerless XDR or binary files with
	   no more than a size to check. They were the keyword branches of
	   popsrestart.c, restartfiles.c and jgasfile.c (rh_io_write), which call
	   them through the hooks of rh->readHooks (species.h) that
	   rhLegacyInstallHooks sets when a keyword file is read; --to-state
	   reads the files with them, and a TOML run never does. A restart reads
	   these files for the programs that run a keyword file: rh (still, with
	   a deprecation message), the test drivers, and rh-convert --to-state.

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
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
#include "options.h"
#include "store.h"
#include "species.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"
#include "legacyrestart.h"

/* ------- begin -------------------------- readPopsFile.c ---------- */

rh_status readPopsFile(RHState *rh, const char *routineName, const char *file, RHPopsRestart **restart)
{
	/* --- The header of the file (the atmosphere ID, Nlevel, Nspace)
		   and the block of n it describes; nstar, which follows, is
		   not read (B-60). The checks against the model are the
		   core's (restorePopulations). A file too short for what its
		   header says is a read error before the block is allocated --- */

	FILE          *fp;
	XDR            xdrs;
	RHPopsRestart *r;
	struct stat    st;
	bool_t         ok;
	size_t         Npop;
	long           pos;

	*restart = NULL;
	if ((fp = fopen(file, "r")) == NULL)
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", file);
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	r = (RHPopsRestart *) callocOrAbort(1, sizeof(RHPopsRestart));

	ok = xdr_counted_string(&xdrs, &r->atmosID) && xdr_int(&xdrs, &r->Nlevel) && xdr_int(&xdrs, &r->Nspace) &&
		 r->Nlevel > 0 && r->Nspace > 0;
	if (ok) {
		Npop = (size_t) r->Nlevel * (size_t) r->Nspace;
		pos  = ftell(fp);
		ok   = pos >= 0 && fstat(fileno(fp), &st) == 0 && (size_t) st.st_size >= (size_t) pos + Npop * 8 /* XDR doubles */;
		if (ok) {
			r->n = (double *) malloc(Npop * sizeof(double));
			ok   = r->n != NULL &&
				 xdr_vector(&xdrs, (char *) r->n, (u_int) Npop, sizeof(double), (xdrproc_t) rh_xdr_double);
		}
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	if (!ok) {
		freePopsRestart(r);
		return Fail(rh, RH_E_DATA, routineName, "Unable to read from input file %s", file);
	}
	*restart = r;
	return RH_OK;
}
/* ------- end ---------------------------- readPopsFile.c ---------- */

/* ------- begin -------------------------- rhRereadPopsRestart.c --- */

rh_status rhRereadPopsRestart(RHState *rh)
{
	/* --- A second solve in the process (the run before rewrote the
		   files of its ACTIVE atoms and molecules, as the core did not
		   keep them: it read them again) starts from what the file holds
		   now; passive entries keep what they have (their files are not
		   written) -- ---------------------------------------------- */

	int            n;
	SpeciesEntry  *entry;
	RHPopsRestart *fresh;

	for (n = 0; n < rh->options->atoms.count && n < rh->solver->species.Natom; n++) {
		entry = &rh->options->atoms.entry[n];
		if (!entry->active || rh->solver->species.atoms[n].pops_restart == NULL) continue;
		RH_TRY(readPopsFile(rh, "readPopulations", entry->populations_file, &fresh));
		freePopsRestart(rh->solver->species.atoms[n].pops_restart);
		rh->solver->species.atoms[n].pops_restart = fresh;
	}
	for (n = 0; n < rh->options->molecules.count && n < rh->solver->species.Nmolecule; n++) {
		entry = &rh->options->molecules.entry[n];
		if (!entry->active || rh->solver->species.molecules[n].pops_restart == NULL) continue;
		RH_TRY(readPopsFile(rh, "readMolPops", entry->populations_file, &fresh));
		freePopsRestart(rh->solver->species.molecules[n].pops_restart);
		rh->solver->species.molecules[n].pops_restart = fresh;
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhRereadPopsRestart.c --- */

/* ------- begin -------------------------- legacyPops.c ----------- */

static rh_status legacyPops(RHState *rh)
{
	int            n;
	SpeciesEntry  *entry;
	AtomState     *ast;
	MoleculeState *mst;

	for (n = 0; n < rh->options->atoms.count && n < rh->solver->species.Natom; n++) {
		entry = &rh->options->atoms.entry[n];
		ast   = &rh->solver->species.atoms[n];
		if (entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		if (!entry->active && n == 0) continue;
		RH_TRY(readPopsFile(rh, "readPopulations", entry->populations_file, &ast->pops_restart));
	}
	for (n = 0; n < rh->options->molecules.count && n < rh->solver->species.Nmolecule; n++) {
		entry = &rh->options->molecules.entry[n];
		mst   = &rh->solver->species.molecules[n];
		if (!entry->active || entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		RH_TRY(readPopsFile(rh, "readMolPops", entry->populations_file, &mst->pops_restart));
	}
	return RH_OK;
}
/* ------- end ---------------------------- legacyPops.c ----------- */

/* ------- begin -------------------------- legacyJ.c ------------- */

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
						(long long) offset, recordsize, RH_STRERROR(errno));
	}
	return RH_OK;
}

static rh_status legacyJ(RHState *rh)
{
	const char routineName[] = "rhReadRestart";

	int         fd_J = -1, fd_J20 = -1, oflag_J, oflag_J20;
	const char *permission_J, *permission_J20;
	char        pathJ[OUTPUT_PATH_LENGTH], pathJ20[OUTPUT_PATH_LENGTH], writtenJ20[OUTPUT_PATH_LENGTH];
	bool_t      writesJ;
	rh_status   status = RH_OK;

	if (rh->options->input.JRestartFile[0] == '\0')
		return Fail(rh, RH_E_INPUT, routineName,
					"A restart (STARTING_J = OLD_J) needs the J file of the earlier run (restart.j_file)");

	/* --- The permission initSolution opened the files with: read and
		   write for a run that rewrites them, so that a file that
		   could not be written fails at the start. A J file that the run
		   does not write (not the J.dat the run writes) is only read; J20.out is read next to
		   the restart J file (legacyJ20Path), and that one is opened for
		   writing only when it is the J20.out the run writes (next to
		   the output J file), as for J -- ----------------------------- */

	RH_TRY(legacyJ20Path(rh, routineName, rh->options->input.JRestartFile, pathJ20, sizeof(pathJ20)));
	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.JFile, pathJ, sizeof(pathJ)));
	RH_TRY(legacyJ20Path(rh, routineName, pathJ, writtenJ20, sizeof(writtenJ20)));
	writesJ = rh->solver->radiation.updateJ && rh->options->input.JFile[0] != '\0' &&
			  rh->commandline.mode != RUN_MODE_TOSTATE; /* (rh --convert --to-state writes no J file: the old run's are only read, Q-107) */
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
/* ------- end ---------------------------- legacyJ.c ------------- */

/* ------- begin -------------------------- readJgas.c -------------- */

rh_status readJgas(RHState *rh, const char *file, double **Jgas)
{
	const char routineName[] = "readJgas";

	rh_status result;
	size_t    recordsize;
	FILE     *fp;

	recordsize = (size_t) rh->atmos->Nspace * rh->model->spectrum.Nspect;
	if ((fp = fopen(file, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Cannot open %s for reading (%s)", file,
					RH_STRERROR(errno));
	}
	if (fread(&(Jgas[0][0]), sizeof(double), recordsize, fp) != recordsize) {
		result = Fail(rh, RH_E_DATA, routineName, "Error reading %s (%zu values expected)", file,
					  recordsize);
		fclose(fp);
		return result;
	}

	fclose(fp);
	return RH_OK;
}
/* ------- end ---------------------------- readJgas.c ------------- */

/* ------- begin -------------------------- legacyJgas.c ----------- */

static rh_status legacyJgas(RHState *rh)
{
	/* --- Jgas.dat of the keyword front end, which it probes for (B-104): a file that is not there is no
		   restart, and initSolution says so (restartJgas); one that is named is read -- ------------ */

	FILE     *fp;
	rh_status status;

	if (rh->commandline.restartJgas) {
		if ((fp = fopen(rh->options->input.JgasRestartFile, "r")) == NULL) return RH_OK;
		fclose(fp);
	}
	RH_TRY(allocMatrixDouble(rh, rh->model->spectrum.Nspect, rh->atmos->Nspace, &rh->solver->radiation.Jgas_restart));
	status = readJgas(rh, rh->options->input.JgasRestartFile, rh->solver->radiation.Jgas_restart);
	if (status != RH_OK) freeMatrixClear(rh, (void ***) &rh->solver->radiation.Jgas_restart);
	return status;
}
/* ------- end ---------------------------- legacyJgas.c ----------- */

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

/* ------- begin -------------------------- legacyRadrate.c ------ */

static rh_status legacyRadrate(RHState *rh)
{
	/* --- The rates of each active atom that has them to restore (radrateRestartNeeded), from radrate.XX.out as
		   the core named it, or the file the list line of the atom gives. The next call replaces what an
		   earlier one read -- ------------------------------------------------------------------------- */

	char        ratesfile[15];
	const char *file;
	Atom       *atom;
	int         n;
	size_t      Nvalues;

	for (n = 0; n < rh->model->Natom; n++) {
		atom = &rh->model->atoms[n];
		free(atomState(rh, atom)->radrate_restart);
		atomState(rh, atom)->radrate_restart = NULL;
		if (!radrateRestartNeeded(rh, atom)) continue;

		file = (n < rh->options->atoms.count) ? rh->options->atoms.entry[n].radrate_file : NULL;
		if (file == NULL) {
			sprintf(ratesfile, (atom->ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", atom->ID);
			file = ratesfile;
		}
		Nvalues = 2 * ((size_t) atom->Nline + (size_t) atom->Ncont) * (size_t) rh->atmos->Nspace;
		RH_TRY(readRadrateFile(rh, file, Nvalues, &atomState(rh, atom)->radrate_restart));
	}
	return RH_OK;
}
/* ------- end ---------------------------- legacyRadrate.c ------ */

/* ------- begin -------------------------- legacyJ20Path.c ------- */

rh_status legacyJ20Path(RHState *rh, const char *who, const char *jpath, char *path, size_t size)
{
	int n = snprintf(path, size, "%s", J20_DOT_OUT);

	if (n < 0 || (size_t) n >= size)
		return Fail(rh, RH_E_DATA, who, "The path of %s next to %s is longer than %d characters", J20_DOT_OUT, jpath,
					(int) size - 1);
	return RH_OK;
}
/* ------- end ---------------------------- legacyJ20Path.c ------- */

/* ------- begin -------------------------- legacyNonIce.c -------- */

static rh_status legacyNonIce(RHState *rh, NonIceFile *nf)
{
	/* --- The bytes of molecules.out (rhReadSpecies has named the file in nf->file); one that cannot be
		   loaded is recorded as absent -- ----------------------------------------------------------- */

	RHBuf     buf;
	int       openErr;
	rh_status status;

	if ((openErr = bufOpen(&rh->loader, rh->options->input.nonIceFile, &buf)) != 0) {
		nf->file.err = openErr;
		return RH_OK;
	}
	status = RH_MALLOC(rh, nf->bytes, buf.size > 0 ? buf.size : 1);
	if (status != RH_OK) {
		bufClose(&buf);
		return status;
	}
	if (buf.size > 0) memcpy(nf->bytes, buf.data, buf.size);
	nf->size = buf.size;
	bufClose(&buf);
	nf->file.present = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- legacyNonIce.c -------- */

/* ------- begin -------------------------- rhLegacyInstallHooks.c - */

void rhLegacyInstallHooks(RHState *rh)
{
	rh->readHooks.legacyPops    = legacyPops;
	rh->readHooks.legacyJ       = legacyJ;
	rh->readHooks.legacyJgas    = legacyJgas;
	rh->readHooks.legacyRadrate = legacyRadrate;
	rh->readHooks.legacyNonIce  = legacyNonIce;
}
/* ------- end ---------------------------- rhLegacyInstallHooks.c - */
