/* ------- file: -------------------------- popsrestart.c -----------

	   The populations of an earlier run (rh_io, Q-77 a): the file of
	   OLD_POPULATIONS, which the core wrote (writePopulations,
	   writeMolPops; src/io/pops_xdr.c) and no longer reads. The
	   program reads it into the solver's record of the atom or molecule
	   (rhReadPopsRestart), the core checks it against the model and
	   copies it (restorePopulations, restoreMolPops).

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "options.h"
#include "xdr.h"
#include "state.h"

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

/* ------- begin -------------------------- rhMakeSpeciesRecords.c - */

void rhMakeSpeciesRecords(RHState *rh)
{
	/* --- The solver's records of the species of the lists, zeroed, if
		   there are none yet: the populations of an earlier run are read
		   before the model is built (the file names are the options',
		   the data is the solver's, Q-85 a3), and solverSetup, which makes
		   the records from the model's counts (Q-85 a4), keeps what is
		   in them -- ----------------------------------------------- */

	if (rh->solver->species.atoms == NULL && rh->options->atoms.count > 0) {
		rh->solver->species.atoms = (AtomState *) callocOrAbort((size_t) rh->options->atoms.count, sizeof(AtomState));
		rh->solver->species.Natom = rh->options->atoms.count;
	}
	if (rh->solver->species.molecules == NULL && rh->options->molecules.count > 0) {
		rh->solver->species.molecules =
			(MoleculeState *) callocOrAbort((size_t) rh->options->molecules.count, sizeof(MoleculeState));
		rh->solver->species.Nmolecule = rh->options->molecules.count;
	}
}
/* ------- end ---------------------------- rhMakeSpeciesRecords.c - */

/* ------- begin -------------------------- rhReadPopsRestart.c ----- */

rh_status rhReadPopsRestart(RHState *rh)
{
	/* --- Every entry that starts from OLD_POPULATIONS and has a file
		   (the core fails on one without): ACTIVE atoms, passive atoms
		   but not the hydrogen the core refuses, ACTIVE molecules (a
		   passive molecule never read its file). An earlier call's data
		   is replaced. The data goes into the solver's record of the
		   atom or molecule (the entry's index is the species' index) -- */

	int            n;
	SpeciesEntry  *entry;
	AtomState     *ast;
	MoleculeState *mst;

	rhMakeSpeciesRecords(rh);
	for (n = 0; n < rh->options->atoms.count && n < rh->solver->species.Natom; n++) {
		entry = &rh->options->atoms.entry[n];
		ast   = &rh->solver->species.atoms[n];
		freePopsRestart(ast->pops_restart);
		ast->pops_restart = NULL;
		if (rh->options->toml) continue; /* a TOML run reads state.h5 once the model is built (rhReadStatePopsRestart, Q-100) */
		if (entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		if (!entry->active && n == 0) continue;
		RH_TRY(readPopsFile(rh, "readPopulations", entry->populations_file, &ast->pops_restart));
	}
	for (n = 0; n < rh->options->molecules.count && n < rh->solver->species.Nmolecule; n++) {
		entry = &rh->options->molecules.entry[n];
		mst   = &rh->solver->species.molecules[n];
		freePopsRestart(mst->pops_restart);
		mst->pops_restart = NULL;
		if (rh->options->toml) continue;
		if (!entry->active || entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		RH_TRY(readPopsFile(rh, "readMolPops", entry->populations_file, &mst->pops_restart));
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhReadPopsRestart.c ----- */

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

/* ------- begin -------------------------- popsRestartForce.c ------ */

void popsRestartForce(RHState *rh)
{
	/* --- A restart of the legacy front end (STARTING_J = OLD_J) starts
		   every ACTIVE atom from its old populations, whatever its list
		   line says; silent, as the core's rule was (an initial solution
		   that is not known stays an error of the core) -- ---------- */

	int n;

	if (rh->options->input.startJ != OLD_J) return;
	for (n = 0; n < rh->options->atoms.count; n++)
		if (rh->options->atoms.entry[n].active && rh->options->atoms.entry[n].initial != UNKNOWN)
			rh->options->atoms.entry[n].initial = OLD_POPULATIONS;
}
/* ------- end ---------------------------- popsRestartForce.c ------ */
