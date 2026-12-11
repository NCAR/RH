/* ------- file: -------------------------- popsrestart.c -----------

	   The populations of an earlier run (rh_io, Q-77 a): the file of
	   OLD_POPULATIONS, which the core wrote (writePopulations,
	   writeMolPops; src/io/pops_xdr.c) and no longer reads. The
	   program reads it into the entry of the species list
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

/* ------- begin -------------------------- swapPopsRestart.c ------- */

static void swapPopsRestart(RHPopsRestart *old, RHPopsRestart *fresh)
{
	/* --- The contents of fresh into old (which keeps its address) and
		   the old contents freed --  ------------------------------- */

	RHPopsRestart tmp = *old;

	*old   = *fresh;
	*fresh = tmp;
	freePopsRestart(fresh);
}
/* ------- end ---------------------------- swapPopsRestart.c ------- */

/* ------- begin -------------------------- rhReadPopsRestart.c ----- */

rh_status rhReadPopsRestart(RHState *rh)
{
	/* --- Every entry that starts from OLD_POPULATIONS and has a file
		   (the core fails on one without): ACTIVE atoms, passive atoms
		   but not the hydrogen the core refuses, ACTIVE molecules (a
		   passive molecule never read its file). An earlier call's data
		   is replaced -- ------------------------------------------- */

	int           n;
	SpeciesEntry *entry;

	for (n = 0; n < rh->options->atoms.count; n++) {
		entry = &rh->options->atoms.entry[n];
		freePopsRestart(entry->restart);
		entry->restart = NULL;
		if (entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		if (!entry->active && n == 0) continue;
		RH_TRY(readPopsFile(rh, "readPopulations", entry->populations_file, &entry->restart));
	}
	for (n = 0; n < rh->options->molecules.count; n++) {
		entry = &rh->options->molecules.entry[n];
		freePopsRestart(entry->restart);
		entry->restart = NULL;
		if (!entry->active || entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		RH_TRY(readPopsFile(rh, "readMolPops", entry->populations_file, &entry->restart));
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
		   now. The data is replaced where it hangs, so that the borrowed
		   pointers of the atoms and molecules stay valid; passive
		   entries keep what they have (their files are not written) -- */

	int            n;
	SpeciesEntry  *entry;
	RHPopsRestart *fresh;

	for (n = 0; n < rh->options->atoms.count; n++) {
		entry = &rh->options->atoms.entry[n];
		if (!entry->active || entry->restart == NULL) continue;
		RH_TRY(readPopsFile(rh, "readPopulations", entry->populations_file, &fresh));
		swapPopsRestart(entry->restart, fresh);
	}
	for (n = 0; n < rh->options->molecules.count; n++) {
		entry = &rh->options->molecules.entry[n];
		if (!entry->active || entry->restart == NULL) continue;
		RH_TRY(readPopsFile(rh, "readMolPops", entry->populations_file, &fresh));
		swapPopsRestart(entry->restart, fresh);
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
