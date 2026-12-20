/* ------- file: -------------------------- popsrestart.c -----------

	   The populations of an earlier run (rh_io, Q-77 a): the file of
	   OLD_POPULATIONS, which the core wrote (writePopulations,
	   writeMolPops; src/io/pops_xdr.c) and no longer reads. The
	   program reads it into the solver's record of the atom or molecule
	   (rhReadPopsRestart), the core checks it against the model and
	   copies it (restorePopulations, restoreMolPops). The reader of the
	   file of a keyword run (readPopsFile) is in src/convert/legacyrestart.c
	   (Q-120); a TOML run reads state.h5.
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

/* ------- begin -------------------------- rhReadPopsRestart.c ----- */

rh_status rhReadPopsRestart(RHState *rh)
{
	/* --- Every entry that starts from OLD_POPULATIONS and has a file
		   (the core fails on one without): ACTIVE atoms, passive atoms
		   but not the hydrogen the core refuses, ACTIVE molecules (a
		   passive molecule never read its file). An earlier call's data
		   is replaced. The data goes into the solver's record of the
		   atom or molecule (the entry's index is the species' index).
		   The files are those of a keyword run: the hook of
		   rh->readHooks (src/convert/legacyrestart.c, installed by the
		   reader of a keyword file) reads them -- ----------------------- */

	int n;

	RH_TRY(rhMakeSpeciesRecords(rh));
	for (n = 0; n < rh->options->atoms.count && n < rh->solver->species.Natom; n++) {
		freePopsRestart(rh->solver->species.atoms[n].pops_restart);
		rh->solver->species.atoms[n].pops_restart = NULL;
	}
	for (n = 0; n < rh->options->molecules.count && n < rh->solver->species.Nmolecule; n++) {
		freePopsRestart(rh->solver->species.molecules[n].pops_restart);
		rh->solver->species.molecules[n].pops_restart = NULL;
	}
	if (rh->options->toml) return RH_OK; /* a TOML run reads state.h5 once the model is built (rhReadStatePopsRestart, Q-100) */
	if (rh->readHooks.legacyPops == NULL)
		return Fail(rh, RH_E_STATE, "rhReadPopsRestart", "The populations files of a keyword run are read by the keyword reader (rh_convert)");
	return rh->readHooks.legacyPops(rh);
}
/* ------- end ---------------------------- rhReadPopsRestart.c ----- */
