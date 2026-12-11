/* ------- file: -------------------------- radrate_xdr.c -----------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Feb 28 22:21:24 2024 --

	   --------------------------                      ----------RH-- */

/* --- Routines for restoring the radiative rates an earlier run wrote
	   (the program reads them, Q-77 b). The rates are written by rh_io
	   (writeradrate_xdr.c, Q-78 a). --                -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- radrateRestart.c ------- */

/* --- The rates of an earlier run (Q-77 b): the program reads the file
	   (rhReadRadrateRestart, rh_io, io/restartfiles.c) into
	   the solver's record of the atom (radrate_restart), laid out as xdr_radrate writes them; the
	   core says for which atoms (radrateRestartNeeded) and copies the
	   rates where it read the file before (initScatter) -- --------- */

bool_t radrateRestartNeeded(RHState *rh, const Atom *atom)
{
	/* --- A restart with PRD lines reads the rates of every active atom;
		   without RADRATE_OUTPUT only of an atom that has PRD lines, as
		   the file is written (writeRadRate) -- ------------------- */

	return rh->model->NPRDactive > 0 && rh->options->input.startJ == OLD_J && atom->active &&
		   !(!strcmp(rh->options->input.radrateFile, "none") && atom->Nprd == 0);
}

rh_status restoreRadRate(RHState *rh, Atom *atom)
{
	const char routineName[] = "restoreRadRate";

	register int  kr;
	size_t        Nspace = (size_t) rh->atmos->Nspace;
	const double *from   = atomState(rh, atom)->radrate_restart;

	if (from == NULL && atom->Nprd == 0) return RH_OK; /* a TOML restart names the rates of atoms with PRD lines only */
	if (from == NULL)
		return Fail(rh, RH_E_STATE, routineName, "The radiative rates of atom %s of an earlier run (STARTING_J = OLD_J)"
												 " were not read: the program reads them after initSolution"
												 " (rhReadRadrateRestart)",
					atom->ID);
	for (kr = 0; kr < atom->Nline; kr++) {
		memcpy(lineState(rh, &atom->line[kr])->Rij, from, Nspace * sizeof(double));
		from += Nspace;
		memcpy(lineState(rh, &atom->line[kr])->Rji, from, Nspace * sizeof(double));
		from += Nspace;
	}
	for (kr = 0; kr < atom->Ncont; kr++) {
		memcpy(continuumState(rh, &atom->continuum[kr])->Rij, from, Nspace * sizeof(double));
		from += Nspace;
		memcpy(continuumState(rh, &atom->continuum[kr])->Rji, from, Nspace * sizeof(double));
		from += Nspace;
	}
	free(atomState(rh, atom)->radrate_restart);
	atomState(rh, atom)->radrate_restart = NULL;
	return RH_OK;
}
/* ------- end ---------------------------- radrateRestart.c ------- */
