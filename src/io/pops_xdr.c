/* ------- file: -------------------------- writen_xdr.c ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Jan 26 14:50:56 2012 --

	   --------------------------                      ----------RH-- */

/* --- Routines for restoring the populations an earlier run wrote (the
	   program reads them, Q-77). They are written by rh_io
	   (writepops_xdr.c, Q-78 a). --                   -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "xdr.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- restoreFromPops.c ------- */

/* --- Copy the populations the program read (restart) into the
	   Nlevel x Nspace block n[0], after the checks xdr_populations made
	   on reading the file: the atmosphere ID, the number of levels and
	   of depths (B-61). The texts are those of before the move. A
	   restart that was not attached is the client's omission -- ---- */

static rh_status restoreFromPops(RHState *rh, const char *routineName, const char *kind, const char *ID,
								 const char *file, const RHPopsRestart *restart, int Nlevel, double *n)
{
	if (restart == NULL || restart->n == NULL || restart->atmosID == NULL)
		return Fail(rh, RH_E_STATE, routineName, "The populations file %s of %s %s was not read: the program reads"
												 " it before the model is built (rhReadPopsRestart)",
					file, kind, ID);
	if (strcmp(restart->atmosID, rh->atmos->ID) != 0)
		return Fail(rh, RH_E_DATA, "xdr_populations", "Populations were computed with atmosphere \"%s\",\n"
													  " not with the current one, \"%s\"",
					restart->atmosID, rh->atmos->ID);
	if (restart->Nlevel != Nlevel || restart->Nspace != rh->atmos->Nspace)
		return Fail(rh, RH_E_DATA, "xdr_populations", "Populations have %d levels at %d depths, the model and\n"
													  " atmosphere %d levels at %d depths",
					restart->Nlevel, restart->Nspace, Nlevel, rh->atmos->Nspace);
	memcpy(n, restart->n, (size_t) Nlevel * rh->atmos->Nspace * sizeof(double));
	return RH_OK;
}

void freePopsRestart(RHPopsRestart *restart)
{
	if (restart == NULL) return;
	free(restart->atmosID);
	free(restart->n);
	free(restart);
}
/* ------- end ---------------------------- restoreFromPops.c ------- */

/* ------- begin -------------------------- restorePopulations.c ---- */

rh_status restorePopulations(RHState *rh, Atom *atom)
{
	/* --- The populations n of an earlier run, read by the program
		   (the LTE populations are those of the current atmosphere and
		   electron density, SetLTEQuantities: nstar of the file was
		   never read, B-60) --                           -------------- */

	return restoreFromPops(rh, "restorePopulations", "atom", atom->ID, atom->popsinFile, atomState(rh, atom)->pops_restart,
						   atom->Nlevel, atomState(rh, atom)->n[0]);
}
/* ------- end ---------------------------- restorePopulations.c ---- */

/* ------- begin -------------------------- restoreMolPops.c -------- */

rh_status restoreMolPops(RHState *rh, struct Molecule *molecule)
{
	/* --- Molecular (vibration) populations of an earlier run: the
		   true populations only, as for atoms -- ---------------------- */

	return restoreFromPops(rh, "restoreMolPops", "molecule", molecule->ID, molecule->popsinFile, moleculeState(rh, molecule)->pops_restart,
						   molecule->Nv, moleculeState(rh, molecule)->nv[0]);
}
/* ------- end ---------------------------- restoreMolPops.c -------- */
