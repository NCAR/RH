/* ------- file: -------------------------- writen_xdr.c ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Jan 26 14:50:56 2012 --

	   --------------------------                      ----------RH-- */

/* --- Routines for writing populations to file, and for restoring the
	   populations an earlier run wrote (the program reads them, Q-77).
	   XDR (external data representation) version. --  -------------- */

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

/* ------- begin -------------------------- xdr_populations.c ------- */

/* --- The file of populations: the counted string of the atmosphere
	   ID, Nlevel and Nspace (int), then n and nstar, each Nlevel x
	   Nspace doubles (XDR). The core writes it (below) and checks a
	   restart against the model (restorePopulations); the program reads
	   it (readPopsFile, src/io/popsrestart.c, rh_io), Q-77 -- ------- */

static rh_status xdrPopulationsEncode(XDR *xdrs, char *atmosID, int Nlevel, int Nspace,
									  double *n, double *nstar, bool_t *ok)
{
	bool_t result = TRUE;
	int    Npop   = Nlevel * Nspace;

	*ok = FALSE;
	result &= xdr_counted_string(xdrs, &atmosID);
	result &= xdr_int(xdrs, &Nlevel);
	result &= xdr_int(xdrs, &Nspace);

	/* --- No transfer if true populations do not exist -- ---------- */

	if (n == NULL) return RH_OK;
	result &= xdr_vector(xdrs, (char *) n, Npop, sizeof(double), (xdrproc_t) rh_xdr_double);
	if (nstar != NULL)
		result &= xdr_vector(xdrs, (char *) nstar, Npop, sizeof(double), (xdrproc_t) rh_xdr_double);
	*ok = result;
	return RH_OK;
}
/* ------- end ---------------------------- xdr_populations.c ------- */

/* ------- begin -------------------------- popsFile.c -------------- */

/* --- Write populations n and nstar of Nlevel levels to file name,
	   as writePopulations and writeMolPops did each: the file is
	   closed and the XDR stream destroyed on every path, and the
	   messages name the routine of the caller -- -------------- */

static rh_status popsFile(RHState *rh, const char *routineName, const char *name,
						  int Nlevel, double *n, double *nstar)
{
	FILE     *fp;
	XDR       xdrs;
	bool_t    ok;
	rh_status status;

	if ((fp = fopen(name, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", name);
	}
	xdrstdio_create(&xdrs, fp, XDR_ENCODE);

	status = xdrPopulationsEncode(&xdrs, rh->atmos.ID, Nlevel, rh->atmos.Nspace, n, nstar, &ok);
	if (status == RH_OK && !ok) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write to output file %s", name);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	return status;
}
/* ------- end ---------------------------- popsFile.c -------------- */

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
	if (strcmp(restart->atmosID, rh->atmos.ID) != 0)
		return Fail(rh, RH_E_DATA, "xdr_populations", "Populations were computed with atmosphere \"%s\",\n"
													  " not with the current one, \"%s\"",
					restart->atmosID, rh->atmos.ID);
	if (restart->Nlevel != Nlevel || restart->Nspace != rh->atmos.Nspace)
		return Fail(rh, RH_E_DATA, "xdr_populations", "Populations have %d levels at %d depths, the model and\n"
													  " atmosphere %d levels at %d depths",
					restart->Nlevel, restart->Nspace, Nlevel, rh->atmos.Nspace);
	memcpy(n, restart->n, (size_t) Nlevel * rh->atmos.Nspace * sizeof(double));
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

/* ------- begin -------------------------- writePopulations.c ------ */

rh_status writePopulations(RHState *rh, Atom *atom)
{
	return popsFile(rh, "writePopulations", atom->popsoutFile, atom->Nlevel,
					atomState(rh, atom)->n[0], atomState(rh, atom)->nstar[0]);
}
/* ------- end ---------------------------- writePopulations.c ------ */

/* ------- begin -------------------------- restorePopulations.c ---- */

rh_status restorePopulations(RHState *rh, Atom *atom)
{
	/* --- The populations n of an earlier run, read by the program
		   (the LTE populations are those of the current atmosphere and
		   electron density, SetLTEQuantities: nstar of the file was
		   never read, B-60) --                           -------------- */

	return restoreFromPops(rh, "restorePopulations", "atom", atom->ID, atom->popsinFile, atom->pops_restart,
						   atom->Nlevel, atomState(rh, atom)->n[0]);
}
/* ------- end ---------------------------- restorePopulations.c ---- */

/* ------- begin -------------------------- writeMolPops.c ---------- */

rh_status writeMolPops(RHState *rh, struct Molecule *molecule)
{
	/* --- Write molecular (vibration) populations to file. -- -------- */

	return popsFile(rh, "writeMolPops", molecule->popsFile, molecule->Nv,
					moleculeState(rh, molecule)->nv[0], moleculeState(rh, molecule)->nvstar[0]);
}
/* ------- end ---------------------------- writeMolPops.c ---------- */

/* ------- begin -------------------------- restoreMolPops.c -------- */

rh_status restoreMolPops(RHState *rh, struct Molecule *molecule)
{
	/* --- Molecular (vibration) populations of an earlier run: the
		   true populations only, as for atoms -- ---------------------- */

	return restoreFromPops(rh, "restoreMolPops", "molecule", molecule->ID, molecule->popsFile, molecule->pops_restart,
						   molecule->Nv, moleculeState(rh, molecule)->nv[0]);
}
/* ------- end ---------------------------- restoreMolPops.c -------- */
