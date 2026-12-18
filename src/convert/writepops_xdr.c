/* ------- file: -------------------------- writepops_xdr.c --------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Jan 26 14:50:56 2012 --

	   --------------------------                      ----------RH-- */

/* --- Routines for writing populations to file (rh_io, Q-78 a). The
	   core restores the populations an earlier run wrote (pops_xdr.c).
	   XDR (external data representation) version. --  -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"

/* ------- begin -------------------------- xdr_populations.c ------- */

/* --- The file of populations: the counted string of the atmosphere
	   ID, Nlevel and Nspace (int), then n and nstar, each Nlevel x
	   Nspace doubles (XDR). rh_io writes it (below), the core checks a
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
	char      path[OUTPUT_PATH_LENGTH];

	RH_TRY(rhOutputPath(rh, routineName, name, path, sizeof(path)));
	if ((fp = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp, XDR_ENCODE);

	status = xdrPopulationsEncode(&xdrs, rh->atmos->ID, Nlevel, rh->atmos->Nspace, n, nstar, &ok);
	if (status == RH_OK && !ok) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write to output file %s", path);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	return status;
}
/* ------- end ---------------------------- popsFile.c -------------- */

/* ------- begin -------------------------- writePopulations.c ------ */

rh_status writePopulations(RHState *rh, Atom *atom)
{
	return popsFile(rh, "writePopulations", atom->popsoutFile, atom->Nlevel,
					atomState(rh, atom)->n[0], atomState(rh, atom)->nstar[0]);
}
/* ------- end ---------------------------- writePopulations.c ------ */

/* ------- begin -------------------------- writeMolPops.c ---------- */

rh_status writeMolPops(RHState *rh, struct Molecule *molecule)
{
	/* --- Write molecular (vibration) populations to file. -- -------- */

	return popsFile(rh, "writeMolPops", molecule->popsFile, molecule->Nv,
					moleculeState(rh, molecule)->nv[0], moleculeState(rh, molecule)->nvstar[0]);
}
/* ------- end ---------------------------- writeMolPops.c ---------- */
