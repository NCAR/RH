/* ------- file: -------------------------- writen_xdr.c ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Jan 26 14:50:56 2012 --

	   --------------------------                      ----------RH-- */

/* --- Routines for reading and writing populations from and to file.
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

rh_status xdr_populations(RHState *rh, XDR *xdrs, char *atmosID, int Nlevel, int Nspace,
						  double *n, double *nstar, bool_t *ok)
{
	const char routineName[] = "xdr_populations";

	char     *ID;
	bool_t    result = TRUE;
	int       Npop   = Nlevel * Nspace, Nl, Ns;
	rh_status status;

	/* --- The actual reading/writing routine. Upon input the values
		   for atmosID, Nlevel and Nspace in the file are checked against
		   the values supplied in the call: populations of another
		   atmosphere (ID) or of another model are an error (B-61).
		   Whether the transfer succeeded goes to *ok --  -------------- */

	*ok = FALSE;
	if (xdrs->x_op == XDR_ENCODE) {
		result &= xdr_counted_string(xdrs, &atmosID);
		result &= xdr_int(xdrs, &Nlevel);
		result &= xdr_int(xdrs, &Nspace);
	} else {
		ID = NULL;
		if (!xdr_counted_string(xdrs, &ID)) {
			free(ID);
			return RH_OK;
		}
		if (strcmp(ID, atmosID) != 0) {
			status = Fail(rh, RH_E_DATA, routineName,
						  "Populations were computed with atmosphere \"%s\",\n"
						  " not with the current one, \"%s\"",
						  ID, atmosID);
			free(ID);
			return status;
		}
		free(ID);

		result &= xdr_int(xdrs, &Nl);
		result &= xdr_int(xdrs, &Ns);
		if (result && ((Nl != Nlevel) || (Ns != Nspace))) {
			return Fail(rh, RH_E_DATA, routineName,
						"Populations have %d levels at %d depths, the model and\n"
						" atmosphere %d levels at %d depths",
						Nl, Ns, Nlevel, Nspace);
		}
	}
	/* --- No transfer if true populations do not exist -- ---------- */

	if (n != NULL) {
		result &= xdr_vector(xdrs, (char *) n, Npop,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	} else
		return RH_OK;

	/* --- We can live without the LTE values since they can always be
		   constructed with routine LTEpops --           -------------- */

	if (nstar != NULL)
		result &= xdr_vector(xdrs, (char *) nstar, Npop,
							 sizeof(double), (xdrproc_t) rh_xdr_double);

	*ok = result;
	return RH_OK;
}
/* ------- end ---------------------------- xdr_populations.c ------- */

/* ------- begin -------------------------- popsFile.c -------------- */

/* --- Write (XDR_ENCODE) or read (XDR_DECODE) populations n (and
	   nstar, if not NULL) of Nlevel levels in file name, as
	   writePopulations and the others below did each: the file is
	   closed and the XDR stream destroyed on every path, and the
	   messages name the routine of the caller -- -------------- */

static rh_status popsFile(RHState *rh, const char *routineName, const char *name,
						  enum xdr_op op, int Nlevel, double *n, double *nstar)
{
	FILE     *fp;
	XDR       xdrs;
	bool_t    ok;
	rh_status status;

	if ((fp = fopen(name, (op == XDR_ENCODE) ? "w" : "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, (op == XDR_ENCODE) ? "Unable to open output file %s" : "Unable to open input file %s",
					name);
	}
	xdrstdio_create(&xdrs, fp, op);

	status = xdr_populations(rh, &xdrs, rh->atmos.ID, Nlevel, rh->atmos.Nspace, n, nstar, &ok);
	if (status == RH_OK && !ok) {
		status = Fail(rh, RH_E_DATA, routineName, (op == XDR_ENCODE) ? "Unable to write to output file %s" : "Unable to read from input file %s",
					  name);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	return status;
}
/* ------- end ---------------------------- popsFile.c -------------- */

/* ------- begin -------------------------- writePopulations.c ------ */

rh_status writePopulations(RHState *rh, Atom *atom)
{
	return popsFile(rh, "writePopulations", atom->popsoutFile, XDR_ENCODE, atom->Nlevel,
					atomState(rh, atom)->n[0], atomState(rh, atom)->nstar[0]);
}
/* ------- end ---------------------------- writePopulations.c ------ */

/* ------- begin -------------------------- readPopulations.c ------- */

rh_status readPopulations(RHState *rh, Atom *atom)
{
	/* --- Read populations from file.

	 Note: readPopulations only reads the true populations and not
		   the LTE populations, which are those of the current
		   atmosphere and electron density (SetLTEQuantities). To this
		   effect it passes a NULL pointer to xdr_populations as its
		   last argument (it passed nstar until B-60).
		   --                                            -------------- */

	return popsFile(rh, "readPopulations", atom->popsinFile, XDR_DECODE, atom->Nlevel,
					atomState(rh, atom)->n[0], NULL);
}
/* ------- end ---------------------------- readPopulations.c ------- */

/* ------- begin -------------------------- writeMolPops.c ---------- */

rh_status writeMolPops(RHState *rh, struct Molecule *molecule)
{
	/* --- Write molecular (vibration) populations to file. -- -------- */

	return popsFile(rh, "writeMolPops", molecule->popsFile, XDR_ENCODE, molecule->Nv,
					moleculeState(rh, molecule)->nv[0], moleculeState(rh, molecule)->nvstar[0]);
}
/* ------- end ---------------------------- writeMolPops.c ---------- */

/* ------- begin -------------------------- readMolPops.c ----------- */

rh_status readMolPops(RHState *rh, struct Molecule *molecule)
{
	/* --- Read molecular (vibration) populations from file.

	 Note: readMolPops only reads the true populations and not
		   the LTE populations. To this effect it passes a NULL pointer
		   to xdr_populations as its last argument.
		   --                                            -------------- */

	return popsFile(rh, "readMolPops", molecule->popsFile, XDR_DECODE, molecule->Nv,
					moleculeState(rh, molecule)->nv[0], NULL);
}
/* ------- end ---------------------------- readMolPops.c ----------- */
