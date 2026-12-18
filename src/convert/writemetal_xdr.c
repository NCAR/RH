/* ------- file: -------------------------- writemetal_xdr.c --------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Apr 21 15:39:29 2009 --

	   --------------------------                      ----------RH-- */

/* --- Writes atomic data of background opacity package to output file.
	   XDR (external data representation) version. --  -------------- */

#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeMetals.c ----------- */

rh_status writeMetals(RHState *rh, char *fileName, bool_t *written)
{
	const char   routineName[] = "writeMetals";
	register int n;

	int       result = TRUE, Nmetal;
	Atom     *atom;
	FILE     *fp_out;
	XDR       xdrs;
	rh_status status;
	char      path[OUTPUT_PATH_LENGTH];

	*written = result;
	if (!strcmp(fileName, "none")) return RH_OK;

	if ((status = rhOutputPath(rh, routineName, fileName, path, sizeof(path))) != RH_OK) {
		*written = FALSE;
		return status;
	}
	if ((fp_out = fopen(path, "w")) == NULL) {
		*written = FALSE;
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	xdr_atom(rh, &xdrs, rh->model->H);

	/* --- Only write active atoms, write Hydrogen seperately -- ------ */

	Nmetal = rh->model->Natom - 1 - rh->model->Nactiveatom;
	result &= xdr_int(&xdrs, &Nmetal);
	for (n = 1; n < rh->model->Natom; n++) {
		atom = &rh->model->atoms[n];
		if (!atom->active)
			result &= xdr_atom(rh, &xdrs, atom);
	}

	xdr_destroy(&xdrs);
	fclose(fp_out);

	*written = result;
	return RH_OK;
}
/* ------- end ---------------------------- writeMetals.c ----------- */
