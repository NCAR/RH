/* ------- file: -------------------------- writecoll_xdr.c ---------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri Jul 26 13:38:58 2002 --

	   --------------------------                      ----------RH-- */

/* --- Routines for writing collisional rates to file.
	   XDR (external data representation) version. --  -------------- */

#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"

/* --- Function prototypes --                          -------------- */

bool_t xdr_collrate(RHState *rh, XDR *xdrs, Atom *atom);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeCollisionRate.c ---- */

rh_status writeCollisionRate(RHState *rh, Atom *atom)
{
	const char routineName[] = "writeCollisionRate";

	char  ratesfile[16];
	char  path[OUTPUT_PATH_LENGTH];
	FILE *fp_rate;
	XDR   xdrs;

	/* --- Write collision rates --                      -------------- */

	if (!strcmp(rh->options->input.collrateFile, "none")) return RH_OK;

	sprintf(ratesfile, (atom->ID[1] == ' ') ? "collrate.%.1s.out" : "collrate.%.2s.out", atom->ID);
	RH_TRY(rhOutputPath(rh, routineName, ratesfile, path, sizeof(path)));
	if ((fp_rate = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp_rate, XDR_ENCODE);

	if (!xdr_collrate(rh, &xdrs, atom)) {
		Warning(rh, routineName, "Unable to write to output file %s", path);
	}
	xdr_destroy(&xdrs);
	fclose(fp_rate);
	return RH_OK;
}
/* ------- end ---------------------------- writeCollisionRate.c ---- */

/* ------- begin -------------------------- xdr_collrate.c ---------- */

bool_t xdr_collrate(RHState *rh, XDR *xdrs, Atom *atom)
{
	register int ij;

	bool_t result = TRUE;

	for (ij = 0; ij < SQ(atom->Nlevel); ij++) {
		result &= xdr_vector(xdrs, (char *) atomState(rh, atom)->C[ij], rh->atmos->Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	return result;
}
/* ------- end ---------------------------- xdr_collrate.c ---------- */
