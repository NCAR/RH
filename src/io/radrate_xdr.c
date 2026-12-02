/* ------- file: -------------------------- radrate_xdr.c -----------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Feb 28 22:21:24 2024 --

	   --------------------------                      ----------RH-- */

/* --- Routines for writing radiative rates to file.
	   XDR (external data representation) version. --  -------------- */

#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

bool_t xdr_radrate(RHState *rh, XDR *xdrs, Atom *atom);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeRadRate.c - -------- */

rh_status writeRadRate(RHState *rh, Atom *atom)
{
	const char routineName[] = "writeRadRate";

	char  ratesfile[15];
	FILE *fp;
	XDR   xdrs;

	/* --- Write radiatve rates for transitions treated in detail.-- -- */

	if (!strcmp(rh->model.input.radrateFile, "none") &&
		atom->Nprd == 0) return RH_OK;

	sprintf(ratesfile, (atom->ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", atom->ID);
	if ((fp = fopen(ratesfile, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", ratesfile);
	}
	xdrstdio_create(&xdrs, fp, XDR_ENCODE);

	if (!xdr_radrate(rh, &xdrs, atom)) {
		Warning(rh, routineName, "Unable to write to output file %s", ratesfile);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	return RH_OK;
}
/* ------- end ---------------------------- writeRadRate.c ---------- */

/* ------- begin -------------------------- readRadRate.c ----------- */

rh_status readRadRate(RHState *rh, Atom *atom)
{
	const char routineName[] = "readRadRate";

	char      ratesfile[15];
	FILE     *fp;
	XDR       xdrs;
	rh_status status = RH_OK;

	if (!strcmp(rh->model.input.radrateFile, "none") &&
		atom->Nprd == 0) return RH_OK;

	sprintf(ratesfile, (atom->ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", atom->ID);

	/* --- Read radiative rates for transitions treated in detail. -- - */

	if ((fp = fopen(ratesfile, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", ratesfile);
	}
	xdrstdio_create(&xdrs, fp, XDR_DECODE);

	if (!xdr_radrate(rh, &xdrs, atom)) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read from input file %s", ratesfile);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	return status;
}
/* ------- end ---------------------------- readRadRate.c ----------- */

/* ------- begin -------------------------- xdr_radrate.c ----------- */

bool_t xdr_radrate(RHState *rh, XDR *xdrs, Atom *atom)
{
	register int kr;

	bool_t           result = TRUE;
	AtomicLine      *line;
	AtomicContinuum *continuum;

	for (kr = 0; kr < atom->Nline; kr++) {
		line = &atom->line[kr];
		result &= xdr_vector(xdrs, (char *) lineState(rh, line)->Rij, rh->atmos.Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(xdrs, (char *) lineState(rh, line)->Rji, rh->atmos.Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	for (kr = 0; kr < atom->Ncont; kr++) {
		continuum = &atom->continuum[kr];
		result &= xdr_vector(xdrs, (char *) continuumState(rh, continuum)->Rij, rh->atmos.Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(xdrs, (char *) continuumState(rh, continuum)->Rji, rh->atmos.Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	return result;
}
/* ------- end ---------------------------- xdr_radrate.c ----------- */
