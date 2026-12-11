/* ------- file: -------------------------- writeradrate_xdr.c ------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Feb 28 22:21:24 2024 --

	   --------------------------                      ----------RH-- */

/* --- Routine for writing radiative rates to file (rh_io, Q-78 a). The
	   core restores the rates an earlier run wrote (radrate_xdr.c).
	   XDR (external data representation) version. --  -------------- */

#include <stdio.h>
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

static bool_t xdr_radrate(RHState *rh, XDR *xdrs, Atom *atom);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeRadRate.c - -------- */

rh_status writeRadRate(RHState *rh, Atom *atom)
{
	const char routineName[] = "writeRadRate";

	char  ratesfile[15];
	char  path[OUTPUT_PATH_LENGTH];
	FILE *fp;
	XDR   xdrs;

	/* --- Write radiatve rates for transitions treated in detail.-- -- */

	if (!strcmp(rh->options->input.radrateFile, "none") &&
		atom->Nprd == 0) return RH_OK;

	sprintf(ratesfile, (atom->ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", atom->ID);
	RH_TRY(rhOutputPath(rh, routineName, ratesfile, path, sizeof(path)));
	if ((fp = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp, XDR_ENCODE);

	if (!xdr_radrate(rh, &xdrs, atom)) {
		Warning(rh, routineName, "Unable to write to output file %s", path);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	return RH_OK;
}
/* ------- end ---------------------------- writeRadRate.c ---------- */

/* ------- begin -------------------------- xdr_radrate.c ----------- */

static bool_t xdr_radrate(RHState *rh, XDR *xdrs, Atom *atom)
{
	/* --- Encode only (the file of the rates of an earlier run is read
		   by rh_io, Q-77 b): per line, then per continuum, Rij and Rji -- */

	register int kr;

	bool_t           result = TRUE;
	AtomicLine      *line;
	AtomicContinuum *continuum;

	for (kr = 0; kr < atom->Nline; kr++) {
		line = &atom->line[kr];
		result &= xdr_vector(xdrs, (char *) lineState(rh, line)->Rij, rh->atmos->Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(xdrs, (char *) lineState(rh, line)->Rji, rh->atmos->Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	for (kr = 0; kr < atom->Ncont; kr++) {
		continuum = &atom->continuum[kr];
		result &= xdr_vector(xdrs, (char *) continuumState(rh, continuum)->Rij, rh->atmos->Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(xdrs, (char *) continuumState(rh, continuum)->Rji, rh->atmos->Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	return result;
}
/* ------- end ---------------------------- xdr_radrate.c ----------- */
