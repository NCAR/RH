/* ------- file: -------------------------- radrate_xdr.c -----------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Feb 28 22:21:24 2024 --

	   --------------------------                      ----------RH-- */

/* --- Routines for writing radiative rates to file, and for restoring
	   the rates an earlier run wrote (the program reads them, Q-77 b).
	   XDR (external data representation) version. --  -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

static bool_t xdr_radrate(RHState *rh, XDR *xdrs, Atom *atom);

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

/* ------- begin -------------------------- radrateRestart.c ------- */

/* --- The rates of an earlier run (Q-77 b): the program reads the file
	   (rhReadRadrateRestart, rh_io, io/restartfiles.c) into
	   atom->radrate_restart, laid out as xdr_radrate writes them; the
	   core says for which atoms (radrateRestartNeeded) and copies the
	   rates where it read the file before (initScatter) -- --------- */

bool_t radrateRestartNeeded(RHState *rh, const Atom *atom)
{
	/* --- A restart with PRD lines reads the rates of every active atom;
		   without RADRATE_OUTPUT only of an atom that has PRD lines, as
		   the file is written (writeRadRate) -- ------------------- */

	return rh->model.NPRDactive > 0 && rh->model.input.startJ == OLD_J && atom->active &&
		   !(!strcmp(rh->model.input.radrateFile, "none") && atom->Nprd == 0);
}

rh_status restoreRadRate(RHState *rh, Atom *atom)
{
	const char routineName[] = "restoreRadRate";

	register int  kr;
	size_t        Nspace = (size_t) rh->atmos.Nspace;
	const double *from   = atom->radrate_restart;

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
	free(atom->radrate_restart);
	atom->radrate_restart = NULL;
	return RH_OK;
}
/* ------- end ---------------------------- radrateRestart.c ------- */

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
