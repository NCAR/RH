/* ------- file: -------------------------- brs_xdr.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Jan  3 14:35:46 2008 --

	   --------------------------                      ----------RH-- */

/* --- Routines to write and read background record structure to file.

	   XDR (external data representation) version. --  -------------- */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "xdr.h"
#include "state.h"

#define BRS_DOT_OUT "brs.out"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeBRS.c -------------- */

rh_status writeBRS(RHState *rh)
{
	const char routineName[] = "writeBRS";

	FILE     *fp_out;
	XDR       xdrs;
	bool_t    ok;
	rh_status status;

	if ((fp_out = fopen(BRS_DOT_OUT, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", BRS_DOT_OUT);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	status = xdr_BRS(rh, &xdrs, &ok);
	if (status == RH_OK && !ok) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write to output file %s", BRS_DOT_OUT);
	}
	xdr_destroy(&xdrs);
	fclose(fp_out);
	return status;
}
/* ------- end ---------------------------- writeBRS.c -------------- */

/* ------- begin -------------------------- readBRS.c --------------- */

rh_status readBRS(RHState *rh)
{
	const char routineName[] = "readBRS";

	FILE     *fp_in;
	XDR       xdrs;
	bool_t    ok;
	rh_status status;

	if ((fp_in = fopen(BRS_DOT_OUT, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", BRS_DOT_OUT);
	}
	xdrstdio_create(&xdrs, fp_in, XDR_DECODE);

	status = xdr_BRS(rh, &xdrs, &ok);
	if (status == RH_OK && !ok) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read from input file %s", BRS_DOT_OUT);
	}
	xdr_destroy(&xdrs);
	fclose(fp_in);
	return status;
}
/* ------- end ---------------------------- readBRS.c --------------- */

/* ------- begin -------------------------- xdr_BRS.c --------------- */

rh_status xdr_BRS(RHState *rh, XDR *xdrs, bool_t *ok)
{
	const char   routineName[] = "xdr_BRS";
	register int nspect;

	char     *atmosID;
	bool_t    result = TRUE, *hasline, *ispolarized;
	int       Nspace, Nsp, Nrecno;
	rh_status status;

	*ok = FALSE;

	hasline =
		(bool_t *) mallocOrAbort(rh->model.spectrum.Nspect * sizeof(bool_t));
	ispolarized =
		(bool_t *) mallocOrAbort(rh->model.spectrum.Nspect * sizeof(bool_t));

	if (rh->atmos.moving || rh->atmos.Stokes)
		Nrecno = 2 * rh->model.spectrum.Nspect * rh->model.rays.Nrays;
	else
		Nrecno = rh->model.spectrum.Nspect;

	if (xdrs->x_op == XDR_ENCODE) {
		atmosID = rh->atmos.ID;
		result &= xdr_counted_string(xdrs, &atmosID);
		result &= xdr_int(xdrs, &rh->atmos.Nspace);
		result &= xdr_int(xdrs, &rh->model.spectrum.Nspect);

		/* --- Flags for presence of background line --    -------------- */

		for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
			hasline[nspect] = rh->solver.background.backgrflags[nspect].hasline;
		result &= xdr_vector(xdrs, (char *) hasline, rh->model.spectrum.Nspect,
							 sizeof(bool_t), (xdrproc_t) rh_xdr_bool);

		/* --- Flags for presence of polarized background -- ------------ */

		for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
			ispolarized[nspect] = rh->solver.background.backgrflags[nspect].ispolarized;
		result &= xdr_vector(xdrs, (char *) ispolarized, rh->model.spectrum.Nspect,
							 sizeof(bool_t), (xdrproc_t) rh_xdr_bool);
	} else {
		free(rh->solver.background.backgrflags);
		free(rh->solver.background.backgrrecno);
		rh->solver.background.backgrflags = (flags *) mallocOrAbort(rh->model.spectrum.Nspect * sizeof(flags));
		rh->solver.background.backgrrecno = (int *) mallocOrAbort(Nrecno * sizeof(int));

		result &= xdr_counted_string(xdrs, &atmosID);
		if (!strstr(atmosID, rh->atmos.ID)) {
			Warning(rh, routineName, "Input was derived from different atmosphere (%s) than current",
					atmosID);
		}
		free(atmosID);

		result &= xdr_int(xdrs, &Nspace);
		result &= xdr_int(xdrs, &Nsp);
		if (Nspace != rh->atmos.Nspace || Nsp != rh->model.spectrum.Nspect) {
			free(hasline);
			free(ispolarized);
			return RH_OK;
		}
		/* --- Flags for presence of background line --    -------------- */

		result &= xdr_vector(xdrs, (char *) hasline, rh->model.spectrum.Nspect,
							 sizeof(bool_t), (xdrproc_t) rh_xdr_bool);
		for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
			rh->solver.background.backgrflags[nspect].hasline = hasline[nspect];

		/* --- Flags for presence of polarized background -- ------------ */

		result &= xdr_vector(xdrs, (char *) ispolarized, rh->model.spectrum.Nspect,
							 sizeof(bool_t), (xdrproc_t) rh_xdr_bool);
		for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
			rh->solver.background.backgrflags[nspect].ispolarized = ispolarized[nspect];
	}

	result &= xdr_vector(xdrs, (char *) rh->solver.background.backgrrecno, Nrecno,
						 sizeof(int), (xdrproc_t) rh_xdr_int);

	/* --- Bytes per value in the background file (4 since M-1) and
		   the power of two by which the emissivities are scaled in it.
		   Files written by older versions end before these and hold
		   unscaled doubles --                            ------------ */

	if (xdrs->x_op == XDR_ENCODE) {
		result &= xdr_int(xdrs, &rh->solver.background.backgrbytes);
		result &= xdr_int(xdrs, &rh->solver.background.backgretaexp);
	} else if (result) {
		if (!xdr_int(xdrs, &rh->solver.background.backgrbytes)) {
			rh->solver.background.backgrbytes  = sizeof(double);
			rh->solver.background.backgretaexp = 0;
		} else
			result &= xdr_int(xdrs, &rh->solver.background.backgretaexp);

		if (result && !((rh->solver.background.backgrbytes == sizeof(float)) ||
						(rh->solver.background.backgrbytes == sizeof(double) &&
						 rh->solver.background.backgretaexp == 0))) {
			status = Fail(rh, RH_E_DATA, routineName, "Unknown format of the background file: %d bytes"
													  " per value, emissivity scale 2^%d",
						  rh->solver.background.backgrbytes, rh->solver.background.backgretaexp);
			free(hasline);
			free(ispolarized);
			return status;
		}
	}

	free(hasline);
	free(ispolarized);

	*ok = result;
	return RH_OK;
}
/* ------- end ---------------------------- xdr_BRS.c --------------- */
