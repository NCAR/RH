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

/* --- brs.out does not say how many ray directions the run that wrote
	   it had, nor whether its atmosphere was moving or polarized, but
	   these decide the length of its record table (2 Nspect Nrays
	   entries if moving or polarized, Nspect otherwise) and so the size
	   of the file. Compare the bytes that follow the two flag vectors
	   with what this run's table needs (with the trailing format of
	   M-1, or without it for older files); the format of the file is
	   not touched. A header of another Nspace or Nspect is left to
	   xdr_BRS -- --------------------------------------------------- */

static rh_status brsCheckLayout(RHState *rh, FILE *fp, const char *who, const char *bgfile)
{
	char     *atmosID = NULL;
	int       Nspace, Nsp, Nrecno, Nfile;
	long      size, pos, rest, base;
	bool_t    ok = TRUE;
	XDR       xdrs;
	rh_status status = RH_OK;

	if (fseek(fp, 0, SEEK_END) != 0 || (size = ftell(fp)) < 0 || fseek(fp, 0, SEEK_SET) != 0)
		return RH_OK;

	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	ok &= xdr_counted_string(&xdrs, &atmosID);
	free(atmosID);
	ok &= xdr_int(&xdrs, &Nspace);
	ok &= xdr_int(&xdrs, &Nsp);
	pos = (long) xdr_getpos(&xdrs);
	xdr_destroy(&xdrs);
	fseek(fp, 0, SEEK_SET);
	if (!ok || Nspace != rh->atmos.Nspace || Nsp != rh->model.spectrum.Nspect) return RH_OK;

	if (rh->atmos.moving || rh->atmos.Stokes)
		Nrecno = 2 * rh->model.spectrum.Nspect * rh->model.rays.Nrays;
	else
		Nrecno = rh->model.spectrum.Nspect;

	/* --- After the header: two flag vectors of Nspect XDR bools (4
		   bytes), the table of Nrecno ints, and the bytes per value and
		   the emissivity exponent (two ints; absent in old files) -- - */

	rest = size - pos - 2L * Nsp * 4;
	base = 4L * Nrecno;
	if (rest == base || rest == base + 8) return RH_OK;

	if (rest < 0) {
		return Fail(rh, RH_E_DATA, who,
					"%s and %s do not fit this run: %s is too short (%ld bytes) to hold the header"
					" and the flags of %d wavelengths. Do not reuse them",
					BRS_DOT_OUT, bgfile, BRS_DOT_OUT, size, Nsp);
	}

	/* --- The count for the format the file appears to be in: with
		   the two format ints at its end if the int 8 bytes before
		   the end is a size of a value (4 or 8), without them
		   otherwise -- ----------------------------------------------- */

	Nfile = (int) (rest / 4);
	if (rest >= 8 && fseek(fp, size - 8, SEEK_SET) == 0) {
		unsigned char b[4];

		if (fread(b, 1, 4, fp) == 4) {
			long v = ((long) b[0] << 24) | ((long) b[1] << 16) | ((long) b[2] << 8) | (long) b[3];

			if (v == 4 || v == 8) Nfile = (int) ((rest - 8) / 4);
		}
		fseek(fp, 0, SEEK_SET);
	}
	status = Fail(rh, RH_E_DATA, who,
				  "%s and %s do not fit this run: %s holds %d record numbers, this run needs %d"
				  " (%d wavelengths, %d ray directions, %s). They come from a run with another number"
				  " of ray directions or another kind of atmosphere: do not reuse them",
				  BRS_DOT_OUT, bgfile, BRS_DOT_OUT, Nfile, Nrecno, Nsp, rh->model.rays.Nrays,
				  (rh->atmos.moving || rh->atmos.Stokes)
					  ? "a moving or polarized atmosphere: 2 entries per wavelength and ray direction"
					  : "a static, unpolarized atmosphere: 1 entry per wavelength");
	return status;
}

rh_status readBRS(RHState *rh, const char *who, const char *bgfile)
{
	const char routineName[] = "readBRS";

	FILE     *fp_in;
	XDR       xdrs;
	bool_t    ok;
	rh_status status;

	if ((fp_in = fopen(BRS_DOT_OUT, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", BRS_DOT_OUT);
	}
	if ((status = brsCheckLayout(rh, fp_in, who, bgfile)) != RH_OK) {
		fclose(fp_in);
		return status;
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
	RHStore  *st = rh->solver.background.store; /* the format of the records */
	rh_status status;

	*ok = FALSE;
	if (st == NULL) return Fail(rh, RH_E_INTERNAL, routineName, "The background has no store");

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
		result &= xdr_int(xdrs, &st->bytes);
		result &= xdr_int(xdrs, &st->etaexp);
	} else if (result) {
		if (!xdr_int(xdrs, &st->bytes)) {
			st->bytes  = sizeof(double);
			st->etaexp = 0;
		} else
			result &= xdr_int(xdrs, &st->etaexp);

		if (result && !((st->bytes == sizeof(float)) ||
						(st->bytes == sizeof(double) &&
						 st->etaexp == 0))) {
			status = Fail(rh, RH_E_DATA, routineName, "Unknown format of the background file: %d bytes"
													  " per value, emissivity scale 2^%d",
						  st->bytes, st->etaexp);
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
