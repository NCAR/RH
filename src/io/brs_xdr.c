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

rh_status writeBRSTo(RHState *rh, const char *path)
{
	const char routineName[] = "writeBRS";

	FILE     *fp_out;
	XDR       xdrs;
	bool_t    ok;
	rh_status status;

	if ((fp_out = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	status = xdr_BRS(rh, &xdrs, &ok);
	if (status == RH_OK && !ok) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write to output file %s", path);
	}
	xdr_destroy(&xdrs);
	fclose(fp_out);
	return status;
}

rh_status writeBRS(RHState *rh)
{
	/* --- The index of the file store, in the working directory, where
		   the store reads it on reuse -- ---------------------------- */

	return writeBRSTo(rh, BRS_DOT_OUT);
}
/* ------- end ---------------------------- writeBRS.c -------------- */

/* ------- begin -------------------------- readBRS.c --------------- */

/* --- The layout record at the end of brs.out (B-111): after the two
	   format ints a version (BRS_LAYOUT_VERSION) and the properties of
	   the run that decide the shape of the record table and of a block
	   (backgroundRecords): Nrays, moving, Stokes,
	   magneto_optical, each an XDR int (backgr_pol is not among them:
	   it does not change background.dat). --  ------------------------- */

#define BRS_LAYOUT_VERSION 1
#define BRS_LAYOUT_NINTS   5

static const char *const brsLayoutName[BRS_LAYOUT_NINTS] = {"version", "Nrays", "moving",
															"Stokes (polarized atmosphere)", "magneto_optical"};

static void brsLayoutOfRun(const RHState *rh, int v[BRS_LAYOUT_NINTS])
{
	v[0] = BRS_LAYOUT_VERSION;
	v[1] = rh->model->rays.Nrays;
	v[2] = rh->atmos->moving ? 1 : 0;
	v[3] = rh->atmos->Stokes ? 1 : 0;
	v[4] = rh->options->input.magneto_optical ? 1 : 0;
}

/* --- brs.out must carry the layout record, and it must agree with
	   this run: every stored property is compared and the ones that
	   differ are named. The size of the file is then a consistency
	   check (the table has 2 Nspect Nrays entries if the atmosphere
	   was moving or polarized and Nspect otherwise, as xdr_BRS writes
	   it). A header of another Nspace or Nspect is left to xdr_BRS. -- */

static rh_status brsCheckLayout(RHState *rh, FILE *fp, const char *who, const char *bgfile, bool_t for_ray)
{
	char  *atmosID = NULL;
	int    Nspace, Nsp, Nrecno, n, f[BRS_LAYOUT_NINTS], r[BRS_LAYOUT_NINTS];
	long   size, pos, rest;
	bool_t ok = TRUE, have = FALSE;
	XDR    xdrs;
	char   diff[1024];
	size_t len = 0;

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
	if (!ok || Nspace != rh->atmos->Nspace || Nsp != rh->model->spectrum.Nspect) return RH_OK;

	/* --- After the header: two flag vectors of Nspect XDR bools (4
		   bytes), the table, two format ints, the layout record -- --- */

	rest = size - pos - 2L * Nsp * 4;
	if (rest < 0)
		return Fail(rh, RH_E_DATA, who,
					"%s and %s do not fit this run: %s is too short (%ld bytes) to hold the header"
					" and the flags of %d wavelengths. Do not reuse them",
					BRS_DOT_OUT, bgfile, BRS_DOT_OUT, size, Nsp);

	/* --- The version leads the record. It is 1; the entries of the
		   table before it are record numbers or -1, and never 1: a block
		   takes 3 or more records and the first numbers are multiples
		   of 3 -- ----------------------------------------------------- */

	if (rest >= 4L * BRS_LAYOUT_NINTS + 8 && fseek(fp, size - 4L * BRS_LAYOUT_NINTS, SEEK_SET) == 0) {
		unsigned char b[4 * BRS_LAYOUT_NINTS];

		if (fread(b, 1, sizeof b, fp) == sizeof b) {
			for (n = 0; n < BRS_LAYOUT_NINTS; n++)
				f[n] = (int) (((unsigned) b[4 * n] << 24) | ((unsigned) b[4 * n + 1] << 16) |
							  ((unsigned) b[4 * n + 2] << 8) | (unsigned) b[4 * n + 3]);
			have = (f[0] == BRS_LAYOUT_VERSION);
		}
		fseek(fp, 0, SEEK_SET);
	}
	if (!have && for_ray)
		return Fail(rh, RH_E_DATA, who,
					"%s of the main run predates the layout record, which ray mode needs to check it"
					" against this run: redo the main run (without ray mode) with this version of RH,"
					" then run ray mode",
					BRS_DOT_OUT);
	if (!have)
		return Fail(rh, RH_E_DATA, who,
					"%s of the previous run predates the layout record (which says how many ray"
					" directions it had and whether its atmosphere was moving or polarized) and cannot be"
					" checked against this run: redo the run that wrote %s and %s without reuse"
					" (storage.background.reuse = false), then reuse",
					BRS_DOT_OUT, BRS_DOT_OUT, bgfile);

	brsLayoutOfRun(rh, r);
	diff[0] = '\0';
	for (n = 1; n < BRS_LAYOUT_NINTS; n++) {
		bool_t angle = (f[2] || f[3]) && (r[2] || r[3]);

		if (f[n] == r[n]) continue;
		if (n == 1 && !angle) continue;          /* Nrays matters for the angle-dependent table only */
		if (n == 4 && !(f[3] || r[3])) continue; /* magneto-optical terms of polarized blocks only */
		len += (size_t) snprintf(diff + len, sizeof diff - len, "%s%s: %s holds %d, this run has %d",
								 len ? "; " : "", brsLayoutName[n], BRS_DOT_OUT, f[n], r[n]);
		if (len >= sizeof diff) {
			len = sizeof diff - 1;
			break;
		}
	}
	if (len)
		return Fail(rh, RH_E_DATA, who,
					"%s and %s do not fit this run (they come from a run that differs in: %s). Do not"
					" reuse them",
					BRS_DOT_OUT, bgfile, diff);

	/* --- Consistency of the file with its own record -- ---------- */

	Nrecno = (f[2] || f[3]) ? 2 * Nsp * f[1] : Nsp;
	if (rest != 4L * Nrecno + 8 + 4L * BRS_LAYOUT_NINTS)
		return Fail(rh, RH_E_DATA, who,
					"%s is inconsistent: its layout record (%d ray directions, %s) needs a table of %d"
					" record numbers for %d wavelengths, but its size holds %ld. It is damaged or"
					" truncated: do not reuse %s and %s",
					BRS_DOT_OUT, f[1], (f[2] || f[3]) ? "moving or polarized" : "static, unpolarized", Nrecno, Nsp,
					(rest - 8L - 4L * BRS_LAYOUT_NINTS) / 4, BRS_DOT_OUT, bgfile);
	return RH_OK;
}

rh_status readBRS(RHState *rh, const char *who, const char *bgfile, bool_t for_ray)
{
	const char routineName[] = "readBRS";

	FILE     *fp_in;
	XDR       xdrs;
	bool_t    ok;
	rh_status status;

	if ((fp_in = fopen(BRS_DOT_OUT, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", BRS_DOT_OUT);
	}
	if ((status = brsCheckLayout(rh, fp_in, who, bgfile, for_ray)) != RH_OK) {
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
	RHStore  *st = rh->solver->background.store; /* the format of the records */
	rh_status status;

	*ok = FALSE;
	if (st == NULL) return Fail(rh, RH_E_INTERNAL, routineName, "The background has no store");

	hasline =
		(bool_t *) mallocOrAbort(rh->model->spectrum.Nspect * sizeof(bool_t));
	ispolarized =
		(bool_t *) mallocOrAbort(rh->model->spectrum.Nspect * sizeof(bool_t));

	if (rh->atmos->moving || rh->atmos->Stokes)
		Nrecno = 2 * rh->model->spectrum.Nspect * rh->model->rays.Nrays;
	else
		Nrecno = rh->model->spectrum.Nspect;

	if (xdrs->x_op == XDR_ENCODE) {
		atmosID = rh->atmos->ID;
		result &= xdr_counted_string(xdrs, &atmosID);
		result &= xdr_int(xdrs, &rh->atmos->Nspace);
		result &= xdr_int(xdrs, &rh->model->spectrum.Nspect);

		/* --- Flags for presence of background line --    -------------- */

		for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++)
			hasline[nspect] = rh->solver->background.backgrflags[nspect].hasline;
		result &= xdr_vector(xdrs, (char *) hasline, rh->model->spectrum.Nspect,
							 sizeof(bool_t), (xdrproc_t) rh_xdr_bool);

		/* --- Flags for presence of polarized background -- ------------ */

		for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++)
			ispolarized[nspect] = rh->solver->background.backgrflags[nspect].ispolarized;
		result &= xdr_vector(xdrs, (char *) ispolarized, rh->model->spectrum.Nspect,
							 sizeof(bool_t), (xdrproc_t) rh_xdr_bool);
	} else {
		free(rh->solver->background.backgrflags);
		free(rh->solver->background.backgrrecno);
		rh->solver->background.backgrflags = (flags *) mallocOrAbort(rh->model->spectrum.Nspect * sizeof(flags));
		rh->solver->background.backgrrecno = (int *) mallocOrAbort(Nrecno * sizeof(int));

		result &= xdr_counted_string(xdrs, &atmosID);
		if (!strstr(atmosID, rh->atmos->ID)) {
			Warning(rh, routineName, "Input was derived from different atmosphere (%s) than current",
					atmosID);
		}
		free(atmosID);

		result &= xdr_int(xdrs, &Nspace);
		result &= xdr_int(xdrs, &Nsp);
		if (Nspace != rh->atmos->Nspace || Nsp != rh->model->spectrum.Nspect) {
			free(hasline);
			free(ispolarized);
			return RH_OK;
		}
		/* --- Flags for presence of background line --    -------------- */

		result &= xdr_vector(xdrs, (char *) hasline, rh->model->spectrum.Nspect,
							 sizeof(bool_t), (xdrproc_t) rh_xdr_bool);
		for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++)
			rh->solver->background.backgrflags[nspect].hasline = hasline[nspect];

		/* --- Flags for presence of polarized background -- ------------ */

		result &= xdr_vector(xdrs, (char *) ispolarized, rh->model->spectrum.Nspect,
							 sizeof(bool_t), (xdrproc_t) rh_xdr_bool);
		for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++)
			rh->solver->background.backgrflags[nspect].ispolarized = ispolarized[nspect];
	}

	result &= xdr_vector(xdrs, (char *) rh->solver->background.backgrrecno, Nrecno,
						 sizeof(int), (xdrproc_t) rh_xdr_int);

	/* --- Bytes per value in the background file (4 since M-1) and
		   the power of two by which the emissivities are scaled in it.
		   Files written by older versions end before these and hold
		   unscaled doubles --                            ------------ */

	if (xdrs->x_op == XDR_ENCODE) {
		int lay[BRS_LAYOUT_NINTS];

		result &= xdr_int(xdrs, &st->bytes);
		result &= xdr_int(xdrs, &st->etaexp);
		brsLayoutOfRun(rh, lay);
		for (int n = 0; n < BRS_LAYOUT_NINTS; n++) result &= xdr_int(xdrs, &lay[n]);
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
