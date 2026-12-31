/* ------- file: -------------------------- tostateresult.c -----------

	   rh-convert --to-state (rh_convert, Q-107 part 2): the results of the
	   old run, converted to result.h5. The XDR files of the run
	   (spectrum.out, atmos.out, geometry.out, flux.out, input.out) are
	   read and their records put into the arrays of the state the
	   program holds, which rhWriteResultH5 writes as it does for a TOML
	   run. Nothing is recomputed: the intensities, the atmosphere and
	   the depth scales are the old run's. The flux is the one sum that
	   the writer of flux.out does; it is written to a scratch file and
	   compared with flux.out, as are the geometries of 2-D and 3-D (their
	   records are not changed by a run): by value, to a relative 1e-12
	   (B-150; the integers of a header must be equal). A check that
	   fails is an error, or with --force recorded in the file.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "alloc.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "geomwriters.h"
#include "outputpath.h"
#include "h5writers.h"
#include "tostate.h"

/* ------- begin -------------------------- helpers ---------------- */

rh_status rhToFailed(RHState *rh, ToState *ts, const char *check, const char *detail)
{
	char outcome[768];

	if (!rh->commandline.toStateForce)
		return Fail(rh, RH_E_DATA, "rh --to-state", "%s (--force goes on regardless and records it in the state file)", detail);
	Warning(rh, "rh --to-state", "%s: going on (--force); the file records it", detail);
	ts->forced = TRUE;
	snprintf(outcome, sizeof outcome, "failed, forced: %s", detail);
	h5ProvenanceConvertedCheck(rh, check, outcome);
	return RH_OK;
}

static size_t nIntensity(RHState *rh)
{
	size_t n = (size_t) rh->model->rays.Nrays * (size_t) rh->model->spectrum.Nspect;

	switch (rh->model->topology) {
	case TWO_D_PLANE:
		return n * (size_t) rh->atmos->N[0];
	case THREE_D_PLANE:
		return n * (size_t) rh->atmos->N[0] * (size_t) rh->atmos->N[1];
	default:
		return n;
	}
}

/* --- Two XDR files of the same layout: header bytes of integers and enums, equal; then doubles, equal to a relative rtol
	   (B-150: another processor or compiler rounds the last bits differently). *maxRel is the largest relative difference
	   of the doubles -- */

static bool_t sameNumbers(const char *a, const char *b, size_t header, double rtol, double *maxRel)
{
	enum { CHUNK = 4096 };
	FILE         *fa = fopen(a, "rb"), *fb = fopen(b, "rb");
	unsigned char ba[CHUNK * 8], bb[CHUNK * 8];
	double        da[CHUNK], db[CHUNK];
	size_t        na, nb, n;
	bool_t        same = (fa != NULL && fb != NULL);

	if (same) {
		na   = fread(ba, 1, header, fa);
		nb   = fread(bb, 1, header, fb);
		same = (na == header && nb == header && memcmp(ba, bb, header) == 0);
	}
	while (same) {
		XDR xa, xb;

		na = fread(ba, 1, sizeof ba, fa);
		nb = fread(bb, 1, sizeof bb, fb);
		if (na != nb || na % 8 != 0) {
			same = FALSE;
			break;
		}
		if (na == 0) break;
		n = na / 8;
		xdrmem_create(&xa, (char *) ba, (u_int) na, XDR_DECODE);
		xdrmem_create(&xb, (char *) bb, (u_int) nb, XDR_DECODE);
		for (size_t i = 0; i < n; i++) same = xdr_double(&xa, &da[i]) && xdr_double(&xb, &db[i]) && same;
		xdr_destroy(&xa);
		xdr_destroy(&xb);
		same = rh_close_doubles(da, db, n, rtol, maxRel) && same;
	}
	if (fa != NULL) fclose(fa);
	if (fb != NULL) fclose(fb);
	return same;
}

/* the scratch files of the checks go next to the result file: no write into the directory of the old run */

static void scratchPath(RHState *rh, const char *name, char *path, size_t size)
{
	const char *slash = strrchr(rh->commandline.toResultFile, '/');
	int         len   = (slash != NULL) ? (int) (slash - rh->commandline.toResultFile + 1) : 0;

	snprintf(path, size, "%.*s%s", len, rh->commandline.toResultFile, name);
}
/* ------- end ---------------------------- helpers ---------------- */

/* ------- begin -------------------------- rhToResultCheckInput --- */

/* --- input.out against the inputs: the flags the run recorded. The background polarization decides the layout of
	   spectrum.out and the files of J: never forced -- ------------------------------------------- */

rh_status rhToResultCheckInput(RHState *rh, ToState *ts)
{
	const InputData *in  = &rh->options->input;
	bool_t           prd = (in->PRD_angle_dep && rh->model->NPRDactive > 0), xrd = (in->XRD && rh->model->NPRDactive > 0);
	char             detail[400];

	if (!ts->haveInput) return RH_OK; /* (said by the check of the byte order) */
	if ((ts->bpol != 0) != (in->backgr_pol != 0))
		return Fail(rh, RH_E_DATA, "rh --to-state",
					"input.out says BACKGROUND_POLARIZATION = %s, the inputs say %s: the files of the run have another layout", ts->bpol ? "TRUE" : "FALSE",
					in->backgr_pol ? "TRUE" : "FALSE");
	if ((ts->mo != 0) != (in->magneto_optical != 0) || (ts->prd != 0) != (prd != 0) || (ts->xrd != 0) != (xrd != 0) ||
		memcmp(&ts->metallicity, &in->metallicity, sizeof(double)) != 0) {
		snprintf(detail, sizeof detail,
				 "The run differs: input.out records magneto_optical = %d, PRD angle dependence = %d, XRD = %d, metallicity = %g; the inputs give %d, %d, %d, %g",
				 ts->mo, ts->prd, ts->xrd, ts->metallicity, (int) (in->magneto_optical != 0), (int) (prd != 0), (int) (xrd != 0), in->metallicity);
		return rhToFailed(rh, ts, "run", detail);
	}
	h5ProvenanceConvertedCheck(rh, "run", "passed: magneto_optical, PRD angle dependence, XRD, metallicity and background polarization of input.out equal the inputs");
	return RH_OK;
}
/* ------- end ---------------------------- rhToResultCheckInput --- */

/* ------- begin -------------------------- rhToResultSpectrum ----- */

/* --- spectrum.out into radiation.I (and Q, U, V): see writeSpectrum. The wavelengths were compared by the grid check -- */

rh_status rhToResultSpectrum(RHState *rh, ToState *ts)
{
	const char *path   = rh->options->input.spectrum_output;
	int         Nspect = rh->model->spectrum.Nspect, nfile = 0, vta = 0;
	size_t      N     = nIntensity(rh);
	double      limit = 0.0, *lambda;
	Radiation  *rad   = &rh->solver->radiation;
	bool_t      pol   = (rh->atmos->Stokes || rh->options->input.backgr_pol), ok;
	FILE       *fp;
	XDR         xdrs;
	char        detail[400];

	if (rad->I == NULL || (pol && (rad->Stokes_Q == NULL || rad->Stokes_U == NULL || rad->Stokes_V == NULL)))
		return Fail(rh, RH_E_STATE, "rh --to-state", "The intensity arrays are not allocated: nothing to put the spectrum into");
	if (!strcmp(path, "none") || (fp = fopen(path, "r")) == NULL)
		return Fail(rh, RH_E_DATA, "rh --to-state", "Cannot read the spectrum: %s is not there", path);
	lambda = (double *) mallocOrAbort((size_t) Nspect * sizeof(double));
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	ok = xdr_int(&xdrs, &nfile) && nfile == Nspect &&
		 xdr_vector(&xdrs, (char *) lambda, (u_int) Nspect, sizeof(double), (xdrproc_t) rh_xdr_double) &&
		 xdr_vector(&xdrs, (char *) rad->I[0], (u_int) N, sizeof(double), (xdrproc_t) rh_xdr_double) && xdr_int(&xdrs, &vta) &&
		 xdr_double(&xdrs, &limit);
	if (ok && pol)
		ok = xdr_vector(&xdrs, (char *) rad->Stokes_Q[0], (u_int) N, sizeof(double), (xdrproc_t) rh_xdr_double) &&
			 xdr_vector(&xdrs, (char *) rad->Stokes_U[0], (u_int) N, sizeof(double), (xdrproc_t) rh_xdr_double) &&
			 xdr_vector(&xdrs, (char *) rad->Stokes_V[0], (u_int) N, sizeof(double), (xdrproc_t) rh_xdr_double);
	xdr_destroy(&xdrs);
	fclose(fp);
	free(lambda);
	if (!ok)
		return Fail(rh, RH_E_DATA, "rh --to-state", "Cannot read the intensities from %s (a file of another run, or too short: %d wavelengths, %lu values per array wanted)", path,
					Nspect, (unsigned long) N);
	if ((vta != 0) != (rh->model->spectrum.vacuum_to_air != 0) || limit != VACUUM_TO_AIR_LIMIT) {
		snprintf(detail, sizeof detail, "%s records vacuum_to_air = %d and a limit of %g nm; the inputs give %d and %g", path, vta, limit,
				 (int) (rh->model->spectrum.vacuum_to_air != 0), VACUUM_TO_AIR_LIMIT);
		return rhToFailed(rh, ts, "spectrum", detail);
	}
	return RH_OK; /* (the file is recorded by the grid check) */
}
/* ------- end ---------------------------- rhToResultSpectrum ----- */

/* ------- begin -------------------------- rhToResultGeometry ----- */

/* --- 1-D: the rays of geometry.out against the model's. 2-D and 3-D: the file the geometry writer makes now against
	   geometry.out (the header of integers equal, the numbers to a relative RH_CONVERT_RTOL; the header is the topology, Nrays,
	   the sizes and the angle set: 5 words in 2-D, 6 in 3-D) -- ----------------------------------------------------------- */

rh_status rhToResultCheckGeometry(RHState *rh, ToState *ts)
{
	char     *path   = rh->options->input.geometry_output, detail[640], tmp[OUTPUT_PATH_LENGTH], saved[MAX_VALUE_LENGTH];
	bool_t    same   = FALSE, ok;
	double    maxRel = 0.0;
	rh_status status;

	if (!strcmp(path, "none")) {
		snprintf(detail, sizeof detail, "Cannot check the geometry: GEOMETRY_OUTPUT = none");
		return rhToFailed(rh, ts, "geometry", detail);
	}
	if (rh->model->topology == ONE_D_PLANE) {
		RH_TRY(rhReadGeometryOut(rh, path, FALSE, RH_CONVERT_RTOL, &maxRel, &same));
		ok = same;
	} else {
		scratchPath(rh, ".convert_geometry.tmp", tmp, sizeof tmp);
		if (strlen(tmp) >= MAX_VALUE_LENGTH)
			return Fail(rh, RH_E_DATA, "rh --to-state", "The path of the scratch file for the geometry check is too long: %s", tmp);
		snprintf(saved, sizeof saved, "%s", path);
		memcpy(path, tmp, strlen(tmp) + 1);
		status = rhWriteGeometry(rh);
		snprintf(path, MAX_VALUE_LENGTH, "%s", saved);
		RH_TRY(status);
		ok = sameNumbers(tmp, path, (rh->model->topology == TWO_D_PLANE ? 5 : 6) * 4, RH_CONVERT_RTOL, &maxRel);
		(void) remove(tmp);
	}
	if (!ok) {
		snprintf(detail, sizeof detail, "The geometry differs: %s is not what the geometry built from the inputs gives (the rays or the grid; relative difference %.3g, more than %.0e)", path, maxRel, RH_CONVERT_RTOL);
		return rhToFailed(rh, ts, "geometry", detail);
	}
	snprintf(detail, sizeof detail, "passed: %s to a relative %.0e (largest difference %.3g)",
			 (rh->model->topology == ONE_D_PLANE) ? "the rays of geometry.out equal the model's" : "geometry.out equals what the geometry writer gives for the geometry built from the inputs",
			 RH_CONVERT_RTOL, maxRel);
	h5ProvenanceConvertedCheck(rh, "geometry", detail);
	h5ProvenanceConvertedFile(rh, "geometry", path);
	return RH_OK;
}

/* --- the flux of the intensities read, by the writer of flux.out, against flux.out -- ------------- */

rh_status rhToResultCheckFlux(RHState *rh, ToState *ts)
{
	char      tmp[OUTPUT_PATH_LENGTH], name[] = FLUX_DOT_OUT, detail[400];
	double    maxRel = 0.0;
	rh_status status;
	bool_t    ok;

	scratchPath(rh, ".convert_flux.tmp", tmp, sizeof tmp);
	status = rhWriteFlux(rh, tmp);
	if (status != RH_OK) {
		(void) remove(tmp);
		return status;
	}
	ok = sameNumbers(tmp, name, 0, RH_CONVERT_RTOL, &maxRel);
	(void) remove(tmp);
	if (!ok) {
		snprintf(detail, sizeof detail, "The flux differs: the flux of the intensities of spectrum.out is not that of %s (relative difference %.3g, more than %.0e)", name, maxRel, RH_CONVERT_RTOL);
		return rhToFailed(rh, ts, "flux", detail);
	}
	snprintf(detail, sizeof detail, "passed: the flux computed from the intensities of spectrum.out equals flux.out to a relative %.0e (largest difference %.3g)", RH_CONVERT_RTOL, maxRel);
	h5ProvenanceConvertedCheck(rh, "flux", detail);
	h5ProvenanceConvertedFile(rh, "flux", name);
	return RH_OK;
}
/* ------- end ---------------------------- rhToResultGeometry ----- */

/* ------- begin -------------------------- rhToResultOverlay ------ */

/* --- atmos.out (writeAtmos): the records that the solve may have changed, or that the model does not hold in the form
	   the run left them, into the arrays of the state -- ------------------------------------------ */

static rh_status overlayAtmos(RHState *rh)
{
	const char *path   = rh->options->input.atmos_output;
	RHAtmos    *a      = rh->atmos;
	int         Nspace = a->Nspace, Nlevel = 0, Nelem = 0, moving = 0, n, stokes = 0;
	FILE       *fp;
	XDR         xdrs;
	bool_t      ok;
	char       *s;
	Atom       *H = rh->model->H;

	if ((fp = fopen(path, "r")) == NULL) return Fail(rh, RH_E_DATA, "rh --to-state", "Cannot read %s", path);
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	ok = xdr_int(&xdrs, &Nlevel) && xdr_int(&xdrs, &Nelem) && xdr_int(&xdrs, &moving) && Nlevel == H->Nlevel && Nelem == rh->model->Nelem &&
		 xdr_vector(&xdrs, (char *) a->T, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double) &&
		 xdr_vector(&xdrs, (char *) a->ne, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double) &&
		 xdr_vector(&xdrs, (char *) a->vturb, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double) &&
		 xdr_vector(&xdrs, (char *) atomState(rh, H)->n[0], (u_int) (Nspace * Nlevel), sizeof(double), (xdrproc_t) rh_xdr_double);
	if (ok) {
		a->moving = (moving != 0);
		s         = NULL;
		ok        = xdr_counted_string(&xdrs, &s);
		if (s != NULL) {
			snprintf(a->ID, sizeof a->ID, "%s", s);
			free(s);
		}
	}
	for (n = 0; ok && n < Nelem; n++) {
		Element *el = &rh->model->elements[n];

		s  = NULL;
		ok = xdr_counted_string(&xdrs, &s);
		if (s != NULL) {
			snprintf(el->ID, sizeof el->ID, "%s", s);
			free(s);
		}
		ok = ok && xdr_double(&xdrs, &el->weight) && xdr_double(&xdrs, &el->abund);
	}
	if (ok && a->Stokes) {
		ok = xdr_int(&xdrs, &stokes) && stokes != 0 &&
			 xdr_vector(&xdrs, (char *) a->B, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double) &&
			 xdr_vector(&xdrs, (char *) a->gamma_B, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double) &&
			 xdr_vector(&xdrs, (char *) a->chi_B, (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	if (!ok) return Fail(rh, RH_E_DATA, "rh --to-state", "Cannot read the atmosphere from %s (a file of another run, or too short)", path);
	return RH_OK;
}

rh_status rhToResultWrite(RHState *rh, ToState *ts, H5Pending *h5set)
{
	InputData *in = &rh->options->input;
	bool_t     same;

	RH_TRY(overlayAtmos(rh));
	if (rh->model->topology == ONE_D_PLANE) RH_TRY(rhReadGeometryOut(rh, in->geometry_output, TRUE, RH_CONVERT_RTOL, NULL, &same));

	/* --- the attributes of the run: as input.out has them -- */

	if (ts->haveInput) {
		in->startJ                       = (enum solution) ts->startJ;
		rh->solver->StokesMode           = (enum StokesMode) ts->stokes;
		rh->solver->radiation.stokesFull = FALSE;
		in->magneto_optical              = (ts->mo != 0);
		in->metallicity                  = ts->metallicity;
		if ((ts->prd != 0) != (in->PRD_angle_dep != 0 && rh->model->NPRDactive > 0)) in->PRD_angle_dep = ts->prd ? PRD_ANGLE_APPROX : PRD_ANGLE_AVER;
		in->XRD = (ts->xrd != 0);
	}
	return rhWriteResultH5(rh, h5set);
}
/* ------- end ---------------------------- rhToResultOverlay ------ */
