/* ------- file: -------------------------- tostateray.c ---------------

	   rh-convert --to-state (rh_convert, Q-110): the ray files of ray mode,
	   spectrum_<mu...>, converted to converted_rays.h5, the layout of
	   the rays.h5 that a TOML run writes (h5rays.c, docs/OUTPUT.md).
	   A keyword ray run writes one XDR file per ray (writeRay in
	   program/ray.c): the doubles that head it (the direction: 1-D
	   muz; 2-D mux, muz; 3-D mux, muy), I (Nspect x columns), the
	   count of the wavelengths asked for, for each its index and chi
	   and S (Nspace each), and Q, U and V (as I) with a field or
	   background polarization. The file is read as that writer wrote
	   it and its records go to the group of the ray as rhRaysH5Add
	   puts the ray of the state there (rhRaysH5AddData, the same code),
	   so that nothing is recomputed and the numbers are the file's.

	   What the file says of itself is all that can be checked: its
	   size is exactly what the model built from the inputs needs (the
	   wavelengths, the columns, the depth points, the Stokes
	   parameters), the direction in its head is one (rayCosineFaults)
	   and the name of the file is that of the direction. The files are
	   found by their names, spectrum_* of the working directory without
	   the ASCII tables (.asc). The checks are done before any file is
	   written (the provenance of every file made records them), the
	   rays are read again when they are written, one at a time.

	   Not in this file: the reading belongs to the program that
	   converts (Q-116 moves it with the rest of --to-state); the core
	   opens no file.

	   --------------------------                      ----------RH-- */

#include <dirent.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "alloc.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "geometryprogram.h"
#include "outputpath.h"
#include "h5writers.h"
#include "tostate.h"

#define RAY_PREFIX "spectrum_"

/* ------- begin -------------------------- helpers ---------------- */

static bool_t hasSuffix(const char *s, const char *suffix)
{
	size_t n = strlen(s), m = strlen(suffix);

	return n >= m && !strcmp(s + n - m, suffix);
}

static int compareNames(const void *a, const void *b)
{
	return strcmp((const char *) a, (const char *) b);
}

/* the names of the ray files of the working directory, sorted: *names has *N entries of RAY_FILE_NAME_SIZE */

static rh_status listRayFiles(RHState *rh, char (**names)[RAY_FILE_NAME_SIZE], int *N)
{
	DIR           *dir = opendir(".");
	struct dirent *e;
	int            cap = 0;

	*names = NULL;
	*N     = 0;
	if (dir == NULL) return RH_OK; /* (no directory to read: no ray files) */
	while ((e = readdir(dir)) != NULL) {
		if (strncmp(e->d_name, RAY_PREFIX, strlen(RAY_PREFIX)) != 0 || hasSuffix(e->d_name, ".asc")) continue;
		if (strlen(e->d_name) >= RAY_FILE_NAME_SIZE) {
			closedir(dir);
			free(*names);
			*names = NULL;
			*N     = 0;
			return Fail(rh, RH_E_DATA, "rh --to-state", "The name of the file %s is longer than %d characters", e->d_name,
						RAY_FILE_NAME_SIZE - 1);
		}
		if (*N == cap) {
			char(*bigger)[RAY_FILE_NAME_SIZE];

			cap    = (cap == 0) ? 8 : 2 * cap;
			bigger = (char(*)[RAY_FILE_NAME_SIZE]) realloc(*names, (size_t) cap * RAY_FILE_NAME_SIZE);
			if (bigger == NULL) {
				closedir(dir);
				free(*names);
				*names = NULL;
				*N     = 0;
				return Fail(rh, RH_E_NOMEM, "rh --to-state", "Out of memory listing the ray files");
			}
			*names = bigger;
		}
		snprintf((*names)[(*N)++], RAY_FILE_NAME_SIZE, "%s", e->d_name);
	}
	closedir(dir);
	if (*N > 1) qsort(*names, (size_t) *N, RAY_FILE_NAME_SIZE, compareNames);
	return RH_OK;
}

/* what the model says of a ray file: the number of header doubles, the columns, the Stokes parameters */

typedef struct {
	int    Nheader, Ncolumn, Nspect, Nspace;
	bool_t pol;
	size_t Ndata;
} RayLayout;

static void rayLayout(RHState *rh, const GeometryProgram *gp, RayLayout *L)
{
	RayOptions probe;
	double     v[2];

	memset(&probe, 0, sizeof probe);
	L->Nheader = gp->ray_header(&probe, v);
	L->Ncolumn = gp->ray_columns(rh);
	L->Nspect  = rh->model->spectrum.Nspect;
	L->Nspace  = rh->atmos->Nspace;
	L->pol     = (rh->atmos->Stokes || rh->options->input.backgr_pol);
	L->Ndata   = (size_t) L->Nspect * (size_t) L->Ncolumn;
}

/* the direction of a header: the two cosines it holds (the third is derived, as the reader of ray.input does, once they are
   known to be a direction: rayDeriveCosines takes the square root of 1 - mux^2 - ...) */

static void headerDirection(const GeometryProgram *gp, const double *h, RayOptions *ray)
{
	memset(ray, 0, sizeof *ray);
	switch (gp->topology) {
	case TWO_D_PLANE:
		ray->mux = h[0];
		ray->muz = h[1];
		break;
	case THREE_D_PLANE:
		ray->mux = h[0];
		ray->muy = h[1];
		break;
	default:
		ray->muz = h[0];
		break;
	}
}
/* ------- end ---------------------------- helpers ---------------- */

/* ------- begin -------------------------- checkRayFile ----------- */

/* --- One file: the exact size, the direction, the name, the wavelength indices. A file that cannot be a ray file of this
	   model (the size, the direction, an index outside the grid) is an error that --force does not go on after, as with the
	   size of J.dat; the name of the file that is not that of its direction is forced. *ok is FALSE for a file that
	   --force left out -- ------------------------------------------------------------------------- */

static rh_status checkRayFile(RHState *rh, const GeometryProgram *gp, ToState *ts, const char *file, const RayLayout *L)
{
	struct stat st;
	FILE       *fp;
	XDR         xdrs;
	double      head[2];
	RayOptions  ray;
	int         Nwave = 0, n, la;
	long long   want, wantNoPol, wantPol, perWave = 4 + 16 * (long long) L->Nspace, base;
	unsigned    faults;
	double      sumsq;
	char        expected[RAY_FILE_NAME_SIZE], detail[800], check[160], outcome[160];
	bool_t      ok;

	if (stat(file, &st) != 0 || (fp = fopen(file, "rb")) == NULL)
		return Fail(rh, RH_E_DATA, "rh --to-state", "Cannot open the ray file %s", file);
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	ok = xdr_vector(&xdrs, (char *) head, (u_int) L->Nheader, sizeof(double), (xdrproc_t) rh_xdr_double);
	if (ok) {
		headerDirection(gp, head, &ray);
		base = 8LL * L->Nheader + 8LL * (long long) L->Ndata;
		ok   = (long long) st.st_size >= base + 4 && fseek(fp, (long) base, SEEK_SET) == 0;
		if (ok) {
			xdr_destroy(&xdrs);
			xdrstdio_create(&xdrs, fp, XDR_DECODE);
			ok = xdr_int(&xdrs, &Nwave) && Nwave >= 0;
		}
	}
	if (!ok) {
		xdr_destroy(&xdrs);
		fclose(fp);
		return Fail(rh, RH_E_DATA, "rh --to-state",
					"The ray file %s cannot be read as a ray file of this model: it has %lld bytes, and a ray file of %d wavelengths and %d columns "
					"has at least %lld (is it of another run?)",
					file, (long long) st.st_size, L->Nspect, L->Ncolumn, 8LL * L->Nheader + 8LL * (long long) L->Ndata + 4);
	}
	wantNoPol = 8LL * L->Nheader + 8LL * (long long) L->Ndata + 4 + (long long) Nwave * perWave;
	wantPol   = wantNoPol + 24LL * (long long) L->Ndata;
	want      = L->pol ? wantPol : wantNoPol;
	if ((long long) st.st_size != want) {
		xdr_destroy(&xdrs);
		fclose(fp);
		return Fail(rh, RH_E_DATA, "rh --to-state",
					"The ray file %s has %lld bytes, this model needs %lld (%d wavelengths, %d columns, %d depth points, %d wavelengths of chi and S, "
					"%s Stokes Q, U and V)%s: the file is of another run",
					file, (long long) st.st_size, want, L->Nspect, L->Ncolumn, L->Nspace, Nwave, L->pol ? "with" : "without",
					((long long) st.st_size == (L->pol ? wantNoPol : wantPol)) ? ", and it has the size of a ray file the other way round" : "");
	}
	faults = rayCosineFaults(gp->topology, &ray, &sumsq);
	if (faults != 0 || !isfinite(head[0]) || (L->Nheader > 1 && !isfinite(head[1]))) {
		char headText[80];

		if (L->Nheader > 1)
			snprintf(headText, sizeof headText, "%g and %g", head[0], head[1]);
		else
			snprintf(headText, sizeof headText, "%g", head[0]);
		xdr_destroy(&xdrs);
		fclose(fp);
		return Fail(rh, RH_E_DATA, "rh --to-state",
					"The ray file %s is headed by %s, which is not a direction of this geometry: it is not a ray file of this model", file, headText);
	}
	for (n = 0; n < Nwave; n++) { /* the indices of the wavelengths: each is followed by chi and S */
		ok = fseek(fp, (long) (8LL * L->Nheader + 8LL * (long long) L->Ndata + 4 + (long long) n * perWave), SEEK_SET) == 0;
		xdr_destroy(&xdrs);
		xdrstdio_create(&xdrs, fp, XDR_DECODE);
		ok = ok && xdr_int(&xdrs, &la);
		if (!ok || la < 0 || la >= L->Nspect) {
			xdr_destroy(&xdrs);
			fclose(fp);
			return Fail(rh, RH_E_DATA, "rh --to-state",
						"The ray file %s asks for the wavelength index %d (the %d-th of its list), outside the %d wavelengths of this model: the file is of "
						"another run",
						file, ok ? la : -1, n + 1, L->Nspect);
		}
	}
	xdr_destroy(&xdrs);
	fclose(fp);

	snprintf(check, sizeof check, "ray_%s", file);
	gp->ray_file_name(&ray, expected, sizeof expected);
	if (strcmp(expected, file) != 0) {
		snprintf(detail, sizeof detail, "The ray file %s is headed by the direction of %s: the file is of another direction than its name says", file,
				 expected);
		RH_TRY(rhToFailed(rh, ts, check, detail));
	} else {
		snprintf(outcome, sizeof outcome, "passed: the size (%d wavelengths, %d columns, %d depth points, %d of chi and S%s), the direction and the name",
				 L->Nspect, L->Ncolumn, L->Nspace, Nwave, L->pol ? ", Q, U, V" : "");
		h5ProvenanceConvertedCheck(rh, check, outcome);
	}
	h5ProvenanceConvertedFile(rh, check, file);
	return RH_OK;
}
/* ------- end ---------------------------- checkRayFile ----------- */

/* ------- begin -------------------------- rhToRaysCheck ---------- */

rh_status rhToRaysCheck(RHState *rh, const GeometryProgram *gp, ToState *ts)
{
	char(*names)[RAY_FILE_NAME_SIZE];
	RayLayout L;
	int       n, N;
	rh_status status = RH_OK;

	ts->Nrays   = 0;
	ts->rayName = NULL;
	RH_TRY(listRayFiles(rh, &names, &N));
	if (N == 0) return RH_OK;
	rayLayout(rh, gp, &L);
	for (n = 0; n < N && status == RH_OK; n++) status = checkRayFile(rh, gp, ts, names[n], &L);
	if (status != RH_OK) {
		free(names);
		return status;
	}
	ts->Nrays   = N;
	ts->rayName = names;
	return RH_OK;
}

void rhToRaysFree(ToState *ts)
{
	free(ts->rayName);
	ts->rayName = NULL;
	ts->Nrays   = 0;
}
/* ------- end ---------------------------- rhToRaysCheck ---------- */

/* ------- begin -------------------------- rhToRaysWrite ---------- */

/* --- Each ray of the checked files again, into its group of the file, which is published with the others -- ---- */

static rh_status readAndAdd(RHState *rh, const GeometryProgram *gp, const char *file, const RayLayout *L)
{
	FILE      *fp;
	XDR        xdrs;
	double     head[2], mu[3], *I = NULL, *Q = NULL, *U = NULL, *V = NULL, *chi = NULL, *S = NULL;
	int        Nwave = 0, *wave = NULL, n, la;
	size_t     Nspace = (size_t) L->Nspace;
	RayOptions ray;
	rh_status  status = RH_OK;
	bool_t     ok;

	if ((fp = fopen(file, "rb")) == NULL) return Fail(rh, RH_E_DATA, "rh --to-state", "Cannot open the ray file %s", file);
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	I  = (double *) mallocOrAbort(L->Ndata * sizeof(double));
	ok = xdr_vector(&xdrs, (char *) head, (u_int) L->Nheader, sizeof(double), (xdrproc_t) rh_xdr_double) &&
		 xdr_vector(&xdrs, (char *) I, (u_int) L->Ndata, sizeof(double), (xdrproc_t) rh_xdr_double) && xdr_int(&xdrs, &Nwave) && Nwave >= 0;
	if (ok && Nwave > 0) {
		wave = (int *) mallocOrAbort((size_t) Nwave * sizeof(int));
		chi  = (double *) mallocOrAbort((size_t) Nwave * Nspace * sizeof(double));
		S    = (double *) mallocOrAbort((size_t) Nwave * Nspace * sizeof(double));
	}
	for (n = 0; ok && n < Nwave; n++) {
		ok = xdr_int(&xdrs, &la) && xdr_vector(&xdrs, (char *) (chi + (size_t) n * Nspace), (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double) &&
			 xdr_vector(&xdrs, (char *) (S + (size_t) n * Nspace), (u_int) Nspace, sizeof(double), (xdrproc_t) rh_xdr_double);
		wave[n] = la;
	}
	if (ok && L->pol) {
		Q  = (double *) mallocOrAbort(L->Ndata * sizeof(double));
		U  = (double *) mallocOrAbort(L->Ndata * sizeof(double));
		V  = (double *) mallocOrAbort(L->Ndata * sizeof(double));
		ok = xdr_vector(&xdrs, (char *) Q, (u_int) L->Ndata, sizeof(double), (xdrproc_t) rh_xdr_double) &&
			 xdr_vector(&xdrs, (char *) U, (u_int) L->Ndata, sizeof(double), (xdrproc_t) rh_xdr_double) &&
			 xdr_vector(&xdrs, (char *) V, (u_int) L->Ndata, sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	xdr_destroy(&xdrs);
	fclose(fp);
	if (!ok) {
		status = Fail(rh, RH_E_DATA, "rh --to-state", "Cannot read the ray file %s again (it changed while it was converted?)", file);
	} else {
		headerDirection(gp, head, &ray);
		rayDeriveCosines(gp->topology, &ray); /* (the check made it a direction) */
		mu[0]  = ray.mux;
		mu[1]  = ray.muy;
		mu[2]  = ray.muz;
		status = rhRaysH5AddData(rh, file, mu, I, Q, U, V, Nwave, wave, chi, S);
	}
	free(I);
	free(Q);
	free(U);
	free(V);
	free(wave);
	free(chi);
	free(S);
	return status;
}

rh_status rhToRaysWrite(RHState *rh, const GeometryProgram *gp, ToState *ts, H5Pending *h5set)
{
	InputData *in = &rh->options->input;
	RayLayout  L;
	char       path[OUTPUT_PATH_LENGTH];
	rh_status  status;
	int        n;

	if (ts->Nrays == 0) return RH_OK;
	rayLayout(rh, gp, &L);
	snprintf(in->raysFile, sizeof in->raysFile, "%s", rh->commandline.toRaysFile);
	RH_TRY(rhRaysH5Begin(rh));
	rh->options->raysH5Open = FALSE; /* (published with the other files of the conversion, not by rhRaysH5End) */
	RH_TRY(rhOutputPath(rh, "rh --to-state", in->raysFile, path, sizeof path));
	h5PendingAdd(h5set, path);
	for (n = 0; n < ts->Nrays; n++) {
		status = readAndAdd(rh, gp, ts->rayName[n], &L);
		if (status != RH_OK) return status; /* (the caller discards the files of the set) */
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhToRaysWrite ---------- */
