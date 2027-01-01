/* ------- file: -------------------------- h5columns.c ----------------

	   columns.h5 of the geometry "columns" (h5columns.h, Q-89).

	   --------------------------                      ----------RH-- */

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
#include "state.h"
#include "h5out.h"
#include "h5writers.h"
#include "h5columns.h"

/* Modification time of a file in ns; the member of struct stat is
   st_mtimespec on macOS and st_mtim elsewhere (as in plane1d/twosolves.c). */
static long long mtimeNs(const struct stat *st)
{
#if defined(__APPLE__)
	return st->st_mtimespec.tv_sec * 1000000000LL + st->st_mtimespec.tv_nsec;
#else
	return st->st_mtim.tv_sec * 1000000000LL + st->st_mtim.tv_nsec;
#endif
}

#define RADIANCE "W m^-2 Hz^-1 sr^-1"

struct ColumnsFile {
	H5Out        *out;
	char          path[OUTPUT_PATH_LENGTH];
	int           nx, ny;
	size_t        nvalues; /* Nspect * Nrays */
	H5OutRecords *I, *Q, *U, *V;
	H5OutRecords *status, *code, *niter, *previous, *change, *seconds, *message, *pass;
	/* the depth cut (Q-171): only when configured; nanGrid: a record of NaN of nmax values for a column that has no grid */
	H5OutRecords *cutIndex, *ndep, *height, *tau;
	int           nmax;
	double       *nanGrid;
	/* a re-run (columnsFileReopen) */
	bool_t  rerun, madeCopy, wrote;
	int     passNumber;
	int    *state; /* the status of every column as the file has it (nx * ny) */
	double *nan;   /* a spectrum of NaN: what a column of a re-run that has none gets (nvalues) */
};

static void closeRecords(ColumnsFile *f);

static void freeFile(ColumnsFile *f)
{
	free(f->state);
	free(f->nan);
	free(f->nanGrid);
	free(f);
}

/* ------- begin -------------------------- gridRecords ------------ */

/* The records of the depth grid of each column, when a depth cut is configured (Q-171): made (a first run) or opened
   (a re-run, whose file has them: the configuration is compared with the file's). nz: the depth points of the cube */

static rh_status gridRecords(RHState *rh, ColumnsFile *f, int nz, bool_t create)
{
	static const char *const dimsX = "x,y", *const dimsZ = "x,y,depth";

	if (!isfinite(rh->options->input.depthCutTmax) && !rh->options->input.depthRefine) return RH_OK;
	nz      = columnsFileDepthMax(&rh->options->input, nz);
	f->nmax = nz;
	RH_TRY(RH_MALLOC(rh, f->nanGrid, (size_t) nz));
	for (int k = 0; k < nz; k++) f->nanGrid[k] = (double) NAN;
	if (create) {
		h5outDim(f->out, "depth", (size_t) nz);
		f->cutIndex = h5outRecords(f->out, "columns/depth_cut", dimsX, 2, H5OUT_REC_I32, -1, "1",
								   "index, in the depth points of the cube, of the first point kept by atmosphere.depth_cut.t_max (-1: none)");
		f->ndep     = h5outRecords(f->out, "columns/ndep", dimsX, 2, H5OUT_REC_I32, -1, "1", "number of depth points of the column that was solved (-1: none)");
		f->height   = h5outRecords(f->out, "atmos/height", dimsZ, 2, H5OUT_REC_F64, 0, "m", "height of the depth points of the column that was solved (NaN after the last)");
		f->tau      = h5outRecords(f->out, "atmos/tau500", dimsZ, 2, H5OUT_REC_F64, 0, "1", "optical depth at 500 nm (the reference wavelength) of the column that was solved (NaN after the last)");
	} else {
		f->cutIndex = h5outRecordsOpen(f->out, "columns/depth_cut", 2, H5OUT_REC_I32);
		f->ndep     = h5outRecordsOpen(f->out, "columns/ndep", 2, H5OUT_REC_I32);
		f->height   = h5outRecordsOpen(f->out, "atmos/height", 2, H5OUT_REC_F64);
		f->tau      = h5outRecordsOpen(f->out, "atmos/tau500", 2, H5OUT_REC_F64);
	}
	return RH_OK;
}
/* ------- end ---------------------------- gridRecords ------------ */

/* ------- begin -------------------------- columnsFileOpen -------- */

rh_status columnsFileOpen(RHState *rh, const char *path, const CubeInfo *cube, const char *cubeName, const double *x, const double *y,
						  const ColumnsOptions *co, bool_t polarized, ColumnsFile **result)
{
	const char      routineName[] = "columnsFileOpen";
	ColumnsFile    *f;
	const Spectrum *sp    = &rh->model->spectrum;
	H5OutRecKind    fkind = co->singlePrecision ? H5OUT_REC_F32 : H5OUT_REC_F64;
	int             nx = cube->nxSel, ny = cube->nySel, k;
	int            *index = NULL;
	double         *air   = NULL;
	rh_status       status;

	*result = NULL;
	if ((status = RH_CALLOC(rh, f, 1)) != RH_OK) return status;
	if ((status = RH_MALLOC(rh, index, (nx > ny) ? nx : ny)) != RH_OK || (sp->vacuum_to_air && (status = RH_MALLOC(rh, air, sp->Nspect)) != RH_OK)) {
		free(index);
		free(f);
		return status;
	}
	snprintf(f->path, sizeof f->path, "%s", path);
	f->nx      = nx;
	f->ny      = ny;
	f->nvalues = (size_t) sp->Nspect * (size_t) rh->model->rays.Nrays;
	if ((status = h5outOpen(rh, routineName, path, "columns", "columns", &f->out)) != RH_OK) {
		free(index);
		free(air);
		free(f);
		return status;
	}

	/* --- The dimensions: x and y (the cube's coordinates when it has them), the wavelengths, the rays -- */

	if (x != NULL)
		h5outCoord(f->out, "x", (size_t) nx, x, "m", "x coordinate of the columns");
	else
		h5outDim(f->out, "x", (size_t) nx);
	if (y != NULL)
		h5outCoord(f->out, "y", (size_t) ny, y, "m", "y coordinate of the columns");
	else
		h5outDim(f->out, "y", (size_t) ny);
	h5Lambda(rh, f->out);
	if (sp->vacuum_to_air) {
		vacuum_to_air(sp->Nspect, sp->lambda, air);
		h5outF64(f->out, "lambda_air", "lambda", air, "nm", "wavelength in air");
		free(air);
	}
	h5outDim(f->out, "ray", (size_t) rh->model->rays.Nrays);
	h5outDim(f->out, "strlen_" STRINGIFY(COLUMN_MESSAGE_WIDTH), COLUMN_MESSAGE_WIDTH);
	h5outF64(f->out, "rays/mu_z", "ray", rh->model->rays.muz, "1", "direction cosine along z (towards the observer)");
	h5outF64(f->out, "rays/wmu", "ray", rh->model->rays.wmu, "1", "angle quadrature weight");

	for (k = 0; k < nx; k++) index[k] = cube->xStart + k * cube->xStep;
	h5outI32(f->out, "x_index", "x", index, "1", "index of the column in the x dimension of the cube");
	for (k = 0; k < ny; k++) index[k] = cube->yStart + k * cube->yStep;
	h5outI32(f->out, "y_index", "y", index, "1", "index of the column in the y dimension of the cube");
	free(index);

	/* --- The spectra, one chunk per column, NaN until written -- ----- */

	f->I = h5outRecords(f->out, "I", "x,y,lambda,ray", 2, fkind, 0, RADIANCE, "emergent intensity");
	if (polarized) {
		f->Q = h5outRecords(f->out, "Q", "x,y,lambda,ray", 2, fkind, 0, RADIANCE, "Stokes Q");
		f->U = h5outRecords(f->out, "U", "x,y,lambda,ray", 2, fkind, 0, RADIANCE, "Stokes U");
		f->V = h5outRecords(f->out, "V", "x,y,lambda,ray", 2, fkind, 0, RADIANCE, "Stokes V");
	}

	/* --- What became of each column -- ------------------------------- */

	f->status   = h5outRecords(f->out, "columns/status", "x,y", 2, H5OUT_REC_I32, COLUMN_NOT_RUN, "1",
							   "0 not run, 1 converged, 2 iteration limit, 3 failed, 4 stopped");
	f->code     = h5outRecords(f->out, "columns/error_code", "x,y", 2, H5OUT_REC_I32, 0, "1", "rh_status of a failed column (0: none)");
	f->niter    = h5outRecords(f->out, "columns/niter", "x,y", 2, H5OUT_REC_I32, -1, "1", "iterations of the solve (-1: none)");
	f->previous = h5outRecords(f->out, "columns/previous", "x,y", 2, H5OUT_REC_I32, -1, "1",
							   "position (x * ny + y, in the selection) of the column that this one was warm started from (-1: cold start)");
	f->pass     = h5outRecords(f->out, "columns/pass", "x,y", 2, H5OUT_REC_I32, -1, "1",
							   "pass in which the column was last solved: 0 the first run, n the n-th re-run (-1: never)");
	f->change   = h5outRecords(f->out, "columns/last_change", "x,y", 2, H5OUT_REC_F64, 0, "1", "largest relative change of the populations in the last iteration");
	f->seconds  = h5outRecords(f->out, "columns/seconds", "x,y", 2, H5OUT_REC_F64, 0, "s", "wall time of the column");
	f->message  = h5outRecords(f->out, "columns/message", "x,y,strlen_" STRINGIFY(COLUMN_MESSAGE_WIDTH), 2, H5OUT_REC_STR, 0, "", "message of a failed or stopped column");

	if ((status = gridRecords(rh, f, cube->nz, TRUE)) != RH_OK) {
		closeRecords(f);
		h5outDiscard(f->out);
		freeFile(f);
		free(index);
		free(air);
		return status;
	}

	/* --- The root attributes -- ---------------------------------------- */

	h5outAttrString(f->out, "", "cube", cubeName);
	h5outAttrI32(f->out, "", "snapshot", cube->snapshot);
	h5outAttrI32(f->out, "", "snapshot_number", cube->snapshotNumber);
	h5outAttrI32(f->out, "", "nx_cube", cube->nx);
	h5outAttrI32(f->out, "", "ny_cube", cube->ny);
	h5outAttrString(f->out, "", "precision", co->singlePrecision ? "single" : "double");
	h5outAttrF64(f->out, "", "gravity_log10_cgs", co->gravity);
	h5outAttrI32(f->out, "", "reruns", 0);
	h5WriteProvenance(rh, f->out);
	h5outFlush(f->out);
	if (h5outFailed(f->out)) {
		closeRecords(f);
		status = h5outAbort(rh, routineName, f->out, RH_E_DATA);
		freeFile(f);
		return status;
	}
	*result = f;
	return RH_OK;
}
/* ------- end ---------------------------- columnsFileOpen -------- */

/* ------- begin -------------------------- columnsFileColumn ------ */

void columnsFileColumn(ColumnsFile *f, int cx, int cy, const ColumnRecord *rec, const double *I, const double *Q, const double *U, const double *V)
{
	size_t record = (size_t) cx * (size_t) f->ny + (size_t) cy;
	char   text[COLUMN_MESSAGE_WIDTH];

	if (I != NULL) {
		h5outRecordWrite(f->I, record, I);
		if (f->Q != NULL && Q != NULL) h5outRecordWrite(f->Q, record, Q);
		if (f->U != NULL && U != NULL) h5outRecordWrite(f->U, record, U);
		if (f->V != NULL && V != NULL) h5outRecordWrite(f->V, record, V);
	} else if (f->rerun) {
		/* (a column that has no spectrum now does not keep the one of the last pass) */
		h5outRecordWrite(f->I, record, f->nan);
		if (f->Q != NULL) h5outRecordWrite(f->Q, record, f->nan);
		if (f->U != NULL) h5outRecordWrite(f->U, record, f->nan);
		if (f->V != NULL) h5outRecordWrite(f->V, record, f->nan);
	}
	if (f->state != NULL) f->state[record] = rec->status;
	f->wrote = TRUE;
	if (f->cutIndex != NULL) {
		h5outRecordWrite(f->cutIndex, record, &rec->depthCut);
		h5outRecordWrite(f->ndep, record, &rec->ndep);
		h5outRecordWrite(f->height, record, (rec->height != NULL) ? rec->height : f->nanGrid);
		h5outRecordWrite(f->tau, record, (rec->tau500 != NULL) ? rec->tau500 : f->nanGrid);
	}
	h5outRecordWrite(f->status, record, &rec->status);
	h5outRecordWrite(f->code, record, &rec->errorCode);
	h5outRecordWrite(f->niter, record, &rec->niter);
	h5outRecordWrite(f->previous, record, &rec->previous);
	h5outRecordWrite(f->pass, record, &rec->pass);
	h5outRecordWrite(f->change, record, &rec->lastChange);
	h5outRecordWrite(f->seconds, record, &rec->seconds);
	memset(text, 0, sizeof text);
	snprintf(text, sizeof text, "%s", rec->message);
	h5outRecordWrite(f->message, record, text);
	h5outFlush(f->out);
}

bool_t columnsFileFailed(const ColumnsFile *f)
{
	return h5outFailed(f->out);
}
/* ------- end ---------------------------- columnsFileColumn ------ */

/* ------- begin -------------------------- columnsFileClose ------- */

static void closeRecords(ColumnsFile *f)
{
	h5outRecordsClose(f->I);
	h5outRecordsClose(f->Q);
	h5outRecordsClose(f->U);
	h5outRecordsClose(f->V);
	h5outRecordsClose(f->status);
	h5outRecordsClose(f->code);
	h5outRecordsClose(f->niter);
	h5outRecordsClose(f->previous);
	h5outRecordsClose(f->change);
	h5outRecordsClose(f->seconds);
	h5outRecordsClose(f->message);
	h5outRecordsClose(f->pass);
	h5outRecordsClose(f->cutIndex);
	h5outRecordsClose(f->ndep);
	h5outRecordsClose(f->height);
	h5outRecordsClose(f->tau);
	f->cutIndex = f->ndep = f->height = f->tau = NULL;
	f->pass                                    = NULL;
	f->I = f->Q = f->U = f->V = f->status = f->code = f->niter = f->previous = f->change = f->seconds = f->message = NULL;
}

rh_status columnsFileClose(RHState *rh, ColumnsFile *f, bool_t complete)
{
	const char routineName[] = "columnsFileClose";
	rh_status  status;

	if (f->rerun && !f->wrote && f->madeCopy) { /* (nothing was solved: the published file stays as it is) */
		columnsFileDiscard(f);
		return RH_OK;
	}
	h5outAttrBool(f->out, "", "complete", complete);
	if (f->rerun && f->wrote) {
		h5outAttrI32(f->out, "", "reruns", f->passNumber);
		h5SegmentsWrite(rh, f->out); /* one row for each process that worked on the file */
	}
	closeRecords(f);
	status = h5outClose(rh, routineName, f->out);
	if (status == RH_OK) status = h5outPublish(rh, routineName, f->path);
	freeFile(f);
	return status;
}

void columnsFileDiscard(ColumnsFile *f)
{
	if (f == NULL) return;
	closeRecords(f);
	h5outDiscard(f->out);
	freeFile(f);
}
/* ------- end ---------------------------- columnsFileClose ------- */

/* ------- begin -------------------------- columnsFileReopen ------ */

/* The keys of the configuration that may differ between a run and its re-run (a key, or a prefix that ends in a dot): the ones that
   decide how the solver gets to its answer and when it stops, and not what the model is. Iteration limits and counts, the Ng
   acceleration, Anderson and Newton-Krylov keys, the solver method and its row to eliminate, the PRD iteration keys, the
   number of threads (and the stop file), and what the columns geometry does for the run: the warm start (ignored in a re-run),
   the failure limit, and `rerun` itself. Not in it, on purpose: the background scattering keys (they make the background of
   the model; background.scattering.iter_limit is derived from solver.iter_limit unless it is set, so a changed
   solver.iter_limit is refused with a message that says to set it), and everything else. */
static const char *const rerunSolverKeys[] = {"run.threads",
											  "run.stop_file",
											  "columns.warm_start",
											  "columns.max_failures",
											  "columns.rerun",
											  "solver.method",
											  "solver.n_max_iter",
											  "solver.iter_limit",
											  "solver.error_limit",
											  "solver.i_sum",
											  "solver.anderson.",
											  "solver.newton.",
											  "solver.ng.",
											  "prd.n_max_iter",
											  "prd.damping",
											  NULL};

static bool_t copyFile(const char *from, const char *to)
{
	FILE  *in = fopen(from, "rb"), *out;
	char  *buf;
	size_t n;
	bool_t ok = TRUE;

	if (in == NULL) return FALSE;
	if ((out = fopen(to, "wb")) == NULL) {
		fclose(in);
		return FALSE;
	}
	if ((buf = (char *) malloc(1 << 20)) == NULL) {
		fclose(in);
		fclose(out);
		remove(to);
		return FALSE;
	}
	while ((n = fread(buf, 1, 1 << 20, in)) > 0)
		if (fwrite(buf, 1, n, out) != n) {
			ok = FALSE;
			break;
		}
	ok = ok && !ferror(in);
	free(buf);
	fclose(in);
	if (fclose(out) != 0) ok = FALSE;
	if (!ok) remove(to);
	return ok;
}

/* the file is not usable for this run: close it (a copy is removed, a .tmp that was there is kept) and say why */
static rh_status refuse(RHState *rh, ColumnsFile *f, const char *detail)
{
	const char routineName[] = "columnsFileReopen";
	char       path[OUTPUT_PATH_LENGTH];
	rh_status  status;

	snprintf(path, sizeof path, "%s", f->path);
	closeRecords(f);
	if (f->madeCopy) {
		h5outDiscard(f->out);
		status = RH_OK;
	} else {
		status = h5outClose(rh, routineName, f->out);
	}
	freeFile(f);
	if (status != RH_OK) return status;
	return Fail(rh, RH_E_INPUT, routineName,
				"columns.rerun = true: the columns file %s cannot be re-run by this run: %s. A re-run needs the same cube, selection, snapshot, precision, "
				"polarization, wavelengths and configuration as the first run; only the solver keys (iteration limits, Ng and the like, threads) may differ",
				path, detail);
}

/* the datasets of the file of a re-run, as they are (the grid records with a depth cut) */

static rh_status openRecords(RHState *rh, ColumnsFile *f, int nz, bool_t polarized, H5OutRecKind fkind)
{
	f->I = h5outRecordsOpen(f->out, "I", 2, fkind);
	if (polarized) {
		f->Q = h5outRecordsOpen(f->out, "Q", 2, fkind);
		f->U = h5outRecordsOpen(f->out, "U", 2, fkind);
		f->V = h5outRecordsOpen(f->out, "V", 2, fkind);
	}
	f->status   = h5outRecordsOpen(f->out, "columns/status", 2, H5OUT_REC_I32);
	f->code     = h5outRecordsOpen(f->out, "columns/error_code", 2, H5OUT_REC_I32);
	f->niter    = h5outRecordsOpen(f->out, "columns/niter", 2, H5OUT_REC_I32);
	f->previous = h5outRecordsOpen(f->out, "columns/previous", 2, H5OUT_REC_I32);
	f->pass     = h5outRecordsOpen(f->out, "columns/pass", 2, H5OUT_REC_I32);
	f->change   = h5outRecordsOpen(f->out, "columns/last_change", 2, H5OUT_REC_F64);
	f->seconds  = h5outRecordsOpen(f->out, "columns/seconds", 2, H5OUT_REC_F64);
	f->message  = h5outRecordsOpen(f->out, "columns/message", 2, H5OUT_REC_STR);
	return gridRecords(rh, f, nz, FALSE);
}

rh_status columnsFileReopen(RHState *rh, const char *path, const CubeInfo *cube, const ColumnsOptions *co, bool_t polarized, ColumnsFile **result)
{
	const char      routineName[] = "columnsFileReopen";
	ColumnsFile    *f;
	const Spectrum *sp   = &rh->model->spectrum;
	const Rays     *rays = &rh->model->rays;
	char            tmp[OUTPUT_PATH_LENGTH + 8], detail[1536], *text;
	struct stat     pubSt, tmpSt;
	bool_t          havePub, haveTmp, useTmp;
	int             nx = cube->nxSel, ny = cube->nySel, k, value, reruns;
	int            *index = NULL;
	double         *buf   = NULL;
	long            n;
	H5OutRecKind    fkind = co->singlePrecision ? H5OUT_REC_F32 : H5OUT_REC_F64;
	rh_status       status;

	*result = NULL;
	snprintf(tmp, sizeof tmp, "%s.tmp", path);
	havePub = (stat(path, &pubSt) == 0);
	haveTmp = (stat(tmp, &tmpSt) == 0);
	if (!havePub && !haveTmp)
		return Fail(rh, RH_E_INPUT, routineName,
					"columns.rerun = true, but there is no columns file to re-run: neither %s nor %s exists (run once without columns.rerun first)", path, tmp);
	useTmp = haveTmp && (!havePub || mtimeNs(&tmpSt) > mtimeNs(&pubSt));
	if ((status = RH_CALLOC(rh, f, 1)) != RH_OK) return status;
	snprintf(f->path, sizeof f->path, "%s", path);
	f->nx      = nx;
	f->ny      = ny;
	f->nvalues = (size_t) sp->Nspect * (size_t) rays->Nrays;
	f->rerun   = TRUE;
	if (useTmp) {
		Message(rh, "\n -- columns: %s is newer than %s: resuming the run that left it\n", tmp, havePub ? path : "(a missing file)");
	} else {
		if (haveTmp) Message(rh, "\n -- columns: %s is older than %s: it is replaced by a copy of it\n", tmp, path);
		if (!copyFile(path, tmp)) {
			free(f);
			return Fail(rh, RH_E_DATA, routineName, "Unable to copy the columns file %s to %s to re-run it there", path, tmp);
		}
		f->madeCopy = TRUE;
	}
	if ((status = h5outAppend(rh, routineName, path, &f->out)) != RH_OK) {
		if (f->madeCopy) h5outRemoveTmp(path);
		free(f);
		return status;
	}
	if ((status = RH_MALLOC(rh, f->state, (size_t) nx * (size_t) ny)) != RH_OK) goto failed;
	if ((status = RH_MALLOC(rh, f->nan, f->nvalues)) != RH_OK) goto failed;
	if ((status = RH_MALLOC(rh, index, (nx > ny) ? nx : ny)) != RH_OK) goto failed;
	if ((status = RH_MALLOC(rh, buf, f->nvalues)) != RH_OK) goto failed;
	for (size_t i = 0; i < f->nvalues; i++) f->nan[i] = (double) NAN;

	/* --- The checks, in the order of the message: the cube, the selection and snapshot, precision, polarization, the spectrum,
		   the rest -- ----------------------------------------------------- */

	if (h5outCount(f->out, "columns/pass") < 0 || !h5outReadAttrI32(f->out, "", "reruns", &reruns)) {
		status = refuse(rh, f, "it has no record of the pass in which each column was solved (columns/pass, the attribute reruns): it was written by a version without re-runs");
		f      = NULL;
		goto cleanup;
	}
	if (h5ProvenanceDiffers(rh, f->out, rerunSolverKeys, H5PROV_ATMOSPHERE, detail, sizeof detail)) goto differs;
	if (!h5outReadAttrI32(f->out, "", "nx_cube", &value) || value != cube->nx || !h5outReadAttrI32(f->out, "", "ny_cube", &value) || value != cube->ny) {
		snprintf(detail, sizeof detail, "the size of the cube in x and y differs");
		goto differs;
	}
	if (!h5outReadAttrI32(f->out, "", "snapshot", &value) || value != cube->snapshot) {
		snprintf(detail, sizeof detail, "the snapshot differs: the file has %d, this run has %d", value, cube->snapshot);
		goto differs;
	}
	if (!h5outReadAttrI32(f->out, "", "snapshot_number", &value) || value != cube->snapshotNumber) {
		snprintf(detail, sizeof detail, "the snapshot number of the cube differs: the file has %d, this run has %d", value, cube->snapshotNumber);
		goto differs;
	}
	for (int axis = 0; axis < 2; axis++) {
		int         N = axis ? ny : nx, start = axis ? cube->yStart : cube->xStart, step = axis ? cube->yStep : cube->xStep;
		const char *name = axis ? "y_index" : "x_index";

		if ((n = h5outCount(f->out, name)) != N) {
			snprintf(detail, sizeof detail, "the selection differs: the file has %ld columns in %c, this run has %d", n, axis ? 'y' : 'x', N);
			goto differs;
		}
		if (!h5outReadI32(f->out, name, index, (size_t) N)) {
			snprintf(detail, sizeof detail, "the selection of %c cannot be read", axis ? 'y' : 'x');
			goto differs;
		}
		for (k = 0; k < N; k++)
			if (index[k] != start + k * step) {
				snprintf(detail, sizeof detail, "the selection differs: %s[%d] is %d in the file, %d in this run", name, k, index[k], start + k * step);
				goto differs;
			}
	}
	text = h5outReadAttrString(f->out, "", "precision");
	if (text == NULL || strcmp(text, co->singlePrecision ? "single" : "double") != 0) {
		snprintf(detail, sizeof detail, "the precision differs: the file has %s, this run has %s", text ? text : "(none)", co->singlePrecision ? "single" : "double");
		free(text);
		goto differs;
	}
	free(text);
	if (h5outExists(f->out, "Q") != polarized) {
		snprintf(detail, sizeof detail, "the polarization differs: the file has %s, this run has %s", polarized ? "no Stokes Q, U, V" : "Stokes Q, U, V",
				 polarized ? "Stokes Q, U, V" : "none");
		goto differs;
	}
	if ((n = h5outCount(f->out, "lambda")) != sp->Nspect) {
		snprintf(detail, sizeof detail, "the number of wavelengths differs: the file has %ld, this run has %d", n, sp->Nspect);
		goto differs;
	}
	if ((n = h5outCount(f->out, "rays/mu_z")) != rays->Nrays) {
		snprintf(detail, sizeof detail, "the number of rays differs: the file has %ld, this run has %d", n, rays->Nrays);
		goto differs;
	}
	for (int w = 0; w < 2; w++) {
		const double *now = w ? rays->wmu : rays->muz;

		if (!h5outReadF64(f->out, w ? "rays/wmu" : "rays/mu_z", buf, (size_t) rays->Nrays) || memcmp(buf, now, (size_t) rays->Nrays * sizeof(double)) != 0) {
			snprintf(detail, sizeof detail, "the rays differ (%s)", w ? "wmu" : "mu_z");
			goto differs;
		}
	}
	if (h5ProvenanceDiffers(rh, f->out, rerunSolverKeys, H5PROV_REST, detail, sizeof detail)) goto differs;

	/* --- Passed: the datasets, as they are --------------------------- */

	if ((status = openRecords(rh, f, cube->nz, polarized, fkind)) != RH_OK) goto failed;
	if (h5outFailed(f->out) || !h5outReadI32(f->out, "columns/status", f->state, (size_t) nx * (size_t) ny)) {
		status = refuse(rh, f, "its datasets are not those of a columns file, or its status of the columns cannot be read");
		f      = NULL;
		goto cleanup;
	}
	f->passNumber = reruns + 1;
	if (!h5SegmentsCarry(rh, f->out)) h5SegmentsBegin(rh, "fresh", 0); /* (a file without the table: its first process, not recorded) */
	h5SegmentsBegin(rh, "rerun", 0);
	free(index);
	free(buf);
	*result = f;
	return RH_OK;

differs:
	status = refuse(rh, f, detail);
	f      = NULL;
	goto cleanup;

failed:
	if (f->madeCopy)
		h5outDiscard(f->out);
	else if (h5outClose(rh, routineName, f->out) != RH_OK)
		ClearError(rh);
	freeFile(f);
cleanup:
	free(index);
	free(buf);
	return status;
}

int columnsFileStatus(const ColumnsFile *f, int cx, int cy)
{
	return f->state[(size_t) cx * (size_t) f->ny + (size_t) cy];
}

int columnsFilePass(const ColumnsFile *f)
{
	return f->passNumber;
}

bool_t columnsFileAllRun(const ColumnsFile *f)
{
	for (size_t i = 0; i < (size_t) f->nx * (size_t) f->ny; i++)
		if (f->state[i] == COLUMN_NOT_RUN || f->state[i] == COLUMN_STOPPED) return FALSE;
	return TRUE;
}

int columnsFileNotConverged(const ColumnsFile *f)
{
	int n = 0;

	for (size_t i = 0; i < (size_t) f->nx * (size_t) f->ny; i++) n += (f->state[i] != COLUMN_CONVERGED);
	return n;
}
/* ------- end ---------------------------- columnsFileReopen ------ */
