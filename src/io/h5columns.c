/* ------- file: -------------------------- h5columns.c ----------------

	   columns.h5 of the geometry "columns" (h5columns.h, Q-89).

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
#include "state.h"
#include "h5out.h"
#include "h5writers.h"
#include "h5columns.h"

#define RADIANCE "W m^-2 Hz^-1 sr^-1"

struct ColumnsFile {
	H5Out        *out;
	char          path[OUTPUT_PATH_LENGTH];
	int           nx, ny;
	size_t        nvalues; /* Nspect * Nrays */
	H5OutRecords *I, *Q, *U, *V;
	H5OutRecords *status, *code, *niter, *previous, *change, *seconds, *message;
};

static void closeRecords(ColumnsFile *f);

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
	f->change   = h5outRecords(f->out, "columns/last_change", "x,y", 2, H5OUT_REC_F64, 0, "1", "largest relative change of the populations in the last iteration");
	f->seconds  = h5outRecords(f->out, "columns/seconds", "x,y", 2, H5OUT_REC_F64, 0, "s", "wall time of the column");
	f->message  = h5outRecords(f->out, "columns/message", "x,y,strlen_" STRINGIFY(COLUMN_MESSAGE_WIDTH), 2, H5OUT_REC_STR, 0, "", "message of a failed or stopped column");

	/* --- The root attributes -- ---------------------------------------- */

	h5outAttrString(f->out, "", "cube", cubeName);
	h5outAttrI32(f->out, "", "snapshot", cube->snapshot);
	h5outAttrI32(f->out, "", "snapshot_number", cube->snapshotNumber);
	h5outAttrI32(f->out, "", "nx_cube", cube->nx);
	h5outAttrI32(f->out, "", "ny_cube", cube->ny);
	h5outAttrString(f->out, "", "precision", co->singlePrecision ? "single" : "double");
	h5outAttrF64(f->out, "", "gravity_log10_cgs", co->gravity);
	h5WriteProvenance(rh, f->out);
	h5outFlush(f->out);
	if (h5outFailed(f->out)) {
		closeRecords(f);
		status = h5outAbort(rh, routineName, f->out, RH_E_DATA);
		free(f);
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
	}
	h5outRecordWrite(f->status, record, &rec->status);
	h5outRecordWrite(f->code, record, &rec->errorCode);
	h5outRecordWrite(f->niter, record, &rec->niter);
	h5outRecordWrite(f->previous, record, &rec->previous);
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
	f->I = f->Q = f->U = f->V = f->status = f->code = f->niter = f->previous = f->change = f->seconds = f->message = NULL;
}

rh_status columnsFileClose(RHState *rh, ColumnsFile *f, bool_t complete)
{
	const char routineName[] = "columnsFileClose";
	rh_status  status;

	h5outAttrBool(f->out, "", "complete", complete);
	closeRecords(f);
	status = h5outClose(rh, routineName, f->out);
	if (status == RH_OK) status = h5outPublish(rh, routineName, f->path);
	free(f);
	return status;
}

void columnsFileDiscard(ColumnsFile *f)
{
	if (f == NULL) return;
	closeRecords(f);
	h5outDiscard(f->out);
	free(f);
}
/* ------- end ---------------------------- columnsFileClose ------- */
