/* ------- file: -------------------------- h5columns.h ----------------

	   columns.h5, the file of the geometry "columns" (rh_io_write, Q-89;
	   the layout is docs/OUTPUT.md). The spectrum of every column of
	   the selection, I(x, y, lambda, ray) (and Q, U, V), and what became of
	   each column, written as the columns finish: the file is
	   <path>.tmp, flushed after every column (so that a run that is
	   killed leaves a file that can be read), and renamed by
	   columnsFileClose when the run ends or stops. A column that is not
	   written (failed, stopped, not run) reads as NaN. All calls are
	   made by one thread at a time (the caller holds a mutex: HDF5 is
	   not thread-safe here, part 2 of Q-89 runs the columns on several
	   threads), between the open and the close, with the state of the
	   model (the builder of the run).

	   --------------------------                      ----------RH-- */

#ifndef RH_H5COLUMNS_H
#define RH_H5COLUMNS_H

#include "rh.h"
#include "inputs.h"
#include "h5cube.h"

/* What became of a column: /columns/status */
enum { COLUMN_NOT_RUN   = 0,
	   COLUMN_CONVERGED = 1,
	   COLUMN_LIMIT     = 2,
	   COLUMN_FAILED    = 3,
	   COLUMN_STOPPED   = 4 };

#define COLUMN_MESSAGE_WIDTH 256
#define STRINGIFY_(x)        #x
#define STRINGIFY(x)         STRINGIFY_(x)

typedef struct {
	int    status;    /* COLUMN_* */
	int    errorCode; /* the rh_status of a failed column, else 0 */
	int    niter;
	int    previous; /* the position in the selection (cx * ny + cy) of the column it was warm started from, -1: cold */
	int    pass;     /* 0: solved in the first run; n: in the n-th re-run (/columns/pass) */
	double lastChange, seconds;
	char   message[COLUMN_MESSAGE_WIDTH]; /* of a failed or stopped column */

	/* --- The depth grid of the column, recorded only when a depth cut is configured (atmosphere.depth_cut.t_max,
		   Q-171; the file then has columns/depth_cut, columns/ndep, atmos/height and atmos/tau500): the index in the
		   cube's column of the first point kept (-1: the column was not cut, e.g. failed before), the points kept (-1),
		   and the height [m] and tau500 of the column that was set (nmax values each, NaN after the last point; NULL:
		   none: NaN) -- ------------------------------------------------------------------- */

	int           depthCut, ndep;
	const double *height, *tau500;
} ColumnRecord;

typedef struct ColumnsFile ColumnsFile;

/* The depth points that a column of the file can have (the length of the depth dimension of atmos/height and atmos/tau500): those of the cube, or
   with atmosphere.depth_refine.points (Q-172) more if that is more */
static inline int columnsFileDepthMax(const InputData *in, int nz)
{
	return (in->depthRefine && in->depthRefinePoints > nz) ? in->depthRefinePoints : nz;
}

/* Make path.tmp: the coordinates, the datasets and the provenance. rh: the state that built the model (the
   wavelengths, the rays, the options). x, y: the coordinates of the selection (NULL: the cube has none). polarized: Q, U and V
   are there. */
/* With atmosphere.depth_cut.t_max (rh->options->input.depthCutTmax finite) the file also has the grid records of
   ColumnRecord, atmos/height and atmos/tau500 as (x, y, depth) with the depth dimension the cube's nz. */
RH_NODISCARD rh_status columnsFileOpen(RHState *rh, const char *path, const CubeInfo *cube, const char *cubeName, const double *x, const double *y,
									   const ColumnsOptions *co, bool_t polarized, ColumnsFile **out);

/* Re-run (columns.rerun, Q-89 part 4): open the columns file of a previous run to solve its columns that did not converge, in
   place. The file is `path` (published), or `path.tmp` when that is newer than it (a run that was killed) or `path` is missing;
   neither: RH_E_INPUT. The work is done on a .tmp copy (a copy of the published file, or the newer .tmp itself), so that the
   published file is never damaged, and published by columnsFileClose. Before anything runs the provenance of the file is
   compared with this run's: the cube (path, size, hash), the selection, the snapshot, the precision, polarization, the
   wavelengths and the rays, the other input files, and the configuration without the solver keys (rerunSolverKeys in
   h5columns.c); a difference, or a file without these records, is RH_E_INPUT naming the first. The other calls of this header
   work on the file as on a first run's; columnsFileColumn writes the column in place (NaN spectrum when it has none). */
RH_NODISCARD rh_status columnsFileReopen(RHState *rh, const char *path, const CubeInfo *cube, const ColumnsOptions *co, bool_t polarized, ColumnsFile **out);

/* of a re-opened file: the status (COLUMN_*) the column had in the file, and the number of this pass (reruns of the file + 1) */
int columnsFileStatus(const ColumnsFile *f, int cx, int cy);
int columnsFilePass(const ColumnsFile *f);

/* whether no column of the file is not run or stopped (the root attribute `complete`), and how many are not converged */
bool_t columnsFileAllRun(const ColumnsFile *f);
int    columnsFileNotConverged(const ColumnsFile *f);

/* The column at position cx, cy of the selection: its record, and its spectrum when it has one (I, Q, U, V:
   Nspect x Nrays doubles each; Q, U, V NULL without polarization), then the file is flushed. cube indices are the
   file's own x_index and y_index. A failure of the file is sticky: columnsFileFailed. */
void   columnsFileColumn(ColumnsFile *f, int cx, int cy, const ColumnRecord *rec, const double *I, const double *Q, const double *U, const double *V);
bool_t columnsFileFailed(const ColumnsFile *f);

/* Close the file and publish it (rename it to its name; a re-run that wrote no column and worked on a copy removes the copy
   instead): complete says that every column of the selection was
   run (the root attribute `complete`). With a failure of the file, it is removed and the status says what failed. */
RH_NODISCARD rh_status columnsFileClose(RHState *rh, ColumnsFile *f, bool_t complete);

/* Close and remove the file (a run that fails for a reason of its own) */
void columnsFileDiscard(ColumnsFile *f);

#endif /* RH_H5COLUMNS_H */

/* ------- end ---------------------------- h5columns.h ------------- */
