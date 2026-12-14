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

#ifndef __H5COLUMNS_H__
#define __H5COLUMNS_H__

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
	double lastChange, seconds;
	char   message[COLUMN_MESSAGE_WIDTH]; /* of a failed or stopped column */
} ColumnRecord;

typedef struct ColumnsFile ColumnsFile;

/* Make path.tmp: the coordinates, the datasets and the provenance. rh: the state that built the model (the
   wavelengths, the rays, the options). x, y: the coordinates of the selection (NULL: the cube has none). polarized: Q, U and V
   are there. */
RH_NODISCARD rh_status columnsFileOpen(RHState *rh, const char *path, const CubeInfo *cube, const char *cubeName, const double *x, const double *y,
									   const ColumnsOptions *co, bool_t polarized, ColumnsFile **out);

/* The column at position cx, cy of the selection: its record, and its spectrum when it has one (I, Q, U, V:
   Nspect x Nrays doubles each; Q, U, V NULL without polarization), then the file is flushed. cube indices are the
   file's own x_index and y_index. A failure of the file is sticky: columnsFileFailed. */
void   columnsFileColumn(ColumnsFile *f, int cx, int cy, const ColumnRecord *rec, const double *I, const double *Q, const double *U, const double *V);
bool_t columnsFileFailed(const ColumnsFile *f);

/* Close the file and publish it (rename it to its name): complete says that every column of the selection was
   run (the root attribute `complete`). With a failure of the file, it is removed and the status says what failed. */
RH_NODISCARD rh_status columnsFileClose(RHState *rh, ColumnsFile *f, bool_t complete);

/* Close and remove the file (a run that fails for a reason of its own) */
void columnsFileDiscard(ColumnsFile *f);

#endif /* !__H5COLUMNS_H__ */

/* ------- end ---------------------------- h5columns.h ------------- */
