/* ------- file: -------------------------- h5out.h ------------------

	   The HDF5 output files of a TOML run (rh_io, Q-99): a small layer
	   over the HDF5 C API and its dimension scales (H5DS), with the
	   conventions of docs/OUTPUT.md. The files are netCDF-4 compatible:

		 - every dimension is a scale at the root of the file, a dataset
		   without values with the netCDF attribute NAME (h5outDim); the
		   datasets that use it have it attached. A dimension with
		   natural values (lambda, x, y, z, depth) is the coordinate
		   variable of that name at the root (h5outCoord);
		 - every dataset has the attributes units and long_name;
		 - a string array is a char array with the extra dimension
		   strlen_<n> (n the width);
		 - a dataset of length 0 is not written;
		 - nothing in the file depends on when it was written: no time
		   stamps (object times are off), the format bounds are fixed
		   (V110), so equal data gives equal bytes with one HDF5 version.

	   The file is written as <path>.tmp and renamed to <path> by
	   h5outPublish, when the writer (or the set of files it belongs to)
	   is complete; a failed write leaves no file. Failure is sticky: the
	   first failing HDF5 call is remembered with the object it was for,
	   the calls after it do nothing, and h5outClose (or h5outAbort)
	   returns it as one status. All calls are made on the thread of the
	   writer. The error printing of HDF5 is off between the open and the
	   close, and the handler the program had is put back.

	   Only calls whose signature is the same in HDF5 1.14 and 2.x are
	   used (docs/LIBRARY.md, Q-99).

	   --------------------------                      ----------RH-- */

#ifndef __H5OUT_H__
#define __H5OUT_H__

#include <stddef.h>

#include "rh.h"

typedef struct H5Out H5Out;

/* Open path.tmp for writing and write the root attributes: rh_file = kind
   ("result"), rh_schema, rh_version and geometry ("plane_1d", ...). */
RH_NODISCARD rh_status h5outOpen(RHState *rh, const char *who, const char *path, const char *kind, const char *geometry, H5Out **out);

/* Close the file and keep it as <path>.tmp, or, when a call has failed since
   h5outOpen (or the close does), remove it and return the failure (RH_E_DATA,
   naming the file and the call). Frees out. */
RH_NODISCARD rh_status h5outClose(RHState *rh, const char *who, H5Out *out);

/* A file written in several steps (the rays of rays.h5): h5outOpen as
   usual and h5outClose, h5outAppend to open <path>.tmp again and add to it
   (the dimensions of the file that are declared again are the ones in it,
   their lengths must agree; h5outClose again), and at the end h5outPublish
   renames <path>.tmp to <path> (the message has the reason) or
   h5outRemoveTmp removes it. */
RH_NODISCARD rh_status h5outAppend(RHState *rh, const char *who, const char *path, H5Out **out);
RH_NODISCARD rh_status h5outPublish(RHState *rh, const char *who, const char *path);
void                   h5outRemoveTmp(const char *path);

/* A writer that fails for a reason of its own (status): the file is removed
   and out freed. When an HDF5 call has failed the returned status is that
   failure (the call and the object), which is where it started. */
RH_NODISCARD rh_status h5outAbort(RHState *rh, const char *who, H5Out *out, rh_status status);

/* Close and remove the file, whatever its state (a writer that fails for
   a reason of its own). Frees out. */
void h5outDiscard(H5Out *out);

/* Whether a call has failed so far. */
bool_t h5outFailed(const H5Out *out);

/* A dimension of length n, a scale at the root; declared once (the same
   name again must have the same length). A dimension of length 0 is known
   but has no scale: the datasets that use it are not written. */
void h5outDim(H5Out *out, const char *name, size_t n);

/* A dimension of length n that has natural values (a wavelength, a
   coordinate): a scale at the root with the name of the dimension that
   holds the values (a netCDF coordinate variable, f8; xarray makes it a
   coordinate). Declared once, before anything uses the dimension. */
/* Returns whether the scale was made now (not declared before): what is to be
   attached to it once is attached when it is. */
bool_t h5outCoord(H5Out *out, const char *name, size_t n, const double *values, const char *units, const char *long_name);

/* A group (and the groups above it), path without a leading slash. */
void h5outGroup(H5Out *out, const char *path);

/* A dataset at path (groups made as needed). dims: the names of the
   dimensions, outermost first, separated by commas ("" for a scalar:
   an attribute is better); each has been declared by h5outDim, and the
   product of their lengths is the number of values. data is in C order.
   Nothing is written for a length of 0 or a NULL pointer. */
void h5outF64(H5Out *out, const char *path, const char *dims, const double *data, const char *units, const char *long_name);
void h5outI32(H5Out *out, const char *path, const char *dims, const int *data, const char *units, const char *long_name);

/* A dataset of f8 that is written record by record: made here at its
   full size, a record being the values of the last dimensions (dims) that
   follow the first nlead; written by h5outStreamWrite (the number of
   the record counts over the leading dimensions in C order, so that
   an index over them all is the record's) and completed by
   h5outStreamClose. Nothing is held in memory. NULL when nothing is to be
   written (a dimension of length 0, a failure): the other two accept it. */
typedef struct H5OutStream H5OutStream;
H5OutStream               *h5outF64Stream(H5Out *out, const char *path, const char *dims, int nlead, const char *units, const char *long_name);
void                       h5outStreamWrite(H5OutStream *s, size_t record, const double *data);
void                       h5outStreamClose(H5OutStream *s);

/* A dataset that is written a record at a time, in any order, and read at any time (the columns file, Q-89):
   made here at its full size and filled with fill (NaN for the floats; the integers' own value; a string of
   zero bytes), so that a record that was not written reads as the fill. A record is the values of the last
   dimensions of dims that follow the first nlead (nlead = the number of dimensions: one value), numbered over
   the leading dimensions in C order. Chunked by record, except a dataset of one value per record, which is
   contiguous. The values are given as double (the float kinds; the file holds f4 or f8), int (I32) or characters
   (STR: the last dimension of dims is strlen_<n>, declared with h5outDim; one record is n chars). NULL from h5outRecords when nothing is to be written (a dimension of length 0, a failure); the
   other two accept it. h5outFlush: everything written so far is in the file (H5Fflush), so that a run that is
   killed leaves a file that can be read. */
typedef enum { H5OUT_REC_F64,
			   H5OUT_REC_F32,
			   H5OUT_REC_I32,
			   H5OUT_REC_STR } H5OutRecKind;
typedef struct H5OutRecords H5OutRecords;
H5OutRecords               *h5outRecords(H5Out *out, const char *path, const char *dims, int nlead, H5OutRecKind kind, int fillInt, const char *units,
										 const char *long_name);
void                        h5outRecordWrite(H5OutRecords *s, size_t record, const void *data);
void                        h5outRecordsClose(H5OutRecords *s);
void                        h5outFlush(H5Out *out);

/* An existing dataset (of a file opened by h5outAppend), written by h5outRecordWrite as one made by h5outRecords: its shape is the
   file's, nlead and kind are as there. NULL, with a failure, when it is not there or its shape is not that. */
H5OutRecords *h5outRecordsOpen(H5Out *out, const char *path, int nlead, H5OutRecKind kind);

/* Reading a file opened by h5outAppend. An object that is not there answers FALSE, -1 or NULL: not a failure of the file. h5outCount:
   the number of values of a dataset. h5outRead*: the whole dataset, when it has n values. h5outReadAttrString: a fixed-length string
   attribute, in memory from malloc (the caller frees it). */
bool_t h5outExists(H5Out *out, const char *path);
long   h5outCount(H5Out *out, const char *path);
bool_t h5outReadF64(H5Out *out, const char *path, double *buf, size_t n);
bool_t h5outReadI32(H5Out *out, const char *path, int *buf, size_t n);
bool_t h5outReadAttrI32(H5Out *out, const char *path, const char *name, int *value);
char  *h5outReadAttrString(H5Out *out, const char *path, const char *name);

/* A dataset of bytes (u1): the opaque blob of a checkpoint (Q-113), and its reading. */
void   h5outU8(H5Out *out, const char *path, const char *dims, const unsigned char *data, const char *units, const char *long_name);
bool_t h5outReadU8(H5Out *out, const char *path, unsigned char *buf, size_t n);

/* A published file opened to be read (not a .tmp): the objects are read with h5outExists, h5outCount, h5outRead*
   and h5outReadAttr*; h5outCloseRead closes it and removes nothing. RH_E_DATA when it cannot be opened as HDF5. */
RH_NODISCARD rh_status h5outOpenRead(RHState *rh, const char *who, const char *path, H5Out **out);
void                   h5outCloseRead(H5Out *out);

/* A string array: dims are the dimensions of the array, the width is
   the longest string and the dimension strlen_<width> is declared here;
   shorter strings are filled with zero bytes. n is the number of strings
   (the product of the dims). */
void h5outStrings(H5Out *out, const char *path, const char *dims, const char *const *str, size_t n, const char *long_name);

/* An attribute of the object at path ("" is the root; a group or a dataset). */
void h5outAttrString(H5Out *out, const char *path, const char *name, const char *value);
void h5outAttrF64(H5Out *out, const char *path, const char *name, double value);
void h5outAttrI32(H5Out *out, const char *path, const char *name, int value);
void h5outAttrBool(H5Out *out, const char *path, const char *name, bool_t value); /* int8, 0 or 1 */

#endif /* !__H5OUT_H__ */

/* ------- end ---------------------------- h5out.h ------------------ */
