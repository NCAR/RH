/* ------- file: -------------------------- h5in.h -------------------

	   Reading a state.h5 of an earlier run (rh_io, Q-100): the small
	   counterpart of h5out for the restarts. A file is opened read
	   only, checked to be a state file of a schema this program reads,
	   read from, and closed before the run writes anything (so that the
	   file a run restarts from may be the file it writes, B-36). Only
	   calls whose signature is the same in HDF5 1.14 and 2.x are used.

	   Every failure is RH_E_DATA, naming the file and the object. The
	   error printing of HDF5 is off while a file is open (and put back).

	   --------------------------                      ----------RH-- */

#ifndef __H5IN_H__
#define __H5IN_H__

#include <stddef.h>

#include "rh.h"

typedef struct H5In H5In;

/* Open path for reading and check the root attributes: rh_file is "state" and the
   major version of rh_schema is the one this program reads. */
RH_NODISCARD rh_status h5inOpen(RHState *rh, const char *who, const char *path, H5In **in);
void                   h5inClose(H5In *in);
const char            *h5inPath(const H5In *in);

/* Whether a group or a dataset exists at path (no leading slash) */
bool_t h5inHas(H5In *in, const char *path);

/* The names of the groups directly below group (no leading slash), in the
   order of the file (by name); *n is their number, the names are freed
   with h5inFreeNames. Datasets are not listed. */
RH_NODISCARD rh_status h5inGroups(RHState *rh, const char *who, H5In *in, const char *group, char ***names, int *n);
void                   h5inFreeNames(char **names, int n);

/* A string, integer or double attribute of the object at path ("" is the root);
   FALSE (and nothing in out) when it is not there. text: size bytes, always terminated. */
bool_t h5inAttrString(H5In *in, const char *path, const char *name, char *text, size_t size);
bool_t h5inAttrI32(H5In *in, const char *path, const char *name, int *value);
bool_t h5inAttrF64(H5In *in, const char *path, const char *name, double *value);

/* The dimensions of the dataset at path: rank and lengths (at most 8). FALSE when there is no such dataset. */
bool_t h5inDims(H5In *in, const char *path, int *rank, size_t dims[8]);

/* The values of the dataset at path, in C order, in memory as double (int):
   the number of values must be count, else RH_E_DATA naming the dataset
   ("what" is the quantity for the message). The caller frees *data. */
RH_NODISCARD rh_status h5inReadF64(RHState *rh, const char *who, H5In *in, const char *path, size_t count, double **data);
RH_NODISCARD rh_status h5inReadI32(RHState *rh, const char *who, H5In *in, const char *path, size_t count, int **data);

/* The same into a buffer of count doubles the caller has */
RH_NODISCARD rh_status h5inReadF64Into(RHState *rh, const char *who, H5In *in, const char *path, size_t count, double *buf);

/* The strings of a char array [n][width] (h5outStrings): n pointers, freed by h5inFreeNames */
RH_NODISCARD rh_status h5inReadStrings(RHState *rh, const char *who, H5In *in, const char *path, size_t n, char ***str);

#endif /* !__H5IN_H__ */

/* ------- end ---------------------------- h5in.h ------------------ */
