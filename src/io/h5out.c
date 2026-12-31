/* ------- file: -------------------------- h5out.c ------------------

	   The HDF5 layer of the output files (h5out.h, rh_io, Q-99).

	   Only functions of the same signature in HDF5 1.14 and 2.x, with
	   their numbers (H5Dcreate2, H5Gcreate2, H5Acreate2,
	   H5Acreate_by_name); no macro that maps to a version by the API
	   level.

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include <hdf5.h>
#include <hdf5_hl.h>

#include "rh.h"
#include "error.h"
#include "alloc.h"
#include "rh_version.h"
#include "h5out.h"

#define H5OUT_MAX_DIMS  8
#define H5OUT_SCHEMA    "1.0"
#define H5OUT_NAME_TEXT "This is a netCDF dimension but not a netCDF variable."

typedef struct {
	char  *name;
	size_t n;
	hid_t  id; /* the scale, open until the file is closed */
	bool_t has_values;
} Dim;

struct H5Out {
	bool_t      append; /* opened by h5outAppend */
	int         nextid; /* the _Netcdf4Dimid of the next scale: the scales in the file so far */
	bool_t      quiet;  /* the error printing of HDF5 is off, to be restored */
	H5E_auto2_t prev_func;
	void       *prev_data;
	hid_t       file;
	char       *path, *tmp;
	char        err[1280];     /* the first failure, "" if none */
	int         nretried;      /* the calls that failed and then succeeded when repeated (B-160) */
	bool_t      gaveup;        /* a call has failed on all its repeats: the later ones are tried once */
	char        retried[1024]; /* the first of them: the call, the object, the HDF5 error */
	Dim        *dim;
	int         Ndim, Ndimalloc;
	hid_t       dcpl; /* of the datasets with a whole write: no fill, no times */
	hid_t       gcpl;
};

/* ------- begin -------------------------- failure ---------------- */

/* The innermost entry of the error stack of HDF5, the one nearest to the system call, as "function: description"
   ("" when the stack is empty); the stack is cleared, so that an old entry never turns up in a later message. The
   system's errno of a failed write is in the description (H5FDsec2.c: "errno = 5, error message = 'Input/output
   error'"). The stack is recorded while the printing of it is off (quietOn) */

#define H5OUT_DETAIL 448

static herr_t firstEntry(unsigned n, const H5E_error2_t *e, void *data)
{
	char *detail = (char *) data;

	(void) n;
	if (detail[0] == '\0') snprintf(detail, H5OUT_DETAIL, "%s: %s", e->func_name != NULL ? e->func_name : "?", e->desc != NULL ? e->desc : "");
	return 0;
}

static void errDetail(char detail[H5OUT_DETAIL])
{
	detail[0] = '\0';
	H5Ewalk2(H5E_DEFAULT, H5E_WALK_UPWARD, firstEntry, detail);
	H5Eclear2(H5E_DEFAULT);
}

static void failDetail(H5Out *out, const char *what, const char *object, const char *detail)
{
	if (out->err[0] != '\0') return;
	if (detail[0] != '\0')
		snprintf(out->err, sizeof out->err, "%.100s failed for %.600s (%.447s)", what, object, detail);
	else
		snprintf(out->err, sizeof out->err, "%.100s failed for %.600s", what, object);
}

static void fail(H5Out *out, const char *what, const char *object)
{
	char detail[H5OUT_DETAIL];

	errDetail(detail);
	failDetail(out, what, object, detail);
}

/* --- A call that fails for a moment (B-160): on a network file system under load a write, a flush or a close
	   fails and succeeds when it is repeated. The calls to H5Fclose, H5Dclose, H5Fflush and H5Dwrite
	   (the same buffer to the same selection: repeating it changes nothing) are repeated up to three times, after 0.1, 0.5
	   and 2 s, a close only while the identifier is still valid (after a failed close it is, and the identifier is
	   released by the next one that works). A call that succeeds on a repeat is not a failure of the file: it is
	   counted, and h5outClose warns of it once. When all fail the failure is that of the call, with the error of
	   HDF5. After one call has failed on all its repeats the others are tried once, so that a file that is gone
	   does not cost 2.6 s per dataset. id: the identifier of a close, or -1 -- ----------------------------- */

static const double retryDelay[3] = {0.1, 0.5, 2.0};

/* after the failure of attempt n (from 0): whether to try again, having waited */
static bool_t again(H5Out *out, hid_t id, int n, char detail[H5OUT_DETAIL])
{
	struct timespec ts;

	if (n == 0)
		errDetail(detail);
	else
		H5Eclear2(H5E_DEFAULT);
	if (n >= 3 || out->gaveup || (id >= 0 && H5Iis_valid(id) <= 0)) {
		out->gaveup = TRUE;
		return FALSE;
	}
	ts.tv_sec  = (time_t) retryDelay[n];
	ts.tv_nsec = (long) ((retryDelay[n] - (double) ts.tv_sec) * 1e9);
	nanosleep(&ts, NULL);
	return TRUE;
}

static void retried(H5Out *out, const char *what, const char *object, const char *detail)
{
	if (out->nretried++ == 0)
		snprintf(out->retried, sizeof out->retried, "%.100s for %.400s%s%.447s%s", what, object, detail[0] != '\0' ? " (" : "", detail, detail[0] != '\0' ? ")" : "");
}

#define H5OUT_TRY(out, what, object, id, call)                    \
	do {                                                          \
		int  n_;                                                  \
		char d_[H5OUT_DETAIL] = "";                               \
		H5Eclear2(H5E_DEFAULT);                                   \
		for (n_ = 0;; n_++) {                                     \
			if ((call) >= 0) {                                    \
				if (n_ > 0) retried((out), (what), (object), d_); \
				break;                                            \
			}                                                     \
			if (!again((out), (id), n_, d_)) {                    \
				failDetail((out), (what), (object), d_);          \
				break;                                            \
			}                                                     \
		}                                                         \
	} while (0)

/* A dataset closed. HDF5 releases the identifier of a dataset whose close fails, with the data it still buffered
   lost (no second close is possible), and the buffer is the sieve buffer of the contiguous datasets: the file
   access list (h5outOpen, h5outAppend) sets it to 0, so that the data go to the file in H5Dwrite, which can be repeated, and
   the close has nothing to write */
#define H5OUT_CLOSE_DATASET(out, object, ds) H5OUT_TRY((out), "H5Dclose", (object), (ds), H5Dclose(ds))

/* the checks: a negative hid_t or herr_t is a failure */
#define CHECKED(out, what, object, call)               \
	do {                                               \
		if ((call) < 0) fail((out), (what), (object)); \
	} while (0)

bool_t h5outFailed(const H5Out *out)
{
	return out->err[0] != '\0';
}
/* ------- end ---------------------------- failure ---------------- */

/* ------- begin -------------------------- h5outOpen -------------- */

/* --- The error stack of HDF5 is not printed while we write (the failure
	   is reported with the file in the message of the status): the handler
	   of a program that uses the library is saved and put back when the
	   file is closed or discarded -- --------------------------------- */

static void quietOn(H5Out *out)
{
	if (H5Eget_auto2(H5E_DEFAULT, &out->prev_func, &out->prev_data) >= 0) {
		H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
		out->quiet = TRUE;
	}
}

static void quietOff(H5Out *out)
{
	if (out->quiet) H5Eset_auto2(H5E_DEFAULT, out->prev_func, out->prev_data);
	out->quiet = FALSE;
}

static char *copyString(const char *s)
{
	char *c = (char *) mallocOrAbort(strlen(s) + 1);

	strcpy(c, s);
	return c;
}

static void attrString(H5Out *out, hid_t loc, const char *object, const char *name, const char *value)
{
	hid_t  type, space, attr;
	size_t size = strlen(value) + 1;

	if (h5outFailed(out)) return;
	type  = H5Tcopy(H5T_C_S1);
	space = H5Screate(H5S_SCALAR);
	if (type < 0 || space < 0 || H5Tset_size(type, size) < 0 || H5Tset_strpad(type, H5T_STR_NULLTERM) < 0) {
		fail(out, "creating a string attribute", object);
	} else if ((attr = H5Acreate2(loc, name, type, space, H5P_DEFAULT, H5P_DEFAULT)) < 0) {
		fail(out, "H5Acreate2", name);
	} else {
		if (H5Awrite(attr, type, value) < 0) fail(out, "H5Awrite", name);
		if (H5Aclose(attr) < 0) fail(out, "H5Aclose", name);
	}
	if (type >= 0) H5Tclose(type);
	if (space >= 0) H5Sclose(space);
}

rh_status h5outOpen(RHState *rh, const char *who, const char *path, const char *kind, const char *geometry, H5Out **result)
{
	H5Out *out;
	hid_t  fapl, fcpl;
	size_t len = strlen(path);

	out       = (H5Out *) callocOrAbort(1, sizeof(H5Out));
	out->file = -1;
	quietOn(out); /* (the failure is reported with the file in the message of the status) */
	out->path = copyString(path);
	out->tmp  = (char *) mallocOrAbort(len + 5);
	snprintf(out->tmp, len + 5, "%s.tmp", path);

	fapl = H5Pcreate(H5P_FILE_ACCESS);
	if (fapl >= 0) {
		if (H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110) < 0) fail(out, "H5Pset_libver_bounds", path);
		if (H5Pset_sieve_buf_size(fapl, 0) < 0) fail(out, "H5Pset_sieve_buf_size", path);
		/* (no times in the file: none in the superblock, and the file creation list turns them
			off for the root group; the lists below do it for the other objects) */
		fcpl = H5Pcreate(H5P_FILE_CREATE);
		if (fcpl >= 0 && H5Pset_obj_track_times(fcpl, 0) >= 0) out->file = H5Fcreate(out->tmp, H5F_ACC_TRUNC, fcpl, fapl);
		if (fcpl >= 0) H5Pclose(fcpl);
		H5Pclose(fapl);
	}
	out->dcpl = H5Pcreate(H5P_DATASET_CREATE);
	out->gcpl = H5Pcreate(H5P_GROUP_CREATE);
	if (out->file < 0 || out->dcpl < 0 || out->gcpl < 0) {
		Fail(rh, RH_E_DATA, who, "Unable to create the HDF5 file %s", out->tmp);
		if (out->file >= 0) H5OUT_TRY(out, "H5Fclose", out->path, out->file, H5Fclose(out->file));
		out->file = -1;
		h5outDiscard(out);
		return RH_E_DATA;
	}
	if (H5Pset_obj_track_times(out->dcpl, 0) < 0 || H5Pset_fill_time(out->dcpl, H5D_FILL_TIME_NEVER) < 0 ||
		H5Pset_obj_track_times(out->gcpl, 0) < 0)
		fail(out, "setting the property lists", path);

	attrString(out, out->file, "the root", "rh_file", kind);
	attrString(out, out->file, "the root", "rh_schema", H5OUT_SCHEMA);
	attrString(out, out->file, "the root", "rh_version", (RH_GIT_DESCRIBE)[0] != '\0' ? RH_GIT_DESCRIBE : RH_VERSION_STR);
	attrString(out, out->file, "the root", "geometry", geometry);
	*result = out;
	return RH_OK;
}
/* ------- end ---------------------------- h5outOpen -------------- */

/* ------- begin -------------------------- h5outClose ------------- */

static void freeOut(H5Out *out)
{
	int n;

	for (n = 0; n < out->Ndim; n++) {
		if (out->dim[n].id >= 0) H5OUT_CLOSE_DATASET(out, out->dim[n].name, out->dim[n].id);
		free(out->dim[n].name);
	}
	free(out->dim);
	if (out->dcpl >= 0) H5Pclose(out->dcpl);
	if (out->gcpl >= 0) H5Pclose(out->gcpl);
	quietOff(out);
	free(out->path);
	free(out->tmp);
	free(out);
}

static void closeDims(H5Out *out)
{
	int n;

	for (n = 0; n < out->Ndim; n++) {
		if (out->dim[n].id >= 0) H5OUT_CLOSE_DATASET(out, out->dim[n].name, out->dim[n].id);
		/* (a close that failed leaves the identifier valid: it is kept, for freeOut to try once more) */
		if (out->dim[n].id >= 0 && H5Iis_valid(out->dim[n].id) <= 0) out->dim[n].id = -1;
	}
}

void h5outDiscard(H5Out *out)
{
	closeDims(out);
	if (out->file >= 0) H5OUT_TRY(out, "H5Fclose", out->path, out->file, H5Fclose(out->file));
	remove(out->tmp);
	freeOut(out);
}

/* the failure of the file as a status: the first HDF5 call that failed, with its object */
static rh_status failedStatus(RHState *rh, const char *who, const H5Out *out)
{
	return Fail(rh, RH_E_DATA, who, "Unable to write the HDF5 file %s: %s", out->path, out->err);
}

rh_status h5outClose(RHState *rh, const char *who, H5Out *out)
{
	rh_status status = RH_OK;
	int       before;

	closeDims(out);
	/* (flushed first, which can be repeated: what is left for the close to write is the superblock) */
	if (!h5outFailed(out)) H5OUT_TRY(out, "H5Fflush", out->path, -1, H5Fflush(out->file, H5F_SCOPE_GLOBAL));
	before = out->nretried;
	H5OUT_TRY(out, "H5Fclose", out->path, out->file, H5Fclose(out->file));
	out->file = -1;
	/* A close that failed and then worked has released the file but may not have written the last of it: the
	   superblock, which says that the file is no longer open for writing, is not written again (the file then
	   refuses to open). That is found by opening it. */
	if (!h5outFailed(out) && out->nretried > before) {
		hid_t check = H5Fopen(out->tmp, H5F_ACC_RDONLY, H5P_DEFAULT);

		if (check < 0) {
			char object[700];

			snprintf(object, sizeof object, "%.300s (the close had failed: %.320s)", out->path, out->retried);
			fail(out, "opening for reading, after a close that was repeated,", object);
		} else
			H5Fclose(check);
	}
	if (h5outFailed(out)) {
		status = failedStatus(rh, who, out);
		remove(out->tmp);
	} else if (out->nretried > 0) {
		Warning(rh, who, "Writing the HDF5 file %s: %d call(s) of HDF5 failed and succeeded when repeated (the file is complete); the first: %s",
				out->path, out->nretried, out->retried);
	}
	freeOut(out);
	return status;
}

/* a writer that fails for a reason of its own (status): the file is removed; when a call of
   HDF5 has failed the status says which, as that is where it started */
rh_status h5outAbort(RHState *rh, const char *who, H5Out *out, rh_status status)
{
	if (h5outFailed(out)) status = failedStatus(rh, who, out);
	h5outDiscard(out);
	return status;
}

rh_status h5outPublish(RHState *rh, const char *who, const char *path)
{
	char tmp[1024];

	snprintf(tmp, sizeof tmp, "%s.tmp", path);
	if (rename(tmp, path) != 0) {
		int err = errno;

		remove(tmp);
		return Fail(rh, RH_E_DATA, who, "Unable to rename %s to %s: %s", tmp, path, RH_STRERROR(err));
	}
	return RH_OK;
}

void h5outRemoveTmp(const char *path)
{
	char tmp[1024];

	snprintf(tmp, sizeof tmp, "%s.tmp", path);
	remove(tmp);
}

/* ------- begin -------------------------- h5outAppend ------------ */

static herr_t countScale(hid_t g, const char *name, const H5L_info2_t *info, void *op)
{
	hid_t ds = H5Dopen2(g, name, H5P_DEFAULT);

	(void) info;
	if (ds >= 0) {
		if (H5DSis_scale(ds) > 0) (*(int *) op)++;
		H5Dclose(ds);
	}
	return 0;
}

rh_status h5outAppend(RHState *rh, const char *who, const char *path, H5Out **result)
{
	H5Out  *out;
	hid_t   fapl;
	hsize_t idx   = 0;
	size_t  len   = strlen(path);
	int     count = 0;

	out       = (H5Out *) callocOrAbort(1, sizeof(H5Out));
	out->file = -1;
	quietOn(out);
	out->append = TRUE;
	out->path   = copyString(path);
	out->tmp    = (char *) mallocOrAbort(len + 5);
	snprintf(out->tmp, len + 5, "%s.tmp", path);
	fapl = H5Pcreate(H5P_FILE_ACCESS);
	if (fapl >= 0) {
		if (H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110) >= 0 && H5Pset_sieve_buf_size(fapl, 0) >= 0)
			out->file = H5Fopen(out->tmp, H5F_ACC_RDWR, fapl);
		H5Pclose(fapl);
	}
	out->dcpl = H5Pcreate(H5P_DATASET_CREATE);
	out->gcpl = H5Pcreate(H5P_GROUP_CREATE);
	if (out->file < 0 || out->dcpl < 0 || out->gcpl < 0 || H5Pset_obj_track_times(out->dcpl, 0) < 0 ||
		H5Pset_fill_time(out->dcpl, H5D_FILL_TIME_NEVER) < 0 || H5Pset_obj_track_times(out->gcpl, 0) < 0) {
		Fail(rh, RH_E_DATA, who, "Unable to open the HDF5 file %s for appending", out->tmp);
		if (out->file >= 0) H5OUT_TRY(out, "H5Fclose", out->path, out->file, H5Fclose(out->file));
		out->file   = -1;
		out->append = FALSE; /* (the caller's discard removes nothing it did not make: see h5outDiscard) */
		freeOut(out);
		return RH_E_DATA;
	}
	if (H5Literate2(out->file, H5_INDEX_NAME, H5_ITER_INC, &idx, countScale, &count) < 0) fail(out, "H5Literate2", path);
	out->nextid = count;
	*result     = out;
	return RH_OK;
}
/* ------- end ---------------------------- h5outAppend ------------ */
/* ------- end ---------------------------- h5outClose ------------- */

/* ------- begin -------------------------- h5outDim --------------- */

/* whether a scale was made (not a dimension that was declared before, or is of length 0) */
static bool_t newDim(H5Out *out, const char *name, size_t n, const double *values, const char *units, const char *long_name)
{
	char    path[160], text[160];
	hid_t   space, type, dcpl, ds;
	hsize_t len = (hsize_t) n;
	int     k;

	if (h5outFailed(out)) return FALSE;
	for (k = 0; k < out->Ndim; k++)
		if (strcmp(out->dim[k].name, name) == 0) {
			if (values != NULL && out->dim[k].id >= 0 && !out->dim[k].has_values) fail(out, "dimension declared without values before", name);
			if (out->dim[k].n != n) {
				char what[200];

				snprintf(what, sizeof what, "dimension %s: lengths %zu and %zu", name, out->dim[k].n, n);
				fail(out, "declaring", what);
			}
			return FALSE;
		}
	if (out->Ndim == out->Ndimalloc) {
		out->Ndimalloc = out->Ndimalloc ? 2 * out->Ndimalloc : 32;
		out->dim       = (Dim *) reallocOrAbort(out->dim, (size_t) out->Ndimalloc * sizeof(Dim));
	}
	snprintf(path, sizeof path, "/%s", name);
	if (out->append && n > 0 && H5Lexists(out->file, path, H5P_DEFAULT) > 0) {
		/* (a file that is added to: the scale of an earlier call is there) */
		hid_t   old = H5Dopen2(out->file, path, H5P_DEFAULT), sp = (old >= 0) ? H5Dget_space(old) : -1;
		hsize_t have = 0;

		if (sp < 0 || H5Sget_simple_extent_dims(sp, &have, NULL) < 0 || have != (hsize_t) n) fail(out, "the dimension of the file has another length", name);
		if (sp >= 0) H5Sclose(sp);
		out->dim[out->Ndim].name       = copyString(name);
		out->dim[out->Ndim].n          = n;
		out->dim[out->Ndim].id         = old;
		out->dim[out->Ndim].has_values = (values != NULL);
		out->Ndim++;
		if (old < 0) fail(out, "H5Dopen2", name);
		return FALSE;
	}
	out->dim[out->Ndim].name       = copyString(name);
	out->dim[out->Ndim].n          = n;
	out->dim[out->Ndim].id         = -1;
	out->dim[out->Ndim].has_values = FALSE;
	k                              = out->Ndim++;
	if (n == 0) return FALSE; /* (known, so that a dataset of it can say it is empty; no scale, nothing is attached) */

	/* --- A scale without values, as netCDF makes the dimension that has no
		   coordinate variable: the datatype netCDF uses, no storage until
		   written (never), the NAME attribute that says what it is -- --- */

	snprintf(path, sizeof path, "/%s", name);
	/* (a scale with values is a netCDF coordinate variable: its NAME is the name of the dimension) */
	if (values != NULL)
		snprintf(text, sizeof text, "%s", name);
	else
		snprintf(text, sizeof text, "%s%10zu", H5OUT_NAME_TEXT, n);
	space = H5Screate_simple(1, &len, NULL);
	type  = H5Tcopy(values != NULL ? H5T_IEEE_F64LE : H5T_IEEE_F32BE);
	dcpl  = H5Pcreate(H5P_DATASET_CREATE);
	if (space < 0 || type < 0 || dcpl < 0 || H5Pset_obj_track_times(dcpl, 0) < 0 || H5Pset_fill_time(dcpl, H5D_FILL_TIME_NEVER) < 0 ||
		(values == NULL && H5Pset_alloc_time(dcpl, H5D_ALLOC_TIME_LATE) < 0)) {
		fail(out, "creating the dimension", name);
	} else if ((ds = H5Dcreate2(out->file, path, type, space, H5P_DEFAULT, dcpl, H5P_DEFAULT)) < 0) {
		fail(out, "H5Dcreate2", path);
	} else {
		out->dim[k].id         = ds;
		out->dim[k].has_values = (values != NULL);
		if (values != NULL) H5OUT_TRY(out, "H5Dwrite", path, -1, H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values));
		CHECKED(out, "H5DSset_scale", path, H5DSset_scale(ds, text));
		if (values != NULL) {
			if (units != NULL) attrString(out, ds, path, "units", units);
			if (long_name != NULL) attrString(out, ds, path, "long_name", long_name);
		}
		/* (the number netCDF numbers its dimensions by) */
		{
			hid_t aspace = H5Screate(H5S_SCALAR), attr;
			int   id     = out->nextid++;

			if (aspace >= 0 && (attr = H5Acreate2(ds, "_Netcdf4Dimid", H5T_STD_I32LE, aspace, H5P_DEFAULT, H5P_DEFAULT)) >= 0) {
				if (H5Awrite(attr, H5T_NATIVE_INT, &id) < 0) fail(out, "H5Awrite", "_Netcdf4Dimid");
				H5Aclose(attr);
			} else
				fail(out, "H5Acreate2", "_Netcdf4Dimid");
			if (aspace >= 0) H5Sclose(aspace);
		}
	}
	if (space >= 0) H5Sclose(space);
	if (type >= 0) H5Tclose(type);
	if (dcpl >= 0) H5Pclose(dcpl);
	return !h5outFailed(out);
}

void h5outDim(H5Out *out, const char *name, size_t n)
{
	newDim(out, name, n, NULL, NULL, NULL);
}

bool_t h5outCoord(H5Out *out, const char *name, size_t n, const double *values, const char *units, const char *long_name)
{
	if (values == NULL) {
		fail(out, "a coordinate without values", name);
		return FALSE;
	}
	return newDim(out, name, n, values, units, long_name);
}
/* ------- end ---------------------------- h5outDim --------------- */

/* ------- begin -------------------------- h5outGroup ------------- */

/* strict: an object of the name that is not a group is a failure (a dataset's parent); not strict:
   whatever object is there will do (an attribute is put on it) */
static void groupMake(H5Out *out, const char *path, bool_t strict)
{
	char   part[512];
	size_t n;

	if (h5outFailed(out)) return;
	for (n = 0; path[n] != '\0'; n++) {
		if (path[n + 1] != '/' && path[n + 1] != '\0') continue;
		if (n + 1 >= sizeof part) {
			fail(out, "the path is too long", path);
			return;
		}
		memcpy(part, path, n + 1);
		part[n + 1] = '\0';
		{
			htri_t exists = H5Lexists(out->file, part, H5P_DEFAULT);
			hid_t  g;

			if (exists < 0) {
				fail(out, "H5Lexists", part);
				return;
			}
			if (!exists) {
				if ((g = H5Gcreate2(out->file, part, H5P_DEFAULT, out->gcpl, H5P_DEFAULT)) < 0) {
					fail(out, "H5Gcreate2", part);
					return;
				}
				H5Gclose(g);
			} else if (strict) {
				if ((g = H5Gopen2(out->file, part, H5P_DEFAULT)) < 0) {
					fail(out, "the name is that of an object that is not a group:", part);
					return;
				}
				H5Gclose(g);
			}
		}
	}
}
void h5outGroup(H5Out *out, const char *path)
{
	groupMake(out, path, TRUE);
}
/* ------- end ---------------------------- h5outGroup ------------- */

/* ------- begin -------------------------- h5outDataset ----------- */

/* the dimensions of a list of names: their indices; the count, or -1 (and a failure) */
static int findDims(H5Out *out, const char *object, const char *dims, int idx[H5OUT_MAX_DIMS], hsize_t len[H5OUT_MAX_DIMS], size_t *total)
{
	char  list[256];
	char *tok, *save = NULL;
	int   nd = 0, k;

	*total = 1;
	if (dims[0] == '\0') return 0;
	if (strlen(dims) >= sizeof list) {
		fail(out, "the dimension list is too long", object);
		return -1;
	}
	strcpy(list, dims);
	for (tok = strtok_r(list, ",", &save); tok != NULL; tok = strtok_r(NULL, ",", &save)) {
		if (nd == H5OUT_MAX_DIMS) {
			fail(out, "too many dimensions", object);
			return -1;
		}
		for (k = 0; k < out->Ndim; k++)
			if (strcmp(out->dim[k].name, tok) == 0) break;
		if (k == out->Ndim) {
			char what[300];

			snprintf(what, sizeof what, "%s (dimension %s not declared)", object, tok);
			fail(out, "writing", what);
			return -1;
		}
		idx[nd]   = k;
		len[nd++] = (hsize_t) out->dim[k].n;
		*total *= out->dim[k].n;
	}
	return nd;
}

static void addTextAttrs(H5Out *out, hid_t ds, const char *object, const char *units, const char *long_name)
{
	if (units != NULL) attrString(out, ds, object, "units", units);
	if (long_name != NULL) attrString(out, ds, object, "long_name", long_name);
}

/* the dataset itself: file type, memory type, the data (NULL: none), the attributes; dims attached */
static void dataset(H5Out *out, const char *path, const char *dims, hid_t ftype, hid_t mtype, const void *data, size_t elements_expected,
					const char *units, const char *long_name, bool_t strings, size_t strwidth)
{
	int     idx[H5OUT_MAX_DIMS], nd, k;
	hsize_t len[H5OUT_MAX_DIMS];
	size_t  total;
	hid_t   space, ds;
	char    sdim[48], list[300];

	if (h5outFailed(out)) return;
	if (strings) {
		snprintf(sdim, sizeof sdim, "strlen_%zu", strwidth);
		h5outDim(out, sdim, strwidth);
		snprintf(list, sizeof list, "%s%s%s", dims, dims[0] != '\0' ? "," : "", sdim);
		dims = list;
	}
	if ((nd = findDims(out, path, dims, idx, len, &total)) < 0) return;
	if (nd == 0 || data == NULL || total == 0) return;
	if (total != elements_expected) {
		char what[300];

		snprintf(what, sizeof what, "%s (%zu values for dimensions of %zu)", path, elements_expected, total);
		fail(out, "writing", what);
		return;
	}
	{
		/* the group of the path */
		char        group[512];
		const char *slash = strrchr(path, '/');

		if (slash != NULL) {
			size_t n = (size_t) (slash - path);

			if (n >= sizeof group) {
				fail(out, "the path is too long", path);
				return;
			}
			memcpy(group, path, n);
			group[n] = '\0';
			h5outGroup(out, group);
			if (h5outFailed(out)) return;
		}
	}
	if ((space = H5Screate_simple(nd, len, NULL)) < 0) {
		fail(out, "H5Screate_simple", path);
		return;
	}
	if ((ds = H5Dcreate2(out->file, path, ftype, space, H5P_DEFAULT, out->dcpl, H5P_DEFAULT)) < 0) {
		fail(out, "H5Dcreate2", path);
	} else {
		H5OUT_TRY(out, "H5Dwrite", path, -1, H5Dwrite(ds, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, data));
		for (k = 0; k < nd && !h5outFailed(out); k++)
			if (H5DSattach_scale(ds, out->dim[idx[k]].id, (unsigned) k) < 0) fail(out, "H5DSattach_scale", path);
		addTextAttrs(out, ds, path, units, long_name);
		H5OUT_CLOSE_DATASET(out, path, ds);
	}
	H5Sclose(space);
}

static size_t countOf(H5Out *out, const char *dims)
{
	int     idx[H5OUT_MAX_DIMS], nd;
	hsize_t len[H5OUT_MAX_DIMS];
	size_t  total;

	nd = findDims(out, dims, dims, idx, len, &total);
	return (nd < 0) ? 0 : total;
}

void h5outF64(H5Out *out, const char *path, const char *dims, const double *data, const char *units, const char *long_name)
{
	if (h5outFailed(out)) return;
	dataset(out, path, dims, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, data, countOf(out, dims), units, long_name, FALSE, 0);
}

/* ------- begin -------------------------- h5outStream ----------- */

struct H5OutStream {
	H5Out  *out;
	hid_t   ds, mspace;
	int     nd, nlead;
	hsize_t len[H5OUT_MAX_DIMS];
	char   *path;
};

H5OutStream *h5outF64Stream(H5Out *out, const char *path, const char *dims, int nlead, const char *units, const char *long_name)
{
	int          idx[H5OUT_MAX_DIMS], nd, k;
	hsize_t      len[H5OUT_MAX_DIMS];
	size_t       total;
	hid_t        space;
	H5OutStream *s;
	const char  *slash = strrchr(path, '/');

	if (h5outFailed(out)) return NULL;
	if ((nd = findDims(out, path, dims, idx, len, &total)) < 0) return NULL;
	if (nd == 0 || total == 0 || nlead < 1 || nlead >= nd) return NULL;
	if (slash != NULL) {
		char   group[512];
		size_t n = (size_t) (slash - path);

		if (n >= sizeof group) {
			fail(out, "the path is too long", path);
			return NULL;
		}
		memcpy(group, path, n);
		group[n] = '\0';
		h5outGroup(out, group);
		if (h5outFailed(out)) return NULL;
	}
	s         = (H5OutStream *) callocOrAbort(1, sizeof *s);
	s->out    = out;
	s->nd     = nd;
	s->nlead  = nlead;
	s->path   = copyString(path);
	s->ds     = -1;
	s->mspace = -1;
	memcpy(s->len, len, sizeof len);
	if ((space = H5Screate_simple(nd, len, NULL)) < 0) {
		fail(out, "H5Screate_simple", path);
	} else {
		if ((s->ds = H5Dcreate2(out->file, path, H5T_IEEE_F64LE, space, H5P_DEFAULT, out->dcpl, H5P_DEFAULT)) < 0) {
			fail(out, "H5Dcreate2", path);
		} else {
			for (k = 0; k < nd && !h5outFailed(out); k++)
				if (H5DSattach_scale(s->ds, out->dim[idx[k]].id, (unsigned) k) < 0) fail(out, "H5DSattach_scale", path);
			addTextAttrs(out, s->ds, path, units, long_name);
			if ((s->mspace = H5Screate_simple(nd - nlead, len + nlead, NULL)) < 0) fail(out, "H5Screate_simple", path);
		}
		H5Sclose(space);
	}
	if (h5outFailed(out)) {
		h5outStreamClose(s);
		return NULL;
	}
	return s;
}

void h5outStreamWrite(H5OutStream *s, size_t record, const double *data)
{
	hsize_t start[H5OUT_MAX_DIMS] = {0}, count[H5OUT_MAX_DIMS];
	hid_t   fspace;
	int     k;

	if (s == NULL || h5outFailed(s->out)) return;
	for (k = s->nlead - 1; k >= 0; k--) {
		start[k] = (hsize_t) (record % s->len[k]);
		record /= s->len[k];
		count[k] = 1;
	}
	for (k = s->nlead; k < s->nd; k++) count[k] = s->len[k];
	if (record != 0) {
		fail(s->out, "writing a record beyond the dataset", s->path);
		return;
	}
	if ((fspace = H5Dget_space(s->ds)) < 0) {
		fail(s->out, "H5Dget_space", s->path);
		return;
	}
	if (H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, NULL, count, NULL) < 0)
		fail(s->out, "H5Sselect_hyperslab", s->path);
	else
		H5OUT_TRY(s->out, "H5Dwrite", s->path, -1, H5Dwrite(s->ds, H5T_NATIVE_DOUBLE, s->mspace, fspace, H5P_DEFAULT, data));
	H5Sclose(fspace);
}

void h5outStreamClose(H5OutStream *s)
{
	if (s == NULL) return;
	if (s->mspace >= 0) H5Sclose(s->mspace);
	if (s->ds >= 0) H5OUT_CLOSE_DATASET(s->out, s->path, s->ds);
	free(s->path);
	free(s);
}
/* ------- end ---------------------------- h5outStream ----------- */

/* ------- begin -------------------------- h5outRecords ---------- */

struct H5OutRecords {
	H5Out       *out;
	hid_t        ds, mspace, mtype;
	int          nd, nlead;
	hsize_t      len[H5OUT_MAX_DIMS];
	char        *path;
	H5OutRecKind kind;
};

H5OutRecords *h5outRecords(H5Out *out, const char *path, const char *dims, int nlead, H5OutRecKind kind, int fillInt, const char *units,
						   const char *long_name)
{
	int           idx[H5OUT_MAX_DIMS], nd, k;
	hsize_t       len[H5OUT_MAX_DIMS], chunk[H5OUT_MAX_DIMS];
	size_t        total;
	hid_t         space = -1, dcpl = -1, ftype = -1, mtype = -1;
	H5OutRecords *s;
	const char   *slash = strrchr(path, '/');
	double        nan   = (double) NAN;
	float         nanf  = (float) NAN;
	char         *zero  = NULL;
	bool_t        scalarRecords;

	if (h5outFailed(out)) return NULL;
	if ((nd = findDims(out, path, dims, idx, len, &total)) < 0) return NULL;
	if (nd == 0 || total == 0 || nlead < 1 || nlead > nd) return NULL;
	if (slash != NULL) {
		char   group[512];
		size_t n = (size_t) (slash - path);

		if (n >= sizeof group) {
			fail(out, "the path is too long", path);
			return NULL;
		}
		memcpy(group, path, n);
		group[n] = '\0';
		h5outGroup(out, group);
		if (h5outFailed(out)) return NULL;
	}
	scalarRecords = (nlead == nd);
	s             = (H5OutRecords *) callocOrAbort(1, sizeof *s);
	s->out        = out;
	s->nd         = nd;
	s->nlead      = nlead;
	s->kind       = kind;
	s->path       = copyString(path);
	s->ds         = -1;
	s->mspace     = -1;
	s->mtype      = -1;
	memcpy(s->len, len, sizeof len);

	switch (kind) {
	case H5OUT_REC_F64:
		ftype = H5Tcopy(H5T_IEEE_F64LE);
		mtype = H5T_NATIVE_DOUBLE;
		break;
	case H5OUT_REC_F32:
		ftype = H5Tcopy(H5T_IEEE_F32LE);
		mtype = H5T_NATIVE_DOUBLE;
		break;
	case H5OUT_REC_I32:
		ftype = H5Tcopy(H5T_STD_I32LE);
		mtype = H5T_NATIVE_INT;
		break;
	default:
		/* (characters, one to an element, along the last dimension strlen_<width>: the form of h5outStrings, which netCDF reads) */
		ftype = H5Tcopy(H5T_C_S1);
		if (ftype >= 0 && (H5Tset_size(ftype, 1) < 0 || H5Tset_strpad(ftype, H5T_STR_NULLTERM) < 0)) {
			H5Tclose(ftype);
			ftype = -1;
		}
		mtype    = (ftype >= 0) ? H5Tcopy(ftype) : -1;
		s->mtype = mtype; /* (closed with the records) */
		break;
	}
	dcpl  = H5Pcopy(out->dcpl);
	space = H5Screate_simple(nd, len, NULL);
	if (ftype < 0 || dcpl < 0 || space < 0 || (kind == H5OUT_REC_STR && mtype < 0)) {
		fail(out, "creating the dataset", path);
	} else {
		/* --- The fill, and the layout: a chunk per record; one value per record: contiguous, allocated and filled now -- */

		switch (kind) {
		case H5OUT_REC_F64: H5Pset_fill_value(dcpl, ftype, &nan); break;
		case H5OUT_REC_F32: H5Pset_fill_value(dcpl, ftype, &nanf); break;
		case H5OUT_REC_I32: H5Pset_fill_value(dcpl, ftype, &fillInt); break;
		default:
			zero = (char *) callocOrAbort(1, 1);
			H5Pset_fill_value(dcpl, ftype, zero);
			break;
		}
		if (scalarRecords) {
			if (H5Pset_alloc_time(dcpl, H5D_ALLOC_TIME_EARLY) < 0 || H5Pset_fill_time(dcpl, H5D_FILL_TIME_ALLOC) < 0) fail(out, "setting the fill", path);
		} else {
			for (k = 0; k < nd; k++) chunk[k] = (k < nlead) ? 1 : len[k];
			if (H5Pset_chunk(dcpl, nd, chunk) < 0 || H5Pset_fill_time(dcpl, H5D_FILL_TIME_IFSET) < 0) fail(out, "setting the chunks", path);
		}
		if (!h5outFailed(out) && (s->ds = H5Dcreate2(out->file, path, ftype, space, H5P_DEFAULT, dcpl, H5P_DEFAULT)) < 0) fail(out, "H5Dcreate2", path);
		if (!h5outFailed(out)) {
			for (k = 0; k < nd && !h5outFailed(out); k++)
				if (H5DSattach_scale(s->ds, out->dim[idx[k]].id, (unsigned) k) < 0) fail(out, "H5DSattach_scale", path);
			addTextAttrs(out, s->ds, path, units, long_name);
			if (scalarRecords) {
				hsize_t one = 1;

				s->mspace = H5Screate_simple(1, &one, NULL);
			} else {
				s->mspace = H5Screate_simple(nd - nlead, len + nlead, NULL);
			}
			if (s->mspace < 0) fail(out, "H5Screate_simple", path);
		}
	}
	if (kind != H5OUT_REC_STR) s->mtype = mtype;
	if (space >= 0) H5Sclose(space);
	if (dcpl >= 0) H5Pclose(dcpl);
	if (ftype >= 0) H5Tclose(ftype);
	free(zero);
	if (h5outFailed(out)) {
		h5outRecordsClose(s);
		return NULL;
	}
	return s;
}

void h5outRecordWrite(H5OutRecords *s, size_t record, const void *data)
{
	hsize_t start[H5OUT_MAX_DIMS] = {0}, count[H5OUT_MAX_DIMS];
	hid_t   fspace;
	int     k;

	if (s == NULL || h5outFailed(s->out)) return;
	for (k = s->nlead - 1; k >= 0; k--) {
		start[k] = (hsize_t) (record % s->len[k]);
		record /= s->len[k];
		count[k] = 1;
	}
	for (k = s->nlead; k < s->nd; k++) count[k] = s->len[k];
	if (record != 0) {
		fail(s->out, "writing a record beyond the dataset", s->path);
		return;
	}
	if ((fspace = H5Dget_space(s->ds)) < 0) {
		fail(s->out, "H5Dget_space", s->path);
		return;
	}
	if (H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, NULL, count, NULL) < 0)
		fail(s->out, "H5Sselect_hyperslab", s->path);
	else
		H5OUT_TRY(s->out, "H5Dwrite", s->path, -1, H5Dwrite(s->ds, s->mtype, s->mspace, fspace, H5P_DEFAULT, data));
	H5Sclose(fspace);
}

/* an existing dataset of the file, to be written a record at a time (h5outAppend): the shape is the file's, nlead and kind as for
   h5outRecords. NULL, with a failure, when there is no such dataset or it is not of that shape */
H5OutRecords *h5outRecordsOpen(H5Out *out, const char *path, int nlead, H5OutRecKind kind)
{
	H5OutRecords *s;
	hid_t         space;
	int           nd;

	if (h5outFailed(out)) return NULL;
	s         = (H5OutRecords *) callocOrAbort(1, sizeof *s);
	s->out    = out;
	s->nlead  = nlead;
	s->kind   = kind;
	s->path   = copyString(path);
	s->ds     = -1;
	s->mspace = -1;
	s->mtype  = -1;
	if ((s->ds = H5Dopen2(out->file, path, H5P_DEFAULT)) < 0) {
		fail(out, "H5Dopen2", path);
	} else if ((space = H5Dget_space(s->ds)) < 0) {
		fail(out, "H5Dget_space", path);
	} else {
		nd = H5Sget_simple_extent_ndims(space);
		if (nd < 1 || nd > H5OUT_MAX_DIMS || nlead < 1 || nlead > nd || H5Sget_simple_extent_dims(space, s->len, NULL) < 0) {
			fail(out, "the shape of the dataset is not the expected one for", path);
		} else {
			s->nd = nd;
			if (nlead == nd) {
				hsize_t one = 1;

				s->mspace = H5Screate_simple(1, &one, NULL);
			} else {
				s->mspace = H5Screate_simple(nd - nlead, s->len + nlead, NULL);
			}
			if (s->mspace < 0) fail(out, "H5Screate_simple", path);
		}
		H5Sclose(space);
	}
	switch (kind) {
	case H5OUT_REC_F64:
	case H5OUT_REC_F32: s->mtype = H5T_NATIVE_DOUBLE; break;
	case H5OUT_REC_I32: s->mtype = H5T_NATIVE_INT; break;
	default:
		s->mtype = H5Tcopy(H5T_C_S1);
		if (s->mtype < 0 || H5Tset_size(s->mtype, 1) < 0 || H5Tset_strpad(s->mtype, H5T_STR_NULLTERM) < 0) fail(out, "creating the string type for", path);
		break;
	}
	if (h5outFailed(out)) {
		h5outRecordsClose(s);
		return NULL;
	}
	return s;
}

void h5outRecordsClose(H5OutRecords *s)
{
	if (s == NULL) return;
	if (s->mspace >= 0) H5Sclose(s->mspace);
	if (s->kind == H5OUT_REC_STR && s->mtype >= 0) H5Tclose(s->mtype);
	if (s->ds >= 0) H5OUT_CLOSE_DATASET(s->out, s->path, s->ds);
	free(s->path);
	free(s);
}

void h5outFlush(H5Out *out)
{
	if (h5outFailed(out) || out->file < 0) return;
	H5OUT_TRY(out, "H5Fflush", out->path, -1, H5Fflush(out->file, H5F_SCOPE_GLOBAL));
}
/* ------- end ---------------------------- h5outRecords ---------- */

/* ------- begin -------------------------- h5outRead -------------- */

/* Reading what a file holds (h5outAppend): an object that is not there is a normal answer, not a failure of the file */

bool_t h5outExists(H5Out *out, const char *path)
{
	return !h5outFailed(out) && H5Lexists(out->file, path, H5P_DEFAULT) > 0 && H5Oexists_by_name(out->file, path, H5P_DEFAULT) > 0;
}

long h5outCount(H5Out *out, const char *path)
{
	hid_t ds, space;
	long  n = -1;

	if (!h5outExists(out, path) || (ds = H5Dopen2(out->file, path, H5P_DEFAULT)) < 0) return -1;
	if ((space = H5Dget_space(ds)) >= 0) {
		n = (long) H5Sget_simple_extent_npoints(space);
		H5Sclose(space);
	}
	H5Dclose(ds);
	return n;
}

static bool_t readDataset(H5Out *out, const char *path, hid_t mtype, void *buf, size_t n)
{
	hid_t  ds;
	bool_t ok = FALSE;

	if ((size_t) h5outCount(out, path) != n || (ds = H5Dopen2(out->file, path, H5P_DEFAULT)) < 0) return FALSE;
	ok = (H5Dread(ds, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0);
	H5Dclose(ds);
	return ok;
}

bool_t h5outReadF64(H5Out *out, const char *path, double *buf, size_t n)
{
	return readDataset(out, path, H5T_NATIVE_DOUBLE, buf, n);
}

bool_t h5outReadI32(H5Out *out, const char *path, int *buf, size_t n)
{
	return readDataset(out, path, H5T_NATIVE_INT, buf, n);
}

bool_t h5outReadAttrI32(H5Out *out, const char *path, const char *name, int *value)
{
	const char *where = (path[0] == '\0') ? "/" : path;
	hid_t       attr;
	bool_t      ok;

	if (h5outFailed(out) || H5Aexists_by_name(out->file, where, name, H5P_DEFAULT) <= 0) return FALSE;
	if ((attr = H5Aopen_by_name(out->file, where, name, H5P_DEFAULT, H5P_DEFAULT)) < 0) return FALSE;
	ok = (H5Aread(attr, H5T_NATIVE_INT, value) >= 0);
	H5Aclose(attr);
	return ok;
}

char *h5outReadAttrString(H5Out *out, const char *path, const char *name)
{
	const char *where = (path[0] == '\0') ? "/" : path;
	hid_t       attr, type;
	size_t      size;
	char       *text = NULL;

	if (h5outFailed(out) || H5Aexists_by_name(out->file, where, name, H5P_DEFAULT) <= 0) return NULL;
	if ((attr = H5Aopen_by_name(out->file, where, name, H5P_DEFAULT, H5P_DEFAULT)) < 0) return NULL;
	if ((type = H5Aget_type(attr)) >= 0) {
		if (H5Tget_class(type) == H5T_STRING && !H5Tis_variable_str(type) && (size = H5Tget_size(type)) > 0) {
			text = (char *) callocOrAbort(size + 1, 1);
			if (H5Aread(attr, type, text) < 0) {
				free(text);
				text = NULL;
			}
		}
		H5Tclose(type);
	}
	H5Aclose(attr);
	return text;
}
/* ------- end ---------------------------- h5outRead -------------- */

void h5outI32(H5Out *out, const char *path, const char *dims, const int *data, const char *units, const char *long_name)
{
	if (h5outFailed(out)) return;
	dataset(out, path, dims, H5T_STD_I32LE, H5T_NATIVE_INT, data, countOf(out, dims), units, long_name, FALSE, 0);
}

void h5outU8(H5Out *out, const char *path, const char *dims, const unsigned char *data, const char *units, const char *long_name)
{
	if (h5outFailed(out)) return;
	dataset(out, path, dims, H5T_STD_U8LE, H5T_NATIVE_UCHAR, data, countOf(out, dims), units, long_name, FALSE, 0);
}

bool_t h5outReadU8(H5Out *out, const char *path, unsigned char *buf, size_t n)
{
	return readDataset(out, path, H5T_NATIVE_UCHAR, buf, n);
}

/* ------- begin -------------------------- h5outOpenRead ---------- */

/* --- A published file opened for reading (the checkpoint of rh --restart, Q-113): the file itself, not its
	   .tmp, and h5outCloseRead leaves it alone. A file that is not HDF5 (truncated, damaged) is RH_E_DATA -- */

rh_status h5outOpenRead(RHState *rh, const char *who, const char *path, H5Out **result)
{
	H5Out *out = (H5Out *) callocOrAbort(1, sizeof(H5Out));

	out->file = -1;
	quietOn(out);
	out->path = copyString(path);
	out->tmp  = copyString(path);
	out->dcpl = out->gcpl = -1;
	out->file             = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
	if (out->file < 0) {
		freeOut(out);
		return Fail(rh, RH_E_DATA, who, "Unable to open %s as an HDF5 file (missing, truncated or damaged)", path);
	}
	*result = out;
	return RH_OK;
}

void h5outCloseRead(H5Out *out)
{
	if (out->file >= 0) H5Fclose(out->file);
	out->file = -1;
	freeOut(out);
}
/* ------- end ---------------------------- h5outOpenRead ---------- */

void h5outStrings(H5Out *out, const char *path, const char *dims, const char *const *str, size_t n, const char *long_name)
{
	size_t width = 1, k, len;
	char  *buf;
	hid_t  type;

	if (h5outFailed(out) || n == 0) return;
	for (k = 0; k < n; k++)
		if ((len = strlen(str[k])) > width) width = len;
	buf = (char *) callocOrAbort(n, width);
	for (k = 0; k < n; k++) memcpy(buf + k * width, str[k], strlen(str[k]));
	type = H5Tcopy(H5T_C_S1);
	if (type < 0 || H5Tset_size(type, 1) < 0 || H5Tset_strpad(type, H5T_STR_NULLTERM) < 0) {
		fail(out, "creating a string type", path);
	} else {
		dataset(out, path, dims, type, type, buf, countOf(out, dims) * width, "", long_name, TRUE, width);
	}
	if (type >= 0) H5Tclose(type);
	free(buf);
}
/* ------- end ---------------------------- h5outDataset ----------- */

/* ------- begin -------------------------- h5outAttr -------------- */

/* an attribute that is in the file already (a file opened by h5outAppend) is made again */
static void attrReplace(H5Out *out, const char *path, const char *name)
{
	const char *where = (path[0] == '\0') ? "/" : path;
	htri_t      exists;

	if (!out->append) return;
	if ((exists = H5Aexists_by_name(out->file, where, name, H5P_DEFAULT)) < 0)
		fail(out, "H5Aexists_by_name", name);
	else if (exists > 0 && H5Adelete_by_name(out->file, where, name, H5P_DEFAULT) < 0)
		fail(out, "H5Adelete_by_name", name);
}

static void attrNumber(H5Out *out, const char *path, const char *name, hid_t ftype, hid_t mtype, const void *value)
{
	hid_t space, attr;

	if (h5outFailed(out)) return;
	if (path[0] != '\0') groupMake(out, path, FALSE); /* (a group that has no dataset yet) */
	if (h5outFailed(out)) return;
	attrReplace(out, path, name);
	if (h5outFailed(out)) return;
	if ((space = H5Screate(H5S_SCALAR)) < 0) {
		fail(out, "H5Screate", path);
		return;
	}
	if ((attr = H5Acreate_by_name(out->file, (path[0] == '\0') ? "/" : path, name, ftype, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)) < 0) {
		fail(out, "H5Acreate_by_name", name);
	} else {
		if (H5Awrite(attr, mtype, value) < 0) fail(out, "H5Awrite", name);
		if (H5Aclose(attr) < 0) fail(out, "H5Aclose", name);
	}
	H5Sclose(space);
}

void h5outAttrString(H5Out *out, const char *path, const char *name, const char *value)
{
	hid_t  type, space, attr;
	size_t size = strlen(value) + 1;

	if (h5outFailed(out)) return;
	if (path[0] != '\0') groupMake(out, path, FALSE);
	if (h5outFailed(out)) return;
	attrReplace(out, path, name);
	if (h5outFailed(out)) return;
	type  = H5Tcopy(H5T_C_S1);
	space = H5Screate(H5S_SCALAR);
	if (type < 0 || space < 0 || H5Tset_size(type, size) < 0 || H5Tset_strpad(type, H5T_STR_NULLTERM) < 0) {
		fail(out, "creating a string attribute", name);
	} else if ((attr = H5Acreate_by_name(out->file, (path[0] == '\0') ? "/" : path, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)) < 0) {
		fail(out, "H5Acreate_by_name", name);
	} else {
		if (H5Awrite(attr, type, value) < 0) fail(out, "H5Awrite", name);
		if (H5Aclose(attr) < 0) fail(out, "H5Aclose", name);
	}
	if (type >= 0) H5Tclose(type);
	if (space >= 0) H5Sclose(space);
}

void h5outAttrF64(H5Out *out, const char *path, const char *name, double value)
{
	attrNumber(out, path, name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, &value);
}

void h5outAttrI32(H5Out *out, const char *path, const char *name, int value)
{
	attrNumber(out, path, name, H5T_STD_I32LE, H5T_NATIVE_INT, &value);
}

void h5outAttrBool(H5Out *out, const char *path, const char *name, bool_t value)
{
	signed char v = value ? 1 : 0;

	attrNumber(out, path, name, H5T_STD_I8LE, H5T_NATIVE_SCHAR, &v);
}
/* ------- end ---------------------------- h5outAttr -------------- */

/* --- Release what the HDF5 library keeps for the process (its free lists and caches), once nothing is open; a client
	   that measures its heap calls this before it does (Q-122) -- ---------- */

void rhReleaseH5(void)
{
	H5close();
}
