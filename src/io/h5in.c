/* ------- file: -------------------------- h5in.c -------------------

	   Reading a state.h5 of an earlier run (rh_io, Q-100); see h5in.h.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include <hdf5.h>

#include "rh.h"
#include "error.h"
#include "alloc.h"
#include "h5in.h"

#define H5IN_SCHEMA_MAJOR 1
#define H5IN_MAX_DIMS     8

struct H5In {
	hid_t       file;
	char       *path;
	bool_t      quiet;
	H5E_auto2_t prev_func;
	void       *prev_data;
};

/* ------- begin -------------------------- h5inOpen ---------------- */

static void quietOn(H5In *in)
{
	if (H5Eget_auto2(H5E_DEFAULT, &in->prev_func, &in->prev_data) >= 0) {
		H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
		in->quiet = TRUE;
	}
}

static void quietOff(H5In *in)
{
	if (in->quiet) H5Eset_auto2(H5E_DEFAULT, in->prev_func, in->prev_data);
	in->quiet = FALSE;
}

void h5inClose(H5In *in)
{
	if (in == NULL) return;
	if (in->file >= 0) H5Fclose(in->file);
	quietOff(in);
	free(in->path);
	free(in);
}

const char *h5inPath(const H5In *in)
{
	return in->path;
}

rh_status h5inOpen(RHState *rh, const char *who, const char *path, H5In **out)
{
	H5In *in;
	char  kind[32], schema[32];
	int   major = -1;

	*out     = NULL;
	in       = (H5In *) callocOrAbort(1, sizeof(H5In));
	in->path = (char *) mallocOrAbort(strlen(path) + 1);
	strcpy(in->path, path);
	in->file = -1;
	quietOn(in);
	if ((in->file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT)) < 0) {
		h5inClose(in);
		return Fail(rh, RH_E_DATA, who, "Unable to open input file %s (it is not there, or not an HDF5 file; a restart reads the state.h5 of an earlier run)", path);
	}
	if (!h5inAttrString(in, "", "rh_file", kind, sizeof kind) || strcmp(kind, "state") != 0) {
		h5inClose(in);
		return Fail(rh, RH_E_DATA, who, "%s is not a state file of RH (its root attribute rh_file is %s%s%s, not \"state\")", path,
					(kind[0] != '\0') ? "\"" : "", (kind[0] != '\0') ? kind : "missing", (kind[0] != '\0') ? "\"" : "");
	}
	if (!h5inAttrString(in, "", "rh_schema", schema, sizeof schema) || sscanf(schema, "%d", &major) != 1 || major != H5IN_SCHEMA_MAJOR) {
		h5inClose(in);
		return Fail(rh, RH_E_DATA, who, "%s has the schema version %s, this program reads %d.x (a state file of another version cannot restart this run)", path,
					(schema[0] != '\0') ? schema : "(none)", H5IN_SCHEMA_MAJOR);
	}
	*out = in;
	return RH_OK;
}
/* ------- end ---------------------------- h5inOpen ---------------- */

/* ------- begin -------------------------- queries ---------------- */

bool_t h5inHas(H5In *in, const char *path)
{
	htri_t e = H5Lexists(in->file, path, H5P_DEFAULT);

	return e > 0 && H5Oexists_by_name(in->file, path, H5P_DEFAULT) > 0;
}

typedef struct {
	char **name;
	int    n, alloc;
	hid_t  loc;
} GroupList;

static herr_t addGroup(hid_t g, const char *name, const H5L_info_t *info, void *op)
{
	GroupList *L = (GroupList *) op;
	hid_t      sub;

	(void) info;
	if ((sub = H5Gopen2(g, name, H5P_DEFAULT)) < 0) return 0; /* a dataset */
	H5Gclose(sub);
	if (L->n == L->alloc) {
		L->alloc = L->alloc ? 2 * L->alloc : 8;
		L->name  = (char **) reallocOrAbort(L->name, (size_t) L->alloc * sizeof(char *));
	}
	L->name[L->n] = (char *) mallocOrAbort(strlen(name) + 1);
	strcpy(L->name[L->n++], name);
	return 0;
}

rh_status h5inGroups(RHState *rh, const char *who, H5In *in, const char *group, char ***names, int *n)
{
	GroupList L;
	hid_t     g;
	hsize_t   idx = 0;

	memset(&L, 0, sizeof L);
	*names = NULL;
	*n     = 0;
	if ((g = H5Gopen2(in->file, group, H5P_DEFAULT)) < 0) return Fail(rh, RH_E_DATA, who, "%s has no group /%s", in->path, group);
	if (H5Literate2(g, H5_INDEX_NAME, H5_ITER_INC, &idx, addGroup, &L) < 0) {
		H5Gclose(g);
		h5inFreeNames(L.name, L.n);
		return Fail(rh, RH_E_DATA, who, "Unable to list the group /%s of %s", group, in->path);
	}
	H5Gclose(g);
	*names = L.name;
	*n     = L.n;
	return RH_OK;
}

void h5inFreeNames(char **names, int n)
{
	int k;

	for (k = 0; k < n; k++) free(names[k]);
	free(names);
}

static hid_t openAttr(H5In *in, const char *path, const char *name)
{
	return H5Aopen_by_name(in->file, (path[0] == '\0') ? "/" : path, name, H5P_DEFAULT, H5P_DEFAULT);
}

bool_t h5inAttrString(H5In *in, const char *path, const char *name, char *text, size_t size)
{
	hid_t  attr, type, mem;
	size_t len;
	char  *buf;
	bool_t ok = FALSE;

	text[0] = '\0';
	if ((attr = openAttr(in, path, name)) < 0) return FALSE;
	if ((type = H5Aget_type(attr)) >= 0) {
		if (H5Tget_class(type) == H5T_STRING && !H5Tis_variable_str(type) && (len = H5Tget_size(type)) > 0) {
			buf = (char *) callocOrAbort(len + 1, 1);
			if ((mem = H5Tcopy(H5T_C_S1)) >= 0) {
				if (H5Tset_size(mem, len) >= 0 && H5Tset_strpad(mem, H5T_STR_NULLTERM) >= 0 && H5Aread(attr, mem, buf) >= 0) {
					snprintf(text, size, "%s", buf);
					ok = TRUE;
				}
				H5Tclose(mem);
			}
			free(buf);
		}
		if (H5Tget_class(type) == H5T_STRING && H5Tis_variable_str(type)) { /* written by another tool (h5py, netCDF) */
			char *vl = NULL;

			if ((mem = H5Tcopy(H5T_C_S1)) >= 0) {
				if (H5Tset_size(mem, H5T_VARIABLE) >= 0 && H5Tset_cset(mem, H5Tget_cset(type)) >= 0 && H5Aread(attr, mem, &vl) >= 0 && vl != NULL) {
					snprintf(text, size, "%s", vl);
					ok = TRUE;
				}
				if (vl != NULL) H5free_memory(vl);
				H5Tclose(mem);
			}
		}
		H5Tclose(type);
	}
	H5Aclose(attr);
	return ok;
}

bool_t h5inAttrI32(H5In *in, const char *path, const char *name, int *value)
{
	hid_t  attr = openAttr(in, path, name);
	bool_t ok;

	if (attr < 0) return FALSE;
	ok = H5Aread(attr, H5T_NATIVE_INT, value) >= 0;
	H5Aclose(attr);
	return ok;
}

bool_t h5inAttrF64(H5In *in, const char *path, const char *name, double *value)
{
	hid_t  attr = openAttr(in, path, name);
	bool_t ok;

	if (attr < 0) return FALSE;
	ok = H5Aread(attr, H5T_NATIVE_DOUBLE, value) >= 0;
	H5Aclose(attr);
	return ok;
}

bool_t h5inDims(H5In *in, const char *path, int *rank, size_t dims[8])
{
	hid_t   ds, sp;
	hsize_t d[H5IN_MAX_DIMS];
	int     r, k;
	bool_t  ok = FALSE;

	if (H5Lexists(in->file, path, H5P_DEFAULT) <= 0 || (ds = H5Dopen2(in->file, path, H5P_DEFAULT)) < 0) return FALSE;
	if ((sp = H5Dget_space(ds)) >= 0) {
		r = H5Sget_simple_extent_ndims(sp);
		if (r >= 0 && r <= H5IN_MAX_DIMS && H5Sget_simple_extent_dims(sp, d, NULL) >= 0) {
			*rank = r;
			for (k = 0; k < r; k++) dims[k] = (size_t) d[k];
			ok = TRUE;
		}
		H5Sclose(sp);
	}
	H5Dclose(ds);
	return ok;
}
/* ------- end ---------------------------- queries ---------------- */

/* ------- begin -------------------------- reading ---------------- */

static size_t countOf(const size_t dims[8], int rank)
{
	size_t n = 1;
	int    k;

	for (k = 0; k < rank; k++) n *= dims[k];
	return n;
}

static rh_status readNumbers(RHState *rh, const char *who, H5In *in, const char *path, size_t count, hid_t memtype, size_t item, void **data)
{
	hid_t  ds;
	int    rank = 0;
	size_t dims[8], have;

	*data = NULL;
	if (!h5inDims(in, path, &rank, dims)) return Fail(rh, RH_E_DATA, who, "%s has no dataset /%s", in->path, path);
	have = countOf(dims, rank);
	if (have != count)
		return Fail(rh, RH_E_DATA, who, "/%s of %s has %zu values, this run needs %zu", path, in->path, have, count);
	if ((ds = H5Dopen2(in->file, path, H5P_DEFAULT)) < 0) return Fail(rh, RH_E_DATA, who, "Unable to open /%s of %s", path, in->path);
	*data = mallocOrAbort((count > 0 ? count : 1) * item);
	if (count > 0 && H5Dread(ds, memtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, *data) < 0) {
		H5Dclose(ds);
		free(*data);
		*data = NULL;
		return Fail(rh, RH_E_DATA, who, "Unable to read /%s of %s", path, in->path);
	}
	H5Dclose(ds);
	return RH_OK;
}

rh_status h5inReadF64(RHState *rh, const char *who, H5In *in, const char *path, size_t count, double **data)
{
	return readNumbers(rh, who, in, path, count, H5T_NATIVE_DOUBLE, sizeof(double), (void **) data);
}

rh_status h5inReadF64Into(RHState *rh, const char *who, H5In *in, const char *path, size_t count, double *buf)
{
	hid_t  ds;
	int    rank = 0;
	size_t dims[8], have;

	if (!h5inDims(in, path, &rank, dims)) return Fail(rh, RH_E_DATA, who, "%s has no dataset /%s", in->path, path);
	have = countOf(dims, rank);
	if (have != count)
		return Fail(rh, RH_E_DATA, who, "/%s of %s has %zu values, this run needs %zu", path, in->path, have, count);
	if ((ds = H5Dopen2(in->file, path, H5P_DEFAULT)) < 0) return Fail(rh, RH_E_DATA, who, "Unable to open /%s of %s", path, in->path);
	if (count > 0 && H5Dread(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) < 0) {
		H5Dclose(ds);
		return Fail(rh, RH_E_DATA, who, "Unable to read /%s of %s", path, in->path);
	}
	H5Dclose(ds);
	return RH_OK;
}

rh_status h5inReadI32(RHState *rh, const char *who, H5In *in, const char *path, size_t count, int **data)
{
	return readNumbers(rh, who, in, path, count, H5T_NATIVE_INT, sizeof(int), (void **) data);
}

rh_status h5inReadStrings(RHState *rh, const char *who, H5In *in, const char *path, size_t n, char ***str)
{
	hid_t  ds, type;
	int    rank = 0;
	size_t dims[8], width, k;
	char  *buf;
	bool_t ok;

	*str = NULL;
	if (!h5inDims(in, path, &rank, dims)) return Fail(rh, RH_E_DATA, who, "%s has no dataset /%s", in->path, path);
	if (rank != 2 || dims[0] != n)
		return Fail(rh, RH_E_DATA, who, "/%s of %s has %zu strings, this run needs %zu", path, in->path, (rank >= 1) ? dims[0] : (size_t) 0, n);
	width = dims[1];
	if ((ds = H5Dopen2(in->file, path, H5P_DEFAULT)) < 0) return Fail(rh, RH_E_DATA, who, "Unable to open /%s of %s", path, in->path);
	buf  = (char *) callocOrAbort(n * width + 1, 1);
	type = H5Tcopy(H5T_C_S1);
	ok   = type >= 0 && H5Tset_size(type, 1) >= 0 && H5Tset_strpad(type, H5T_STR_NULLTERM) >= 0 &&
		 H5Dread(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
	if (type >= 0) H5Tclose(type);
	H5Dclose(ds);
	if (!ok) {
		free(buf);
		return Fail(rh, RH_E_DATA, who, "Unable to read /%s of %s", path, in->path);
	}
	*str = (char **) mallocOrAbort((n > 0 ? n : 1) * sizeof(char *));
	for (k = 0; k < n; k++) {
		(*str)[k] = (char *) callocOrAbort(width + 1, 1);
		memcpy((*str)[k], buf + k * width, width);
	}
	free(buf);
	return RH_OK;
}
/* ------- end ---------------------------- reading ---------------- */

/* ------- end ---------------------------- h5in.c ------------------ */
