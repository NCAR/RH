/* ------- file: -------------------------- h5out.c ------------------

	   The HDF5 layer of the output files (h5out.h, rh_io, Q-99).

	   Only functions of the same signature in HDF5 1.14 and 2.x, with
	   their numbers (H5Dcreate2, H5Gcreate2, H5Acreate2,
	   H5Acreate_by_name); no macro that maps to a version by the API
	   level.

	   --------------------------                      ----------RH-- */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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
} Dim;

struct H5Out {
	hid_t file;
	char *path, *tmp;
	char  err[640]; /* the first failure, "" if none */
	Dim  *dim;
	int   Ndim, Ndimalloc;
	hid_t dcpl; /* of the datasets with a whole write: no fill, no times */
	hid_t gcpl;
};

/* ------- begin -------------------------- failure ---------------- */

static void fail(H5Out *out, const char *what, const char *object)
{
	if (out->err[0] == '\0') snprintf(out->err, sizeof out->err, "%s failed for %s", what, object);
}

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
	hid_t  fapl;
	size_t len = strlen(path);

	/* --- The error stack of HDF5 is not printed: the failure is
		   reported with the file in the message of the status -- --- */

	H5Eset_auto2(H5E_DEFAULT, NULL, NULL);

	out       = (H5Out *) callocOrAbort(1, sizeof(H5Out));
	out->file = -1;
	out->path = copyString(path);
	out->tmp  = (char *) mallocOrAbort(len + 5);
	snprintf(out->tmp, len + 5, "%s.tmp", path);

	fapl = H5Pcreate(H5P_FILE_ACCESS);
	if (fapl >= 0) {
		if (H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110) < 0) fail(out, "H5Pset_libver_bounds", path);
		/* (no times in the file: there are none in the superblock, and the objects below get none) */
		out->file = H5Fcreate(out->tmp, H5F_ACC_TRUNC, H5P_DEFAULT, fapl);
		H5Pclose(fapl);
	}
	out->dcpl = H5Pcreate(H5P_DATASET_CREATE);
	out->gcpl = H5Pcreate(H5P_GROUP_CREATE);
	if (out->file < 0 || out->dcpl < 0 || out->gcpl < 0) {
		Fail(rh, RH_E_DATA, who, "Unable to create the HDF5 file %s", out->tmp);
		if (out->file >= 0) H5Fclose(out->file);
		out->file = -1;
		h5outDiscard(out);
		return RH_E_DATA;
	}
	if (H5Pset_obj_track_times(out->dcpl, 0) < 0 || H5Pset_fill_time(out->dcpl, H5D_FILL_TIME_NEVER) < 0 ||
		H5Pset_obj_track_times(out->gcpl, 0) < 0)
		fail(out, "setting the property lists", path);

	attrString(out, out->file, "the root", "rh_file", kind);
	attrString(out, out->file, "the root", "rh_schema", H5OUT_SCHEMA);
	attrString(out, out->file, "the root", "rh_version", (RH_GIT_DESCRIBE)[0] != '\0' ? RH_GIT_DESCRIBE : RH_VERSION);
	attrString(out, out->file, "the root", "geometry", geometry);
	*result = out;
	return RH_OK;
}
/* ------- end ---------------------------- h5outOpen -------------- */

/* ------- begin -------------------------- rootTimes -------------- */

/* --- The group and dataset creation lists turn the times off for every
	   object the writer creates, but not for the root group, which HDF5
	   makes with the default list: its object header holds four
	   time stamps (access, modification, change, birth), so the same
	   data written a second later is other bytes. After the file is closed
	   they are set to 0 in place, and the checksum of that header chunk
	   (lookup3, as H5_checksum_metadata) is made again. The header is
	   read as the format has it (superblock version 2 or 3 with 8-byte
	   addresses, object header version 2) and left as it is unless its
	   stored checksum is what this function computes of it, so that a
	   layout it does not know is not damaged -- ---------------------- */

#define ROT(x, k) (((x) << (k)) | ((x) >> (32 - (k))))

static uint32_t lookup3(const unsigned char *k, size_t length)
{
	uint32_t a, b, c;

	a = b = c = 0xdeadbeefu + (uint32_t) length;
	while (length > 12) {
		a += k[0] + ((uint32_t) k[1] << 8) + ((uint32_t) k[2] << 16) + ((uint32_t) k[3] << 24);
		b += k[4] + ((uint32_t) k[5] << 8) + ((uint32_t) k[6] << 16) + ((uint32_t) k[7] << 24);
		c += k[8] + ((uint32_t) k[9] << 8) + ((uint32_t) k[10] << 16) + ((uint32_t) k[11] << 24);
		a -= c;
		a ^= ROT(c, 4);
		c += b;
		b -= a;
		b ^= ROT(a, 6);
		a += c;
		c -= b;
		c ^= ROT(b, 8);
		b += a;
		a -= c;
		a ^= ROT(c, 16);
		c += b;
		b -= a;
		b ^= ROT(a, 19);
		a += c;
		c -= b;
		c ^= ROT(b, 4);
		b += a;
		length -= 12;
		k += 12;
	}
	switch (length) {
	case 12: c += (uint32_t) k[11] << 24; /* fall through */
	case 11: c += (uint32_t) k[10] << 16; /* fall through */
	case 10: c += (uint32_t) k[9] << 8;   /* fall through */
	case 9: c += k[8];                    /* fall through */
	case 8: b += (uint32_t) k[7] << 24;   /* fall through */
	case 7: b += (uint32_t) k[6] << 16;   /* fall through */
	case 6: b += (uint32_t) k[5] << 8;    /* fall through */
	case 5: b += k[4];                    /* fall through */
	case 4: a += (uint32_t) k[3] << 24;   /* fall through */
	case 3: a += (uint32_t) k[2] << 16;   /* fall through */
	case 2: a += (uint32_t) k[1] << 8;    /* fall through */
	case 1: a += k[0]; break;
	case 0: return c;
	}
	c ^= b;
	c -= ROT(b, 14);
	a ^= c;
	a -= ROT(c, 11);
	b ^= a;
	b -= ROT(a, 25);
	c ^= b;
	c -= ROT(b, 16);
	a ^= c;
	a -= ROT(c, 4);
	b ^= a;
	b -= ROT(a, 14);
	c ^= b;
	c -= ROT(b, 24);
	return c;
}

static uint64_t le(const unsigned char *p, int n)
{
	uint64_t v = 0;
	int      k;

	for (k = n - 1; k >= 0; k--) v = (v << 8) | p[k];
	return v;
}

/* TRUE when the times are 0 in the file now (also when they were stored never) */
static bool_t zeroRootTimes(const char *path)
{
	FILE         *fp = fopen(path, "r+b");
	unsigned char sb[48], hdr[8], *chunk = NULL;
	uint64_t      root, size, prefix;
	bool_t        done = FALSE;
	int           flags;

	if (fp == NULL) return FALSE;
	if (fread(sb, 1, sizeof sb, fp) != sizeof sb || memcmp(sb, "\211HDF\r\n\032\n", 8) != 0 || (sb[8] != 2 && sb[8] != 3) || sb[9] != 8 || sb[10] != 8)
		goto out;
	root = le(sb + 36, 8);
	if (fseek(fp, (long) root, SEEK_SET) != 0 || fread(hdr, 1, 8, fp) != 8 || memcmp(hdr, "OHDR", 4) != 0 || hdr[4] != 2) goto out;
	flags = hdr[5];
	if (!(flags & 0x20)) {
		done = TRUE; /* no times stored */
		goto out;
	}
	prefix = 6 + 16 + ((flags & 0x10) ? 4 : 0) + (1u << (flags & 3));
	if (fseek(fp, (long) root, SEEK_SET) != 0) goto out;
	{
		unsigned char first[40];
		int           nsize = 1 << (flags & 3);

		if (prefix > sizeof first || fread(first, 1, prefix, fp) != prefix) goto out;
		size = le(first + prefix - nsize, nsize);
	}
	if (size > ((uint64_t) 1 << 24)) goto out;
	chunk = (unsigned char *) mallocOrAbort(prefix + size + 4);
	if (fseek(fp, (long) root, SEEK_SET) != 0 || fread(chunk, 1, prefix + size + 4, fp) != prefix + size + 4) goto out;
	if (lookup3(chunk, prefix + size) != (uint32_t) le(chunk + prefix + size, 4)) goto out; /* not the layout this knows */
	memset(chunk + 6, 0, 16);
	{
		uint32_t sum = lookup3(chunk, prefix + size);

		chunk[prefix + size]     = (unsigned char) (sum & 0xff);
		chunk[prefix + size + 1] = (unsigned char) ((sum >> 8) & 0xff);
		chunk[prefix + size + 2] = (unsigned char) ((sum >> 16) & 0xff);
		chunk[prefix + size + 3] = (unsigned char) ((sum >> 24) & 0xff);
	}
	if (fseek(fp, (long) root, SEEK_SET) == 0 && fwrite(chunk, 1, prefix + size + 4, fp) == prefix + size + 4) done = TRUE;
out:
	free(chunk);
	if (fclose(fp) != 0) done = FALSE;
	return done;
}
/* ------- end ---------------------------- rootTimes -------------- */

/* ------- begin -------------------------- h5outFinish ------------ */

static void freeOut(H5Out *out)
{
	int n;

	for (n = 0; n < out->Ndim; n++) {
		if (out->dim[n].id >= 0) H5Dclose(out->dim[n].id);
		free(out->dim[n].name);
	}
	free(out->dim);
	if (out->dcpl >= 0) H5Pclose(out->dcpl);
	if (out->gcpl >= 0) H5Pclose(out->gcpl);
	free(out->path);
	free(out->tmp);
	free(out);
}

static void closeDims(H5Out *out)
{
	int n;

	for (n = 0; n < out->Ndim; n++) {
		if (out->dim[n].id >= 0 && H5Dclose(out->dim[n].id) < 0) fail(out, "H5Dclose", out->dim[n].name);
		out->dim[n].id = -1;
	}
}

void h5outDiscard(H5Out *out)
{
	closeDims(out);
	if (out->file >= 0) H5Fclose(out->file);
	remove(out->tmp);
	freeOut(out);
}

rh_status h5outFinish(RHState *rh, const char *who, H5Out *out)
{
	rh_status status = RH_OK;

	closeDims(out);
	if (H5Fclose(out->file) < 0) fail(out, "H5Fclose", out->path);
	out->file = -1;
	/* (a layout that zeroRootTimes does not know is left as HDF5 wrote it: the file is
		good, only not reproducible to the byte; tests/e2e/hdf5_files.py checks that it is) */
	if (!h5outFailed(out)) (void) zeroRootTimes(out->tmp);
	if (h5outFailed(out)) {
		status = Fail(rh, RH_E_DATA, who, "Unable to write the HDF5 file %s: %s", out->path, out->err);
		remove(out->tmp);
	} else if (rename(out->tmp, out->path) != 0) {
		status = Fail(rh, RH_E_DATA, who, "Unable to rename %s to %s", out->tmp, out->path);
		remove(out->tmp);
	}
	freeOut(out);
	return status;
}
/* ------- end ---------------------------- h5outFinish ------------ */

/* ------- begin -------------------------- h5outDim --------------- */

void h5outDim(H5Out *out, const char *name, size_t n)
{
	char    path[160], text[160];
	hid_t   space, type, dcpl, ds;
	hsize_t len = (hsize_t) n;
	int     k;

	if (h5outFailed(out) || n == 0) return;
	for (k = 0; k < out->Ndim; k++)
		if (strcmp(out->dim[k].name, name) == 0) {
			if (out->dim[k].n != n) {
				char what[200];

				snprintf(what, sizeof what, "dimension %s: lengths %zu and %zu", name, out->dim[k].n, n);
				fail(out, "declaring", what);
			}
			return;
		}
	if (out->Ndim == out->Ndimalloc) {
		out->Ndimalloc = out->Ndimalloc ? 2 * out->Ndimalloc : 32;
		out->dim       = (Dim *) reallocOrAbort(out->dim, (size_t) out->Ndimalloc * sizeof(Dim));
	}
	out->dim[out->Ndim].name = copyString(name);
	out->dim[out->Ndim].n    = n;
	out->dim[out->Ndim].id   = -1;
	k                        = out->Ndim++;

	/* --- A scale without values, as netCDF makes the dimension that has no
		   coordinate variable: the datatype netCDF uses, no storage until
		   written (never), the NAME attribute that says what it is -- --- */

	snprintf(path, sizeof path, "/%s", name);
	snprintf(text, sizeof text, "%s%10zu", H5OUT_NAME_TEXT, n);
	space = H5Screate_simple(1, &len, NULL);
	type  = H5Tcopy(H5T_IEEE_F32BE);
	dcpl  = H5Pcreate(H5P_DATASET_CREATE);
	if (space < 0 || type < 0 || dcpl < 0 || H5Pset_obj_track_times(dcpl, 0) < 0 || H5Pset_fill_time(dcpl, H5D_FILL_TIME_NEVER) < 0 ||
		H5Pset_alloc_time(dcpl, H5D_ALLOC_TIME_LATE) < 0) {
		fail(out, "creating the dimension", name);
	} else if ((ds = H5Dcreate2(out->file, path, type, space, H5P_DEFAULT, dcpl, H5P_DEFAULT)) < 0) {
		fail(out, "H5Dcreate2", path);
	} else {
		out->dim[k].id = ds;
		CHECKED(out, "H5DSset_scale", path, H5DSset_scale(ds, text));
		/* (the number netCDF numbers its dimensions by) */
		{
			hid_t aspace = H5Screate(H5S_SCALAR), attr;
			int   id     = k;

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
}
/* ------- end ---------------------------- h5outDim --------------- */

/* ------- begin -------------------------- h5outGroup ------------- */

void h5outGroup(H5Out *out, const char *path)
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
			}
		}
	}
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
		if (H5Dwrite(ds, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0) fail(out, "H5Dwrite", path);
		for (k = 0; k < nd && !h5outFailed(out); k++)
			if (H5DSattach_scale(ds, out->dim[idx[k]].id, (unsigned) k) < 0) fail(out, "H5DSattach_scale", path);
		addTextAttrs(out, ds, path, units, long_name);
		if (H5Dclose(ds) < 0) fail(out, "H5Dclose", path);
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

void h5outI32(H5Out *out, const char *path, const char *dims, const int *data, const char *units, const char *long_name)
{
	if (h5outFailed(out)) return;
	dataset(out, path, dims, H5T_STD_I32LE, H5T_NATIVE_INT, data, countOf(out, dims), units, long_name, FALSE, 0);
}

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

static void attrNumber(H5Out *out, const char *path, const char *name, hid_t ftype, hid_t mtype, const void *value)
{
	hid_t space, attr;

	if (h5outFailed(out)) return;
	if (path[0] != '\0') h5outGroup(out, path); /* (a group that has no dataset yet) */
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
	if (path[0] != '\0') h5outGroup(out, path);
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
