/* ------- file: -------------------------- h5cube.c ------------------

	   The cube of an RH 1.5D atmosphere, read by column (h5cube.h, Q-89).

	   --------------------------                      ----------RH-- */

#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <hdf5.h>

#include "rh.h"
#include "constant.h"
#include "error.h"
#include "alloc.h"
#include "inputs.h"
#include "atmosio.h"
#include "h5cube.h"

#define CUBE_MAX_DIMS 8

struct CubeReader {
	hid_t       file;
	char       *path;
	bool_t      quiet;
	H5E_auto2_t prev_func;
	void       *prev_data;
	CubeInfo    info;
	hid_t       dT, dV, dVt, dNe, dNH, dZ, dBx, dBy, dBz;
	double     *x, *y; /* the selected coordinates */
	double     *zTop;  /* z of a (nt, nz) cube */
	double     *vbuf;  /* nz values: the scan */
};

/* ------- begin -------------------------- quiet ------------------- */

static void quietOn(CubeReader *c)
{
	if (H5Eget_auto2(H5E_DEFAULT, &c->prev_func, &c->prev_data) >= 0) {
		H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
		c->quiet = TRUE;
	}
}

static void quietOff(CubeReader *c)
{
	if (c->quiet) H5Eset_auto2(H5E_DEFAULT, c->prev_func, c->prev_data);
	c->quiet = FALSE;
}
/* ------- end ---------------------------- quiet ------------------- */

/* ------- begin -------------------------- close ------------------- */

static void closeDataset(hid_t *d)
{
	if (*d >= 0) H5Dclose(*d);
	*d = -1;
}

void cubeClose(CubeReader *c)
{
	if (c == NULL) return;
	closeDataset(&c->dT);
	closeDataset(&c->dV);
	closeDataset(&c->dVt);
	closeDataset(&c->dNe);
	closeDataset(&c->dNH);
	closeDataset(&c->dZ);
	closeDataset(&c->dBx);
	closeDataset(&c->dBy);
	closeDataset(&c->dBz);
	if (c->file >= 0) H5Fclose(c->file);
	quietOff(c);
	free(c->path);
	free(c->x);
	free(c->y);
	free(c->zTop);
	free(c->vbuf);
	free(c);
}

const CubeInfo *cubeInfo(const CubeReader *c)
{
	return &c->info;
}

const double *cubeX(const CubeReader *c)
{
	return c->x;
}

const double *cubeY(const CubeReader *c)
{
	return c->y;
}

int cubeIndexX(const CubeReader *c, int cx)
{
	return c->info.xStart + cx * c->info.xStep;
}

int cubeIndexY(const CubeReader *c, int cy)
{
	return c->info.yStart + cy * c->info.yStep;
}

void cubeColumnFree(CubeColumn *col)
{
	free(col->z);
	free(col->T);
	free(col->vz);
	free(col->vturb);
	free(col->ne);
	free(col->nH);
	free(col->Bx);
	free(col->By);
	free(col->Bz);
	memset(col, 0, sizeof *col);
}
/* ------- end ---------------------------- close ------------------- */

/* ------- begin -------------------------- attributes -------------- */

static bool_t attrInt(hid_t obj, const char *name, int *value)
{
	hid_t  a = H5Aopen(obj, name, H5P_DEFAULT);
	hid_t  t;
	bool_t ok = FALSE;

	if (a < 0) return FALSE;
	t = H5Aget_type(a);
	if (t >= 0) {
		if (H5Tget_class(t) == H5T_INTEGER || H5Tget_class(t) == H5T_FLOAT) {
			double v = 0.0;

			ok = (H5Aread(a, H5T_NATIVE_DOUBLE, &v) >= 0);
			if (ok) *value = (int) v;
		}
		H5Tclose(t);
	}
	H5Aclose(a);
	return ok;
}

/* the string attribute (fixed or variable length): 1 read, 0 there is none,
   -1 there is one that cannot be read as a text (not a string, or longer than a units text can be) */
static int attrString(hid_t obj, const char *name, char *text, size_t size)
{
	hid_t  a, t, mt;
	bool_t ok = FALSE;

	text[0] = '\0';
	if (H5Aexists(obj, name) <= 0) return 0;
	if ((a = H5Aopen(obj, name, H5P_DEFAULT)) < 0) return -1;
	t = H5Aget_type(a);
	if (t >= 0 && H5Tget_class(t) == H5T_STRING) {
		if (H5Tis_variable_str(t) > 0) {
			char *p = NULL;

			mt = H5Tcopy(t); /* (the file's type: a text of another character set would not convert) */
			if (mt >= 0 && H5Aread(a, mt, &p) >= 0 && p != NULL) {
				snprintf(text, size, "%s", p);
				H5free_memory(p);
				ok = TRUE;
			}
			if (mt >= 0) H5Tclose(mt);
		} else {
			size_t n = H5Tget_size(t);
			char   buf[120]; /* (a units text is short; a longer one is refused) */

			memset(buf, 0, sizeof buf);
			mt = H5Tcopy(t);
			if (n < sizeof buf && mt >= 0 && H5Aread(a, mt, buf) >= 0) {
				snprintf(text, size, "%s", buf);
				ok = TRUE;
			}
			if (mt >= 0) H5Tclose(mt);
		}
	}
	if (t >= 0) H5Tclose(t);
	H5Aclose(a);
	return ok ? 1 : -1;
}

/* the text of a units attribute without blanks and signs of power, lower case */
static void normalizeUnits(char *s)
{
	char *w = s;

	for (; *s != '\0'; s++)
		if (*s != ' ' && *s != '^' && *s != '*' && *s != '.' && *s != '_') *w++ = (char) tolower((unsigned char) *s);
	*w = '\0';
}

static bool_t unitsIn(const char *u, const char *const *ok)
{
	for (; *ok != NULL; ok++)
		if (!strcmp(u, *ok)) return TRUE;
	return FALSE;
}
/* ------- end ---------------------------- attributes -------------- */

/* ------- begin -------------------------- datasets ---------------- */

static int dimsOf(hid_t ds, hsize_t dims[CUBE_MAX_DIMS])
{
	hid_t sp = H5Dget_space(ds);
	int   r  = -1;

	if (sp >= 0) {
		r = H5Sget_simple_extent_ndims(sp);
		if (r > CUBE_MAX_DIMS || H5Sget_simple_extent_dims(sp, dims, NULL) < 0) r = -1;
		H5Sclose(sp);
	}
	return r;
}

static const char *describeDims(const hsize_t *d, int r, char *text, size_t size)
{
	size_t n = 0;
	int    k;

	text[0] = '\0';
	n += (size_t) snprintf(text + n, size - n, "(");
	for (k = 0; k < r && n < size; k++) n += (size_t) snprintf(text + n, size - n, "%s%llu", k ? ", " : "", (unsigned long long) d[k]);
	snprintf(text + n, size - n, ")");
	return text;
}

/* open a required dataset */
static rh_status openRequired(RHState *rh, const char *who, CubeReader *c, const char *name, hid_t *ds)
{
	if ((*ds = H5Dopen2(c->file, name, H5P_DEFAULT)) < 0)
		return Fail(rh, RH_E_INPUT, who,
					"The atmosphere cube %s has no dataset \"%s\" (the layout is that of RH 1.5D: temperature, velocity_z, electron_density,"
					" hydrogen_populations and z, all in SI)",
					c->path, name);
	return RH_OK;
}

/* a dataset of (nt, nx, ny, nz) */
static rh_status checkShape4(RHState *rh, const char *who, const CubeReader *c, const char *name, hid_t ds)
{
	hsize_t d[CUBE_MAX_DIMS];
	int     r = dimsOf(ds, d);
	char    text[160];

	if (r != 4 || d[0] != (hsize_t) c->info.nt || d[1] != (hsize_t) c->info.nx || d[2] != (hsize_t) c->info.ny || d[3] != (hsize_t) c->info.nz)
		return Fail(rh, RH_E_INPUT, who, "%s of the cube %s has the shape %s, the others (nt, nx, ny, nz) = (%d, %d, %d, %d)", name, c->path,
					describeDims(d, (r < 0) ? 0 : r, text, sizeof text), c->info.nt, c->info.nx, c->info.ny, c->info.nz);
	return RH_OK;
}

static rh_status checkUnits(RHState *rh, const char *who, const CubeReader *c, const char *name, hid_t ds, const char *const *ok, const char *si)
{
	char text[128], norm[128];
	int  got = attrString(ds, "units", text, sizeof text);

	if (got == 0) return RH_OK;
	if (got < 0)
		return Fail(rh, RH_E_INPUT, who, "%s of the cube %s has a units attribute that is not a short text: the cube must be in SI (%s)",
					name, c->path, si);
	snprintf(norm, sizeof norm, "%s", text);
	normalizeUnits(norm);
	if (norm[0] == '\0' || unitsIn(norm, ok)) return RH_OK;
	return Fail(rh, RH_E_INPUT, who,
				"%s of the cube %s has the units \"%s\": the cube must be in SI (%s). Convert the cube, or remove the attribute if the"
				" units are SI",
				name, c->path, text, si);
}

/* the selection of one axis: Python's range, the end exclusive; -1 end: all */
static rh_status selectRange(RHState *rh, const char *who, const CubeReader *c, const char *axis, int n, int start, int end, int step, int *e,
							 int *count)
{
	if (start >= n)
		return Fail(rh, RH_E_INPUT, who, "columns.%s_start = %d is not below n%s = %d of the cube %s", axis, start, axis, n, c->path);
	if (end < 0) end = n;
	if (end > n)
		return Fail(rh, RH_E_INPUT, who, "columns.%s_end = %d is above n%s = %d of the cube %s (the end is exclusive)", axis, end, axis, n, c->path);
	if (end <= start) return Fail(rh, RH_E_INPUT, who, "columns.%s_end = %d is not above columns.%s_start = %d", axis, end, axis, start);
	*e     = end;
	*count = (end - start + step - 1) / step;
	return RH_OK;
}

static rh_status readVector(RHState *rh, const char *who, const CubeReader *c, const char *name, hid_t ds, hsize_t n, double *out)
{
	(void) n;
	if (H5Dread(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) < 0)
		return Fail(rh, RH_E_DATA, who, "Unable to read %s of the cube %s", name, c->path);
	return RH_OK;
}

/* z of one column decreasing (top first) and finite */
static rh_status checkZ(RHState *rh, const char *who, const CubeReader *c, const double *z, int nz, const char *where)
{
	int k;

	for (k = 0; k < nz; k++)
		if (!isfinite(z[k])) return Fail(rh, RH_E_DATA, who, "z of the cube %s is not finite at depth point %d%s", c->path, k, where);
	for (k = 1; k < nz; k++)
		if (!(z[k] < z[k - 1]))
			return Fail(rh, RH_E_INPUT, who,
						"z of the cube %s does not decrease with the depth index%s (z[%d] = %g, z[%d] = %g): the cube must have the top of the"
						" atmosphere at index 0 and z decreasing, as RH 1.5D has it; a cube that is bottom first is refused, not turned over",
						c->path, where, k - 1, z[k - 1], k, z[k]);
	return RH_OK;
}
/* ------- end ---------------------------- datasets ---------------- */

/* ------- begin -------------------------- cubeOpen ---------------- */

static rh_status openCube(RHState *rh, const char *who, CubeReader *c, const ColumnsOptions *co, bool_t hydrogenLte)
{
	hsize_t d[CUBE_MAX_DIMS];
	int     r, v, top, bottom;
	char    text[160];
	int     nt, nx, ny, nz, nhydr;
	hid_t   ds;

	/* --- The datasets that are required, and the shape that they give -- */

	RH_TRY(openRequired(rh, who, c, "hydrogen_populations", &c->dNH));
	r = dimsOf(c->dNH, d);
	if (r != 5)
		return Fail(rh, RH_E_INPUT, who, "hydrogen_populations of the cube %s has the shape %s, (nt, nhydr, nx, ny, nz) is expected", c->path,
					describeDims(d, (r < 0) ? 0 : r, text, sizeof text));
	nt = (int) d[0], nhydr = (int) d[1], nx = (int) d[2], ny = (int) d[3], nz = (int) d[4];
	if (nt < 1 || nx < 1 || ny < 1 || nz < 2)
		return Fail(rh, RH_E_INPUT, who, "hydrogen_populations of the cube %s has the shape %s: no snapshot, column or depth point to solve (nz >= 2)",
					c->path, describeDims(d, r, text, sizeof text));
	c->info.nt    = nt;
	c->info.nx    = nx;
	c->info.ny    = ny;
	c->info.nz    = nz;
	c->info.nhydr = nhydr;
	if (nhydr != 1 && nhydr != 6)
		return Fail(rh, RH_E_INPUT, who, "hydrogen_populations of the cube %s has nhydr = %d: 6 (the populations of the 6 levels of the hydrogen atom) or"
										 " 1 (the total, with background.hydrogen_lte = true) are the cases of this program",
					c->path, nhydr);
	if (nhydr == 1 && !hydrogenLte)
		return Fail(rh, RH_E_INPUT, who,
					"The cube %s has nhydr = 1 (the total hydrogen density only): set background.hydrogen_lte = true, which takes the hydrogen"
					" populations in LTE from it. The run does not set it for you",
					c->path);
	RH_TRY(openRequired(rh, who, c, "temperature", &c->dT));
	RH_TRY(openRequired(rh, who, c, "velocity_z", &c->dV));
	RH_TRY(openRequired(rh, who, c, "electron_density", &c->dNe));
	RH_TRY(openRequired(rh, who, c, "z", &c->dZ));
	RH_TRY(checkShape4(rh, who, c, "temperature", c->dT));
	RH_TRY(checkShape4(rh, who, c, "velocity_z", c->dV));
	RH_TRY(checkShape4(rh, who, c, "electron_density", c->dNe));
	if ((c->dVt = H5Dopen2(c->file, "velocity_turbulent", H5P_DEFAULT)) >= 0) RH_TRY(checkShape4(rh, who, c, "velocity_turbulent", c->dVt));

	/* --- z: (nt, nz) or (nt, nx, ny, nz) -- ------------------------- */

	r = dimsOf(c->dZ, d);
	if (r == 2 && d[0] == (hsize_t) nt && d[1] == (hsize_t) nz) {
		c->info.zPerColumn = FALSE;
	} else if (r == 4 && d[0] == (hsize_t) nt && d[1] == (hsize_t) nx && d[2] == (hsize_t) ny && d[3] == (hsize_t) nz) {
		c->info.zPerColumn = TRUE;
	} else {
		return Fail(rh, RH_E_INPUT, who, "z of the cube %s has the shape %s, (nt, nz) or (nt, nx, ny, nz) = (%d, %d, %d, %d) is expected", c->path,
					describeDims(d, (r < 0) ? 0 : r, text, sizeof text), nt, nx, ny, nz);
	}

	/* --- The selection -- -------------------------------------------- */

	if (co->snapshot >= nt)
		return Fail(rh, RH_E_INPUT, who, "columns.snapshot = %d is not below nt = %d of the cube %s", co->snapshot, nt, c->path);
	c->info.snapshot = co->snapshot;
	c->info.xStart   = co->xStart;
	c->info.xStep    = co->xStep;
	c->info.yStart   = co->yStart;
	c->info.yStep    = co->yStep;
	RH_TRY(selectRange(rh, who, c, "x", nx, co->xStart, co->xEnd, co->xStep, &c->info.xEnd, &c->info.nxSel));
	RH_TRY(selectRange(rh, who, c, "y", ny, co->yStart, co->yEnd, co->yStep, &c->info.yEnd, &c->info.nySel));

	/* --- Attributes: the field, the boundaries. has_B is 0 when the cube does not say -- */

	if (!attrInt(c->file, "has_B", &v)) v = 0;
	c->info.hasB = (v != 0);
	if (c->info.hasB) {
		RH_TRY(openRequired(rh, who, c, "B_x", &c->dBx));
		RH_TRY(openRequired(rh, who, c, "B_y", &c->dBy));
		RH_TRY(openRequired(rh, who, c, "B_z", &c->dBz));
		RH_TRY(checkShape4(rh, who, c, "B_x", c->dBx));
		RH_TRY(checkShape4(rh, who, c, "B_y", c->dBy));
		RH_TRY(checkShape4(rh, who, c, "B_z", c->dBz));
	}
	if (!attrInt(c->file, "boundary_top", &top)) top = 0;
	if (!attrInt(c->file, "boundary_bottom", &bottom)) bottom = 1;
	if (top != 0 || bottom != 1) {
		if ((top != 0 && top != 1) || (bottom != 0 && bottom != 1))
			return Fail(rh, RH_E_INPUT, who, "boundary_top = %d and boundary_bottom = %d of the cube %s: only 0 (zero radiation) and 1 (thermalized) are read",
						top, bottom, c->path);
		return Fail(rh, RH_E_INPUT, who,
					"boundary_top = %d and boundary_bottom = %d of the cube %s: the plane_1d operations that every column uses have a zero radiation"
					" at the top (boundary_top = 0) and a thermalized bottom (boundary_bottom = 1) only",
					top, bottom, c->path);
	}

	/* --- Units, when the cube says -- -------------------------------- */

	{
		static const char *const kelvin[]   = {"k", "kelvin", NULL};
		static const char *const meter[]    = {"m", "meter", "meters", "metre", "metres", NULL};
		static const char *const velocity[] = {"m/s", "ms-1", "m/s1", "meter/second", "ms1", NULL};
		static const char *const density[]  = {"m-3", "1/m3", "1/m-3", "m3-1", "per m3", "perm3", NULL};
		static const char *const tesla[]    = {"t", "tesla", NULL};

		RH_TRY(checkUnits(rh, who, c, "temperature", c->dT, kelvin, "K"));
		RH_TRY(checkUnits(rh, who, c, "z", c->dZ, meter, "m"));
		RH_TRY(checkUnits(rh, who, c, "velocity_z", c->dV, velocity, "m s^-1"));
		if (c->dVt >= 0) RH_TRY(checkUnits(rh, who, c, "velocity_turbulent", c->dVt, velocity, "m s^-1"));
		RH_TRY(checkUnits(rh, who, c, "electron_density", c->dNe, density, "m^-3"));
		RH_TRY(checkUnits(rh, who, c, "hydrogen_populations", c->dNH, density, "m^-3"));
		if (c->info.hasB) {
			RH_TRY(checkUnits(rh, who, c, "B_x", c->dBx, tesla, "T"));
			RH_TRY(checkUnits(rh, who, c, "B_y", c->dBy, tesla, "T"));
			RH_TRY(checkUnits(rh, who, c, "B_z", c->dBz, tesla, "T"));
		}
	}

	/* --- z of (nt, nz) is checked here; the other form per column -- */

	if (!c->info.zPerColumn) {
		hsize_t start[2] = {(hsize_t) c->info.snapshot, 0}, count[2] = {1, (hsize_t) nz};
		hid_t   fs, ms;
		hsize_t mdim = (hsize_t) nz;

		RH_TRY(RH_MALLOC(rh, c->zTop, nz));
		fs = H5Dget_space(c->dZ);
		ms = H5Screate_simple(1, &mdim, NULL);
		if (fs < 0 || ms < 0 || H5Sselect_hyperslab(fs, H5S_SELECT_SET, start, NULL, count, NULL) < 0 ||
			H5Dread(c->dZ, H5T_NATIVE_DOUBLE, ms, fs, H5P_DEFAULT, c->zTop) < 0) {
			if (fs >= 0) H5Sclose(fs);
			if (ms >= 0) H5Sclose(ms);
			return Fail(rh, RH_E_DATA, who, "Unable to read z of the cube %s", c->path);
		}
		H5Sclose(fs);
		H5Sclose(ms);
		RH_TRY(checkZ(rh, who, c, c->zTop, nz, ""));
	}

	/* --- The coordinates and the snapshot number, if the cube has them -- */

	c->info.snapshotNumber = c->info.snapshot;
	if ((ds = H5Dopen2(c->file, "snapshot_number", H5P_DEFAULT)) >= 0) {
		hsize_t sd[CUBE_MAX_DIMS];

		if (dimsOf(ds, sd) == 1 && sd[0] == (hsize_t) nt) {
			hsize_t start = (hsize_t) c->info.snapshot, count = 1, one = 1;
			hid_t   fs = H5Dget_space(ds), ms = H5Screate_simple(1, &one, NULL);
			int     value = 0;

			if (fs >= 0 && ms >= 0 && H5Sselect_hyperslab(fs, H5S_SELECT_SET, &start, NULL, &count, NULL) >= 0 &&
				H5Dread(ds, H5T_NATIVE_INT, ms, fs, H5P_DEFAULT, &value) >= 0)
				c->info.snapshotNumber = value;
			if (fs >= 0) H5Sclose(fs);
			if (ms >= 0) H5Sclose(ms);
		}
		H5Dclose(ds);
	}
	{
		static const char *const axis[2] = {"x", "y"};
		int                      a, k;

		for (a = 0; a < 2; a++) {
			int      n = (a == 0) ? nx : ny, nsel = (a == 0) ? c->info.nxSel : c->info.nySel;
			int      first = (a == 0) ? c->info.xStart : c->info.yStart, step = (a == 0) ? c->info.xStep : c->info.yStep;
			double **dst = (a == 0) ? &c->x : &c->y;
			hsize_t  sd[CUBE_MAX_DIMS];

			if ((ds = H5Dopen2(c->file, axis[a], H5P_DEFAULT)) < 0) continue;
			if (dimsOf(ds, sd) == 1 && sd[0] == (hsize_t) n) {
				double   *all = NULL;
				rh_status st;

				if ((st = RH_MALLOC(rh, all, n)) != RH_OK) {
					H5Dclose(ds);
					return st;
				}
				if (readVector(rh, who, c, axis[a], ds, sd[0], all) == RH_OK) {
					if ((st = RH_MALLOC(rh, *dst, nsel)) != RH_OK) {
						free(all);
						H5Dclose(ds);
						return st;
					}
					for (k = 0; k < nsel; k++) (*dst)[k] = all[first + k * step];
				} else {
					ClearError(rh); /* (no coordinates: the dimension has none) */
				}
				free(all);
			}
			H5Dclose(ds);
		}
	}
	RH_TRY(RH_MALLOC(rh, c->vbuf, nz));
	return RH_OK;
}

rh_status cubeOpen(RHState *rh, const char *who, const char *path, const ColumnsOptions *co, bool_t hydrogenLte, CubeReader **out)
{
	CubeReader *c;
	rh_status   status;

	*out = NULL;
	if ((status = RH_CALLOC(rh, c, 1)) != RH_OK) return status;
	c->file = c->dT = c->dV = c->dVt = c->dNe = c->dNH = c->dZ = c->dBx = c->dBy = c->dBz = -1;
	if ((status = RH_MALLOC(rh, c->path, strlen(path) + 1)) != RH_OK) {
		free(c);
		return status;
	}
	strcpy(c->path, path);
	quietOn(c);
	if ((c->file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT)) < 0) {
		cubeClose(c);
		return Fail(rh, RH_E_DATA, who, "Unable to open the atmosphere cube %s (it is not there, or not an HDF5 file)", path);
	}
	status = openCube(rh, who, c, co, hydrogenLte);
	if (status != RH_OK) {
		cubeClose(c);
		return status;
	}
	*out = c;
	return RH_OK;
}
/* ------- end ---------------------------- cubeOpen ---------------- */

/* ------- begin -------------------------- cubeReadColumn ---------- */

/* one array of nz values of the column (ix, iy): rank 4 datasets */
static rh_status readLine(RHState *rh, const char *who, const CubeReader *c, const char *name, hid_t ds, int ix, int iy, double *out)
{
	hsize_t start[4] = {(hsize_t) c->info.snapshot, (hsize_t) ix, (hsize_t) iy, 0}, count[4] = {1, 1, 1, (hsize_t) c->info.nz};
	hsize_t mdim = (hsize_t) c->info.nz;
	hid_t   fs = H5Dget_space(ds), ms = H5Screate_simple(1, &mdim, NULL);
	herr_t  err;

	if (fs < 0 || ms < 0 || H5Sselect_hyperslab(fs, H5S_SELECT_SET, start, NULL, count, NULL) < 0)
		err = -1;
	else
		err = H5Dread(ds, H5T_NATIVE_DOUBLE, ms, fs, H5P_DEFAULT, out);
	if (fs >= 0) H5Sclose(fs);
	if (ms >= 0) H5Sclose(ms);
	if (err < 0) return Fail(rh, RH_E_DATA, who, "Unable to read %s of the cube %s at x = %d, y = %d", name, c->path, ix, iy);
	return RH_OK;
}

static rh_status checkFinite(RHState *rh, const char *who, const CubeReader *c, const char *name, const double *v, int n, int ix, int iy)
{
	int k;

	for (k = 0; k < n; k++)
		if (!isfinite(v[k]))
			return Fail(rh, RH_E_DATA, who, "%s of the cube %s is not finite at x = %d, y = %d, depth point %d", name, c->path, ix, iy, k);
	return RH_OK;
}

/* a negative microturbulence is an error of the cube (RH 1.5D sets it to 0 without saying so; here it is not changed) */
static rh_status checkTurbulence(RHState *rh, const char *who, const CubeReader *c, const double *v, int n, int ix, int iy)
{
	int k;

	for (k = 0; k < n; k++)
		if (v[k] < 0.0)
			return Fail(rh, RH_E_INPUT, who,
						"velocity_turbulent of the cube %s is negative (%g m s^-1) at x = %d, y = %d, depth point %d: correct the cube (a value of 0 is accepted)",
						c->path, v[k], ix, iy, k);
	return RH_OK;
}

rh_status cubeReadColumn(RHState *rh, CubeReader *c, int cx, int cy, bool_t wantField, CubeColumn *col)
{
	const char who[] = "cubeReadColumn";
	int        ix = cubeIndexX(c, cx), iy = cubeIndexY(c, cy), nz = c->info.nz, nh = c->info.nhydr;

	if (col->z == NULL) {
		col->nz      = nz;
		col->nhydr   = nh;
		rh_status st = RH_OK;

		if ((st = RH_MALLOC(rh, col->z, nz)) != RH_OK || (st = RH_MALLOC(rh, col->T, nz)) != RH_OK || (st = RH_MALLOC(rh, col->vz, nz)) != RH_OK ||
			(st = RH_MALLOC(rh, col->vturb, nz)) != RH_OK || (st = RH_MALLOC(rh, col->ne, nz)) != RH_OK ||
			(st = RH_MALLOC(rh, col->nH, nh * nz)) != RH_OK ||
			(c->info.hasB && ((st = RH_MALLOC(rh, col->Bx, nz)) != RH_OK || (st = RH_MALLOC(rh, col->By, nz)) != RH_OK || (st = RH_MALLOC(rh, col->Bz, nz)) != RH_OK))) {
			cubeColumnFree(col);
			return st;
		}
	}
	if (c->info.zPerColumn) {
		RH_TRY(readLine(rh, who, c, "z", c->dZ, ix, iy, col->z));
		RH_TRY(checkZ(rh, who, c, col->z, nz, ""));
	} else {
		memcpy(col->z, c->zTop, (size_t) nz * sizeof(double));
	}
	RH_TRY(readLine(rh, who, c, "temperature", c->dT, ix, iy, col->T));
	RH_TRY(checkFinite(rh, who, c, "temperature", col->T, nz, ix, iy));
	RH_TRY(readLine(rh, who, c, "velocity_z", c->dV, ix, iy, col->vz));
	RH_TRY(checkFinite(rh, who, c, "velocity_z", col->vz, nz, ix, iy));
	RH_TRY(readLine(rh, who, c, "electron_density", c->dNe, ix, iy, col->ne));
	RH_TRY(checkFinite(rh, who, c, "electron_density", col->ne, nz, ix, iy));
	if (c->dVt >= 0) {
		RH_TRY(readLine(rh, who, c, "velocity_turbulent", c->dVt, ix, iy, col->vturb));
		RH_TRY(checkFinite(rh, who, c, "velocity_turbulent", col->vturb, nz, ix, iy));
		RH_TRY(checkTurbulence(rh, who, c, col->vturb, nz, ix, iy));
	} else {
		memset(col->vturb, 0, (size_t) nz * sizeof(double));
	}
	{
		hsize_t start[5] = {(hsize_t) c->info.snapshot, 0, (hsize_t) ix, (hsize_t) iy, 0};
		hsize_t count[5] = {1, (hsize_t) nh, 1, 1, (hsize_t) nz};
		hsize_t mdim[2]  = {(hsize_t) nh, (hsize_t) nz};
		hid_t   fs = H5Dget_space(c->dNH), ms = H5Screate_simple(2, mdim, NULL);
		herr_t  err;

		if (fs < 0 || ms < 0 || H5Sselect_hyperslab(fs, H5S_SELECT_SET, start, NULL, count, NULL) < 0)
			err = -1;
		else
			err = H5Dread(c->dNH, H5T_NATIVE_DOUBLE, ms, fs, H5P_DEFAULT, col->nH);
		if (fs >= 0) H5Sclose(fs);
		if (ms >= 0) H5Sclose(ms);
		if (err < 0) return Fail(rh, RH_E_DATA, who, "Unable to read hydrogen_populations of the cube %s at x = %d, y = %d", c->path, ix, iy);
		RH_TRY(checkFinite(rh, who, c, "hydrogen_populations", col->nH, nh * nz, ix, iy));
	}
	if (wantField && c->info.hasB) {
		RH_TRY(readLine(rh, who, c, "B_x", c->dBx, ix, iy, col->Bx));
		RH_TRY(readLine(rh, who, c, "B_y", c->dBy, ix, iy, col->By));
		RH_TRY(readLine(rh, who, c, "B_z", c->dBz, ix, iy, col->Bz));
		RH_TRY(checkFinite(rh, who, c, "B_x", col->Bx, nz, ix, iy));
		RH_TRY(checkFinite(rh, who, c, "B_y", col->By, nz, ix, iy));
		RH_TRY(checkFinite(rh, who, c, "B_z", col->Bz, nz, ix, iy));
	}
	return RH_OK;
}
/* ------- end ---------------------------- cubeReadColumn ---------- */

/* ------- begin -------------------------- cubeScanMoving ---------- */

rh_status cubeScanMoving(RHState *rh, CubeReader *c, double vmacroTresh, bool_t *moving)
{
	const char who[] = "cubeScanMoving";
	int        cx, cy, k, nz = c->info.nz;

	*moving = FALSE;
	for (cx = 0; cx < c->info.nxSel; cx++)
		for (cy = 0; cy < c->info.nySel; cy++) {
			RH_TRY(readLine(rh, who, c, "velocity_z", c->dV, cubeIndexX(c, cx), cubeIndexY(c, cy), c->vbuf));
			for (k = 0; k < nz; k++) c->vbuf[k] /= KM_TO_M; /* the km/s of the descriptor, as the column's conversion */
			if (atmosMoving1D(c->vbuf, nz, vmacroTresh)) {
				*moving = TRUE;
				return RH_OK;
			}
		}
	return RH_OK;
}

/* the same refusal for the whole selection, before any work: one pass over velocity_turbulent */
rh_status cubeScanTurbulence(RHState *rh, CubeReader *c)
{
	const char who[] = "cubeScanTurbulence";
	int        cx, cy, nz = c->info.nz;

	if (c->dVt < 0) return RH_OK;
	for (cx = 0; cx < c->info.nxSel; cx++)
		for (cy = 0; cy < c->info.nySel; cy++) {
			int ix = cubeIndexX(c, cx), iy = cubeIndexY(c, cy);

			RH_TRY(readLine(rh, who, c, "velocity_turbulent", c->dVt, ix, iy, c->vbuf));
			RH_TRY(checkFinite(rh, who, c, "velocity_turbulent", c->vbuf, nz, ix, iy));
			RH_TRY(checkTurbulence(rh, who, c, c->vbuf, nz, ix, iy));
		}
	return RH_OK;
}
/* ------- end ---------------------------- cubeScanMoving ---------- */
