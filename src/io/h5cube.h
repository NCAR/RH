/* ------- file: -------------------------- h5cube.h ------------------

	   Reading the cube of an RH 1.5D atmosphere (rh_io_write, Q-89):
	   the helita layout, one column at a time by hyperslab. The file is
	   SI and all arrays are (nt, nx, ny, nz) with z fastest and index 0
	   the top of the atmosphere; hydrogen_populations is (nt, nhydr, nx,
	   ny, nz); z is (nt, nz) or (nt, nx, ny, nz); x, y and snapshot_number
	   are optional. docs/CONFIG.md ([columns]) says what is read and what
	   is refused.

	   The functions return statuses only (RH_E_INPUT for a cube that
	   this run cannot use, RH_E_DATA for a value that is not
	   finite or a file that cannot be read), with a message that names
	   the file and the object; none ends the program. The HDF5 error
	   printing is off while a cube is open (and put back). Only calls
	   whose signature is the same in HDF5 1.14 and 2.x are used. One
	   reader belongs to one thread.

	   --------------------------                      ----------RH-- */

#ifndef __H5CUBE_H__
#define __H5CUBE_H__

#include "rh.h"
#include "inputs.h"

typedef struct CubeReader CubeReader;

typedef struct {
	int    nt, nx, ny, nz, nhydr; /* the dimensions of the cube */
	int    snapshot;              /* the selected index in nt */
	int    xStart, xEnd, xStep;   /* the selected columns: x = xStart, xStart + xStep, ... below xEnd */
	int    yStart, yEnd, yStep;
	int    nxSel, nySel;   /* their numbers */
	bool_t hasB;           /* the cube has a magnetic field (attribute has_B) */
	bool_t zPerColumn;     /* z is (nt, nx, ny, nz) */
	int    snapshotNumber; /* snapshot_number[snapshot], or the index if the cube has none */
} CubeInfo;

/* One column, as the cube has it (SI): z [m] (top first, decreasing), T [K], vz [m s^-1] (positive up),
   vturb [m s^-1], ne [m^-3], nH [m^-3] (nhydr rows of nz), B [T] as Bx, By, Bz of the field. */
typedef struct {
	int     nz, nhydr;
	double *z, *T, *vz, *vturb, *ne, *nH, *Bx, *By, *Bz;
} CubeColumn;

/* Open the cube and check it against co (shapes, the selection, the layout of z, units attributes, boundaries,
   nhydr: 1 needs hydrogenLte, the setting of background.hydrogen_lte). */
RH_NODISCARD rh_status cubeOpen(RHState *rh, const char *who, const char *path, const ColumnsOptions *co, bool_t hydrogenLte, CubeReader **out);
void                   cubeClose(CubeReader *cube);
const CubeInfo        *cubeInfo(const CubeReader *cube);

/* The coordinates of the selected columns (nxSel, nySel values) as the cube holds them (its x and y, m), NULL
   when it has none */
const double *cubeX(const CubeReader *cube);
const double *cubeY(const CubeReader *cube);

/* Whether any selected column of the cube is moving, by the test of the 1-D reader (atmosMoving1D on the
   velocities in km/s, with the threshold vmacroTresh in m/s): one pass over the velocities of the selection */
RH_NODISCARD rh_status cubeScanMoving(RHState *rh, CubeReader *cube, double vmacroTresh, bool_t *moving);
RH_NODISCARD rh_status cubeScanTurbulence(RHState *rh, CubeReader *cube);

/* A column of the selection: cx in 0 .. nxSel - 1 and cy in 0 .. nySel - 1 (the position in the selection, not the
   cube index). wantField: read B too (the cube has it). The arrays of col are made by the first call and reused. */
RH_NODISCARD rh_status cubeReadColumn(RHState *rh, CubeReader *cube, int cx, int cy, bool_t wantField, CubeColumn *col);
void                   cubeColumnFree(CubeColumn *col);

/* The cube indices of position cx, cy */
int cubeIndexX(const CubeReader *cube, int cx);
int cubeIndexY(const CubeReader *cube, int cy);

#endif /* !__H5CUBE_H__ */

/* ------- end ---------------------------- h5cube.h ---------------- */
