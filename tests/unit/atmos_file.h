/* ------- file: -------------------------- atmos_file.h -----------

	   Generated atmosphere files for the unit tests of the atmosphere
	   parsers and the boundary radiation (Q-74 c): the MULTI text
	   atmosphere of 1-D, the XDR atmospheres of 2-D and 3-D with the
	   boundary radiation that follows the atmosphere data in the same
	   file (the shipped atmospheres have none: their boundaries are
	   ZERO or THERMALIZED), the irradiation file of 1-D and the
	   magnetic field file. Every number is afValue(tag, index), so that
	   a test says what a parsed array must hold without a table.

	   The boundary values and conditions are written as numbers (the
	   tests of the parsers do not see a geometry's enums): AF_IRRADIATED,
	   AF_ZERO, AF_THERMALIZED; AF_FIXED, AF_PERIODIC (2-D horizontal).

	   --------------------------                      ----------RH-- */

#ifndef RH_TEST_ATMOS_FILE_H
#define RH_TEST_ATMOS_FILE_H

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "xdr.h"

#define AF_IRRADIATED  0
#define AF_ZERO        1
#define AF_THERMALIZED 2
#define AF_FIXED       0
#define AF_PERIODIC    1

/* --- The grids: 2-D Nx x Nz, 3-D Nx x Ny x Nz; NHydr = 2 -- ------ */

#define AF_NX   3
#define AF_NY   2
#define AF_NZ   2
#define AF_NH   2
#define AF_NDEP 3

/* --- The tags of the arrays -- --------------------------------- */

enum { AF_T = 1,
	   AF_NE,
	   AF_VTURB,
	   AF_VX,
	   AF_VY,
	   AF_VZ,
	   AF_DX  = 8,
	   AF_NH0 = 10,
	   AF_B   = 20,
	   AF_GAMMA,
	   AF_CHI,
	   AF_ITOP = 30,
	   AF_IBOTTOM,
	   AF_ILEFT,
	   AF_IRIGHT };

/* --- A value that is exact in binary and says where it came from -- */

static inline double afValue(int tag, int i)
{
	return 1000.0 * tag + i + 0.25;
}

/* --- How much of an XDR atmosphere file is written: everything and
	   the boundary radiation (AF_ALL), the atmosphere only
	   (AF_NO_TAIL), the grid size (AF_GRID), or up to NHydr
	   (AF_HEADER) -- ------------------------------------------- */

enum { AF_ALL,
	   AF_NO_TAIL,
	   AF_GRID,
	   AF_HEADER };

static inline void afPut(XDR *x, int tag, int n)
{
	int k;

	for (k = 0; k < n; k++) {
		double v = afValue(tag, k);

		xdr_double(x, &v);
	}
}

/* --- 2-D: Nx Nz NHydr, hb top bottom, dx[Nx], z[Nz], T ne vturb vx
	   vz, nH[NHydr][Nspace]; the tail for Nspect wavelengths: Itop,
	   Ibottom (Nspect x Nx) if irradiated, then for FIXED horizontal
	   boundaries Ileft and Iright (Nspect x Nz). -- ----------- */

static inline void writeAtmos2D(const char *path, int hb, int top, int bottom, int part, int Nspect)
{
	FILE  *fp = fopen(path, "w");
	int    Nx = AF_NX, Nz = AF_NZ, NHydr = AF_NH, Nspace = AF_NX * AF_NZ, n;
	double z[AF_NZ] = {200.0, 100.0};
	XDR    x;

	if (fp == NULL) return;
	xdrstdio_create(&x, fp, XDR_ENCODE);
	xdr_int(&x, &Nx);
	xdr_int(&x, &Nz);
	if (part != AF_GRID) {
		xdr_int(&x, &NHydr);
		if (part != AF_HEADER) {
			xdr_int(&x, &hb);
			xdr_int(&x, &top);
			xdr_int(&x, &bottom);
			afPut(&x, AF_DX, Nx);
			for (n = 0; n < Nz; n++) xdr_double(&x, &z[n]);
			afPut(&x, AF_T, Nspace);
			afPut(&x, AF_NE, Nspace);
			afPut(&x, AF_VTURB, Nspace);
			afPut(&x, AF_VX, Nspace);
			afPut(&x, AF_VZ, Nspace);
			for (n = 0; n < NHydr; n++) afPut(&x, AF_NH0 + n, Nspace);
			if (part == AF_ALL) {
				if (top == AF_IRRADIATED) afPut(&x, AF_ITOP, Nspect * Nx);
				if (bottom == AF_IRRADIATED) afPut(&x, AF_IBOTTOM, Nspect * Nx);
				if (hb == AF_FIXED) {
					afPut(&x, AF_ILEFT, Nspect * Nz);
					afPut(&x, AF_IRIGHT, Nspect * Nz);
				}
			}
		}
	}
	xdr_destroy(&x);
	fclose(fp);
}

/* --- 3-D: Nx Ny Nz NHydr, top bottom, dx, dy, z[Nz], T ne vturb, vx
	   vy vz, nH[NHydr][Nspace]; the tail: Itop, Ibottom (Nspect x
	   Nx*Ny) if irradiated -- ------------------------------------- */

static inline void writeAtmos3D(const char *path, int top, int bottom, int part, int Nspect)
{
	FILE *fp = fopen(path, "w");
	int   Nx = AF_NX, Ny = AF_NY, Nz = AF_NZ, NHydr = AF_NH, Nplane = AF_NX * AF_NY,
		Nspace = AF_NX * AF_NY * AF_NZ, n;
	double dx = 100.0, dy = 50.0, z[AF_NZ] = {200.0, 100.0};
	XDR    x;

	if (fp == NULL) return;
	xdrstdio_create(&x, fp, XDR_ENCODE);
	xdr_int(&x, &Nx);
	xdr_int(&x, &Ny);
	xdr_int(&x, &Nz);
	if (part != AF_GRID) {
		xdr_int(&x, &NHydr);
		if (part != AF_HEADER) {
			xdr_int(&x, &top);
			xdr_int(&x, &bottom);
			xdr_double(&x, &dx);
			xdr_double(&x, &dy);
			for (n = 0; n < Nz; n++) xdr_double(&x, &z[n]);
			afPut(&x, AF_T, Nspace);
			afPut(&x, AF_NE, Nspace);
			afPut(&x, AF_VTURB, Nspace);
			afPut(&x, AF_VX, Nspace);
			afPut(&x, AF_VY, Nspace);
			afPut(&x, AF_VZ, Nspace);
			for (n = 0; n < NHydr; n++) afPut(&x, AF_NH0 + n, Nspace);
			if (part == AF_ALL) {
				if (top == AF_IRRADIATED) afPut(&x, AF_ITOP, Nspect * Nplane);
				if (bottom == AF_IRRADIATED) afPut(&x, AF_IBOTTOM, Nspect * Nplane);
			}
		}
	}
	xdr_destroy(&x);
	fclose(fp);
}

/* --- 1-D, MULTI text format: ID, depth scale, log g, Ndep, the rows
	   dscale T ne v vturb, and with nH the rows of six populations;
	   comments and blank lines in between. -- --------------------- */

static inline void writeAtmos1D(const char *path, const char *scale, int withNH)
{
	FILE *fp = fopen(path, "w");
	int   k, n;

	if (fp == NULL) return;
	fprintf(fp, "* a comment\nTESTATM\n\n%s\n4.44\n%d\n", scale, AF_NDEP);
	for (k = 0; k < AF_NDEP; k++)
		fprintf(fp, "%.17g %.17g %.17g %.17g %.17g\n", -4.0 + k, afValue(AF_T, k), afValue(AF_NE, k),
				afValue(AF_VX, k), afValue(AF_VTURB, k));
	if (withNH) {
		for (k = 0; k < AF_NDEP; k++) {
			for (n = 0; n < 6; n++) fprintf(fp, "%.17g ", afValue(AF_NH0 + n, k));
			fputc('\n', fp);
		}
	}
	fclose(fp);
}

/* --- An XDR file of n values tagged tag (a 1-D irradiation, Nspect x
	   Nrays) or the field B, gamma, chi (3 x Nspace) -- ---------- */

static inline void writeXdrValues(const char *path, int tag, int n)
{
	FILE *fp = fopen(path, "w");
	XDR   x;

	if (fp == NULL) return;
	xdrstdio_create(&x, fp, XDR_ENCODE);
	afPut(&x, tag, n);
	xdr_destroy(&x);
	fclose(fp);
}

/* --- The field file: B, gamma_B, chi_B of Nspace points, XDR -- --- */

static inline void writeField(const char *path, int Nspace)
{
	FILE *fp = fopen(path, "w");
	XDR   x;

	if (fp == NULL) return;
	xdrstdio_create(&x, fp, XDR_ENCODE);
	afPut(&x, AF_B, Nspace);
	afPut(&x, AF_GAMMA, Nspace);
	afPut(&x, AF_CHI, Nspace);
	xdr_destroy(&x);
	fclose(fp);
}

#endif /* RH_TEST_ATMOS_FILE_H */

/* ------- end ---------------------------- atmos_file.h ------------- */
