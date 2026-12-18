/* ------- file: -------------------------- atmosio.h ---------------

	   The atmosphere, the magnetic field and the boundary radiation of
	   a run, as the program reads them (Q-74 c, phase 5 of the library
	   track): the parsers are in rh_io (src/io/atmosio.c) and fill the
	   plain structures below with what the files hold, in the units of
	   the file; the geometries (src/geometry/<name>/, the core) build
	   rh->atmos and the grid from them and open no file. The program's
	   orchestration (src/program/atmosread.c) parses, then calls the
	   geometry's build_atmos, and after SortLambda parses the boundary
	   radiation and calls assign_boundary.

	   The structures say nothing of a geometry's types (Grid): the
	   boundary conditions of the file are ints, the checks of their
	   values are the build's. What the build learns that the program
	   needs for the rest of the file (which boundary radiation the
	   file holds, and its sizes) it writes in the plan of the reader
	   context, which is the program's: a 2-D or 3-D atmosphere file
	   is one XDR stream, which the atmosphere parser leaves open
	   after the atmosphere data and the boundary parser continues
	   (the file can be gigabytes, so it is not read into memory).

	   Ownership: the parsers allocate the arrays once; the build
	   adopts them by pointer (and sets the pointer in the structure
	   to NULL); freeAtmosData frees what is left. A parser that fails
	   frees what it allocated and, for the reader context, closes it.

	   --------------------------                      ----------RH-- */

#ifndef __ATMOSIO_H__
#define __ATMOSIO_H__

#include <math.h>
#include <stdio.h>

#include "rh.h"
#include "constant.h"
#include "atmos.h"
#include "xdr.h"

/* --- The number of hydrogen populations of a MULTI atmosphere -- */

#define N_HYDROGEN_MULTI 6

/* --- The magnetic field file: B [T], gamma_B and chi_B [rad], Nspace
	   values each; present when a file is named (STOKES_INPUT) -- --- */

typedef struct {
	bool_t  present;
	double *B, *gamma_B, *chi_B;
} FieldData;

/* --- 1-D, MULTI text format: ID, depth scale type, log gravity [cgs],
	   Ndep, the columns dscale, T, ne, v, vturb as read (units of the
	   file), and the rows of nH (6 columns) if the file has them
	   (NnH = Ndep; else NnH = 0 and nH is allocated and zero) -- ---- */

#define ATMOS_SCALE_SIZE 21 /* the depth scale type, NUL included */

typedef struct {
	char    ID[ATMOS_ID_WIDTH];
	char    scaleStr[ATMOS_SCALE_SIZE];
	double  gravity;
	int     Ndep, NnH;
	double *dscale, *T, *ne, *vel, *vturb, **nH;
} Atmos1DData;

/* --- 2-D and 3-D, XDR: the sizes, the boundary conditions as ints
	   (2-D: horizontal, top, bottom; 3-D: top, bottom), the grid, the
	   quantities, nH[NHydr][Nspace] (units of the file). The ID is
	   made from the name and the modification time of the file -- --- */

typedef struct {
	char    ID[ATMOS_ID_WIDTH];
	int     Nx, Nz, NHydr, bc[3];
	double *dx, *z, *T, *ne, *vturb, *vx, *vz, **nH;
} Atmos2DData;

typedef struct {
	char    ID[ATMOS_ID_WIDTH];
	int     Nx, Ny, Nz, NHydr, bc[2];
	double  dx, dy;
	double *z, *T, *ne, *vturb, *vx, *vy, *vz, **nH;
} Atmos3DData;

typedef struct {
	enum Topology topology;
	union {
		Atmos1DData d1;
		Atmos2DData d2;
		Atmos3DData d3;
	} u;
	FieldData field;

	/* --- 1-D, rhSetAtmos (Q-86): the boundary radiation is given with
		   the atmosphere, so that the top is IRRADIATED when it holds
		   one (topIrradiated); without boundaryGiven (the programs that
		   read the file of the boundary after the model, ray mode) the
		   option Itop says -- --------------------------------------- */

	bool_t boundaryGiven, topIrradiated;
} AtmosData;

/* --- Whether a 1-D atmosphere is moving: one of its velocities, in
	   m/s, is above the threshold of the model. The one test of the
	   build (buildAtmos_1D, on the converted velocities) and of the
	   grid flags that the model is built with (rhSetModelGridFlags, on
	   the velocities of the file in km/s, converted by the same product),
	   so that the two agree to the last bit -- ---------------------- */

static inline bool_t velocityMoves(double v_ms, double vmacro_tresh)
{
	return fabs(v_ms) > vmacro_tresh;
}

static inline bool_t atmosMoving1D(const double *vel_kms, int Ndep, double vmacro_tresh)
{
	int k;

	for (k = 0; k < Ndep; k++)
		if (velocityMoves(vel_kms[k] * KM_TO_M, vmacro_tresh)) return TRUE;
	return FALSE;
}

/* --- Which boundary radiation the atmosphere's file holds, written
	   by the geometry's build_atmos: top and bottom irradiated
	   (Nhoriz columns each; 1-D has the top only and its number of
	   columns is Nrays, read when the boundary is), and for FIXED
	   horizontal boundaries (2-D) left and right (Nvert columns) -- - */

typedef struct {
	bool_t top, bottom, left_right;
	int    Nhoriz, Nvert;
} BoundaryPlan;

typedef struct {
	double **Itop, **Ibottom, **Ileft, **Iright; /* [Nspect][columns], NULL if not read */
} BoundaryData;

/* --- The reader context: owned by the program (rhRunProgram, rhRunRay,
	   the test drivers), not by RHState. A 2-D or 3-D atmosphere file
	   stays open in it, positioned after the atmosphere data, until the
	   boundary parser has read the rest of it or the context is closed
	   (3-D ray mode never reads the boundary, B-102) -- ---------------- */

typedef struct {
	FILE        *fp;
	XDR          xdrs;
	bool_t       xdrOpen;
	BoundaryPlan plan;
} AtmosReader;

void atmosReaderInit(AtmosReader *ctx);
void atmosReaderClose(AtmosReader *ctx); /* idempotent */

/* --- rh_io: the parsers. The atmosphere parsers close an older
	   context first and leave the new one open (2-D, 3-D); every
	   failure is an RH_E_DATA error with the message of the reader of
	   old. readB parses the file named by rh->options->input.Stokes_input
	   for Nspace points (field->present is FALSE for "none"); the
	   boundary parsers take Nspect, and Nrays for 1-D, from the
	   caller and the name of the file from rh->options->input (Itop for
	   1-D, atmos_input for the messages of 2-D and 3-D) -- ------------ */

RH_NODISCARD rh_status parseAtmos1D(RHState *rh, AtmosReader *ctx, Atmos1DData *d);
RH_NODISCARD rh_status parseAtmos2D(RHState *rh, AtmosReader *ctx, Atmos2DData *d);
RH_NODISCARD rh_status parseAtmos3D(RHState *rh, AtmosReader *ctx, Atmos3DData *d);
RH_NODISCARD rh_status readB(RHState *rh, int Nspace, FieldData *field);
RH_NODISCARD rh_status parseBoundary1D(RHState *rh, int Nspect, int Nrays, BoundaryData *bd);
RH_NODISCARD rh_status parseBoundary2D(RHState *rh, AtmosReader *ctx, int Nspect, BoundaryData *bd);
RH_NODISCARD rh_status parseBoundary3D(RHState *rh, AtmosReader *ctx, int Nspect, BoundaryData *bd);

void freeAtmosData(RHState *rh, AtmosData *ad);
void freeBoundaryData(RHState *rh, BoundaryData *bd);
void freeFieldData(FieldData *field);

#endif /* !__ATMOSIO_H__ */

/* ------- end ---------------------------- atmosio.h --------------- */
