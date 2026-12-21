/* ------- file: -------------------------- geometry.h --------------

	   Version:       rh2.0, 3-D Cartesian, short characteristics
	   Authors:       Han Uitenbroek   (huitenbroek@nso.edu)
					  Jorrit Leenaarts (j.leenaarts@astro.uu.nl)

	   Last modified: Fri Jun 15 10:49:52 2018 --

	   --------------------------                     -----------RH-- */

#ifndef RH_CART3D_GEOMETRY_H
#define RH_CART3D_GEOMETRY_H

#include "stokesgrid.h"
#include "atmosio.h"

/* --- Defines structures to contain the angle quadrature and
	   interpolation mesh for 3-D Cartesian version. --  ------------ */

#define NCC 4

enum boundary { FIXED,
				PERIODIC };
enum boundval { IRRADIATED,
				ZERO,
				THERMALIZED,
				REFLECTIVE };
enum vertical { TOP = 0,
				BOTTOM };
enum direction { UPWIND = 0,
				 DOWNWIND };
enum intersect { XY,
				 XZ,
				 YZ };

typedef struct Stencil  Stencil;
typedef struct Longchar Longchar;

struct Stencil {
	enum intersect plane;
	int            quadrant, xbase[NCC], ybase[NCC], zbase[2];
	double         ds, xkernel[NCC], ykernel[NCC], zkernel[2];
	Longchar      *longchar;
};

struct Longchar {
	int      Nst;
	Stencil *stencil;
};

/* --- The atmosphere's grid (Q-68, part 3): what the atmosphere reader
	   reads and the program's boundary files give (rh->atmos->grid).
	   Geometry, below, is what is built for it and the pointers to the
	   grid and the rays -- ---------------------------------------- */

typedef struct Grid {
	enum boundary x_boundary, y_boundary;
	enum boundval z_boundary_value[2];
	int           Nx, Ny, Nz, Nplane;
	double        dx, dy, *z, *vx, *vy, *vz, **Itop, **Ibottom;
} Grid;

typedef struct Geometry {
	int       Nlongchar;
	Stencil **stencil_uw, **stencil_dw;
	Grid     *grid; /* rh->atmos->grid (linkGeometry_3D) */
	Rays     *rays; /* rh->model->rays (linkGeometry_3D) */
} Geometry;

typedef struct {
	enum intersect plane;
	int            index; /* the plane crossed, relative to the local point */
	double         s, x, y, z;
} Intersect;

/* --- Associated function prototypes --               -------------- */

/* --- The atmosphere and the boundary radiation the program parsed (atmosio.h),
	   built into rh->atmos and the grid (Q-74 c) -- ---------------------------- */

RH_NODISCARD rh_status buildAtmos_3D(RHState *rh, AtmosData *ad, AtmosReader *ctx);
RH_NODISCARD rh_status assignBoundary_3D(RHState *rh, BoundaryData *bd);
/* --- The two parts of what a program frees (Q-68): freeGeometry_3D frees
	   what the Geometry owns (the stencils and long characteristics,
	   counted by the rays and the grid), freeGrid_3D what the grid owns:
	   the grid, velocities and boundary radiation of the atmosphere.
	   freeGrid_3D is NULL-safe; freeGeometry_3D needs a linked geometry
	   (geometry->rays and ->grid, set by linkGeometry_3D) and must run
	   before freeGrid_3D, which asserts it. A program calls freeGeometry_3D,
	   then freeGrid_3D, then freeRun. The rays are the model's (freeModel) -- ------- */

void freeGeometry_3D(RHState *rh, Geometry *geometry);
void freeGrid_3D(RHState *rh);

/* --- The rays of the model (rh->model->rays) from the angle set and
	   NRAYS that readInput read; call once, before the atmosphere
	   reader. Call-once: a later call returns at once, so a changed
	   angle set or NRAYS has no effect until freeModel (Q-68) -- -- */

RH_NODISCARD rh_status initRays_3D(RHState *rh);
void                   linkGeometry_3D(RHState *rh);
RH_NODISCARD rh_status fillMesh_3D(RHState *rh, Geometry *geometry);
RH_NODISCARD rh_status writeFlux_3D(RHState *rh, char *fileName);
RH_NODISCARD rh_status Bproject_3D(RHState *rh);

/* --- Entries of this geometry's GeometryOps (geometryops.h) that are
	   defined in files of their own: the projection of the velocity
	   of depth point k on ray mu, and the redistribution function
	   of a line between the rays mu1 and mu2 -- ------- */

double                 vproject_3D(RHState *rh, int k, int mu);
double                 vprojectDir_3D(RHState *rh, int k, const RayDir *n);
double                 RII_3D(RHState *rh, double v_emit, double v_abs, double adamp, const RayDir *n1, const RayDir *n2,
							  bool_t same);
RH_NODISCARD rh_status writeGeometry_3D(RHState *rh, Geometry *geometry);
double                 Interpolate_3D(RHState *rh, double *f, Geometry *geometry, Stencil *st,
									  int l, int m);
double                 Interpolate_3D_linear(RHState *rh, double *f, Geometry *geometry, Stencil *st,
											 int l, int m);

void                   ShortChar(RHState *rh, Geometry *geometry, int nspect, int mu,
								 bool_t to_observer, double *chi, double *S, double *I,
								 double *Psi);
RH_NODISCARD rh_status ShortChar_Stokes(RHState *rh, Geometry *geometry, int nspect, int mu,
										bool_t to_observer, double *chi,
										double **S, double **I, double *Psi);
void                   Piecewise_Linear_3D(RHState *rh, Geometry *geometry, Stencil *st_uw, Stencil *st_dw,
										   int k, int kend, int l, int m, double I_uw,
										   double *chi, double *S, double *I, double *Psi);
void                   Piecewise_Bezier3_3D(RHState *rh, Geometry *geometry, Stencil *st_uw, Stencil *st_dw,
											int k, int kend, int l, int m, double I_uw,
											double *chi, double *S, double *I, double *Psi);

void Piece_Stokes_Bezier3_3D(RHState *rh, Geometry *geometry, Stencil *st_uw,
							 Stencil *st_dw, StokesGrid *sg,
							 int k, int kend, int l, int m,
							 double *I_uw, double *Psi);

double SolveLong_3D(RHState *rh, Geometry *geometry, Longchar *lc, int k, int l, int m,
					double *chi, double *S, double *I);
void   SolveLongStokes_3D(RHState *rh, Geometry *geometry, Longchar *lc, StokesGrid *sg,
						  int k, int l, int m, double *I_uw);

void StokesK_3D(RHState *rh, StokesGrid *sg, Geometry *geometry, Stencil *st,
				int l, int m, double chi_I, double K[4][4]);
void Interpolate_Stokes_3D(RHState *rh, StokesGrid *sg, enum stokes_vector v,
						   Geometry *geometry, Stencil *st, int l, int m,
						   double out[4]);

#endif /* RH_CART3D_GEOMETRY_H */

/* ---------------------------------------- geometry.h -------------- */
