/* ------- file: -------------------------- geometry.h --------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu May 31 14:45:26 2018 --

	   --------------------------                      ----------RH-- */

#ifndef RH_PLANE1D_GEOMETRY_H
#define RH_PLANE1D_GEOMETRY_H

#include "atmosio.h"

/* --- Define geometric quantities for 1-D plane-parallel version --  */

enum boundcond { IRRADIATED,
				 ZERO,
				 THERMALIZED,
				 REFLECTIVE };
enum mass_scale { GEOMETRIC,
				  COLUMN_MASS,
				  TAU500 };
enum vertical { TOP = 0,
				BOTTOM };

/* --- The atmosphere's grid (Q-68, part 3): what the atmosphere reader
	   reads and the program's boundary files give (rh->atmos->grid).
	   Geometry, below, is what is built for it and the pointers to the
	   grid and the rays -- ---------------------------------------- */

typedef struct Grid {
	enum mass_scale scale;
	enum boundcond  vboundary[2];
	int             Ndep;
	double         *height, *cmass, *tau_ref, *vel, **Itop, **Ibottom;
} Grid;

typedef struct Geometry {
	Grid *grid; /* rh->atmos->grid (linkGeometry_1D) */
	Rays *rays; /* rh->model->rays (linkGeometry_1D) */
} Geometry;

/* --- Associated function prototypes --               -------------- */

RH_NODISCARD rh_status convertScales(RHState *rh, Geometry *geometry);

/* --- The rays of the model, once (the angle set and NRAYS read by readInput),
	   and the geometry's pointer to them: before the atmosphere
	   reader, and first thing in a program. Call-once: a later call
	   returns at once, so a changed NRAYS has no effect until
	   freeModel -- --------------------------------------------- */

RH_NODISCARD rh_status initRays_1D(RHState *rh);
void                   linkGeometry_1D(RHState *rh);
/* --- The atmosphere and the boundary radiation the program parsed (atmosio.h),
	   built into rh->atmos and the grid (Q-74 c) -- ---------------------------- */

RH_NODISCARD rh_status buildAtmos_1D(RHState *rh, AtmosData *ad, AtmosReader *ctx);
RH_NODISCARD rh_status assignBoundary_1D(RHState *rh, BoundaryData *bd);
/* --- The two parts of what a program frees (Q-68): freeGeometry_1D frees
	   what the Geometry owns (nothing in 1-D), freeGrid_1D what the grid
	   owns: the depth scales, velocities and boundary radiation of the
	   atmosphere. Both NULL-safe; a program calls freeGeometry_1D, then
	   freeGrid_1D, then freeRun. The rays are the model's (freeModel) -- */

void freeGeometry_1D(RHState *rh, Geometry *geometry);
void freeGrid_1D(RHState *rh);

RH_NODISCARD rh_status writeGeometry_1D(RHState *rh, Geometry *geometry);
RH_NODISCARD rh_status writeFlux_1D(RHState *rh, char *fileName);

/* --- The magnetic field projected on the rays of the model (if the
	   atmosphere has a field) -- ----------------------------- */

RH_NODISCARD rh_status Bproject_1D(RHState *rh);

/* --- Entries of this geometry's GeometryOps (geometryops.h) that are
	   defined in files of their own: the projection of the velocity
	   of depth point k on ray mu, and the redistribution function
	   of a line between the rays mu1 and mu2, and the
	   hydrostatic equilibrium iteration -- ------- */

double                 vproject_1D(RHState *rh, int k, int mu);
double                 vprojectDir_1D(RHState *rh, int k, const RayDir *n);
double                 RII_1D(RHState *rh, double v_emit, double v_abs, double adamp, const RayDir *n1, const RayDir *n2,
							  bool_t same);
RH_NODISCARD rh_status Hydrostatic_1D(RHState *rh, int NmaxIter, double iterLimit);

/* --- Formal solution related --                      -------------- */

RH_NODISCARD rh_status Feautrier(RHState *rh, int nspect, int mu, double *chi, double *S,
								 enum FeautrierOrder order, double *P, double *Psi, double *Iplus);

void Piecewise_Linear_1D(RHState *rh, int nspect, int mu, bool_t to_obs,
						 double *chi, double *S, double *I, double *Psi);
void Piecewise_Linear_1D_tri(RHState *rh, int nspect, int mu, bool_t to_obs,
							 double *chi, double *S, double *I, double *Psi,
							 double *Tri);

/* --- Prototype for parabolic DELO solver --          -------------- */

/* --- Prototypes for cubic Bezier solvers --          -------------- */

void Piece_Stokes_Bezier3_1D(RHState *rh, int nspect, int mu, bool_t to_obs,
							 double *chi, double **S, double **I,
							 double *Psi);

void Piecewise_Bezier3_1D(RHState *rh, int nspect, int mu, bool_t to_obs,
						  double *chi, double *S, double *I,
						  double *Psi);
void Piecewise_Bezier3_1D_tri(RHState *rh, int nspect, int mu, bool_t to_obs,
							  double *chi, double *S, double *I, double *Psi,
							  double *Tri);

#endif /* RH_PLANE1D_GEOMETRY_H */

/* ---------------------------------------- geometry.h -------------- */
