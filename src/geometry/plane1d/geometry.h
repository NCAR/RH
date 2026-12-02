/* ------- file: -------------------------- geometry.h --------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu May 31 14:45:26 2018 --

	   --------------------------                      ----------RH-- */

#ifndef __GEOMETRY_H__
#define __GEOMETRY_H__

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
	   reads and the program's boundary files give (rh->atmos.grid).
	   Geometry, below, is what is built for it and the pointers to the
	   grid and the rays -- ---------------------------------------- */

typedef struct Grid {
	enum mass_scale scale;
	enum boundcond  vboundary[2];
	int             Ndep;
	double         *height, *cmass, *tau_ref, *vel, **Itop, **Ibottom;
} Grid;

typedef struct Geometry {
	enum mass_scale scale;
	enum boundcond  vboundary[2];
	int             Ndep;
	double         *height, *cmass, *tau_ref, *vel, **Itop, **Ibottom;
	Grid           *grid; /* rh->atmos.grid (linkGeometry) */
	Rays           *rays; /* rh->model.rays (linkGeometry) */
} Geometry;

/* --- Associated function prototypes --               -------------- */

RH_NODISCARD rh_status convertScales(RHState *rh, Geometry *geometry);

/* --- The rays of the model, once (the angle set and NRAYS read by readInput),
	   and the geometry's pointer to them: before the atmosphere
	   reader, and first thing in a program. Call-once: a later call
	   returns at once, so a changed NRAYS has no effect until
	   freeModel -- --------------------------------------------- */

RH_NODISCARD rh_status initRays(RHState *rh);
void                   linkGeometry(RHState *rh);
RH_NODISCARD rh_status getBoundary(RHState *rh);
RH_NODISCARD rh_status MULTIatmos(RHState *rh);
/* --- The two parts of what a program frees (Q-68): freeGeometry frees
	   what the Geometry owns (nothing in 1-D), freeGrid what the grid
	   owns: the depth scales, velocities and boundary radiation of the
	   atmosphere. Both NULL-safe; a program calls freeGeometry, then
	   freeGrid, then freeRun. The rays are the model's (freeModel) -- */

void freeGeometry(RHState *rh, Geometry *geometry);
void freeGrid(RHState *rh);

RH_NODISCARD rh_status writeGeometry(RHState *rh, Geometry *geometry);

/* --- Formal solution related --                      -------------- */

double Feautrier(RHState *rh, int nspect, int mu, double *chi, double *S,
				 enum FeautrierOrder order, double *P, double *Psi);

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

#endif /* !__GEOMETRY_H__ */

/* ---------------------------------------- geometry.h -------------- */
