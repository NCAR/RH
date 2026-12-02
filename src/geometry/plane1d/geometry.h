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

typedef struct Geometry {
	enum mass_scale scale;
	enum boundcond  vboundary[2];
	int             Ndep, Nrays;
	double         *height, *cmass, *tau_ref, *mux, *muy, *muz, *wmu, *vel,
		**Itop, **Ibottom;
} Geometry;

/* --- Associated function prototypes --               -------------- */

RH_NODISCARD rh_status convertScales(RHState *rh, Atmosphere *atmos, Geometry *geometry);
void                   getAngleQuad(RHState *rh, Geometry *geometry);
RH_NODISCARD rh_status getBoundary(RHState *rh, Geometry *geometry);
RH_NODISCARD rh_status MULTIatmos(RHState *rh, Atmosphere *atmos, Geometry *geometry);
/* --- Frees everything the geometry holds (Q-68): the rays (model
	   data), the atmosphere's grid and boundary radiation, and what is
	   built for the atmosphere; NULL-safe --          -------------- */

void freeGeometry(RHState *rh, Geometry *geometry);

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
