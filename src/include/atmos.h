/* ------- file: -------------------------- atmos.h -----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri Jun 17 16:00:40 2022 --

	   --------------------------                      ----------RH-- */

#ifndef __ATMOS_H__
#define __ATMOS_H__

/* --- Define structure to hold geometry-independent
	   atmospheric quantities. --                      -------------- */

#define ATMOS_ID_WIDTH 200

/* --- Maximum values of number of angles per octant in azimuth and
	   inclination in case of Gauss-Legendre quadrature in inclination.
	   --                                              -------------- */

#define NMAXINCLINATION 9
#define NMAXAZIMUTH     5

/* --- Number of rays for the Gauss--Lobatto quadrature -- ---------- */

#define NRO_GLOB_4 2
#define NRO_GLOB_6 3

#define MOLECULAR_CONCENTRATION_FILE "molecules.out"

/* --- Angle set identifications. Most are Carlsson type -- --------- */

enum angleset { SET_VERTICAL,
				SET_GL,
				SET_A2,
				SET_A4,
				SET_A6,
				SET_A8,
				SET_B4,
				SET_B6,
				SET_B8,
				SET_GAUSS_LOBATTO,
				SET_EDDINGTON,
				NO_SET };

typedef struct {
	bool_t hasline;
	bool_t ispolarized;
} flags;

typedef struct {
	enum angleset set;
	int           Ninclination, Nazimuth;
} AngleSet;

/* --- The angle set of a model (Q-68): the options it was made from
	   and the rays it gives. Made once by initRays of each geometry,
	   rh->model.rays; a geometry points to them (geometry->rays) -- - */

typedef struct {
	AngleSet angleSet;
	int      Nrays;
	double  *mux, *muy, *muz, *wmu;
} Rays;

/* --- The atmosphere: what is read for a column and what is derived
	   from it. The model's fields (the species, the Kurucz lines, the
	   angle set) are in RHModel, rh->model (Q-68) -- -------------- */

typedef struct {
	char    ID[ATMOS_ID_WIDTH];
	bool_t  moving, H_LTE, Stokes;
	int     Ndim, *N, Nspace, *backgrrecno, NHydr, fd_background;
	double *T, *ne, *vturb, gravity, *nHtot, **nH, *nHmin, *B, *gamma_B, *chi_B, B_char,
		**cos_gamma, **cos_2chi, **sin_2chi;
	FILE  *fp_atmos;
	flags *backgrflags;

	/* --- The grid of the atmosphere (velocities, boundary radiation,
		   the depth scales of 1-D): the type is the geometry's, Grid
		   (geometry.h), and opaque here (Q-68, part 3) -- ----------- */

	struct Grid *grid;

	/* --- Bytes per value in the background file: 4 (float) when this
		   run computes it, or as recorded in brs.out when an existing
		   file is read (8 for files from versions that wrote double).
		   Emissivities are stored multiplied by 2^backgretaexp, which
		   keeps them within the range of float (see backgroundIO) -- */
	int backgrbytes, backgretaexp;

	/* --- The number of atmospheres this instance has read (Q-65):
		   the per-atmosphere arrays of the atoms, molecules and
		   elements record the one they were made for, and are made
		   again for a later one --                       -------------- */

	int generation, nHmin_generation;
} RHAtmos;

/* --- Associated function prototypes --               -------------- */

void                   freeAtmos(RHState *rh);
RH_NODISCARD rh_status readAbundance(RHState *rh);
RH_NODISCARD rh_status atmosGridFlags(RHState *rh);
RH_NODISCARD rh_status atmosArraysCurrent(RHState *rh);
RH_NODISCARD rh_status writeAtmos(RHState *rh);
void                   Solve_ne(RHState *rh, double *ne, bool_t fromscratch);
double                 Solve_ne_OfState(RHState *rh, double *ne, int Niter);
void                   initAngleSet(AngleSet *angleSet);

/* --- Background opacities due to various lines --    -------------- */

typedef struct PassiveBBCache PassiveBBCache;

PassiveBBCache *passiveBBCacheCreate(void);
void            passiveBBCacheFree(PassiveBBCache *cache);

RH_NODISCARD rh_status passive_bb(RHState *rh, PassiveBBCache *cache, double lambda, int nspect,
								  int mu, bool_t to_obs, double *chi, double *eta, double *chip,
								  flags *result);

flags rlk_opacity(RHState *rh, double lambda, int nspect, int mu, bool_t to_obs,
				  double *chi, double *eta, double *scatt, double *chip);

RH_NODISCARD rh_status molecularPrepare(RHState *rh);

RH_NODISCARD rh_status MolecularOpacity(RHState *rh, double lambda, int nspect, int mu,
										bool_t to_obs, double *chi, double *eta, double *chip,
										flags *result);

/* --- Moleculear concentrations --                    -------------- */

RH_NODISCARD rh_status writeMolecules(RHState *rh, char *fileName);
RH_NODISCARD rh_status readMolecules(RHState *rh, char *fileName);

#endif /* !__ATMOS_H__ */

/* ---------------------------------------- atmos.h ----------------- */
