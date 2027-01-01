/* ------- file: -------------------------- atmos.h -----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri Jun 17 16:00:40 2022 --

	   --------------------------                      ----------RH-- */

#ifndef RH_ATMOS_H
#define RH_ATMOS_H

#include "rh.h"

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
	   rh->model->rays; a geometry points to them (geometry->rays) -- - */

typedef struct {
	AngleSet angleSet;
	int      Nrays;
	double  *mux, *muy, *muz, *wmu;
} Rays;

/* --- A direction by its cosines (N-78): what the redistribution
	   function and the projection of a velocity take, so that a
	   direction need not be one of the model's rays -- ------------- */

typedef struct {
	double mux, muy, muz;
} RayDir;

/* --- The atmosphere: what is read for a column (Q-68, part 3). The
	   model's fields (the species, the Kurucz lines, the angle set) are
	   in RHModel, rh->model, and what is derived from the atmosphere
	   (the background records, cos_gamma, nHmin, the radiation field)
	   is the solver's, rh->solver -- -------------------------------- */

typedef struct {
	char    ID[ATMOS_ID_WIDTH];
	bool_t  moving, H_LTE, Stokes;
	int     Ndim, *N, Nspace, NHydr;
	double *T, *ne, *vturb, gravity, *nHtot, **nH, *B, *gamma_B, *chi_B;

	/* --- The grid of the atmosphere (velocities, boundary radiation,
		   the depth scales of 1-D): the type is the geometry's, Grid
		   (geometry.h), and opaque here (Q-68, part 3) -- ----------- */

	struct Grid *grid;

	/* --- The number of atmospheres this instance has read (Q-65):
		   the per-atmosphere arrays of the atoms, molecules and
		   elements record the one they were made for, and are made
		   again for a later one --                       -------------- */

	int generation;

	/* --- SHA-256 of the atmosphere as it was read (Q-98: the ID, the
		   sizes and T, ne, vturb, nHtot and nH, before any solve for ne
		   or hydrostatic update), made by atmosGridFlags; part of the
		   key of the scratch files -- ----------------------------- */

	unsigned char asread_sha256[32];

	/* --- The depth cut of a 1-D run (atmosphere.depth_cut.t_max, Q-171), made before the atmosphere was set: the index of
		   the new top in the atmosphere as read, and the number of its depth points. The second is 0 when no cut is
		   configured (result.h5 records both only then) -- ---------------------------------------------------- */

	int depthCutFirst, NdepUncut;

	/* --- The refinement of the depth grid of a 1-D run (atmosphere.depth_refine, Q-172): the number of depth points
		   of the refined grid, 0 when it is not enabled (result.h5 records it and tau_max only then) -- -------- */

	int depthRefinePoints;
} RHAtmos;

/* --- Associated function prototypes --               -------------- */

void                   freeAtmos(RHState *rh);
void                   rhGridSha256(RHState *rh, unsigned char d[32]);       /* the wavelength grid, in the core (Q-112) */
void                   rhAtmosFieldDigest(RHState *rh, unsigned char d[32]); /* velocities and magnetic field */
RH_NODISCARD rh_status readAbundance(RHState *rh);
RH_NODISCARD rh_status atmosGridFlags(RHState *rh);
RH_NODISCARD rh_status atmosCheckFlags(RHState *rh, const char *ID, bool_t moving, bool_t polarized);
RH_NODISCARD rh_status atmosArraysCurrent(RHState *rh);
RH_NODISCARD rh_status writeAtmos(RHState *rh);
RH_NODISCARD rh_status Solve_ne(RHState *rh, double *ne, bool_t fromscratch);
RH_NODISCARD rh_status Solve_ne_OfState(RHState *rh, double *ne, int Niter, double *neChange);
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

/* --- P-15: rlk_opacity of a static atmosphere with Stokes parameters in
	   two steps. rlk_sums adds the ray-independent part of the Kurucz
	   lines at one wavelength into depth arrays (13 of Nspace doubles in
	   one block, however many lines: U for the lines without polarized
	   profile terms, D, S, A for the others, P for the magneto-optical
	   terms, s for the scattering), and rlk_ray makes the outputs of
	   rlk_opacity for one ray and direction from them. rlk_sums_bind
	   sets the pointers into a block of RLK_SUMS_N * Nspace doubles. -- */

#define RLK_SUMS_N 13

typedef struct {
	double *block, *cU, *eU, *cD, *eD, *cS, *eS, *cA, *eA, *pD, *pA, *sU, *sD, *sS;
	double  lambda;
	bool_t  hasline, ispolarized;
	int     Npol, Nunpol, Nscat; /* contributing lines: with polarized terms, without; with rlkscatter */
} RLKSums;

void  rlk_sums_bind(RLKSums *s, double *block, int Nspace);
flags rlk_sums(RHState *rh, double lambda, RLKSums *s);
void  rlk_ray(RHState *rh, const RLKSums *s, int mu, bool_t to_obs,
			  double *chi, double *eta, double *scatt, double *chip);

/* --- Flag-only entry points (Q-98): the flags the corresponding
	   opacity routine would return at this wavelength, without any
	   profile work. They share the window tests with the routines
	   (hasline and ispolarized depend on the wavelength only). -- ---- */

flags                  rlk_flags(RHState *rh, double lambda);
flags                  passive_bb_flags(RHState *rh, double lambda);
RH_NODISCARD rh_status MolecularFlags(RHState *rh, double lambda, flags *result);

RH_NODISCARD rh_status molecularZeeman(RHState *rh);

RH_NODISCARD rh_status MolecularOpacity(RHState *rh, double lambda, int nspect, int mu,
										bool_t to_obs, double *chi, double *eta, double *chip,
										flags *result);

/* --- Moleculear concentrations --                    -------------- */

RH_NODISCARD rh_status writeMolecules(RHState *rh, char *fileName);

#endif /* RH_ATMOS_H */

/* ---------------------------------------- atmos.h ----------------- */
