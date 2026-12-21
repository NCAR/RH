/* ------- file: -------------------------- spectrum.h --------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 09:47:52 2024 --

	   --------------------------                      ----------RH-- */

#ifndef RH_SPECTRUM_H
#define RH_SPECTRUM_H

#include <pthread.h>
#include "rh.h"
#include "atom.h"

/* --- Defines structure containing the overall set of wavelengths,
	   and the transitions that are active at each of the wavelengths.
	   --                                              -------------- */

#define N_MAX_OVERLAP 500

#define VACUUM_TO_AIR_LIMIT 200.0000
#define AIR_TO_VACUUM_LIMIT 199.9352

/* --- File for storage of intensities in case of angle-dependent PRD */

#define IMU_FILENAME "Imu.dat"

/* --- Stores set of active transitions at each wavelength. The
	   temporary storage for opacity and emissivity components is the
	   solver's: ActiveBuffers, below --                -------------- */

typedef struct {
	int *Nactiveatomrt, *Nactivemolrt,
		*Nlower, *Nupper, **lower_levels, **upper_levels;
	AtomicTransition **art;
	MolTransition    **mrt;
} ActiveSet;

/* --- The opacity and emissivity buffers of a wavelength's active set
	   (Q-68, part 4): from the pool by alloc_as, one per wavelength in
	   rh->solver->opacity.buf, indexed like Spectrum.as. They are the
	   solver's scratch; the ActiveSet is the model's -- ----------- */

typedef struct {
	double *chi, *eta, *chip, *chi_c, *eta_c, *sca_c, *chip_c;
} ActiveBuffers;

/* --- The wavelength grid and the active sets: the model's part of
	   what was Spectrum (rh->model->spectrum, Q-68). The radiation
	   field and the rest are Radiation, below -- ---------------- */

typedef struct {
	bool_t     vacuum_to_air;
	int        Nspect;
	double    *lambda;
	ActiveSet *as;
} Spectrum;

/* --- The radiation field and the other fields of Spectrum that are
	   not the wavelength grid (Q-68): the solver's, rh->solver->radiation.
	   Spectrum keeps the model's fields: Nspect, lambda, as,
	   vacuum_to_air -- --------------------------------------------- */

/* --- The buffers one thread of a sweep uses to add a ray to Jgas
	   (addJgasRay): the solver owns them, one slot per thread index of
	   the sweep (Q-88), made on first use and freed with the solver
	   (freeJgasWork). Before Q-88 they were per thread of the process -- */

typedef struct {
	double *buf;
	char   *used;
	int     rows;  /* capacity: rows ... */
	int     space; /* ... of this many depth points (B-124) */
	void   *br;    /* PRDhBracket[brN]: brackets of one ray, PRDH_LIMIT_MEM */
	int     brN;
} JgasWork;

/* --- The incoming directions of the angle-dependent PRD integral
	   (N-78): N directions with weights wmu, whose intensities are
	   the rows of the Imu. In a run these are the model's rays (the
	   solver's prd_in is empty and prdIncoming gives them, borrowed);
	   a ray run takes the directions of the main run's rays, an
	   owned copy -- --------------------------------------------- */

typedef struct {
	int     N;
	double *mux, *muy, *muz, *wmu;
	bool_t  owned; /* the arrays are the solver's, freed with it */
} PRDQuadrature;

typedef struct {
	bool_t updateJ;
	bool_t stokesFull; /* adjustStokesMode switched this solve to full
						  Stokes; stokesMode() (state.h), Q-67 */
	int          *PRDindex;
	bool_t        prd_near_warned; /* the warning of nearly parallel directions of the PRD integral was given (N-86) */
	PRDQuadrature prd_in;          /* the incoming directions of the angle-dependent PRD integral, when they are not
									  the model's rays (N-78); N = 0: the model's rays (prdIncoming, state.h) */
	bool_t             imu_lent;   /* imu_store and prd_in are the main state's (a ray state, Q-152): nothing here resets, fills or frees them */
	struct RHImuStore *imu_store;  /* Imu of PRD_ANGLE_DEP = full (store.h, Q-76 c): made by initSolution */
	double           **J, **I, **Stokes_Q, **Stokes_U, **Stokes_V, **J20, **Jgas, **Jgas_fixed, **Ilast,
		**v_los;
	double **Jgas_restart;             /* Jgas of an earlier run, read by the program (jgasReadRestart) before
										  initSolution, which copies it into Jgas and frees it (Q-76 d) */
	double **J_restart, **J20_restart; /* J and J20 of an earlier run (STARTING_J = OLD_J), read by the
										  program (rhReadRestart) before initSolution, which adopts them
										  as J and J20 (Q-77 b) */
	bool_t imu_restored;               /* the program filled the Imu store from the file of an
										  earlier run (rhReadRestart, imuRestartFills); initSolution does not reset it */
	bool_t J_lent;                     /* J, J20 and their restart pointers belong to another state (Q-80 a: the ray
										  state is lent the J and J20 of the main run): initSolution adopts them as
										  before, but nothing here frees them. Set by the program with J_restart,
										  for a state that owns no J of its own; read through releaseJ and
										  releaseJRestart (freerun.c) */
	int  NJgasFixed;                   /* number of rows of Jgas_fixed (N-27) */
	int *PRDrow;                       /* N-27: -1 wavelength without PRD line, else the row of Jgas_fixed
										  of a PRD wavelength a wavelength without PRD line can reach,
										  -2 for one it cannot */
	long            *nc;               /* cumulative coefficient counts (B-32) */
	int             *iprdh;
	double          *cprdh;
	pthread_mutex_t *Jgas_lock; /* one per wavelength row of Jgas (T-4) */
	JgasWork        *Jgas_work; /* one workspace per thread of the sweep (Q-88), owned by the solver */
	int              NJgasWork;
} Radiation;

/* --- Associated function prototypes --               -------------- */

RH_NODISCARD rh_status Formal(RHState *rh, int nt, int nspect, bool_t eval_operator, bool_t redistribute,
							  double *dJmax);
RH_NODISCARD rh_status solveSpectrum(RHState *rh, bool_t eval_operator, bool_t redistribute,
									 double *dJmax);

void                   addtoGamma(RHState *rh, int nspect, double wmu, double *P, double *Psi);
void                   addtoRates(RHState *rh, int nspect, int mu, bool_t to_obs, double wmu,
								  double *I, bool_t redistribute);
RH_NODISCARD rh_status initScatter(RHState *rh);

/* --- J, J20 and the restart copies: freed, unless the state was lent
	   them (radiation.J_lent, Q-80 a), which are then only let go (freerun.c) -- */

void releaseJ(RHState *rh);
void releaseJRestart(RHState *rh);

void StokesK(RHState *rh, int nspect, int k, double chi_I, double K[4][4]);
void addtoCoupling(RHState *rh, int nspect);
void addPreconditionedRates(int Nlevel, int i, int j, double twohnu3_c2,
							const double *Vij, const double *wla,
							const double *gij, const double *n_i,
							const double *n_j, const double *U_i,
							const double *U_j, const double *I,
							const double *Psi, double wmu, int Nspace,
							double **Gam);

/* --- What type of lines are present in active set as? -- ---------- */

bool_t containsPolarized(RHState *rh, ActiveSet *as);
bool_t containsBoundBound(RHState *rh, ActiveSet *as);
bool_t containsPRDline(RHState *rh, ActiveSet *as);
bool_t containsActive(RHState *rh, ActiveSet *as);

void                   init_as(ActiveSet *as);
RH_NODISCARD rh_status alloc_as(RHState *rh, int nspect, bool_t crosscoupling);
void                   free_as(RHState *rh, int nspect, bool_t crosscoupling);
void                   freeOpacityPool(RHState *rh);

/* --- The opacity buffers of alloc_as, pooled per thread slot (see
	   opacity.c), its part of the solver (rh->solver->opacity, Q-46) -- ------ */

typedef struct {
	double *chi_c, *eta_c, *sca_c, *chip_c, *chi, *eta, *chip;
	int     Nrec_c, Nrec_as;
} AsPool;

typedef struct {
	AsPool         *as_pool; /* run.Nthreads slots, made at first use */
	int             as_pool_size;
	int             as_pool_generation; /* the atmosphere it was sized for */
	ActiveBuffers  *buf;                /* Nbuf entries, made by alloc_as (Q-68) */
	int             Nbuf;               /* the Nspect buf was made for */
	pthread_mutex_t as_pool_lock;
} OpacityState;

void                   initSpectrum(void);
RH_NODISCARD rh_status Opacity(RHState *rh, int nspect, int mu, bool_t top_to_bottom, bool_t activate);
void                   Planck(int Nspace, double *T, double lambda0, double *Bnu);

long                   imuRowCount(RHState *rh);              /* rows of the Imu store: 2 N per PRD wavelength, N the incoming directions (prdIncoming) */
bool_t                 imuRestartFills(RHState *rh);          /* the Imu of a restart is put into the store by the program (Q-77 c) */
RH_NODISCARD rh_status writeJgas(RHState *rh, double **Jgas); /* rh_io (io/jgasfile.c) */
RH_NODISCARD rh_status jgasWrite(RHState *rh);                /* writeJgas where writeSpectrum wrote it before (Q-76 d) */
RH_NODISCARD rh_status jgasReadRestart(RHState *rh);          /* before initSolution (Q-76 d) */
RH_NODISCARD rh_status initJgasRows(RHState *rh, const char *isPRD);
void                   beginJgas(RHState *rh, bool_t redistribute);
void                   endJgas(RHState *rh, bool_t redistribute);
RH_NODISCARD rh_status addJgasRow(RHState *rh, int nspect, double wmu, double *I);
RH_NODISCARD rh_status addJgasRay(RHState *rh, int nt, int nspect, int mu, int to_obs, double wmu, double *I);
long                   prdhIndex(RHState *rh, int nspect, int mu, int to_obs, int k);
RH_NODISCARD rh_status initJgasLocks(RHState *rh);
RH_NODISCARD rh_status jgasWorkReserve(RHState *rh, int Nthreads); /* slots for the threads of a sweep */
void                   freeJgasWork(RHState *rh);
void                   freeJgasLocks(RHState *rh);
RH_NODISCARD rh_status readJgas(RHState *rh, const char *file, double **Jgas); /* rh_convert (legacyrestart.c) */

RH_NODISCARD rh_status readImu(RHState *rh, int nspect, int mu, bool_t to_obs, double *I);
RH_NODISCARD rh_status writeImu(RHState *rh, int nspect, int mu, bool_t to_obs, double *I);
RH_NODISCARD rh_status writeSpectrum(RHState *rh); /* rh_io (io/writespect_xdr.c, Q-78 a) */
RH_NODISCARD rh_status writeJ(RHState *rh);        /* rh_io (io/writej.c): J.dat and J20.out, after writeSpectrum */
void                   freeSpectrum(RHState *rh);
RH_NODISCARD rh_status writeOpacity(RHState *rh); /* rh_io (io/writeopac_xdr.c) */

/* --- Wavelength conversion --                         ------------- */

void vacuum_to_air(int Nlambda, double *lambda_vac, double *lambda_air);
void air_to_vacuum(int Nlambda, double *lambda_air, double *lambda_vac);

#endif /* RH_SPECTRUM_H */

/* ------- end ---------------------------- spectrum.h -------------- */
