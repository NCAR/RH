/* ------- file: -------------------------- background.h ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Jan 16 14:10:02 2013 --

	   --------------------------                      ----------RH-- */

#ifndef __BACKGROUND_H__
#define __BACKGROUND_H__

#include <stdatomic.h>

#include "rh.h"
#include "atmos.h" /* flags */

/* --- Include file for background opacities and emissivities. -- --- */

/* --- Chemical equilibrium (N-61): the largest number of Newton steps,
	   and the relative residual of the conservation equations below
	   which one more full step ends the iteration (the result is then
	   converged to rounding). A location that does not converge stops
	   the run or invalidates a trial point --          -------------- */

#define N_MAX_CHEM_ITER 100
#define CHEM_ITER_LIMIT 1.0E-12

/* --- Fixed number of Newton steps for the electron density in the
	   map G with ne in the state (S-2b), from the ne of the state -- */

#define N_NE_ITER_OF_STATE 10

/* --- Power of two by which emissivities are multiplied in the
	   (single-precision) background file, see backgroundIO in readj.c */

#define BACKGR_ETA_EXP 100

/* --- Maximum number of iterations and minimum accuracy for hydrostatic
	   equilibrium calculations --                     -------------- */

#define N_MAX_HSE_ITER 20
#define HSE_ITER_LIMIT 1.0E-2

/* --- Structure definitions --                        -------------- */

struct Linelist {
	bool_t      used;
	double     *adamp;
	AtomicLine *line;
};

/* --- Associated function prototypes --               -------------- */

RH_NODISCARD rh_status ChemicalEquilibrium(RHState *rh, int NmaxIter, double iterLimit);
RH_NODISCARD rh_status ChemicalEquilibriumOfState(RHState *rh, int NmaxIter, double iterLimit);

/* --- The chemical equilibrium of one location in log densities of the
	   free nuclei (N-61, chemequil.c): Nn nuclei, Ns species with
	   stoichiometry nu[s][0 .. Nn-1] and ln c_s in lnc[s] (-HUGE_VAL:
	   absent); n, g, du, ut, sc and H are work space (Ns, Nn, Nn, Nn,
	   Nn, Nn x Nn). chemSolve returns the number of Newton steps, with
	   n the densities of the solution u, or -1 if not converged in
	   maxIter --                                       -------------- */

typedef struct {
	int      Nn, Ns;
	double **nu, *lnc, *n, *g, *du, *ut, *sc, **H;
} ChemSystem;

int                    chemSolve(ChemSystem *cs, const double *a, double *u, int maxIter, double tol,
								 double *res, double *step);
RH_NODISCARD rh_status BackgroundOfState(RHState *rh, bool_t write_analyze_output);
double                 chemLastChangeReset(RHState *rh);

/* --- The state of the background opacities between calls, their
	   parts of the solver, rh->solver (Q-46, Q-68) --  -------------- */

/* --- rh->solver.background (background.c): the ne solves so far (with
	   SOLVE_NE = ITERATION the first starts from scratch). Whether the
	   Kurucz lines have been read is rh->model.kurucz.rlk_read -- - */

typedef struct {
	int ne_iter;
	int ne_generation; /* the atmosphere ne_iter counts (Q-67) */

	/* --- The background file and its records (Q-68, part 4: from the
		   atmosphere, whose derived fields they are). backgrbytes:
		   bytes per value, 4 (float) when this run computes the file,
		   or as recorded in brs.out when an existing file is read (8
		   for files from versions that wrote double). Emissivities are
		   stored multiplied by 2^backgretaexp, which keeps them within
		   the range of float (see backgroundIO) -- ---------------- */

	flags *backgrflags;
	int   *backgrrecno;
	int    fd_background;
	int    backgrbytes, backgretaexp;
} BackgroundState;

/* --- rh->model.kurucz (kurucz.c): per-point tables that depend only on
	   the atmosphere, the element or the ionization stage, and not on
	   wavelength. They are filled by rlk_prepare, are read-only
	   afterwards, and are released by rlk_cleanup -- -------------- */

typedef struct {
	double ***lnU;    /* [element][stage][k], only for (element, stage) used */
	double  **vbroad; /* [element][k], only for elements used                */
	double   *T03;    /* [k], pow(T, 0.3), only if Unsold lines are present  */
} RLK_Tables;

typedef struct {
	RLK_Tables rlk_tab;
	bool_t     rlk_read; /* the Kurucz lines have been read (Q-64, Q-68) */
} KuruczState;

/* --- rh->solver.hydrogen (hydrogen.c): per depth point, the fractional
	   index into the theta table of H2- free-free and into the
	   temperature table of H2+ free-free, made by hydrogenPrepare from
	   atmos.T; and whether the note that a table ends has been
	   written, once per run, from the threads of the background
	   opacities (cleared by hydrogenPrepare) --       -------------- */

typedef struct {
	double     *H2mff_theta_index;
	double     *H2pff_temp_index;
	atomic_flag H2mff_beyond_told, H2pff_beyond_told;
} HydrogenState;

/* --- rh->solver.chemequil (chemequil.c): the largest change of a log
	   density in the last Newton step of the chemical equilibrium of
	   state, since chemLastChangeReset --             -------------- */

typedef struct {
	double chemLastChange;
} ChemEquilState;

double                 Gaunt_bf(double lambda, double n_eff, int charge);
RH_NODISCARD rh_status Gaunt_ff(RHState *rh, double lambda, int charge, double T, double *gff);
int                    Gaunt_ff_readTable(const char *fileName, char *errmsg, size_t len);
void                   Gaunt_ff_freeTable(void);
void                   FMetals(RHState *rh, double *Fmetal);
RH_NODISCARD rh_status dFMetals(RHState *rh, double *dFdne);
RH_NODISCARD rh_status Hydrostatic(RHState *rh, int NmaxIter, double iterLimit);

RH_NODISCARD rh_status Background(RHState *rh, bool_t analyze_output, bool_t equilibria_only);
RH_NODISCARD rh_status backgrOpac(RHState *rh, int Nlambda, double *lambda);
RH_NODISCARD rh_status backgroundPrepare(RHState *rh);
void                   backgroundCleanup(RHState *rh);
RH_NODISCARD rh_status readBackground(RHState *rh, int nspect, int mu, bool_t top_to_bottom);
void                   mapBackground(RHState *rh);
void                   unmapBackground(void);
int                    backgroundRecords(RHState *rh, int nspect);
RH_NODISCARD rh_status writeBackground(RHState *rh, int nspect, int mu, bool_t to_obs,
									   double *chi_c, double *eta_c, double *sca_c,
									   double *chip_c, int *Nwritten);
RH_NODISCARD rh_status writeBRS(RHState *rh);
RH_NODISCARD rh_status readBRS(RHState *rh);

RH_NODISCARD rh_status readKuruczLines(RHState *rh, char *fileName);
int                    rlk_ascend(const void *v1, const void *v2);
void                   rlk_locate(int N, RLK_Line *lines, double lambda, int *low);
RH_NODISCARD rh_status rlk_prepare(RHState *rh);
void                   rlk_cleanup(RHState *rh);

bool_t                 Hminus_bf(RHState *rh, double lambda, double *chi, double *eta);
double                 Hminus_bf_sigma(double lambda);
int                    Hminus_bf_readTable(const char *fileName, char *errmsg, size_t len);
void                   Hminus_bf_freeTable(void);
void                   Hminus_bf_joins(double *short_ratio, double *long_ratio);
bool_t                 Hminus_ff(RHState *rh, double lambda, double *chi);
double                 Hminus_ff_kappa(double lambda, double theta);
bool_t                 Hydrogen_bf(RHState *rh, double lambda, double *chi, double *eta);
RH_NODISCARD rh_status Hydrogen_ff(RHState *rh, double lambda, double *chi);
bool_t                 H2minus_ff(RHState *rh, double lambda, double *chi);
bool_t                 H2plus_ff(RHState *rh, double lambda, double *chi);
RH_NODISCARD rh_status hydrogenPrepare(RHState *rh);
void                   hydrogenCleanup(RHState *rh);
RH_NODISCARD rh_status RayleighCheck(RHState *rh, const Atom *atom);
bool_t                 Rayleigh(RHState *rh, double lambda, Atom *atom, double *chi);
bool_t                 Rayleigh_H2(RHState *rh, double lambda, double *chi);
void                   Thomson(RHState *rh, double *chi);
bool_t                 Metal_bf(RHState *rh, double lambda, int Nmetal, Atom *metals,
								double *chi, double *eta);
RH_NODISCARD rh_status metalPrepare(RHState *rh);
bool_t                 OH_bf_opac(RHState *rh, double lambda, double *chi, double *eta);
bool_t                 CH_bf_opac(RHState *rh, double lambda, double *chi, double *eta);

#endif /* !__BACKGROUND_H__ */

/* ------- end ---------------------------- background.h ------------ */
