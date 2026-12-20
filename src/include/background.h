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
#include "tables.h"
#include "store.h"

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
RH_NODISCARD rh_status BackgroundOfState(RHState *rh, bool_t analyze);
double                 chemLastChangeReset(RHState *rh);

/* --- The analysis files of the background (Q-78 a): the copy of the index of its records, brs.out, and the snapshot of the
	   molecules for state.h5; metals.out and molecules.out, which Background(analyze = TRUE) used to write itself, are not
	   written any more (Q-123). The program sets this (rhAttachAnalysisWriter, rh_io): write is called by the core at the
	   end of the background loop, after the index of the store was saved, and writes the files whose flag is set; a state
	   whose program set none (a library client) writes no file --  -------------- */

typedef struct {
	rh_status (*write)(struct RHState *rh);
	bool_t brs;

	/* --- What write kept for the HDF5 files of a TOML run (Q-99): the
		   densities of the molecules and of H^- that only the background
		   has (it frees those of the passive molecules when it is done),
		   as molecules.out has them. The program's, freed with the
		   solver by snapshot_free -- ------------------------------- */

	void *snapshot;
	void (*snapshot_free)(void *snapshot);

	/* --- What the HDF5 files record of the run (/provenance), computed
		   at the first file and used for all of them (Q-99) -- ------- */

	void *provenance;
	void (*provenance_free)(void *provenance);
} RHAnalysisWriter;

RH_NODISCARD rh_status rhAttachAnalysisWriter(struct RHState *rh);

/* --- The state of the background opacities between calls, their
	   parts of the solver, rh->solver (Q-46, Q-68) --  -------------- */

/* --- rh->solver->background (background.c): the ne solves so far (with
	   SOLVE_NE = ITERATION the first starts from scratch). Whether the
	   Kurucz lines have been read is rh->model->kurucz.rlk_read: the
	   model build reads them (buildBackgroundLines), no Background() does -- */

/* --- rh->solver->background.rlk_tab (kurucz.c; Q-85 a3: the solver's, they
	   are per atmosphere): per-point tables that depend only on
	   the atmosphere, the element or the ionization stage, and not on
	   wavelength. They are filled by rlk_prepare, are read-only
	   afterwards, and are released by rlk_cleanup -- -------------- */

typedef struct {
	double ***lnU;    /* [element][stage][k], only for (element, stage) used */
	double  **vbroad; /* [element][k], only for elements used                */
	double   *T03;    /* [k], pow(T, 0.3), only if Unsold lines are present  */
} RLK_Tables;

typedef struct {
	int    ne_iter;
	int    ne_generation; /* the atmosphere ne_iter counts (Q-67) */
	bool_t ne_given;      /* n_e is that of a main run (a ray run from its state.h5, B-112): Background() does not solve it,
							 whatever input.solve_ne says (the options of the background file are those of the main run) */

	/* --- The background records (Q-68, part 4: from the atmosphere,
		   whose derived fields they are): which record each block of
		   wavelength (and ray, direction) starts at, and the store that
		   holds them (Q-75, store.h). The format of the values is the
		   store's: store->bytes per value, 4 (float) when this run
		   computes the records, or as recorded in brs.out when an
		   existing file is read (8 for files from versions that wrote
		   double); the emissivities are stored multiplied by
		   2^store->etaexp, which keeps them within the range of float
		   (see backgroundIO). NULL until Background() makes it, freed
		   by freeSolver -- ----------------------------------------- */

	flags   *backgrflags;
	int     *backgrrecno;
	RHStore *store;

	RLK_Tables rlk_tab; /* of the Kurucz lines, made and freed by every Background() */
} BackgroundState;

typedef struct {
	bool_t rlk_read;    /* the Kurucz lines have been read (Q-64, Q-68, Q-85 a3) */
	bool_t lines_built; /* buildBackgroundLines has run: Background() needs it (Q-85 a3) */
} KuruczState;

/* --- rh->solver->hydrogen (hydrogen.c): per depth point, the fractional
	   index into the theta table of H2- free-free and into the
	   temperature table of H2+ free-free, made by hydrogenPrepare from
	   atmos.T; and whether the note that a table ends has been
	   written, once per run, from the threads of the background
	   opacities (cleared by hydrogenPrepare) --       -------------- */

typedef struct {
	double     *H2mff_theta_index;
	double     *H2pff_temp_index;
	atomic_flag H2mff_beyond_told, H2pff_beyond_told;
	bool_t      hminus_join_checked; /* the H- join warning is given once per state (not cleared) */
} HydrogenState;

/* --- rh->solver->chemequil (chemequil.c): the largest change of a log
	   density in the last Newton step of the chemical equilibrium of
	   state, since chemLastChangeReset --             -------------- */

typedef struct {
	double chemLastChange;
} ChemEquilState;

double                 Gaunt_bf(double lambda, double n_eff, int charge);
RH_NODISCARD rh_status Gaunt_ff(RHState *rh, double lambda, int charge, double T, double *gff);
RH_NODISCARD rh_status FMetals(RHState *rh, double *Fmetal);
RH_NODISCARD rh_status dFMetals(RHState *rh, double *dFdne);

RH_NODISCARD rh_status Background(RHState *rh, bool_t analyze, bool_t equilibria_only);
RH_NODISCARD rh_status backgroundPrepare(RHState *rh);
void                   backgroundCleanup(RHState *rh);
RHStore               *backgroundEnsureStore(RHState *rh);
rh_status              backgroundNoStore(RHState *rh, const char *who);
RH_NODISCARD rh_status readBackground(RHState *rh, int nspect, int mu, bool_t top_to_bottom);
int                    backgroundRecords(RHState *rh, int nspect);
int                    backgroundRecordsOf(const RHState *rh, flags f);

/* --- The layout of the blocks of a headed store (Q-98): from the flags
	   of the Nspect wavelengths (fl), fills recno (the table of the
	   state, backgrrecno: 2 Nspect Nrays entries if the atmosphere is
	   moving or polarized, Nspect otherwise) with the record number each
	   entry starts at, as a sequential run numbers them (the blocks in
	   the order of wavelength, ray and direction; an entry that is not
	   written points to the next block of its wavelength), and gives the
	   blocks in lay (free with backgroundLayoutFree). Used by the core
	   to make the layout of a run and by the file store to rebuild it
	   from the flags of a header -- ---------------------------- */

RH_NODISCARD rh_status backgroundLayout(RHState *rh, const flags *fl, int *recno, RHBackgroundLayout *lay);
void                   backgroundLayoutFree(RHBackgroundLayout *lay);
RH_NODISCARD rh_status backgroundFlagsPrepass(RHState *rh, flags *out);
RH_NODISCARD rh_status writeBackground(RHState *rh, int nspect, int mu, bool_t to_obs,
									   double *chi_c, double *eta_c, double *sca_c,
									   double *chip_c, int *Nwritten);

RH_NODISCARD rh_status readKuruczLines(RHState *rh);
RH_NODISCARD rh_status readKurucz(RHState *rh);
RH_NODISCARD rh_status buildBackgroundLines(RHState *rh);
int                    rlk_ascend(const void *v1, const void *v2);
void                   rlk_locate(int N, RLK_Line *lines, double lambda, int *low);
RH_NODISCARD rh_status rlk_prepare(RHState *rh);
void                   rlk_cleanup(RHState *rh);

bool_t                 Hminus_bf(RHState *rh, double lambda, double *chi, double *eta);
double                 Hminus_bf_sigma(const HminusBfTable *t, double lambda);
void                   Hminus_bf_joins(const HminusBfTable *t, double *short_ratio, double *long_ratio);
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
RH_NODISCARD rh_status Metal_bf(RHState *rh, double lambda, int Nmetal, Atom *metals,
								double *chi, double *eta, bool_t *added);
RH_NODISCARD rh_status metalPrepare(RHState *rh);
bool_t                 OH_bf_opac(RHState *rh, double lambda, double *chi, double *eta);
bool_t                 CH_bf_opac(RHState *rh, double lambda, double *chi, double *eta);

#endif /* !__BACKGROUND_H__ */

/* ------- end ---------------------------- background.h ------------ */
