/* ------- file: -------------------------- atom.h ------------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Sep 23 10:58:12 2025 --

	   --------------------------                      ----------RH-- */

#ifndef RH_ATOM_H
#define RH_ATOM_H

#include "rh.h"

/* --- Defines atomic data structures. --              -------------- */

#define ATOM_LABEL_WIDTH 20
#define ATOM_LABEL_SIZE  21 /* ATOM_LABEL_WIDTH + 1, as a plain number for SCAN_TOKEN */
_Static_assert(ATOM_LABEL_SIZE == ATOM_LABEL_WIDTH + 1, "ATOM_LABEL_SIZE");
#define ATOM_ID_WIDTH 2
#define ATOM_ID_SIZE  3 /* ATOM_ID_WIDTH + 1, as a plain number for SCAN_TOKEN */
_Static_assert(ATOM_ID_SIZE == ATOM_ID_WIDTH + 1, "ATOM_ID_SIZE");
#define MOLECULE_ID_WIDTH 10
#define MOLECULE_ID_SIZE  11 /* MOLECULE_ID_WIDTH + 1, as a plain number for SCAN_TOKEN */
_Static_assert(MOLECULE_ID_SIZE == MOLECULE_ID_WIDTH + 1, "MOLECULE_ID_SIZE");

#define PRD_QCORE   2.0
#define PRD_QWING   4.0
#define PRD_QSPREAD 5.0
#define PRD_DQ      0.25

enum type { ATOMIC_LINE,
			ATOMIC_CONTINUUM,
			VIBRATION_ROTATION,
			MOLECULAR_ELECTRONIC };
enum ftype { FIXED_LINE,
			 FIXED_CONTINUUM };
enum Trad_option { TRAD_ATMOSPHERIC,
				   TRAD_PHOTOSPHERIC,
				   TRAD_CHROMOSPHERIC };
enum vdWaals { UNSOLD,
			   RIDDER_RENSBERGEN,
			   BARKLEM,
			   KURUCZ };
enum fit_type { KURUCZ_70,
				KURUCZ_85,
				SAUVAL_TATUM_84,
				IRWIN_81,
				TSUJI_73 };
enum Hund { CASE_A,
			CASE_B };
enum Barklemtype { SP,
				   PD,
				   DF };
enum orbit_am { S_ORBIT = 0,
				P_ORBIT,
				D_ORBIT,
				F_ORBIT };
enum zeeman_cpl { LS_COUPLING = 0,
				  JK_COUPLING,
				  JJ_COUPLING };

/* --- Structure prototypes --                         -------------- */

typedef struct Atom             Atom;
typedef struct Molecule         Molecule;
typedef struct AtomicTransition AtomicTransition;
typedef struct MolTransition    MolTransition;
typedef struct AtomicLine       AtomicLine;
typedef struct ZeemanMultiplet  ZeemanMultiplet;
typedef struct rhthread         rhthread;

/* --- Structure defines radiative transition --       -------------- */

struct AtomicLine {
	bool_t       symmetric, polarizable, Voigt, PRD;
	enum vdWaals vdWaals;
	int          i, j, Nlambda, Nblue, Ncomponent, Nxrd;
	double       lambda0, *lambda, isotope_frac, g_Lande_eff,
		Aji, Bji, Bij, Grad, cvdWaals[4],
		cStark, qcore, qwing, *c_shift, *c_fraction;

	/* --- Wavelength integration weights (nm) on the merged grid where
		   they differ from the trapezoid; NULL otherwise (N-62,
		   mirrorQuadrature) --                         -------------- */

	double *wquad;

	Atom            *atom;
	AtomicLine     **xrd;
	ZeemanMultiplet *zm;
};

typedef struct {
	bool_t     hydrogenic;
	int        i, j, Nlambda, Nblue;
	double     lambda0, *lambda, isotope_frac, alpha0, *alpha;
	double    *wquad; /* as in AtomicLine (N-62) */
	Atom      *atom;
	PchipTable bftable; /* Cross-sections for passive Metal_bf */
} AtomicContinuum;

typedef struct {
	enum type type;
	enum Hund Hundi, Hundj;
	bool_t    symmetric, Voigt, polarizable;
	char      configi[3], configj[3], parityi[2], parityj[2];
	int       vi, vj, Nlambda, Nblue, subi, subj, Lambdai, Lambdaj, ecnoi, ecnoj;
	double    lambda0, *lambda, isotope_frac, Ei, Ej, gi, gj, Si, Sj,
		Omegai, Omegaj, g_Lande_eff,
		Grad, qcore, qwing, Aji, Bji, Bij;
	double          *wquad; /* as in AtomicLine (N-62) */
	Molecule        *molecule;
	ZeemanMultiplet *zm;
} MolecularLine;

typedef struct {
	enum ftype       type;
	enum Trad_option option;
	int              i, j;
	double           lambda0, strength, Trad;
	Atom            *atom;
} FixedTransition;

struct AtomicTransition {
	enum type type;
	union {
		AtomicLine      *line;
		AtomicContinuum *continuum;
	} ptype;
	Atom *atom;
};

struct MolTransition {
	enum type type;
	union {
		MolecularLine *vrline;
	} ptype;
	Molecule *molecule;
};

struct rhthread {
	double **gij, **Vij, **wla, **Uji_down, *eta,
		**Gamma;
	int Nrt_alloc;
};

/* --- One record of the collision section of an active atom's file,
	   read once by readCollisionData (Q-63): the keyword, the levels as
	   written, the coefficients (Nitem; a table's values), the
	   temperature grid in force (tables), the rows of BADNELL (2 x Ncoef)
	   and AR85-CDI (Nrow x 5), the SUMMERS factor in force, and the
	   interpolant of a table --                       -------------- */

typedef struct CollisionRecord {
	const char *keyword;
	int         i1, i2, Nitem, Nrow, Ncoef;
	double     *coeff, *T, **rows, sumscl;
	PchipTable  table;
} CollisionRecord;

struct Atom {
	char          ID[ATOM_ID_WIDTH + 1], **label, *popsinFile, *popsoutFile;
	bool_t        active;
	enum solution initial_solution;
	int           Nlevel, Nline, Ncont, Nfixed, Nprd, *stage, periodic_table,
		activeindex, Ncoll, index;
	double           abundance, weight, *g, *E;
	AtomicLine      *line;
	AtomicContinuum *continuum;
	FixedTransition *ft;
	CollisionRecord *coll;
};

typedef struct {
	char   ID[ATOM_ID_WIDTH + 1];
	bool_t abundance_set;
	int   *mol_index, Nstage, Nmolecule, index;
	double weight, abund, *ionpot, **pf;
	Atom  *model;
} Element;

/* --- Per-atmosphere and solver data of the species (Q-66, phase 4 of
	   the library track): the model's Atom and Element hold what is
	   fixed once the model is built; what depends on the atmosphere or
	   changes during a solve lives in these records, one per atom and
	   per element, indexed like the model (Atom.index, Element.index)
	   and found with atomState(rh, atom) and elementState(rh, element)
	   (state.h). They are held in rh->solver->species, the solver's
	   part (Q-68), and freed by freeSolver.

	   atmos_generation: the atmosphere the depth arrays were made for
	   (Q-65), 0 when they are not made --            -------------- */

/* --- The rates of a line or continuum (part 2): Rij and Rji, and
	   their per-thread accumulators (one row per thread, see addtoRates()
	   in fillgamma.c, the same pattern as rhth[nt].Gamma for
	   addtoGamma(), so no lock is needed; only allocated when
	   N_THREADS > 1, with one thread the shared Rij/Rji are accumulated
	   into directly) --                               -------------- */

typedef struct TransitionState {
	double *Rij, *Rji, **Rij_thread, **Rji_thread;

	/* --- Of lines only (part 3): the absorption profiles (and the
		   Stokes and magneto-optical profiles), stored in single
		   precision: they are by far the largest arrays in
		   angle-dependent runs (M-1). They are computed in double,
		   rounded once on storage, and wphi normalizes the stored
		   values. Then the PRD state: Qelast, rho_prd and its Ng
		   structure, the file of the folded PRD weights with the sizes of
		   its per-location blocks (scatter.c), and the hybrid-PRD tables
		   --                                             ---------- */

	float              **phi, **phi_Q, **phi_U, **phi_V, **psi_Q, **psi_U, **psi_V;
	double              *wphi, *Qelast, **rho_prd, **frac;
	struct Ng           *Ng_prd;
	struct RHBlockStore *prd_store; /* the weights (store.h), NULL until the first PRD call */
	long                *prd_block;
	double              *prd_damp_b, *prd_vbroad_b; /* the damping and Doppler width the PRD_ANGLE_DEP weights were built at (F-31), Nspace each, with prd_block */
	int                **id0, **id1;
} TransitionState;

typedef struct AtomState {
	bool_t popsInit;
	bool_t restartPops;          /* start from pops_restart whatever the model's atom says (initial_solution): the atom is the
									model's, shared with the main state, so a ray state on a clone (rhRestartPops, Q-125) cannot
									change its start there; set by rhRestartPops, never by the readers */
	double *radrate_restart;     /* the rates of an earlier run (radrate.XX.out), read by the program
									(rhReadRadrateRestart), copied and freed by initScatter (Q-77 b): per line,
									then per continuum, Rij and Rji, each Nspace doubles */
	RHPopsRestart *pops_restart; /* the populations of an earlier run (OLD_POPULATIONS), read by the
									program (rhReadPopsRestart) before the model is built, the solver's
									record is made by it; owned here, freed with the record (Q-85 a3) */
	bool_t NLTEpops;             /* the populations of this solver are NLTE (the atom's own, read, or
									the hydrogen of the background); getfjk reads it */
	int                 atmos_generation;
	struct RateReports *rateReports; /* the collision records already warned about (collision.c) */
	double            **n, **nstar, *ntotal, *vbroad, **C, **Gamma;
	double            **b_warm;   /* b = n/nstar of the last solve (rhSetAtmos), [Nlevel][Nspace], for rhInit(WARM); ACTIVE atoms */
	double           ***rho_warm; /* the PRD rho of that solve, [Nline] of [rows][Nspace] (NULL for a line without PRD) */
	struct Ng          *Ng_n;
	rhthread           *rhth;             /* per-thread accumulators */
	int                 Nrhth;            /* their slots (Q-67) */
	TransitionState    *line, *continuum; /* Nline and Ncont, per line */
} AtomState;

/* --- A molecule (part 3): its depth arrays, populations, rates and
	   per-thread accumulators, and the profiles of its lines --  --- */

typedef struct MolLineState {
	float **phi;
	double *wphi;
} MolLineState;

typedef struct MoleculeState {
	int            atmos_generation;
	RHPopsRestart *pops_restart; /* as AtomState.pops_restart */
	bool_t         restartPops;  /* as AtomState.restartPops */
	double        *vbroad, *pf, **pfv, *n, **nv, **nvstar, *C_ul, **Gamma;
	double       **b_warm; /* b = nv/nvstar of the last solve, [Nv][Nspace]; as AtomState.b_warm */
	struct Ng     *Ng_nv;
	rhthread      *rhth;
	int            Nrhth; /* slots of rhth (Q-67) */
	MolLineState  *line;  /* Nrt, per line */
} MoleculeState;

typedef struct ElementState {
	int      n_generation;
	double **n;
} ElementState;

typedef struct SpeciesState {
	int            Natom, Nelem, Nmolecule;
	AtomState     *atoms;
	ElementState  *elements;
	MoleculeState *molecules;
} SpeciesState;

struct Molecule {
	char          ID[MOLECULE_ID_WIDTH + 1], *popsFile, *popsinFile, *configs;
	bool_t        active;
	enum fit_type fit;
	enum solution initial_solution;
	int          *pt_index, *pt_count, Nelement, Nnuclei, Npf, Neqc, Nrt,
		charge, Nconfig, Nv, NJ, activeindex, index;
	double         Ediss, Tmin, Tmax, weight, *pf_coef, *eqc_coef;
	MolecularLine *mrt;
};

typedef struct {
	int             L, L1, l1, l2, l;
	double          g, E, S, J, S1, J1, j1, j2, K, gL, hfs;
	enum zeeman_cpl cpl;
	bool_t          zm_explicit;
} RLK_level;

RH_NODISCARD rh_status RLKdet_level(RHState *rh, char *label, RLK_level *level,
									bool_t *determined);

typedef struct {
	bool_t       polarizable;
	enum vdWaals vdwaals;
	int          pt_index, stage, isotope;
	double       lambda0, Bji, Aji, Bij,
		Grad, GStark, GvdWaals, hyperfine_frac,
		isotope_frac, iso_dl, cross, alpha;
	RLK_level        level_i, level_j;
	ZeemanMultiplet *zm;
} RLK_Line;

struct ZeemanMultiplet {
	int     Ncomponent, *q;
	double *shift, *strength, g_eff;
};

typedef struct {
	int     N1, N2;
	double *neff1, *neff2, **cross, **alpha;
} Barklemstruct;

/* --- Associated function prototypes --               -------------- */

RH_NODISCARD rh_status initSolution(RHState *rh);
RH_NODISCARD rh_status initSolutionWarm(RHState *rh); /* rhInit(RH_INIT_WARM): the populations from b of the last solve, J kept (Q-86) */
RH_NODISCARD rh_status warmCapture(RHState *rh);      /* keep b = n/nstar (and the PRD rho) of the solve that rhSetAtmos replaces */
void                   warmRelease(RHState *rh);      /* drop them */
void                   warmFreeAtom(RHState *rh, AtomState *ast, int Nline);
RH_NODISCARD rh_status Iterate(RHState *rh, int NmaxIter, double iterLimit);

RH_NODISCARD rh_status readAtomicModels(RHState *rh);
RH_NODISCARD rh_status readMolecularModels(RHState *rh);
void                   OHCH_bf_check(RHState *rh);
RH_NODISCARD rh_status statEquil(RHState *rh, Atom *atom, int isum);
RH_NODISCARD rh_status updatePopulations(RHState *rh, int niter, double *dpopsmax);

RH_NODISCARD rh_status CollisionRate(RHState *rh, Atom *atom);
void                   freeCollisionData(RHState *rh, Atom *atom);
RH_NODISCARD rh_status fone(RHState *rh, double x, double *f);
RH_NODISCARD rh_status summers(RHState *rh, int i, int j, double nne, Atom *atom,
							   double *factor);
RH_NODISCARD rh_status Damping(RHState *rh, AtomicLine *line, double *adamp);
RH_NODISCARD rh_status FixedRate(RHState *rh, Atom *atom);
void                   freeAtom(RHState *rh, Atom *atom);
void                   freeRateReports(AtomState *ast);
void                   freeAtomicLine(RHState *rh, AtomicLine *line);
void                   freeAtomicContinuum(RHState *rh, AtomicContinuum *continuum);
void                   getfjk(RHState *rh, Element *element, double ne, int k, double *fjk, double *dfjk);
RH_NODISCARD rh_status getLambda(RHState *rh, AtomicLine *line);
RH_NODISCARD rh_status asymmetricBlends(RHState *rh, const double *extra, int Nextra,
										int *Nchanged);
RH_NODISCARD rh_status mirrorQuadrature(RHState *rh, int *Npairs);
void                   getLambdaCont(AtomicContinuum *continuum, double lambdamin);
double                 getwlambda_line(AtomicLine *line, int la);
double                 getwlambda_cont(AtomicContinuum *continuum, int la);
void                   initAtom(Atom *atom);
void                   initAtomicLine(AtomicLine *line);
void                   initAtomicContinuum(AtomicContinuum *continuum);

void   initZeeman(ZeemanMultiplet *zm);
void   freeZeeman(ZeemanMultiplet *zm);
double zm_gamma(double J, double S, double L);

void initGammaAtom(RHState *rh, Atom *atom, int iter);
void initGammaMolecule(RHState *rh, Molecule *molecule);
void zeroGammaThreads(RHState *rh, Atom *atom);
void zeroGammaThreadsMolecule(RHState *rh, Molecule *molecule);
void mergeGammaThreads(RHState *rh, Atom *atom);
void mergeGammaThreadsMolecule(RHState *rh, Molecule *molecule);

RH_NODISCARD rh_status LTEpops(RHState *rh, Atom *atom, bool_t Debeye);
RH_NODISCARD rh_status LTEpops_elem(RHState *rh, Element *element);
RH_NODISCARD rh_status SetLTEQuantities(RHState *rh);
RH_NODISCARD rh_status getProfiles(RHState *rh);
RH_NODISCARD rh_status refreshProfiles(RHState *rh);
void                   PRDWeightsDrop(RHState *rh, AtomicLine *PRDline);
void                   PRDDampingOf(RHState *rh, const AtomicLine *PRDline, double *adamp);
bool_t                 prdKeepWeights(double D, double c, double r, bool_t rValid);
RH_NODISCARD rh_status Profile(RHState *rh, AtomicLine *line);
RH_NODISCARD rh_status restorePopulations(RHState *rh, Atom *atom);
void                   freePopsRestart(RHPopsRestart *restart);
RH_NODISCARD rh_status atomDepthArrays(RHState *rh, Atom *atom);
RH_NODISCARD rh_status atomAtmosArrays(RHState *rh, Atom *atom, bool_t announce);
void                   freeAtomDepthArrays(RHState *rh, Atom *atom);
void                   freeAtomAtmosArrays(RHState *rh, Atom *atom);
RH_NODISCARD rh_status moleculeDepthArrays(RHState *rh, Molecule *molecule);
void                   passiveMoleculePf(RHState *rh, Molecule *molecule);
RH_NODISCARD rh_status moleculeAtmosArrays(RHState *rh, Molecule *molecule, bool_t announce);
void                   freeMoleculeDepthArrays(RHState *rh, Molecule *molecule);
RH_NODISCARD rh_status molecularAtmosArrays(RHState *rh);
RH_NODISCARD rh_status distribute_nH(RHState *rh);
RH_NODISCARD rh_status atmosArrays(RHState *rh);

/* --- What a state needs of the built model before it gets an atmosphere
	   (Q-85 a4): solverSetup makes its solver's records from the model's
	   counts (atoms with the records of their lines and continua and the
	   per-thread slots, molecules, elements), atmosArrays then the arrays
	   for its atmosphere. Both after the model is built (readAtomicModels,
	   readMolecularModels, SortLambda, buildBackgroundLines) and the
	   atmosphere is read, in that order; the model is not written by
	   either -- */

RH_NODISCARD rh_status solverSetup(RHState *rh);
RH_NODISCARD rh_status SortLambda(RHState *rh);
void                   Stark(RHState *rh, AtomicLine *line, double *GStark);
int                    overlyingContinuum(const Atom *atom, int level);
void                   StarkLinear(RHState *rh, AtomicLine *line, double *GStark);
void                   VanderWaals(RHState *rh, AtomicLine *line, double *GvdW);
RH_NODISCARD rh_status writeAtom(RHState *rh, Atom *atom);
RH_NODISCARD rh_status writePopulations(RHState *rh, Atom *atom);
void                   zeroRates(RHState *rh, bool_t redistribute);
void                   mergeRates(RHState *rh, bool_t redistribute);

RH_NODISCARD rh_status restoreRadRate(RHState *rh, Atom *atom);
bool_t                 radrateRestartNeeded(RHState *rh, const Atom *atom);
RH_NODISCARD rh_status writeRadRate(RHState *rh, Atom *atom);
RH_NODISCARD rh_status writeCollisionRate(RHState *rh, Atom *atom);
RH_NODISCARD rh_status writeDamping(RHState *rh, Atom *atom);

bool_t                 getBarklemcross(RHState *rh, const Barklemstruct *bs, RLK_Line *rlk);
RH_NODISCARD rh_status getBarklemactivecross(RHState *rh, AtomicLine *line, bool_t *found);
bool_t                 getBarklemExplicit(RHState *rh, AtomicLine *line);
bool_t                 determinate_abo(RHState *rh, char *label, int *l);

/* --- Associated function prototypes --               -------------- */

RH_NODISCARD rh_status statEquilMolecule(RHState *rh, Molecule *molecule, int isum);

RH_NODISCARD rh_status COcollisions(RHState *rh, Molecule *molecule);
void                   MolecularDamping(RHState *rh, MolecularLine *mrt, double *adamp);
double                 equilconstant(RHState *rh, Molecule *molecule, double T);
void                   freeMolecule(RHState *rh, Molecule *molecule);
void                   freeMolLine(RHState *rh, MolecularLine *mrt);
double                 getwlambda_mrt(MolecularLine *mrt, int la);
void                   initMolecule(Molecule *molecule);
void                   initMolLine(MolecularLine *mrt, enum type line_type);
RH_NODISCARD rh_status MolecularProfile(RHState *rh, MolecularLine *mrt);
void                   mrt_locate(int N, MolecularLine *lines, double lambda, int *low);
RH_NODISCARD rh_status LTEmolecule(RHState *rh, Molecule *molecule);
double                 partfunction(RHState *rh, Molecule *molecule, double T);
RH_NODISCARD rh_status readMolecule(RHState *rh, Molecule *molecule, char *fileName,
									bool_t active);
RH_NODISCARD rh_status readMolecularLines(RHState *rh, Molecule *molecule, char *line_data);
RH_NODISCARD rh_status restoreMolPops(RHState *rh, Molecule *molecule);
RH_NODISCARD rh_status writeMolPops(RHState *rh, Molecule *molecule);

/* --- Redistribution function --                      -------------- */

/* --- rh->solver->redistribute (redistribute.c): whether the PRD_DAMPING note
	   is in the log, once per run --                  -------------- */

typedef struct {
	bool_t dampingNoted;
} RedistributeState;

double                 GII(double adamp, double waveRatio, double q_emit, double q_abs);
RH_NODISCARD rh_status Redistribute(RHState *rh, int NmaxIter, double iterLimit);
double                 PRDDamp(RHState *rh, AtomicLine *line, const double *old, long N);
long                   PRDRhoSize(RHState *rh, const AtomicLine *line);
RH_NODISCARD rh_status PRDRhoCheck(RHState *rh, const Atom *atom, int kr, bool_t *valid);
RH_NODISCARD rh_status PRDScatter(RHState *rh, AtomicLine *line);
RH_NODISCARD rh_status PRDAngleScatter(RHState *rh, AtomicLine *PRDline);

/* --- Polarization related --                         -------------- */

RH_NODISCARD rh_status adjustStokesMode(RHState *rh);
RH_NODISCARD rh_status restoreStokesMode(RHState *rh);
void                   freeThreadBuffers(RHState *rh, rhthread *rhth, int Nslot, int Nlevel);
void                   threadSlots(RHState *rh);
bool_t                 determinate(RHState *rh, char *label, double g, int *n, double *S, int *L,
								   double *J);
double                 effectiveLande(RHState *rh, AtomicLine *line);
bool_t                 zeemanPolarizable(RHState *rh, Atom *atom, int i, int j, double g_Lande_eff);
bool_t                 zeemanJAllowed(double Jl, double Ju);
double                 Lande(double S, int L, double J);
void                   StokesProfile(AtomicLine *line);
RH_NODISCARD rh_status Zeeman(RHState *rh, AtomicLine *line);
RH_NODISCARD rh_status atomZeeman(RHState *rh, Atom *atom);
RH_NODISCARD rh_status MolZeeman(RHState *rh, MolecularLine *mrt);
int                    getOrbital(RHState *rh, char orbit);
double                 ZeemanStrength(RHState *rh, double Ju, double Mu, double Jl, double Ml);

#endif /* RH_ATOM_H */

/* ------- end ---------------------------- atom.h ------------------ */
