/* ------- file: -------------------------- state.h -----------------

	   The state of an RH run in one struct (Q-45, phase 2 of the
	   library track, docs/LIBRARY.md 6.3).

	   --------------------------                      ----------RH-- */

#ifndef RH_STATE_H
#define RH_STATE_H

/* --- What the programs used to define as separate globals. Each
	   program (and tests/unit/globals.c) makes the one instance
	   with rhStateCreate and a pointer rh to it, and passes rh to the
	   library: the functions that use the state take it as their
	   first parameter, RHState *rh, as in rh->atmos->T (Q-49). There is
	   no global: the library cannot reach a state it was not given.

	 - The parts are pointers (Q-85, parts 1 and 2): RHState holds the
	   options, the model, the atmosphere, the solver and the tables as
	   pointers to blocks of their own, rh->options->input, rh->model->H,
	   rh->atmos->T, rh->solver->radiation, rh->tables->..., made by
	   rhStateCreate and freed by rhStateDestroy. Each state still owns
	   its parts: sharing the options, the model or the tables between
	   states comes later in phase 6. The run (rh->run), the error, the
	   stop hook, the statistics and the command line are members of the
	   state itself. A state is never copied by value: a copy would
	   share the parts and free them twice.

	 - The options (Q-85, part 2): rh->options is the one copy of what
	   the run was asked to do: the keyword table, the lists of the
	   species and Kurucz files and rh->options->input, the values of the
	   keywords. Nothing copies them into the model; every reader reads
	   them. The few fields that the model, the atmosphere and the run
	   keep of them (rays.Nrays and angleSet, hydrostatic, vmicro_char,
	   vmacro_tresh, lambda_ref, B_char, spectrum.vacuum_to_air, atmos->H_LTE,
	   run.Nthreads) are derived values, set by one function,
	   optionsApply (model/options.c), from the finished options.

	 - The type of the geometry differs per geometry (geometry.h in
	   src/geometry/<geometry>), so the library holds a pointer to it
	   and never looks inside.

	   And what the modules kept in static variables for the length of
	   a run (Q-46): one part per module, of a type declared in the
	   module's header, in the solver: rh->solver->outer, rh->solver->opacity
	   and so on. Their initial values are in the module's
	   <MODULE>_STATE_INIT (set by rhStateCreate, which also makes the
	   mutexes); the others start at zero.
	   The physics tables are the state's own since Q-74 (rh->tables).
	   Still static: the file handles and the thread-local Jgas
	   buffers of readj.c (phase 5).
	   Return buffers are the caller's, and the warn-once flags are
	   here (Q-50).

	 - The model (Q-68, part 2): rh->model holds what is built once
	   from the options and the model files, whatever the atmosphere:
	   the topology, the species and Kurucz
	   lines, the wavelength grid and its active sets, and the rays.
	   The rays are made once by initRays of the geometry, which a
	   program calls after readInput; the geometry points to them
	   (geometry->rays, set by linkGeometry). The model is still
	   written during a run in a few places (docs/changes/Q-68-2.md
	   lists them).

	 - The atmosphere (Q-68, part 3): rh->atmos holds what is read for
	   a column, and rh->atmos->grid its grid (velocities, boundary
	   radiation, in 1-D the depth scales). n_e, n_Htot and the 1-D
	   depth scales are still written in place (docs/changes/
	   Q-68-3.md).

	 - The solver (Q-68, part 4): rh->solver holds what is derived
	   from the model and the atmosphere and iterated: the geometry
	   (the stencils and long characteristics), the radiation field,
	   the background records, the opacity buffers and the states of
	   the modules. The error, the stop hook, the statistics and the
	   command line are the program's and stay at the top of RHState.
	   --                                              -------------- */

#include <stdint.h>

#include "rh.h"
#include "loader.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "tables.h"
#include "modelfiles.h"
#include "statistics.h"
#include "error.h"
#include "background.h"
#include "solver.h"
#include "bgscatter.h"
#include "negtau.h"

struct Geometry;
struct Grid;
struct GeometryOps;
struct GeometryProgram;

/* --- The model (Q-68, part 2): what is built once from the options
	   and the model files and does not depend on an atmosphere. The
	   atmosphere is RHAtmos (Q-68, part 3), and the solver RHSolver
	   (part 4) --                                    -------------- */

typedef struct RHModel {
	/* --- Shared and reference counted (Q-85 a4): the model is built
		   once and read by any number of states, each holding one
		   reference (rhStateCreate makes the first, rhStateCreateOn
		   takes another); the last modelRelease frees it. The model
		   holds one reference on its options and one on its tables:
		   it borrows their lists and tables, so they outlive it. The
		   counts are atomic (Q-88): states of one model may run in
		   threads of their own --- */

	atomic_int refs;
	Options   *options;
	RHTables  *tables;

	/* --- A ray clone (Q-118, rhStateCreateOnRays): NULL for a model of
		   its own. A clone is a shallow copy of its parent with rays of
		   its own: every pointer but rays.mux, muy, muz and wmu (and the
		   counts) is the parent's, borrowed. The clone holds one reference
		   on the parent (and on the options and tables the parent holds),
		   freeModel frees the rays only, and modelRelease then drops the
		   references -- ----------------------------------------------- */

	struct RHModel *parent;

	enum Topology topology; /* the rays depend on it */
	Rays          rays;     /* initRays of the geometry */
	Spectrum      spectrum; /* Nspect, lambda, as, vacuum_to_air */
	KuruczState   kurucz;   /* the Kurucz tables and lines */
	ModelFiles    files;    /* the files the program read (modelfiles.h, Q-74) */

	Element  *elements;
	int       Nelem, Npf;
	double   *Tpf;
	Atom     *H, *atoms, **activeatoms;
	int       Natom, Nactiveatom, NPRDactive;
	Molecule *H2, *OH, *CH, *molecules, **activemols;
	int       Nmolecule, Nactivemol;
	RLK_Line *rlk_lines;
	int       Nrlk;
	double    totalAbund, avgMolWght, wght_per_H, vmicro_char, vmacro_tresh, lambda_ref;
	double    B_char; /* B_STRENGTH_CHAR (Q-86: the model's, it sizes the wavelength grid of SortLambda; an atmosphere has none) */
	bool_t    hydrostatic;

	/* --- The grid flags of the model (Q-65, LIBRARY.md 3.2; Q-85 b:
		   a model's, no longer an option's): whether the wavelength grid
		   allows for velocities (asymmetric line profiles) and for a
		   magnetic field (polarizable lines, the Zeeman points of their
		   grids). Not keywords: the caller of the model build sets them,
		   the program from the first atmosphere it reads
		   (atmosGridFlags), before the model is read -- ------------- */

	bool_t grid_set, grid_moving, grid_polarized;

	/* --- The model is built (Q-87 a review): set at the end of the
		   build (rhModelBuildEnd, or the sequence of a client that does
		   not call it), cleared when the model is freed. rhSetAtmos
		   needs it. It is part of the read-only checksum (the whole
		   struct is hashed), so it must be set before the first
		   checksum of a built model -- ------------------------------- */

	bool_t built;
} RHModel;

/* --- The solver (Q-68, part 4): everything derived from the model and
	   the atmosphere and iterated: the radiation field, the arrays the
	   background and the opacities fill, the per-atom records and the
	   states of the modules. The geometry (the stencils and long
	   characteristics, built for the atmosphere's grid) is the
	   solver's, as a pointer: its type is the geometry's --  ---- */

typedef struct {
	struct Geometry *geometry;

	/* --- The geometry's side of the program (geometryprogram.h): set by
		   rhSelectGeometry, called through by the model build and by
		   rhSetAtmos and rhSynthesize (setatmos.h), which therefore need no
		   argument for it. The core only stores it and calls through it;
		   NULL until a geometry is selected -- ------------------------ */

	const struct GeometryProgram *gprog;
	Radiation                     radiation;

	/* --- What a solve may change of what the options say (Q-85 a3: the
		   options are read-only during a solve). Set from the options by
		   optionsApply; ray mode edits them (program/ray.c): the Stokes
		   mode the solve uses (FULL_STOKES in ray mode when the atmosphere
		   is polarized or the background is: stokesMode() below) and the
		   file of the background -- -------------------------------- */

	enum StokesMode StokesMode;
	char            background_File[MAX_VALUE_LENGTH];

	NonIce nonIce; /* the NON_ICE file decoded for this atmosphere (parseNonIce, species.h) */

	/* --- What the state is in (rhSetAtmos, rhInit, rhSolve, Q-86):
		   atmosReady, an atmosphere has been set and everything that
		   depends on it is made (rhSetAtmos sets it last and clears it
		   first); atmosFailed, the last rhSetAtmos failed (the state has
		   no atmosphere then, and says so); solutionValid, a solve has
		   completed since the last rhSetAtmos, so that its departure
		   coefficients are there to be kept (warm); warm.captured and
		   warm.Nspace, whether the b_warm of the active atoms and
		   molecules hold them, and for how many depth points, and warm.cmass
		   the column mass of those points (Q-173) -- ------ */

	bool_t atmosReady, atmosFailed, solutionValid;

	/* --- The order of the calls (Q-87 a): initDone, a successful rhInit
		   since the last rhSetAtmos (rhSolve and rhSynthesize refuse
		   without it); solveDone, rhSolve has been called since the last
		   rhInit (a second one is refused: Iterate frees Gamma and the
		   solve cannot be resumed) -- ------------------------------ */

	bool_t initDone, solveDone;
	bool_t restoring; /* rhInit(RH_INIT_RESTORE) is running initSolution: the checkpoint supplies what the files of a restart (J, populations) would (Q-113) */
	struct {
		bool_t  captured;
		int     Nspace;
		double *cmass; /* the column mass of the grid they were kept on (Nspace values; NULL if the geometry has none), Q-173 */
	} warm;

	double  *nHmin; /* the H- density, made by the background */
	int      nHmin_generation;
	double **cos_gamma, **cos_2chi, **sin_2chi; /* the field's angles, per ray */

	SolverState       outer;        /* nlte/solver.c */
	SpeciesState      species;      /* per-atom solver records (atom.h, Q-66) */
	BackgroundState   background;   /* physics/background.c, the background file */
	BgScatterState    bgscatter;    /* transfer/bgscatter.c */
	NegTauState       negtau;       /* transfer/negtau.c */
	OpacityState      opacity;      /* transfer/opacity.c */
	HydrogenState     hydrogen;     /* physics/hydrogen.c */
	RedistributeState redistribute; /* nlte/redistribute.c */
	ChemEquilState    chemequil;    /* physics/chemequil.c */
	WorkCounters      work;         /* runtime/work.c */

	/* --- What the program made for the core to make its file stores
		   with (rhAttachStores, store.h): the core never calls rh_io -- */

	RHStoreFactories factories;

	/* --- The program's writer of the analysis files of the background
		   (rhAttachAnalysisWriter, background.h, Q-78 a): the same --- */

	RHAnalysisWriter analysis;
} RHSolver;

/* --- How the run is carried out (Q-79 b), not what it computes: the
	   number of threads (N_THREADS, [run] threads). rhStateCreate makes it 1,
	   so a state that no reader set up is a serial one -- ---------- */

typedef struct {
	int Nthreads;
} RHRun;

typedef struct RHState {
	RHRun     run;
	RHModel  *model;
	RHAtmos  *atmos;
	RHSolver *solver;

	/* --- The physics tables (Q-74 a, tables.h): read by the program
		   before the model is built. Shared and reference counted (Q-85
		   a4): the state holds one reference, as does every model built
		   with them (rh->model->tables); freeRun drops it -- ------- */

	RHTables *tables;

	/* --- Not one of the three parts: the program's environment
		   (Q-68 leaves them here) --                  -------------- */

	ErrorState   error; /* runtime/error.c */
	StopHook     stop;  /* runtime/stop.c */
	ProgramStats stats;
	CommandLine  commandline;
	RHLogHook    logHook;   /* error.h: where Log writes when set (Q-87 a) */
	RHLoader     loader;    /* loader.h: where the readers get the bytes of a named input (Q-146); zero: none, they fail with RH_E_STATE */
	RHReadHooks  readHooks; /* species.h: the readers of rh_io_write that rh_io_read calls (Q-87 c); zero in the API */
	Options     *options;   /* the keyword schema (model/options.c, Q-71); shared and reference counted (Q-85 a4) */

	/* --- The operations of the geometry (geometryops.h, Q-73): what the
		   core calls where it depends on the geometry. Set by
		   rhSelectGeometry (src/geometry/select.c, program side) from
		   model.topology before anything uses the geometry; the core
		   does not know the tables of the geometries -- -------- */

	const struct GeometryOps *ops;
} RHState;

/* --- The solver record of an atom or element of the model (Q-66) - */

static inline AtomState *atomState(RHState *rh, const Atom *atom)
{
#ifndef NDEBUG
	RH_ASSERT(rh, atom->index >= 0 && atom->index < rh->solver->species.Natom, "atomState",
			  "atom %s has no solver record (index %d of %d)", atom->ID, atom->index,
			  rh->solver->species.Natom);
#endif
	return &rh->solver->species.atoms[atom->index];
}

static inline TransitionState *lineState(RHState *rh, const AtomicLine *line)
{
#ifndef NDEBUG
	RH_ASSERT(rh, atomState(rh, line->atom)->line != NULL, "lineState",
			  "the lines of atom %s have no solver records yet", line->atom->ID);
#endif
	return &atomState(rh, line->atom)->line[line - line->atom->line];
}

static inline TransitionState *continuumState(RHState *rh, const AtomicContinuum *continuum)
{
#ifndef NDEBUG
	RH_ASSERT(rh, atomState(rh, continuum->atom)->continuum != NULL, "continuumState",
			  "the continua of atom %s have no solver records yet", continuum->atom->ID);
#endif
	return &atomState(rh, continuum->atom)->continuum[continuum - continuum->atom->continuum];
}

static inline MoleculeState *moleculeState(RHState *rh, const Molecule *molecule)
{
#ifndef NDEBUG
	RH_ASSERT(rh, molecule->index >= 0 && molecule->index < rh->solver->species.Nmolecule,
			  "moleculeState", "molecule %s has no solver record (index %d of %d)",
			  molecule->ID, molecule->index, rh->solver->species.Nmolecule);
#endif
	return &rh->solver->species.molecules[molecule->index];
}

static inline MolLineState *molLineState(RHState *rh, const MolecularLine *mrt)
{
#ifndef NDEBUG
	RH_ASSERT(rh, moleculeState(rh, mrt->molecule)->line != NULL, "molLineState",
			  "the lines of molecule %s have no solver records yet", mrt->molecule->ID);
#endif
	return &moleculeState(rh, mrt->molecule)->line[mrt - mrt->molecule->mrt];
}

static inline ElementState *elementState(RHState *rh, const Element *element)
{
#ifndef NDEBUG
	RH_ASSERT(rh, element->index >= 0 && element->index < rh->solver->species.Nelem, "elementState",
			  "element %s has no solver record (index %d of %d)", element->ID,
			  element->index, rh->solver->species.Nelem);
#endif
	return &rh->solver->species.elements[element->index];
}

/* --- The Stokes mode the solve uses: the configured STOKES_MODE (the
	   solver's copy of it, optionsApply, which ray mode may raise), or
	   FULL_STOKES after adjustStokesMode switched to it for the final
	   formal solution. The configuration is not written (Q-67) -- -- */

static inline enum StokesMode stokesMode(const RHState *rh)
{
	return (rh->solver->radiation.stokesFull) ? FULL_STOKES : rh->solver->StokesMode;
}

/* --- The incoming directions of the angle-dependent PRD integral (N-78):
	   the solver's prd_in where it has one, else the model's rays, which
	   are borrowed (valid while the model's rays are not replaced) -- - */

static inline PRDQuadrature prdIncoming(const RHState *rh)
{
	PRDQuadrature q;

	if (rh->solver->radiation.prd_in.N > 0) return rh->solver->radiation.prd_in;
	q.N     = rh->model->rays.Nrays;
	q.mux   = rh->model->rays.mux;
	q.muy   = rh->model->rays.muy;
	q.muz   = rh->model->rays.muz;
	q.wmu   = rh->model->rays.wmu;
	q.owned = FALSE;
	return q;
}

/* --- The making of a state (Q-85): rhStateCreate allocates the state
	   and its parts and gives every field its initial value: the
	   topology of the program, the addresses of its grid and geometry
	   (NULL in the tools), one thread, and the initial values of the
	   modules (<MODULE>_STATE_INIT, and the mutexes, which are made
	   by pthread_mutex_init). The state is returned through out; the
	   allocations are small (structs) and abort on out-of-memory, so
	   the status is RH_OK (the same holds for rhStateCreateOn).
	   rhStateDestroy is the free path of a run (freeRun, below), then
	   the mutexes and the blocks; it is NULL-safe. The geometry and
	   the grid are the program's: it frees them before freeRun --  */

RH_NODISCARD rh_status rhStateCreate(enum Topology topology, void *grid, void *geometry, RHState **out);
void                   rhStateDestroy(RHState *rh);

/* --- Sharing (Q-85 a4). The options, the tables and the model are
	   shared by reference count: a state holds one reference on each
	   (rhStateCreate makes them with one), the model holds one on its
	   options and one on its tables.
	   rhStateCreateOn makes a state on a model that already exists, built
	   by another state: it takes a reference on the model and, through
	   it, on its options and tables, and makes its own atmosphere and
	   solver (the caller sets its grid and geometry pointers, as for a
	   state of rhStateCreate(topology, NULL, NULL), and calls
	   optionsApplyState). Its own derived values are those of the
	   options; the model is read-only (Q-85 a3), so the states of one
	   model need no coordination, but they must not edit the options or
	   the tables they share (no readInput, no rhReadTables, no change of
	   rh->options->input) unless the state has copies of its own
	   (optionsCopy into an options block the state alone holds, which
	   cannot be the model's: the model's options are what it was built
	   with).
	   modelRetain adds a reference and returns the model. modelRelease
	   drops the reference rh holds on rh->model and sets rh->model to
	   NULL; the last reference frees the model (freeModel) and drops
	   its references on the options and the tables. freeRun calls it
	   after freeSolver and freeAtmosphere (a state's records are the
	   state's). rhStateUseTables makes a state that has not read its
	   tables (and has no model built yet) use those of another: it
	   drops its own and retains the other's, for the state and its model.
   rhStateOwnOptions gives a state a copy of its options that nobody else
   holds (the model keeps the options it was built with): a state that
   changes its options (another atmosphere file for the next solve) does
   it on its copy, never on shared options.
	   The counts of the options, the tables and the model are atomic
	   (Q-88).
	   rhStateCreateOnRays (Q-118) makes a state on a clone of the model
	   with a ray set of its own (Nrays directions, copied; wmu may be
	   NULL for 1): the clone shares everything of the parent (references
	   on the parent, the options and the tables) and owns only its Rays.
	   The state holds the clone's one reference, so destroying the state
	   frees the clone's rays and drops the references. Like rhStateCreateOn
	   the caller sets the grid and geometry pointers and calls
	   optionsApplyState; the geometry's rays are the clone's. The arrays of
	   the rays are model-sized: a failure to allocate them gives
	   RH_E_NOMEM with *out NULL and no message (there is no state to hold
	   it: the caller reports). rhStateOwnOptions: RH_E_NOMEM (recorded
	   in rh) leaves the state its old options -- ----- */

RH_NODISCARD rh_status rhStateCreateOn(RHModel *model, RHState **out);
RH_NODISCARD rh_status rhStateCreateOnRays(RHModel *parent, int Nrays, const double *mux, const double *muy, const double *muz,
										   const double *wmu, RHState **out);
RHModel               *modelRetain(RHModel *model);
void                   modelRelease(RHState *rh);
void                   rhStateUseTables(RHState *rh, RHTables *tables);
RH_NODISCARD rh_status rhStateOwnOptions(RHState *rh);

/* --- The free path of a run (model/freerun.c, Q-68): the solver,
	   the atmosphere and the model in that order (a model outlives
	   its solvers), then the physics tables (rh->tables, Q-74). The
	   geometry and the grid are the program's (freeGeometry and
	   freeGrid of each geometry, in that order) -- */

/* freeSolver frees what RHSolver owns, freeAtmosphere what RHAtmos
   owns, freeModel what RHModel owns (a clone's rays only). The per-atom, per-molecule and
   per-element solver records (Q-66) and the arrays of the atoms for the
   atmosphere (the model's atoms refer to them) are the state's:
   solverSetup and atmosArrays make them (Q-85 a4), freeSolver frees
   them, with the model's atoms in place: freeSolver comes before
   freeModel (freeRun, modelRelease). freeModel frees the rays
   (initRays), which freeGeometry counts the stencils by: a program
   calls freeGeometry and freeGrid before freeRun */
void freeSolver(RHState *rh);
void freeAtmosphere(RHState *rh);
void freeModel(RHState *rh);
void freeRun(RHState *rh);

/* freeRun: freeSolver, freeAtmosphere, then drops the state's references
   on the model (the last holder frees it, freeModel), the tables and the
   options (the last holder frees them, optionsRelease, tablesRelease); the
   state holds none afterwards (rh->model, rh->tables and rh->options are
   NULL) and a second call finds nothing to free. rhStateDestroy then
   frees the state's own blocks */

/* --- Checksums of the options and of the model (model/readonlysum.c,
	   Q-85 a3): equal before and after a solve, since nothing writes
	   them then (program.h: rhReadOnlyReport prints them) -- --------- */

uint64_t rhOptionsChecksum(const RHState *rh);
uint64_t rhModelChecksum(const RHState *rh);
void     freeTables(void); /* what is left per process: the Jgas buffer of the calling thread */

#endif /* RH_STATE_H */

/* ------- end ---------------------------- state.h ----------------- */
