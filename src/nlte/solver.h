/* ------- file: -------------------------- solver.h ----------------

	   The map G of docs/SOLVER.md (S-2) and the solvers built on it.

	   --------------------------                      ----------RH-- */

#ifndef RH_SOLVER_H
#define RH_SOLVER_H

#include "inputs.h" /* enum solver_variables; needs rh.h first */
#include "anderson.h"
#include "newton.h"

/* --- State vector x (populations, molecular populations, PRD rho, J)
	   and the map G, see solver.c --                 -------------- */

RH_NODISCARD rh_status stateInit(RHState *rh, long *Nstate); /* Nstate (may be NULL): the length of x */
void                   stateGather(RHState *rh, double *x);
void                   stateScatter(RHState *rh, const double *x);
int                    stateNblocks(RHState *rh);
const char            *stateBlockName(RHState *rh, int n);
long                   stateBlockSize(RHState *rh, int n);
RH_NODISCARD rh_status G_eval(RHState *rh, const double *x_in, double *x_out, bool_t *valid);
long                   G_count(RHState *rh);

/* --- The state of the solver between calls, its part of RHState
	   (rh->solver->outer, Q-46, Q-68) --                          -------------- */

/* --- One block of the state vector: a contiguous array of RH -- --- */

enum BlockKind { BLOCK_ATOM,
				 BLOCK_MOLECULE,
				 BLOCK_RHO,
				 BLOCK_J,
				 BLOCK_J20,
				 BLOCK_NE };

typedef struct {
	char           name[MAX_MESSAGE_LENGTH];
	double        *data;
	long           N;
	enum BlockKind kind;
	void          *owner; /* the Atom or Molecule of a population or rho block */
} StateBlock;

/* --- How the last Iterate ended (Q-87 a), written by the four outer
	   solvers (solveInfoSet, solveInfoEnd) and read by the caller after
	   rhSolve: the outcome (CONVERGED: the change measure fell below
	   ITER_LIMIT; LIMIT: N_MAX_ITER, or a zero N_MAX_ITER, was reached;
	   STOPPED: the caller's stop request, at an iteration boundary or
	   RH_E_STOPPED inside an iteration; FAILED: any other error status;
	   NOT_RUN: Iterate has not been called), converged (the outcome is
	   CONVERGED), niter (the iterations completed: the one that
	   converged, else the last complete one; NEWTON_KRYLOV: the base
	   point of the last measurement; after a failure: the last
	   iteration that measured a change, the one lastChange is of;
	   ANDERSON: the solver's own iteration counter, which counts
	   a rejected trial point as an iteration, as its log does),
	   lastChange (the change measure
	   of the last iteration that measured one: the largest relative
	   change of the populations, dpopsmax, in every solver; 0 before
	   the first), and seconds (the wall time of Iterate, also when it
	   fails). Reset by rhSetAtmos, rhInit (when they start) and Iterate -- */

enum SolveOutcome { SOLVE_NOT_RUN,
					SOLVE_CONVERGED,
					SOLVE_LIMIT,
					SOLVE_STOPPED,
					SOLVE_FAILED };

typedef struct {
	bool_t            converged;
	int               niter;
	double            lastChange;
	double            seconds;
	enum SolveOutcome outcome;
} SolveInfo;

void solveInfoSet(RHState *rh, enum SolveOutcome outcome, int niter, double lastChange);
void solveInfoEnd(RHState *rh, rh_status status, int niter, double lastChange);

#define RES_HIST_MAX 11 /* residuals kept for the contraction estimate (N-3) */

/* --- The stopping test of the Anderson and Newton-Krylov solvers
	   (ERROR_LIMIT, solver.c errorTest*): it carries its target from one
	   iteration to the next, so it is part of the iteration state -- */

typedef struct {
	double limit;    /* ERROR_LIMIT, 0: off */
	double target;   /* residual at which the next estimate is made */
	double residual; /* r and the estimate of the last one, -1: none */
	double estimate;
	int    Nestimate;
	long   Geval;
} ErrorTest;

/* --- What G reads that is not in x, as it was at the last iteration
	   boundary (Q-111): the background-scattering memory of
	   rh->solver->bgscatter (per wavelength), the G count and the error
	   test. A stop now (RH_STOP_NOW) drops an evaluation that has
	   updated them part way; a continuation takes them back from here.
	   Nothing reads it yet in this layer -- ------------------------ */

/* --- The scalars of the loops that the iteration changes before the
	   next boundary (and so that a stop now must take back) -- ----- */

typedef struct {
	long Ndamped, Nguardplain, Ncarried, Ncarried_ok, Nbadtrial;
} AndersonCounters;

typedef struct {
	bool_t headDone; /* the loop is past the error test of this base point */
	long   Neval, Nbase, Nkrylov, Nline, Nplain, Nguard, Nsteps, Nlost, Nrestore;
	long   Ninvalid, NbadProbe; /* of the Jacobian probes */
	double rnorm_prev, eta;
} NewtonScalars;

typedef struct {
	bool_t           taken;
	int              phase; /* NEWTON_KRYLOV: 0 before the error test of the base point, 1 after it */
	long             Gcount;
	ErrorTest        et;
	int              Nspect;    /* length of the arrays, 0: the memory is not there */
	bool_t           hasLinear; /* the memory has the linear flags (S_BEZIER3 fallback) */
	unsigned char   *pending, *linear;
	float           *kappa;
	long             Nlinear;
	int              niter, measured;
	double           dpopsmax, lastChange;
	AndersonCounters ac;
	NewtonScalars    ns;
} IterSnapshot;

/* --- The iteration state of the three solvers of G (Q-111): what the
	   loop of iterateAnderson, iterateNewton or iterateFixedPoint
	   carries from one iteration to the next, kept in the solver (the
	   locals of the functions were this) so that a solve that stopped can
	   go on. Each solver has one loop: its prologue either makes the state
	   for a fresh solve, or, if `active`, finds the state of a solve that
	   stopped and continues it. A solve that ends (converged, limit,
	   failed) frees it; one that stops (a boundary, or RH_E_STOPPED)
	   keeps it. The scratch vectors are kept with it, as they are
	   allocated once -- ---------------------------------------------- */

typedef struct {
	double          *gx, *gacc, *u, *gu, *un, *w, *gamma;
	unsigned char   *valid, *validg;
	AndersonSolve   *info;
	Anderson        *a;        /* the ring of pairs, its counters and the trial flag */
	bool_t           haveGacc; /* gacc is G of an accepted point: false before the first one (gacc is not written) */
	AndersonCounters c;
} AndersonIter;

typedef struct {
	double        *gx, *u, *gu, *r, *d, *xt, *gt, *ut, *gut, *rt, *w;
	unsigned char *valid, *validg, *validt, *validgt;
	Gmres         *gm;
	NewtonScalars  s;
} NewtonIter;

typedef struct {
	bool_t       active; /* holds the state of a solve that stopped: the next solve of the same solver continues it */
	int          kind;   /* enum solver_type of the solver it belongs to */
	int          niter;  /* the iteration (Newton: the base point) the loop is at */
	int          measured;
	double       dpopsmax, lastChange;
	double      *x; /* the point to evaluate next (Newton: the base point) */
	ErrorTest    et;
	IterSnapshot snap;
	AndersonIter anderson;
	NewtonIter   newton;
} SolverIter;

typedef struct {
	StateBlock *blocks; /* the blocks of x, rebuilt by stateInit */
	int         Nblocks;
	long        Nstate;     /* length of x */
	long       *blockStart; /* Nblocks + 1 offsets of the blocks into x */
	long        Gcount;     /* G evaluations */
	double      rLast;      /* the change measure (dpopsmax) of the latest iteration, compared with ITER_LIMIT; with rValid, read by
								refreshProfiles to decide whether PRD weights are rebuilt (F-31) */
	bool_t rValid;          /* rLast is of a completed iteration of this solve: false at its start and at the end-of-solve refresh */
	int    prdStage;        /* enum PrdStage: PRD_STAGE_AVERAGED while angle-dependent PRD still runs angle-averaged (F-33); FULL otherwise, also outside Iterate */
	int    prdFullFrom;     /* the iteration the angle-dependent PRD began at: 1 from the start, 0 not an angle-dependent PRD run (F-33) */
	int    prdStageIters;   /* iterations measured in the current PRD stage (F-33) */
	double neChange, chemChange;
	double resHist[RES_HIST_MAX]; /* residuals of FIXED_POINT (N-3) */
	int    NresHist;

	/* --- Variables u of the solvers (setupVariables) -- ---------- */

	int                  *packBlock;  /* block of each packed block */
	int                  *carryBlock; /* the other blocks: carried */
	int                   Ncarry;
	long                 *packStart; /* Npack + 1 offsets into u */
	int                   Npack;
	long                  Npacked;  /* length of u */
	long                  offJ;     /* offset of J in x */
	double               *varScale; /* RELATIVE: fixed scale per entry of u */
	enum solver_variables varKind;

	SolveInfo info; /* how the last Iterate ended (above) */

	SolverIter iter; /* the iteration state of the G solvers (above) */
} SolverState;

#define SOLVER_STATE_INIT {.offJ = -1, .varKind = VARIABLES_LOG}

/* --- Angle-dependent PRD that starts angle-averaged and switches to the angle-dependent treatment near convergence
	   (F-33, prdstage.c; prd.angle_switch). The stage is FULL (angle-dependent, the configured treatment) except
	   during a fresh Iterate that was staged. prdSwitchDecision, prdStageWanted and prdMayStop are pure -- */

enum PrdStage { PRD_STAGE_FULL = 0,
				PRD_STAGE_AVERAGED };
enum PrdSwitch { PRD_SWITCH_NONE = 0,
				 PRD_SWITCH_RESIDUAL,      /* r < X ITER_LIMIT */
				 PRD_SWITCH_FORCED_ITERS,  /* the averaged stage lasted PRD_STAGE_MAX_ITERS iterations */
				 PRD_SWITCH_FORCED_ROOM }; /* fewer than PRD_STAGE_ROOM iterations left */

#define PRD_STAGE_MAX_ITERS 30 /* iterations of the averaged stage at most */
#define PRD_STAGE_ROOM      10 /* iterations the angle-dependent stage needs at least */
#define PRD_STAGE_MIN_FULL  3  /* iterations of the angle-dependent stage before the run may be declared converged */

bool_t                 prdStageWanted(bool_t full, double X, bool_t xrd, bool_t oldJ);
int                    prdSwitchDecision(double r, bool_t rValid, double X, double iterLimit, int stageIters, int itersLeft);
bool_t                 prdMayStop(int stage, int fullFrom, int stageIters);
bool_t                 prdAngleNow(RHState *rh);
void                   prdStageBegin(RHState *rh, bool_t resume);
RH_NODISCARD rh_status prdStageEnd(RHState *rh, rh_status status);
void                   prdStageMeasured(RHState *rh, double r);
bool_t                 prdStageCheck(RHState *rh, int niter, int itersLeft, double iterLimit);
RH_NODISCARD rh_status prdFillRho(RHState *rh, double *x);
RH_NODISCARD rh_status ngHistoriesRestart(RHState *rh);

RH_NODISCARD rh_status iterateFixedPoint(RHState *rh, int NmaxIter, double iterLimit);
RH_NODISCARD rh_status iterateAnderson(RHState *rh, int NmaxIter, double iterLimit);
RH_NODISCARD rh_status iterateNewton(RHState *rh, int NmaxIter, double iterLimit);
void                   solverIterRelease(RHState *rh);
RH_NODISCARD rh_status solverIterPrepare(RHState *rh);  /* the state of a fresh solve, for the solver of the options, not active (checkpoint.c fills it) */
void                   solverIterSnapshot(RHState *rh); /* snapshotTake after a restore */
extern int             solverNoRollback;                /* a test switch (tests/unit/test_solver_resume.c): a stop now leaves the half-updated state (the negative control of the snapshot) */

/* --- The rate matrices of the active atoms and molecules live for the
	   length of a solve (Iterate, all four solvers; the gcheck driver
	   evaluates G without Iterate) -- ---------------------------- */

RH_NODISCARD rh_status solverGammaAlloc(RHState *rh);
void                   solverGammaFree(RHState *rh);

/* --- Acceptance checks of G (gchecks.c), run by the gcheck programs */

typedef struct GCheckOptions {
	int    Nsteps, lag, Necn;
	double hEcnoise, fdmax;
	bool_t fd;
	char  *perturb;
} GCheckOptions;

RH_NODISCARD rh_status gcheckRun(RHState *rh, const GCheckOptions *opt);

#endif /* RH_SOLVER_H */

/* ------- end ---------------------------- solver.h ---------------- */
