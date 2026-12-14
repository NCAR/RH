/* ------- file: -------------------------- solver.h ----------------

	   The map G of docs/SOLVER.md (S-2) and the solvers built on it.

	   --------------------------                      ----------RH-- */

#ifndef __SOLVER_H__
#define __SOLVER_H__

#include "inputs.h" /* enum solver_variables; needs rh.h first */

/* --- State vector x (populations, molecular populations, PRD rho, J)
	   and the map G, see solver.c --                 -------------- */

long                   stateInit(RHState *rh);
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

typedef struct {
	StateBlock *blocks; /* the blocks of x, rebuilt by stateInit */
	int         Nblocks;
	long        Nstate;     /* length of x */
	long       *blockStart; /* Nblocks + 1 offsets of the blocks into x */
	long        Gcount;     /* G evaluations */
	double      neChange, chemChange;
	double      resHist[RES_HIST_MAX]; /* residuals of FIXED_POINT (N-3) */
	int         NresHist;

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
} SolverState;

#define SOLVER_STATE_INIT {.offJ = -1, .varKind = VARIABLES_LOG}

RH_NODISCARD rh_status iterateFixedPoint(RHState *rh, int NmaxIter, double iterLimit);
RH_NODISCARD rh_status iterateAnderson(RHState *rh, int NmaxIter, double iterLimit);
RH_NODISCARD rh_status iterateNewton(RHState *rh, int NmaxIter, double iterLimit);

/* --- Acceptance checks of G (gchecks.c), run by the gcheck programs */

typedef struct GCheckOptions {
	int    Nsteps, lag, Necn;
	double hEcnoise, fdmax;
	bool_t fd;
	char  *perturb;
} GCheckOptions;

RH_NODISCARD rh_status gcheckRun(RHState *rh, const GCheckOptions *opt);

#endif /* !__SOLVER_H__ */

/* ------- end ---------------------------- solver.h ---------------- */
