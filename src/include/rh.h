/* ------- file: -------------------------- rh.h --------------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Feb 22 17:06:40 2024 --

	   --------------------------                      ----------RH-- */

/* --- General include file for Rybicki & Hummer family of radiative
	   transfer codes. --                              -------------- */

/* --- Include stdio.h here because it defines NULL
	 - bool_t and TRUE/FALSE come from rhtypes.h (Q-9)
	   --                                              -------------- */

#ifndef RH_CORE_RH_H
#define RH_CORE_RH_H

#include <stdatomic.h>
#include <stdio.h>

#include <rh/rh.h>

#include "alloc.h"
#include "rhtypes.h"

/* --- The state of a run (state.h); a parameter of most functions
	   (Q-49) --                                       -------------- */

typedef struct RHState RHState;

/* --- The populations of an earlier run (the file of OLD_POPULATIONS),
	   read by the program (rhReadPopsRestart, rh_io) into the solver's
	   record of the atom or molecule (Q-85 a3); the core copies them
	   where it read the file before (Q-77). Header as in the file; n is Nlevel x Nspace
	   doubles, contiguous. Freed by freePopsRestart --  ------------ */

typedef struct RHPopsRestart {
	char   *atmosID;
	int     Nlevel, Nspace;
	double *n;
} RHPopsRestart;

/* --- The status of a function that can fail (Q-51; the codes and how
	   to use them: error.h), RH_NODISCARD, and the stop types of
	   rh_stop_poll are public: include/rh/rh.h (Q-87 b) -- --------- */

typedef struct {
	const atomic_int *request; /* the env's atomic stop request (Q-88), read before the poll; NULL: none */
	rh_stop_poll      poll;    /* NULL: never stop */
	void             *data;    /* passed to poll */
	bool_t            armed;   /* the running solver can go back to its last
								  completed iterate: in-sweep and between-G
								  points are polled */

	/* --- Why the poll asked to stop: set by the poll when it answers a
		   stop request (a string that outlives the run: "STOP_RH",
		   "SIGTERM"), named in the message of the solver that stopped.
		   NULL: not named -- ---------------------------------------- */

	const char *reason;
	bool_t      quiet;      /* the poll gives no warning of its own (the program asks between rays) */
	bool_t      checkpoint; /* the stop at this boundary is the program's periodic checkpoint (Q-113): the solver
							   notes it without the warning and the exit flag, and the program continues the solve */
	char reasonText[96];    /* StopReasonText: " (reason)" */
} StopHook;

/* --- SPHERICAL_SYMMETRIC is no longer a geometry (rhsphere was
	   retired in Q-43); it keeps its value because geometry.out
	   stores the topology as a number (python/rhanalyze) -- */

enum Topology { ONE_D_PLANE,
				TWO_D_PLANE,
				SPHERICAL_SYMMETRIC,
				THREE_D_PLANE };
enum FeautrierOrder { STANDARD,
					  FEAUTRIER_HERMITE };
enum Interpolation { LINEAR,
					 SPLINE,
					 EXP_SPLINE };
enum solution { UNKNOWN = -1,
				LTE_POPULATIONS,
				ZERO_RADIATION,
				OLD_POPULATIONS,
				NEW_J,
				OLD_J };
enum StokesMode { NO_STOKES,
				  FIELD_FREE,
				  FULL_STOKES };
enum PRDangle { PRD_ANGLE_AVER = 0,
				PRD_ANGLE_APPROX,
				PRD_ANGLE_DEP };

#define MAX_LINE_SIZE      512
#define MAX_MESSAGE_LENGTH 512
#define MAX_KEYWORD_SIZE   32

#define LG10 2.30258509299404568402

#ifndef MAX
#define MAX(x, y) (((x) > (y) ? (x) : (y)))
#endif
#ifndef MIN
#define MIN(x, y) (((x) < (y) ? (x) : (y)))
#endif

#define SWAPPOINTER(a, b) \
	{                     \
		void *tmp;        \
		tmp = a;          \
		a   = b;          \
		b   = tmp;        \
	}
#define SWAPDOUBLE(a, b) \
	{                    \
		double tmp;      \
		tmp = a;         \
		a   = b;         \
		b   = tmp;       \
	}

#define SQ(x)    ((x) * (x))
#define CUBE(x)  ((x) * (x) * (x))
#define POW10(x) exp(LG10 *(x))

/* Periodic wrap of a grid index into [0, N). Adds or subtracts N in a loop
   instead of dividing: the offsets can lie several periods away (so a single
   conditional is not enough), the loop is exact for any n. Same result as the
   former MODULO macro (P-3, P-20). */
static inline int wrapIndex(int n, int N)
{
	while (n < 0) n += N;
	while (n >= N) n -= N;
	return n;
}

#define FLUX_DOT_OUT "flux.out"
#define J20_DOT_OUT  "J20.out"

#define PERMISSIONS 0666

/* --- Function prototypes --                          -------------- */

RH_NODISCARD rh_status checkNread(RHState *rh, int Nread, int Nrequired,
								  const char *routineName, int checkPoint);
void                   SetStopPoll(RHState *rh, rh_stop_poll poll, void *data);
void                   SetStopRequest(RHState *rh, const atomic_int *request);
bool_t                 StopAtBoundary(RHState *rh);
const char            *StopReasonText(RHState *rh);
RH_NODISCARD rh_status StopPoll(RHState *rh, rh_stop_point where, const char *routineName);
char                 **getWords(char *label, char *separator, int *count);

/* --- Matrix manipulation --                          -------------- */

char   **matrix_char(RHState *rh, int Nrow, int Ncol);
int    **matrix_int(RHState *rh, int Nrow, int Ncol);
double **matrix_double(RHState *rh, int Nrow, int Ncol);
float  **matrix_float(RHState *rh, int Nrow, int Ncol);

/* --- The matrices of a size that grows with the model: a failed
	   allocation returns RH_E_NOMEM, recorded with the calling routine
	   (__func__, as RH_MALLOC does) and the bytes, and leaves *matrix
	   NULL. Q-153: matrix_* above are for the small, fixed sizes. -- */

RH_NODISCARD rh_status allocMatrixDoubleAt(RHState *rh, const char *routineName, int Nrow, int Ncol, double ***matrix);
RH_NODISCARD rh_status allocMatrixIntAt(RHState *rh, const char *routineName, int Nrow, int Ncol, int ***matrix);
RH_NODISCARD rh_status allocMatrixFloatAt(RHState *rh, const char *routineName, int Nrow, int Ncol, float ***matrix);

#define allocMatrixDouble(rh, Nrow, Ncol, matrix) allocMatrixDoubleAt((rh), __func__, (Nrow), (Ncol), (matrix))
#define allocMatrixInt(rh, Nrow, Ncol, matrix)    allocMatrixIntAt((rh), __func__, (Nrow), (Ncol), (matrix))
#define allocMatrixFloat(rh, Nrow, Ncol, matrix)  allocMatrixFloatAt((rh), __func__, (Nrow), (Ncol), (matrix))

/* --- Problem-sized allocations that return RH_E_NOMEM (Q-103,
	   alloc.c). out is the address of the pointer (passed as void *);
	   the size is n x size bytes, checked for overflow; the failure is
	   recorded with the routine, what and the byte count. malloc and
	   calloc leave *out NULL; realloc leaves it as it was. The macros
	   take the pointer itself and use sizeof of what it points to. */

RH_NODISCARD rh_status allocOrNomem(RHState *rh, void *out, size_t n, size_t size, const char *routineName, const char *what);
RH_NODISCARD rh_status callocOrNomem(RHState *rh, void *out, size_t n, size_t size, const char *routineName, const char *what);
RH_NODISCARD rh_status reallocOrNomem(RHState *rh, void *out, size_t n, size_t size, const char *routineName, const char *what);

#define RH_MALLOC(rh, ptr, n)  allocOrNomem((rh), &(ptr), (size_t) (n), sizeof(*(ptr)), __func__, #ptr)
#define RH_CALLOC(rh, ptr, n)  callocOrNomem((rh), &(ptr), (size_t) (n), sizeof(*(ptr)), __func__, #ptr)
#define RH_REALLOC(rh, ptr, n) reallocOrNomem((rh), &(ptr), (size_t) (n), sizeof(*(ptr)), __func__, #ptr)
void                   freeMatrix(RHState *rh, void **Matrix);
void                   freeMatrixClear(RHState *rh, void ***matrix); /* NULL-safe, leaves NULL */
RH_NODISCARD rh_status SolveLinearEq(RHState *rh, int N, double **A, double *b,
									 bool_t improve);
RH_NODISCARD rh_status LUdecomp(RHState *rh, int N, double **A, int *index, double *d);
void                   LUbacksubst(int N, double **A, int *index, double *b);

/* --- Rate equations by GTH elimination (gth.c, N-31) -- ---------- */

enum GTHStatus { GTH_OK,
				 GTH_NEGATIVE,
				 GTH_NONFINITE,
				 GTH_REDUCIBLE,
				 GTH_NOMEM }; /* the work arrays could not be allocated; n untouched */

enum GTHStatus SolveGTH(int N, double **R, int root, double ntotal, double *n,
						int *i_bad, int *j_bad);

/* --- Interpolation routines --                       -------------- */

int qsascend(const void *v1, const void *v2);
int qsdescend(const void *v1, const void *v2);

void   Hunt(int n, const double *array, double value, int *iLower);
void   Locate(int n, const double *array, double value, int *theIndex);
double bilinear(int Ncol, int Nrow, const double *f, double x, double y);

void Linear(int Ntable, double *xtable, double *ytable,
			int N, double *x, double *y, bool_t hunt);

enum tau_unity_status { TAU_UNITY_OK,
						TAU_NOT_INCREASING,
						TAU_NOT_BRACKETED };

int                    heightAtUnityTau(int N, const double *tau_ref, const double *z, double *z1);
RH_NODISCARD rh_status zeroPointAtUnityTau(RHState *rh, const char *routineName,
										   const char *atmosID, int N, const double *tau_ref,
										   const double *z, double *z0);

/* --- Monotone piecewise cubic Hermite interpolation (pchip.c, N-32),
	   optionally in log x and log y. The table is copied; evaluation
	   keeps no state. -- --------------------------------------------- */

enum PchipScale { PCHIP_LINEAR = 0,
				  PCHIP_LOGX   = 1,
				  PCHIP_LOGY   = 2,
				  PCHIP_LOGLOG = 3 };

typedef struct {
	int     N;
	bool_t  logx, logy;
	double *x, *y, *d;
	double *ylin, *dlin; /* logy with a node <= 0 (N-49), else NULL */
} PchipTable;

RH_NODISCARD rh_status pchipTableInit(RHState *rh, PchipTable *pt, int N, const double *x,
									  const double *y, int scale);
void                   pchipTableEval(const PchipTable *pt, int N, const double *x, double *y);
void                   pchipTableFree(PchipTable *pt);

void   cc_kernel(double s, double *u);
double cubeconvol(int Nx, int Ny, double *f, double x, double y);

/* --- Special functions --                            -------------- */

RH_NODISCARD rh_status E1(RHState *rh, double x, double *e1);
RH_NODISCARD rh_status E2(RHState *rh, double x, double *e2);

void   GaussLeg(double x1, double x2, double *x, double *w, int n);
double Voigt(double a, double v, double *F);

void w2(double dtau, double *w);
void w3(double dtau, double *w);

void U3(double dtau, double *U);

#endif /* RH_CORE_RH_H */

/* ------- end ---------------------------- rh.h -------------------- */
