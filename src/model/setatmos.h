/* ------- file: -------------------------- setatmos.h --------------

	   The four steps of a run, as core functions (Q-86, phase 6 step b
	   of the library track, docs/LIBRARY.md 3.3; in the core, librh,
	   since Q-87 a): set the atmosphere, make the starting state,
	   solve, synthesize. run.c, the test drivers (twosolves) and, later,
	   the public API (Q-87 b) and the column mode (Q-89) call them: the
	   recipe was a sequence of calls in each program before.

	   rhSetAtmos    the atmosphere (1-D, from a descriptor), and everything
					 that depends on it: a copy of the descriptor (the
					 caller's is never written) built into rh->atmos and
					 the grid, the field angles, the arrays of the
					 species, the boundary radiation, the background, the
					 depth scales that need it, the line profiles. A
					 failed call leaves the state without an atmosphere
					 (RH_E_STATE from the next steps until one is set)
	   rhSetAtmosFinish
					 the same for an atmosphere that the caller has built
					 already (2-D and 3-D, whose readers are the program's:
					 atmosinput.h): the steps from the arrays of the species
					 on, with the boundary radiation from the caller's hook
	   rhInit        the starting solution: COLD, as a program starts
					 (initSolution and initScatter), or WARM, the
					 populations of the last solve as departure
					 coefficients on the LTE populations of this
					 atmosphere, and its J. The atmosphere may have
					 another number of depth points or other depth
					 points than the solve that was kept (Q-173): b, the
					 PRD rho and J are then moved onto its column mass
					 (log10 column mass, PCHIP, end values outside the
					 range; warmresample.c); on the same grid (same
					 number of points, bit-equal column mass) they are
					 used as they are. Column masses that are not finite,
					 above 0 and strictly increasing refuse the call
					 (RH_E_DATA) and leave the state as it was; there is
					 no cold fallback in the library
	   rhSolve       the iteration (Iterate)
	   rhSynthesize  the final formal solutions; with the hydrostatic
					 equilibrium, the depth scale back to the column
					 mass at the end

	   The geometry is that of rh->solver->gprog (rhSelectGeometry): the
	   core stores it and calls through it, and no function here takes
	   it as an argument. Nothing here opens a file: what a program reads
	   (the atmosphere, the boundary radiation, the restarts, the NON_ICE
	   file) it reads before and passes in, or in a hook of the
	   RHSetAtmosParams.

	   The descriptor is the parser's output (atmosio.h, the units of the
	   file). The model is built before the atmosphere (the model's grid
	   flags come from the descriptor, rhSetModelGridFlags, or from the
	   caller, rhSetGridFlags), which is the order of run.c since Q-86.

	   --------------------------                      ----------RH-- */

#ifndef RH_SETATMOS_H
#define RH_SETATMOS_H

#include "rh.h"
#include "atmosio.h"

/* --- The 1-D atmosphere as the parser gives it: the columns in the
	   units of the file, the magnetic field if there is one, and the
	   irradiation at the top, Itop[NspectItop][NraysItop], if the
	   boundary is irradiated (NULL: not). The caller owns every array;
	   rhSetAtmos copies them -- ---------------------------------- */

typedef struct RHAtmosInput {
	Atmos1DData atmos;
	FieldData   field;
	double    **Itop;
	int         NspectItop, NraysItop;
} RHAtmosInput;

/* --- The grid flags of the model (moving, polarized) from the parsed
	   atmosphere, before the model is built: whether its wavelength grid
	   has room for velocities and for a magnetic field. A model that
	   has them already is left as it is: rhSetAtmos checks the atmosphere
	   against them -- ------------------------------------------------ */

void rhSetModelGridFlags(RHState *rh, const RHAtmosInput *in);

/* --- The same from the caller's statement of what its atmospheres
	   are: moving (a velocity above the threshold of the model),
	   polarized (a magnetic field). rhSetModelGridFlags is this with the
	   two derived from a descriptor -- ------------------------------ */

void rhSetGridFlags(RHState *rh, bool_t moving, bool_t polarized);

/* --- The parameters of the set. beforeArrays, if not NULL, is called
	   once the atmosphere is built, before the arrays of the species are
	   made (the populations of an earlier run that the program attaches
	   to the solver, rhReadStatePopsRestart: what they are checked
	   against is the atmosphere). afterBuild, if not NULL, is called
	   right after the atmosphere is built, before the background is made
	   and before its field angles (n_e and n_Htot that a hook sets are
	   the background's; Q-118) (1-D
	   only: a program's NON_ICE file decoded for the new atmosphere,
	   parseNonIce; 2-D and 3-D read it with their atmosphere); a client
	   without such a file passes NULL. analyze: the background writes its
	   analysis files. keepForWarm: keep the departure coefficients
	   b = n/n* of the solve that this call replaces, for
	   rhInit(RH_INIT_WARM): Natom_active x Nlevel x Nspace doubles per
	   active atom (and Nv x Nspace per active molecule), made only when
	   asked. b is from the last completed solve (rhSolve succeeded since
	   the last rhInit): keepForWarm with such a solve captures and
	   replaces any older b; keepForWarm without one (a retry after a
	   failed set, or a solve that did not complete) keeps the b that
	   exists; a call without keepForWarm always releases it. keepForWarm
	   is for 1-D (rhSetAtmos); rhSetAtmosFinish refuses it (RH_E_INPUT) -- */

typedef rh_status (*RHSetAtmosHook)(RHState *rh, void *user);

typedef struct RHSetAtmosParams {
	bool_t         analyze;
	bool_t         keepForWarm;
	RHSetAtmosHook beforeArrays;
	RHSetAtmosHook afterBuild;
	void          *user; /* the second argument of both hooks (Q-118): what they reach besides the state, e.g. the
							main state that a ray state is built from (rhRayAfterBuild, raystate.h) */
} RHSetAtmosParams;

/* --- rhSetAtmos: a 1-D atmosphere from its descriptor; in is not NULL -- */

RH_NODISCARD rh_status rhSetAtmos(RHState *rh, const RHAtmosInput *in, const RHSetAtmosParams *params);

/* --- rhSetAtmosFinish: the atmosphere (2-D or 3-D) was read and built
	   by the caller (rhReadAtmosphere, Bproject and fill_mesh), and the
	   rest is done. The boundary radiation is the caller's: boundary is
	   called, once the arrays of the species are made, to read what the
	   atmosphere's stream holds and give it to the grid
	   (GeometryProgram.assign_boundary), with the data pointer -- --- */

typedef rh_status (*RHBoundaryHook)(RHState *rh, void *data);

RH_NODISCARD rh_status rhSetAtmosFinish(RHState *rh, const RHSetAtmosParams *params, RHBoundaryHook boundary, void *data);

/* RH_INIT_RESTORE (Q-112): the start of a solver that takes its state from a
   checkpoint (rhSolverRestore, checkpoint.c): what a cold start does, without the
   scatter iterations that would rewrite J (the checkpoint has it) */

enum RHInitMode { RH_INIT_COLD,
				  RH_INIT_WARM,
				  RH_INIT_RESTORE };

RH_NODISCARD rh_status rhInit(RHState *rh, enum RHInitMode mode);

typedef struct RHSolveParams {
	int    NmaxIter;
	double iterLimit;
} RHSolveParams;

RH_NODISCARD rh_status rhSolve(RHState *rh, const RHSolveParams *params);
RH_NODISCARD rh_status rhSolveContinue(RHState *rh, const RHSolveParams *params); /* a solve that stopped (Q-111), internal */

/* --- stokes_full: switch to the full Stokes equations for the final
	   solutions if the atmosphere has a field (adjustStokesMode); the
	   programs do -- --------------------------------------------- */

typedef struct RHSynthRequest {
	bool_t stokes_full;
} RHSynthRequest;

RH_NODISCARD rh_status rhSynthesize(RHState *rh, const RHSynthRequest *req);

#endif /* RH_SETATMOS_H */

/* ------- end ---------------------------- setatmos.h -------------- */
