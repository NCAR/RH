/* ------- file: -------------------------- setatmos.h --------------

	   The four steps of a run, as core functions (Q-86, phase 6 step b
	   of the library track, docs/LIBRARY.md 3.3): set the atmosphere,
	   make the starting state, solve, synthesize. run.c, the test
	   driver twosolves and, later, the public API (Q-87) and the
	   column mode (Q-89) call them: the recipe was a sequence of
	   calls in each program before.

	   rhSetAtmos    the atmosphere, and everything that depends on it:
					 a copy of the descriptor (the caller's is never
					 written) built into rh->atmos and the grid, the
					 field angles, the arrays of the species, the
					 boundary radiation, the background, the depth
					 scales that need it, the line profiles. A failed
					 call leaves the state without an atmosphere
					 (RH_E_STATE from the next steps until one is set)
	   rhInit        the starting solution: COLD, as a program starts
					 (initSolution and initScatter), or WARM, the
					 populations of the last solve as departure
					 coefficients on the LTE populations of this
					 atmosphere, and its J
	   rhSolve       the iteration (Iterate)
	   rhSynthesize  the final formal solutions; with the hydrostatic
					 equilibrium, the depth scale back to the column
					 mass at the end

	   Not the public API: no argument checks beyond the state
	   (Q-87), no opaque handles, the descriptor is the parser's
	   output (atmosio.h, the units of the file). The model is built
	   before the atmosphere (the model's grid flags come from the
	   parsed descriptor, rhSetModelGridFlags), which is the order of
	   run.c since Q-86.

	   --------------------------                      ----------RH-- */

#ifndef __SETATMOS_H__
#define __SETATMOS_H__

#include "rh.h"
#include "atmosio.h"

struct GeometryProgram;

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

/* --- The parser's side (rh_io, run by the programs): the atmosphere
	   file of the options and its magnetic field, then, once the model
	   is built and Nspect and Nrays are known, the irradiation of the
	   top if the options name a file. rhFreeAtmosInput frees what the
	   caller still holds -- -------------------------------------- */

RH_NODISCARD rh_status rhParseAtmosInput(RHState *rh, AtmosReader *ctx, RHAtmosInput *in);
RH_NODISCARD rh_status rhParseBoundaryInput(RHState *rh, RHAtmosInput *in);
void                   rhFreeAtmosInput(RHState *rh, RHAtmosInput *in);

/* --- The grid flags of the model (moving, polarized) from the parsed
	   atmosphere, before the model is built: whether its wavelength grid
	   has room for velocities and for a magnetic field. A model that
	   has them already is left as it is: rhSetAtmos checks the atmosphere
	   against them -- ------------------------------------------------ */

void rhSetModelGridFlags(RHState *rh, const RHAtmosInput *in);

/* --- rhSetAtmos. in NULL: the atmosphere was read and built by the
	   caller (rhReadAtmosphere, Bproject and fill_mesh: 2-D and 3-D, whose
	   readers are not converted), and the rest is done. beforeArrays,
	   if not NULL, is called once the atmosphere is built, before the
	   arrays of the species are made (the populations of an earlier run
	   that the program attaches to the solver, rhReadStatePopsRestart:
	   what they are checked against is the atmosphere). analyze: the
	   background writes its analysis files. keepForWarm: keep the
	   departure coefficients b = n/n* of the solve that this call
	   replaces, for rhInit(RH_INIT_WARM): Natom_active x Nlevel x
	   Nspace doubles per active atom (and Nv x Nspace per active
	   molecule), made only when asked. b is from the last completed
	   solve (rhSolve succeeded since the last rhInit): keepForWarm
	   with such a solve captures and replaces any older b; keepForWarm
	   without one (a retry after a failed set, or a solve that did not
	   complete) keeps the b that exists; a call without keepForWarm
	   always releases it. keepForWarm is for 1-D (in != NULL); with a
	   2-D or 3-D atmosphere it is refused (RH_E_INPUT) -- ---------- */

typedef struct RHSetAtmosParams {
	bool_t analyze;
	bool_t keepForWarm;
	rh_status (*beforeArrays)(RHState *rh);
} RHSetAtmosParams;

RH_NODISCARD rh_status rhSetAtmos(RHState *rh, const struct GeometryProgram *gp, AtmosReader *ctx,
								  const RHAtmosInput *in, const RHSetAtmosParams *params);

enum RHInitMode { RH_INIT_COLD,
				  RH_INIT_WARM };

RH_NODISCARD rh_status rhInit(RHState *rh, enum RHInitMode mode);

typedef struct RHSolveParams {
	int    NmaxIter;
	double iterLimit;
} RHSolveParams;

RH_NODISCARD rh_status rhSolve(RHState *rh, const RHSolveParams *params);

/* --- stokes_full: switch to the full Stokes equations for the final
	   solutions if the atmosphere has a field (adjustStokesMode); the
	   programs do -- --------------------------------------------- */

typedef struct RHSynthRequest {
	bool_t stokes_full;
} RHSynthRequest;

RH_NODISCARD rh_status rhSynthesize(RHState *rh, const struct GeometryProgram *gp, const RHSynthRequest *req);

#endif /* !__SETATMOS_H__ */

/* ------- end ---------------------------- setatmos.h -------------- */
