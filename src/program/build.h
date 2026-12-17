/* ------- file: -------------------------- build.h -----------------

	   The per-geometry setup that rh and rh-convert --to-state share
	   (Q-120, library rh_program_build): the state of a program for a
	   geometry (rhProgramStateMake, rhFreeProgramState), and the build of
	   the model and the atmosphere of a run, from the reading of the
	   data to rhSetAtmos, in the order of Q-86 (rhProgramReadData,
	   rhProgramBuild). A run that does more than build (the restart
	   files, rhInit, the solve) continues from there; the two hooks of
	   rhProgramBuild are where a mode puts its own checks, which keeps
	   rh_program_build free of the code of the modes (rh-convert's
	   checks of the files of an old run, rh's checks of the output
	   names).

	   --------------------------                      ----------RH-- */

#ifndef __BUILD_H__
#define __BUILD_H__

#include "rh.h"
#include "inputs.h"
#include "geometryprogram.h"
#include "atmosio.h"
#include "setatmos.h"

/* --- The state of a program for the geometry of topology: made, the command line cl copied in, the read hooks of
	   rh_io_write installed, the geometry chosen, the Grid and the Geometry of that geometry allocated (zeroed) and
	   linked. Always returns a state (which holds the error, for ExitOnError, when *status is not RH_OK); free it
	   with rhFreeProgramState and rhStateDestroy -- --------------------------------------------------------- */

RHState *rhProgramStateMake(enum Topology topology, const CommandLine *cl, const GeometryProgram **gp,
							rh_status *status);

/* --- The free path of a state made like rhProgramStateMake's (the geometry, the grid, the run), for the
	   program's own state or one made like it (Q-68); not the per-process tables (freeTables), which the last
	   state of the process frees -- ---------------------------------------------------------------- */

void rhFreeProgramState(RHState *rh, const GeometryProgram *gp);

/* --- The tables and the files of the model (rhReadData) and the stores the program attaches to the state
	   (rhAttachStores), which every mode that builds a model does first -- ------------------------------- */

RH_NODISCARD rh_status rhProgramReadData(RHState *rh);

/* --- What a mode adds to the build. afterModel (NULL: nothing) is called once the model is built, before the
	   boundary radiation is parsed; afterSetAtmos once rhSetAtmos has set the atmosphere. mode says which of
	   rhSetAtmos's analysis is wanted (run and to-state: yes); fromCheckpoint leaves out the populations of
	   state.h5 (the checkpoint holds the state) -- ------------------------------------------------------ */

typedef struct RHBuildParams {
	enum RunMode mode;
	bool_t       fromCheckpoint;
	rh_status (*afterModel)(RHState *rh, const GeometryProgram *gp, void *user);
	rh_status (*afterSetAtmos)(RHState *rh, void *user);
	void *user;
} RHBuildParams;

/* The model and the atmosphere of a run (the four steps of setatmos.h and the populations restart): the
   analysis writer attached, the rays and abundances, the atmosphere parsed or read and the model built for it,
   the boundary radiation, rhSetAtmos. ctx and input are those of the run (atmosReaderInit, zeroed
   RHAtmosInput); the caller frees them -- ------------------------------------------------------------- */

RH_NODISCARD rh_status rhProgramBuild(RHState *rh, const GeometryProgram *gp, AtmosReader *ctx, RHAtmosInput *input,
									  const RHBuildParams *params);

#endif /* !__BUILD_H__ */

/* ------- end ---------------------------- build.h ----------------- */
