/* ------- file: -------------------------- raystaterestart.h --------------

	   The fills of a ray state from the state of a main run in this
	   process (Q-80 a; in the core since Q-118 a, raystaterestart.c in
	   src/model). They read the arrays of the main state, never a file,
	   and leave it as it was (J and J20 are lent). The program (ray mode,
	   [[output.rays]], src/program/raystate.c) and the library call them.

	   rhRayOptionsFrom: the options of the ray state (optionsCopy of the
	   main state's, patched; RESTART_STATE: what a ray from a state needs,
	   RESTART_FILES: as the configuration says).
	   rhRestartAtmosphere: n_e and n_Htot of the main state (and the depth
	   scale of a hydrostatic run); it must come before the background is
	   made. rhRestartPops: the converged populations of the ACTIVE
	   species (and the main entries' own for passive ones), into the
	   solver's records, before the arrays of the species are made.
	   rhRestartJ: J and J20 lent, Jgas copied, the Imu store and the
	   angle quadrature of full angle-dependent PRD lent (before initSolution).
	   rhRestartRates: the radiative rates (between initSolution and
	   initScatter). rhRayAfterBuild and rhRayBeforeArrays are the first
	   and second as hooks of RHSetAtmosParams, with .user the main state.
	   rhMakeSpeciesRecords: the solver's records of the species of the
	   lists, if there are none.
	   --                                              -------------- */

#ifndef RH_RAYSTATERESTART_H
#define RH_RAYSTATERESTART_H

#include "state.h"

/* --- Where a ray takes what it restarts from: the files of an earlier
	   run (RESTART_FILES: ray mode, as it always was) or the state of a
	   main run in this process (RESTART_STATE: the ray state) -- ---- */

enum RestartKind { RESTART_FILES,
				   RESTART_STATE };

RH_NODISCARD rh_status rhRayOptionsFrom(RHState *ray, const RHState *mstate, enum RestartKind kind);
RH_NODISCARD rh_status rhRestartAtmosphere(RHState *ray, const RHState *from);
RH_NODISCARD rh_status rhRestartPops(RHState *ray, const RHState *from);
RH_NODISCARD rh_status rhRestartJ(RHState *ray, const RHState *from);
RH_NODISCARD rh_status rhRestartRates(RHState *ray, const RHState *from);
RH_NODISCARD rh_status rhRayAfterBuild(RHState *ray, void *from);
RH_NODISCARD rh_status rhRayBeforeArrays(RHState *ray, void *from);

#endif
