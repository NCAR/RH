/* ------- file: -------------------------- checkpoint.h ------------

	   Save and restore of the iteration state of a solve that stopped
	   (Q-112, checkpoint.c): the core under rh_solver_save and
	   rh_solver_restore.

	   --------------------------                      ----------RH-- */

#ifndef __CHECKPOINT_H__
#define __CHECKPOINT_H__

RH_NODISCARD rh_status rhSolverSave(RHState *rh, rh_checkpoint_level level, rh_write_fn write_fn, void *user);
RH_NODISCARD rh_status rhSolverRestore(RHState *rh, rh_read_fn read_fn, void *user);

#endif /* !__CHECKPOINT_H__ */

/* ------- end ---------------------------- checkpoint.h ------------ */
