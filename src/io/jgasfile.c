/* ------- file: -------------------------- jgasfile.c ----------------

	   The file Jgas.dat of the hybrid PRD approximation (rh_io, Q-76
	   d): the gas-frame mean intensity, Nspect x Nspace doubles. The
	   core knows nothing of it: the program reads it into
	   radiation.Jgas_restart before initSolution (jgasReadRestart),
	   which copies it into Jgas. The reader of the file of a keyword run
	   (readJgas) is in src/convert/legacyrestart.c (rh_convert, Q-120),
	   and its writer (writeJgas, jgasWrite) in src/convert/writejgas.c
	   (Q-123).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "state.h"

/* ------- begin -------------------------- jgasReadRestart.c ------- */

rh_status jgasReadRestart(RHState *rh)
{

	freeMatrixClear(rh, (void ***) &rh->solver->radiation.Jgas_restart);

	/* --- Only where initSolution would use it: the hybrid PRD
		   approximation with active PRD lines and a file asked for
		   (JgasRestartFile: the legacy front end names Jgas.dat and
		   probes for it, restartJgas, initSolution says if it is not
		   there; TOML takes it from restart.state_file with restart.jgas, and a
		   state file without it is an error, B-104, Q-100) -- ------------------- */

	if (rh->model->NPRDactive <= 0 || rh->options->input.PRD_angle_dep != PRD_ANGLE_APPROX ||
		rh->options->input.JgasRestartFile[0] == '\0')
		return RH_OK;
	if (rh->options->toml) return rhReadStateJgas(rh); /* the state.h5 of restart.state_file (Q-100) */
	if (rh->readHooks.legacyJgas == NULL)
		return Fail(rh, RH_E_STATE, "jgasReadRestart", "Jgas.dat of a keyword run is read by the keyword reader (rh_convert)");
	return rh->readHooks.legacyJgas(rh);
}
/* ------- end ---------------------------- jgasReadRestart.c ------ */
