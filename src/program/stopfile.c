/* ------- file: -------------------------- stopfile.c --------------

	   The programs' stop request: the file STOP_RH (Q-52).

	   --------------------------                      ----------RH-- */

/* --- A run stops at the end of an iteration when the file STOP_RH
	   is present in its directory, as suggested by Jo Bruls (KIS). The
	   library asks at its stop points (src/runtime/stop.c); the file is
	   looked at only between iterations, so the cost and the behaviour
	   of a run are those of the old StopRequested --  -------------- */

#include <unistd.h>

#include "rh.h"
#include "error.h"
#include "program.h"

#define STOP_REQUEST_FILE "STOP_RH"

/* ------- begin -------------------------- stopFile.c -------------- */

static rh_stop_request stopFile(void *data, rh_stop_point where)
{
	RHState *rh = (RHState *) data;

	if (where != RH_STOP_BOUNDARY) return RH_RUN;
	if (access(STOP_REQUEST_FILE, F_OK) == 0) {
		Warning(rh, "StopRequested", "Stopping iterations because file %s is present",
				STOP_REQUEST_FILE);
		return RH_STOP_AT_BOUNDARY;
	}
	return RH_RUN;
}
/* ------- end ---------------------------- stopFile.c -------------- */

/* ------- begin -------------------------- installStopFile.c ------- */

void installStopFile(RHState *rh)
{
	SetStopPoll(rh, stopFile, rh);
}
/* ------- end ---------------------------- installStopFile.c ------- */
