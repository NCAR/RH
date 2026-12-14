/* ------- file: -------------------------- nonice_stub.c -----------
	   The two calls of readSpecies that read an HDF5 file (the NON_ICE
	   state of an earlier run, staterestart.c: rhReadNonIceState,
	   rhCheckNonIceState), for librh.so, which has no HDF5 (Q-87 c).
	   The API refuses chemistry.non_ice at rh_model_create (a file the
	   model would read), so these are never reached through it; they
	   answer RH_E_INPUT if they are. The programs link the real ones
	   (rh_io_write).
	   --------------------------                      ----------RH-- */

#include "rh.h"
#include "error.h"
#include "species.h"
#include "state.h"

rh_status rhReadNonIceState(RHState *rh, NonIceFile *nf)
{
	(void) nf;
	return Fail(rh, RH_E_INPUT, "rhReadNonIceState", "The state file of an earlier run is not read by the shared library");
}

rh_status rhCheckNonIceState(RHState *rh, const NonIceFile *nf)
{
	(void) nf;
	return Fail(rh, RH_E_INPUT, "rhCheckNonIceState", "The state file of an earlier run is not read by the shared library");
}
