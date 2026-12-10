/* ------- file: -------------------------- writeanalysis.c ---------

	   The analysis files of the background, metals.out and
	   molecules.out (rh_io, Q-78 a). Background(analyze = TRUE) used to
	   write them itself; now it calls the writer the program set in
	   rh->solver.analysis (background.h), at the same place: once per
	   background, so again at every call of the electron-density
	   iteration. The writers (writeMetals, writeMolecules) are in
	   rh_io too.

	   --------------------------                      ----------RH-- */

#include "rh.h"
#include "atmos.h"
#include "background.h"
#include "error.h"
#include "xdr.h"
#include "state.h"

/* ------- begin -------------------------- writeAnalysis.c -------- */

static rh_status writeAnalysis(RHState *rh)
{
	bool_t written;

	/* --- Whether metals.out was written is not checked (B-85) -- --- */

	if (rh->solver.analysis.metals) RH_TRY(writeMetals(rh, "metals.out", &written));
	if (rh->solver.analysis.molecules) RH_TRY(writeMolecules(rh, MOLECULAR_CONCENTRATION_FILE));
	return RH_OK;
}

rh_status rhAttachAnalysisWriter(RHState *rh)
{
	/* --- The files a run wrote before: both -- ---------------------- */

	rh->solver.analysis.write     = writeAnalysis;
	rh->solver.analysis.metals    = TRUE;
	rh->solver.analysis.molecules = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- writeAnalysis.c -------- */
