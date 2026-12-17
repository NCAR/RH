/* ------- file: -------------------------- writeanalysis.c ---------

	   The analysis files of the background: the copy of the index of
	   the background (brs.out) and the snapshot of the molecules for
	   state.h5 (rh_io, Q-78 a). Background(analyze = TRUE) used to
	   write them itself; now it calls the writer the program set in
	   rh->solver->analysis (background.h), at the same place: once per
	   background, so again at every call of the electron-density
	   iteration. (The XDR files metals.out and molecules.out of a
	   keyword run, whose writers are in rh_convert, are not written
	   any more, Q-123: those of a run are in its HDF5 files, Q-100.)

	   --------------------------                      ----------RH-- */

#include <sys/stat.h>

#include "rh.h"
#include "atmos.h"
#include "background.h"
#include "error.h"
#include "state.h"
#include "outputpath.h"
#include "h5writers.h"

/* ------- begin -------------------------- writeAnalysis.c -------- */

static bool_t sameFile(const char *a, const char *b)
{
	struct stat sa, sb;

	return stat(a, &sa) == 0 && stat(b, &sb) == 0 && sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino;
}

static rh_status writeIndexCopy(RHState *rh)
{
	char path[OUTPUT_PATH_LENGTH];

	/* --- The analysis copy of the index of the background records, in
		   output.dir. The file store has written its own, brs.out of the
		   working directory, where it reads it on reuse (store-owned,
		   whatever output.background says); when that is the file asked for
		   (no directory) it is not written twice. The memory store has
		   no index file: this writes the one the file store would,
		   with the same bytes -- ------------------------------------ */

	RH_TRY(rhOutputPath(rh, "writeBRS", "brs.out", path, sizeof(path)));
	if (rh->options->input.background_store == BG_STORE_FILE && sameFile(path, "brs.out")) return RH_OK;
	return writeBRSTo(rh, path);
}

static rh_status writeAnalysis(RHState *rh)
{
	/* --- brs.out (the store's, at save_index, then this copy) -- ---- */

	if (rh->solver->analysis.brs) RH_TRY(writeIndexCopy(rh));
	if (rh->options->input.stateFile[0] != '\0') h5SnapshotMolecules(rh); /* state.h5 has the same densities (Q-99) */
	return RH_OK;
}

rh_status rhAttachAnalysisWriter(RHState *rh)
{
	/* --- Which files: the copy of the index when output.background asks (metals and molecules are in
		   diagnostics.h5, h5diag.c) -- ------------------------------ */

	rh->solver->analysis.write = writeAnalysis;
	rh->solver->analysis.brs   = rh->options->input.outputBRS;
	return RH_OK;
}
/* ------- end ---------------------------- writeAnalysis.c -------- */
