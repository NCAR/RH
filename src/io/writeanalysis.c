/* ------- file: -------------------------- writeanalysis.c ---------

	   The analysis files of the background, metals.out and
	   molecules.out, and the copy of the index of the background
	   (brs.out) (rh_io, Q-78 a). Background(analyze = TRUE) used to
	   write them itself; now it calls the writer the program set in
	   rh->solver->analysis (background.h), at the same place: once per
	   background, so again at every call of the electron-density
	   iteration. The writers (writeMetals, writeMolecules) are in
	   rh_io too.

	   --------------------------                      ----------RH-- */

#include <sys/stat.h>

#include "rh.h"
#include "atmos.h"
#include "background.h"
#include "error.h"
#include "xdr.h"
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
	bool_t written;

	/* --- In the order of the files of before: brs.out (the store's, at
		   save_index, then this copy), metals.out, molecules.out -- --- */

	if (rh->solver->analysis.brs) RH_TRY(writeIndexCopy(rh));

	/* --- Whether metals.out was written is not checked (B-85) -- --- */

	if (rh->solver->analysis.metals && !rh->options->toml) RH_TRY(writeMetals(rh, "metals.out", &written));
	if (rh->solver->analysis.molecules && !rh->options->toml) RH_TRY(writeMolecules(rh, MOLECULAR_CONCENTRATION_FILE)); /* (a TOML run's are in its HDF5 files, Q-100) */
	if (rh->options->input.stateFile[0] != '\0') h5SnapshotMolecules(rh);                                               /* state.h5 has the same densities (Q-99) */
	return RH_OK;
}

rh_status rhAttachAnalysisWriter(RHState *rh)
{
	/* --- Which files: the keyword file front end asks for all three, a
		   TOML run for the ones it names (output.metals, .molecules,
		   .brs) -- ------------------------------------------------- */

	rh->solver->analysis.write     = writeAnalysis;
	rh->solver->analysis.brs       = rh->options->input.outputBRS;
	rh->solver->analysis.metals    = rh->options->input.outputMetals;
	rh->solver->analysis.molecules = rh->options->input.outputMolecules;
	return RH_OK;
}
/* ------- end ---------------------------- writeAnalysis.c -------- */
