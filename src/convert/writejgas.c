/* ------- file: -------------------------- writejgas.c ----------------

	   The writer of the file Jgas.dat of a keyword run (rh_convert since
	   Q-123; rh writes the Jgas to state.h5): the gas-frame mean
	   intensity, Nspect x Nspace doubles, written after writeSpectrum
	   (jgasWrite). The reader is readJgas, src/convert/legacyrestart.c.

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "outputpath.h"

/* ------- begin -------------------------- writeJgas.c ------------ */

rh_status writeJgas(RHState *rh, double **Jgas)
{
	const char routineName[] = "writeJgas";

	rh_status result;
	size_t    recordsize;
	FILE     *fp;
	char      path[OUTPUT_PATH_LENGTH];

	recordsize = (size_t) rh->atmos->Nspace * rh->model->spectrum.Nspect;
	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.JgasFile, path, sizeof(path)));
	if ((fp = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Cannot open %s for writing (%s)", path, RH_STRERROR(errno));
	}
	if (fwrite(&(Jgas[0][0]), sizeof(double), recordsize, fp) != recordsize) {
		result = Fail(rh, RH_E_DATA, routineName, "Error writing %s (%zu values expected)", path, recordsize);
		fclose(fp);
		return result;
	}

	fclose(fp);
	return RH_OK;
}
/* ------- end ------------------------------- writeJgas.c ---------- */

/* ------- begin -------------------------- jgasWrite.c ------------- */

rh_status jgasWrite(RHState *rh)
{
	/* --- What writeSpectrum wrote before the move: with the mean
		   intensity, for the hybrid PRD approximation -- ------------- */

	if (!rh->solver->radiation.updateJ || rh->options->input.JgasFile[0] == '\0' || rh->model->NPRDactive <= 0 || rh->options->input.PRD_angle_dep != PRD_ANGLE_APPROX ||
		!strcmp(rh->options->input.spectrum_output, "none"))
		return RH_OK;
	return writeJgas(rh, rh->solver->radiation.Jgas);
}
/* ------- end ---------------------------- jgasWrite.c ------------- */
