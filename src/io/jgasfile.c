/* ------- file: -------------------------- jgasfile.c ----------------

	   The file Jgas.dat of the hybrid PRD approximation (rh_io, Q-76
	   d): the gas-frame mean intensity, Nspect x Nspace doubles. The
	   core knows nothing of it: the program reads it into
	   radiation.Jgas_restart before initSolution (jgasReadRestart),
	   which copies it into Jgas, and writes it after writeSpectrum
	   (jgasWrite).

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

/* ------- begin -------------------------- readJgas.c -------------- */

rh_status readJgas(RHState *rh, const char *file, double **Jgas)
{
	const char routineName[] = "readJgas";

	rh_status result;
	size_t    recordsize;
	FILE     *fp;

	recordsize = (size_t) rh->atmos->Nspace * rh->model->spectrum.Nspect;
	if ((fp = fopen(file, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Cannot open %s for reading (%s)", file,
					RH_STRERROR(errno));
	}
	if (fread(&(Jgas[0][0]), sizeof(double), recordsize, fp) != recordsize) {
		result = Fail(rh, RH_E_DATA, routineName, "Error reading %s (%zu values expected)", file,
					  recordsize);
		fclose(fp);
		return result;
	}

	fclose(fp);
	return RH_OK;
}
/* ------- end ---------------------------- readJgas.c ------------- */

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

/* ------- begin -------------------------- jgasReadRestart.c ------- */

rh_status jgasReadRestart(RHState *rh)
{
	FILE     *fp;
	rh_status status;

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
	if (rh->commandline.restartJgas) {
		if ((fp = fopen(rh->options->input.JgasRestartFile, "r")) == NULL) return RH_OK;
		fclose(fp);
	}
	RH_TRY(allocMatrixDouble(rh, rh->model->spectrum.Nspect, rh->atmos->Nspace, &rh->solver->radiation.Jgas_restart));
	status = readJgas(rh, rh->options->input.JgasRestartFile, rh->solver->radiation.Jgas_restart);
	if (status != RH_OK) freeMatrixClear(rh, (void ***) &rh->solver->radiation.Jgas_restart);
	return status;
}
/* ------- end ---------------------------- jgasReadRestart.c ------ */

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
