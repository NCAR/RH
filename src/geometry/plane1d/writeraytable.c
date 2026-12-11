/* ------- file: -------------------------- writeraytable.c --------

	   The ASCII table of the spectrum of the 1-D ray mode (rh_io_geom1d,
	   Q-78 b): wavelength, I, Q, U, V, one line per wavelength, for
	   RAY_ASCII_TABLE (ray.ascii_table). The program calls it through
	   rhWriteRayTable (src/io/geomwriters.h).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "error.h"
#include "state.h"
#include "outputpath.h"

#define ASCII_SPECTRUM_FILE "spectrum_%4.2f.asc"

/* ------- begin -------------------------- writeRayTable.c -------- */

rh_status writeRayTable_1D(RHState *rh, const RayOptions *ray)
{
	const char *who = (rh->commandline.program) ? rh->commandline.program : "writeRayTable";
	char        ascFilename[RAY_NAME_SIZE + 8], path[OUTPUT_PATH_LENGTH];
	FILE       *fp_out_asc;
	int         la;

	if (ray->name[0] != '\0')
		snprintf(ascFilename, sizeof(ascFilename), "%s.asc", ray->name); /* [[output.rays]] (Q-80 b) */
	else
		snprintf(ascFilename, sizeof(ascFilename), ASCII_SPECTRUM_FILE, ray->muz);
	RH_TRY(rhOutputPath(rh, who, ascFilename, path, sizeof(path)));
	if ((fp_out_asc = fopen(path, "w")) == NULL)
		return Fail(rh, RH_E_DATA, who, "Unable to open output file %s", path);
	fprintf(fp_out_asc, "%d\n", rh->model->spectrum.Nspect);

	if (rh->atmos->Stokes || rh->options->input.backgr_pol) {
		for (la = 0; la < rh->model->spectrum.Nspect; la++) {
			fprintf(fp_out_asc, "%15.6lg %12.5lg %12.5lg %12.5lg %12.5lg\n", rh->model->spectrum.lambda[la],
					rh->solver->radiation.I[0][la], rh->solver->radiation.Stokes_Q[0][la],
					rh->solver->radiation.Stokes_U[0][la], rh->solver->radiation.Stokes_V[0][la]);
		}
	} else {
		for (la = 0; la < rh->model->spectrum.Nspect; la++) {
			fprintf(fp_out_asc, "%15.6lg %12.5lg %12.5lg %12.5lg %12.5lg\n", rh->model->spectrum.lambda[la],
					rh->solver->radiation.I[0][la], 0.0, 0.0, 0.0);
		}
	}
	fclose(fp_out_asc);
	return RH_OK;
}
/* ------- end ---------------------------- writeRayTable.c -------- */
