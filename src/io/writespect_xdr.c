/* ------- file: -------------------------- writespect_xdr.c --------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 27 15:54:34 2024 --

	   --------------------------                      ----------RH-- */

/* --- Writes spectroscopic data to output file.
	   XDR (external data representation) version. --  -------------- */

#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "constant.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeSpectrum.c --------- */

rh_status writeSpectrum(RHState *rh)
{
	const char   routineName[] = "writeSpectrum";
	register int nspect;

	bool_t    result = TRUE;
	int       Nintensity;
	double   *lambda_air, vacuum_to_air_limit = VACUUM_TO_AIR_LIMIT;
	FILE     *fp_spectrum;
	XDR       xdrs;
	rh_status status;

	if (!strcmp(rh->model.input.spectrum_output, "none")) return RH_OK;

	if ((fp_spectrum = fopen(rh->model.input.spectrum_output, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s",
					rh->model.input.spectrum_output);
	}
	xdrstdio_create(&xdrs, fp_spectrum, XDR_ENCODE);

	result &= xdr_int(&xdrs, &rh->model.spectrum.Nspect);

	if (rh->model.spectrum.vacuum_to_air) {
		lambda_air = (double *) mallocOrAbort(rh->model.spectrum.Nspect * sizeof(double));
		vacuum_to_air(rh->model.spectrum.Nspect, rh->model.spectrum.lambda, lambda_air);
		result &= xdr_vector(&xdrs, (char *) lambda_air, rh->model.spectrum.Nspect,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		free(lambda_air);
	} else
		result &= xdr_vector(&xdrs, (char *) rh->model.spectrum.lambda, rh->model.spectrum.Nspect,
							 sizeof(double), (xdrproc_t) rh_xdr_double);

	switch (rh->model.topology) {
	case ONE_D_PLANE:
		Nintensity = rh->model.rays.Nrays * rh->model.spectrum.Nspect;
		break;
	case TWO_D_PLANE:
		Nintensity = rh->atmos.N[0] * rh->model.rays.Nrays * rh->model.spectrum.Nspect;
		break;
	case THREE_D_PLANE:
		Nintensity = rh->atmos.N[0] * rh->atmos.N[1] * rh->model.rays.Nrays * rh->model.spectrum.Nspect;
		break;
	default:
		Nintensity = 0;
		break;
	}
	result &= xdr_vector(&xdrs, (char *) rh->solver.radiation.I[0], Nintensity,
						 sizeof(double), (xdrproc_t) rh_xdr_double);

	result &= xdr_bool(&xdrs, &rh->model.spectrum.vacuum_to_air);
	result &= xdr_double(&xdrs, &vacuum_to_air_limit);

	if (rh->atmos.Stokes || rh->model.input.backgr_pol) {
		result &= xdr_vector(&xdrs, (char *) rh->solver.radiation.Stokes_Q[0], Nintensity,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) rh->solver.radiation.Stokes_U[0], Nintensity,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) rh->solver.radiation.Stokes_V[0], Nintensity,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}

	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write proper amount to output file %s",
					  rh->model.input.spectrum_output);
		xdr_destroy(&xdrs);
		fclose(fp_spectrum);
		return status;
	}
	xdr_destroy(&xdrs);
	fclose(fp_spectrum);

	/* --- Write angle-averaged mean intensity to file -- ------------- */

	if (rh->solver.radiation.updateJ && !rh->model.input.limit_memory) {
		if ((rh->solver.radiation.fd_J =
				 open(rh->model.input.JFile, O_WRONLY | O_CREAT, PERMISSIONS)) == -1) {
			return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", rh->model.input.JFile);
		}
		status = RH_OK;
		for (nspect = 0; nspect < rh->model.spectrum.Nspect && status == RH_OK; nspect++)
			status = writeJlambda(rh, nspect, rh->solver.radiation.J[nspect]);

		close(rh->solver.radiation.fd_J);
		rh->solver.radiation.fd_J = -1; /* not closed again by freeSolver (Q-68) */
		if (status != RH_OK) return status;

		/* --- Write the anisotropy J^2_0 in the z-direction -- --------- */

		if (rh->model.input.backgr_pol) {
			if ((rh->solver.radiation.fd_J20 =
					 open(J20_DOT_OUT, O_WRONLY | O_CREAT, PERMISSIONS)) == -1) {
				return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", J20_DOT_OUT);
			}
			for (nspect = 0; nspect < rh->model.spectrum.Nspect && status == RH_OK; nspect++)
				status = writeJ20lambda(rh, nspect, rh->solver.radiation.J20[nspect]);

			close(rh->solver.radiation.fd_J20);
			rh->solver.radiation.fd_J20 = -1;
			if (status != RH_OK) return status;
		}
		/* --- Write the mean intensity transformed to the gas frame -- - */

		if (rh->model.NPRDactive > 0 &&
			rh->model.input.PRD_angle_dep == PRD_ANGLE_APPROX) {

			RH_TRY(writeJgas(rh, rh->solver.radiation.Jgas));
		}
	}
	return RH_OK;
}

/* ------- end ---------------------------- writeSpectrum.c --------- */

/* ------- begin -------------------------- freeSpectrum.c ---------- */

void freeSpectrum(RHState *rh)
{
	register int nspect, nact;

	ActiveSet *as;

	/* --- Clean up memory allocations for the Spectrum structure -- -- */

	free(rh->model.spectrum.lambda);

	if (rh->model.NPRDactive > 0 && rh->model.input.PRD_angle_dep == PRD_ANGLE_DEP)
		free(rh->solver.radiation.PRDindex);

	free(rh->solver.radiation.PRDrow);
	if (rh->solver.radiation.Jgas_fixed != NULL) freeMatrix(rh, (void **) rh->solver.radiation.Jgas_fixed);
	freeMatrix(rh, (void **) rh->solver.radiation.I);
	freeMatrix(rh, (void **) rh->solver.radiation.J);

	if (rh->atmos.Stokes || rh->model.input.backgr_pol) {
		freeMatrix(rh, (void **) rh->solver.radiation.Stokes_Q);
		freeMatrix(rh, (void **) rh->solver.radiation.Stokes_U);
		freeMatrix(rh, (void **) rh->solver.radiation.Stokes_V);
	}
	if (rh->model.input.backgr_pol) freeMatrix(rh, (void **) rh->solver.radiation.J20);

	for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
		as = &rh->model.spectrum.as[nspect];

		for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
			if (as->Nactiveatomrt[nact] > 0) {
				free(as->art[nact]);
				free(as->lower_levels[nact]);
				free(as->upper_levels[nact]);
			}
		}
		if (rh->model.Nactiveatom > 0) free(as->art);

		/* --- Reallocate space for the molecular transition arrays -- -- */

		for (nact = 0; nact < rh->model.Nactivemol; nact++) {
			if (as->Nactivemolrt[nact] > 0) {
				free(as->mrt[nact]);
			}
		}
		if (rh->model.Nactivemol > 0) free(as->mrt);
	}
	free(rh->model.spectrum.as);
}

/* ------- end ---------------------------- freeSpectrum.c ---------- */
