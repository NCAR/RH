/* ------- file: -------------------------- h5rays.c ------------------

	   rays.h5 of ray mode and of [[output.rays]] (rh_io, Q-99): one
	   group per direction or entry, named like the XDR file of the ray
	   (the entry's name, or spectrum_<mu...>), holding what that file
	   holds (docs/OUTPUT.md is the list of the datasets):

		 /<name>@mux, @muy, @muz  the direction
		 /<name>/I                emergent intensity [lambda, <columns>]
		 /<name>/Q, U, V          with a magnetic field or backgr_pol
		 /<name>/wave_index       the wavelengths (0-based) that chi
								  and S are written for
		 /<name>/chi, S           [wave_<name>, <space>]: the opacity
								  and the scalar source function, as writeRay
								  has them (S is scalar: Nspace values, also
								  with polarization)

	   The file is made in steps: rhRaysH5Begin makes rays.h5.tmp (the
	   coordinates and the provenance are in it from then on), every
	   ray adds its group, rhRaysH5End renames it to rays.h5 or, when a
	   ray failed, removes it. A run that has no rays writes none.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "outputpath.h"
#include "h5out.h"
#include "h5writers.h"

#define RADIANCE "W m^-2 Hz^-1 sr^-1"

/* ------- begin -------------------------- rhRaysH5Begin ---------- */

static bool_t raysPath(RHState *rh, const char *who, char *path, size_t size, rh_status *status)
{
	if (rh->options->input.raysFile[0] == '\0') return FALSE;
	*status = rhOutputPath(rh, who, rh->options->input.raysFile, path, size);
	return TRUE;
}

rh_status rhRaysH5Begin(RHState *main)
{
	const char routineName[] = "rhRaysH5Begin";
	char       path[OUTPUT_PATH_LENGTH];
	rh_status  status = RH_OK;
	H5Out     *out    = NULL;

	if (!raysPath(main, routineName, path, sizeof path, &status)) return RH_OK;
	RH_TRY(status);
	/* (h5outOpen truncates a .tmp that an earlier run left) */
	RH_TRY(h5outOpen(main, routineName, path, "rays", h5GeometryName(main), &out));
	h5WriteProvenance(main, out);
	RH_TRY(h5outClose(main, routineName, out));
	main->options->raysH5Open = TRUE; /* the rays of this program add their groups: a ray run that is not (a library client's) writes none */
	return RH_OK;
}
/* ------- end ---------------------------- rhRaysH5Begin ---------- */

/* ------- begin -------------------------- rhRaysH5Add ------------ */

rh_status rhRaysH5AddData(RHState *ray, const char *name, const double mu[3], const double *I, const double *Q,
						  const double *U, const double *V, int Nwave, const int *wave_index, const double *chi,
						  const double *S)
{
	const char  routineName[] = "rhRaysH5Add";
	char        path[OUTPUT_PATH_LENGTH], group[160], p[260], dims[420], dwave[200];
	rh_status   status = RH_OK;
	H5Out      *out    = NULL;
	const char *space = h5SpaceDims(ray), *cols = "";
	size_t      n;

	if (!raysPath(ray, routineName, path, sizeof path, &status)) return RH_OK;
	RH_TRY(status);
	RH_TRY(h5outAppend(ray, routineName, path, &out));

	snprintf(group, sizeof group, "%s", name);
	for (n = 0; group[n] != '\0'; n++)
		if (group[n] == '/') group[n] = '_';

	h5Lambda(ray, out);
	rhCoordinatesH5(ray, out);

	h5outAttrF64(out, group, "mux", mu[0]);
	h5outAttrF64(out, group, "muy", mu[1]);
	h5outAttrF64(out, group, "muz", mu[2]);

	if (ray->model->topology == TWO_D_PLANE)
		cols = ",x";
	else if (ray->model->topology == THREE_D_PLANE)
		cols = ",y,x";
	snprintf(dims, sizeof dims, "lambda%s", cols);
	snprintf(p, sizeof p, "%s/I", group);
	h5outF64(out, p, dims, I, RADIANCE, "emergent intensity along the ray");
	if (Q != NULL) {
		snprintf(p, sizeof p, "%s/Q", group);
		h5outF64(out, p, dims, Q, RADIANCE, "Stokes Q");
		snprintf(p, sizeof p, "%s/U", group);
		h5outF64(out, p, dims, U, RADIANCE, "Stokes U");
		snprintf(p, sizeof p, "%s/V", group);
		h5outF64(out, p, dims, V, RADIANCE, "Stokes V");
	}

	snprintf(dwave, sizeof dwave, "wave_%s", group);
	h5outDim(out, dwave, (size_t) Nwave);
	snprintf(p, sizeof p, "%s/wave_index", group);
	h5outI32(out, p, dwave, wave_index, "1", "index of the wavelength (0-based)");
	snprintf(dims, sizeof dims, "%s,%s", dwave, space);
	snprintf(p, sizeof p, "%s/chi", group);
	h5outF64(out, p, dims, chi, "m^-1", "opacity: active and background");
	snprintf(p, sizeof p, "%s/S", group);
	h5outF64(out, p, dims, S, RADIANCE, "source function (scalar)");
	return h5outClose(ray, routineName, out);
}

/* --- A ray of the state: its direction, intensities and Stokes parameters are the state's -- */

rh_status rhRaysH5Add(RHState *ray, const char *name, int Nwave, const int *wave_index, const double *chi,
					  const double *S)
{
	const double mu[3] = {ray->model->rays.mux[0], ray->model->rays.muy[0], ray->model->rays.muz[0]};
	const bool_t pol   = (ray->atmos->Stokes || ray->options->input.backgr_pol);

	if (!ray->options->raysH5Open) return RH_OK; /* (no Begin: a ray run that is not the program's) */
	return rhRaysH5AddData(ray, name, mu, ray->solver->radiation.I[0], pol ? ray->solver->radiation.Stokes_Q[0] : NULL,
						   pol ? ray->solver->radiation.Stokes_U[0] : NULL, pol ? ray->solver->radiation.Stokes_V[0] : NULL, Nwave,
						   wave_index, chi, S);
}
/* ------- end ---------------------------- rhRaysH5Add ------------ */

/* ------- begin -------------------------- rhRaysH5End ------------ */

rh_status rhRaysH5End(RHState *main, bool_t ok)
{
	const char routineName[] = "rhRaysH5End";
	char       path[OUTPUT_PATH_LENGTH];
	rh_status  status = RH_OK;

	if (!main->options->raysH5Open) return RH_OK;
	main->options->raysH5Open = FALSE;
	if (!raysPath(main, routineName, path, sizeof path, &status)) return RH_OK;
	RH_TRY(status);
	if (!ok) {
		h5outRemoveTmp(path);
		return RH_OK;
	}
	return h5outPublish(main, routineName, path);
}
/* ------- end ---------------------------- rhRaysH5End ------------ */
