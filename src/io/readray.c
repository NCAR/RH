/* ------- file: -------------------------- readray.c ----------------

	   The direction of a ray of ray mode (Q-73 c, library rh_io_read),
	   for either front end: the third direction cosine from the two that
	   are given, its checks, and the check of the file name of a ray of
	   [[output.rays]]. The TOML front end fills rh->options->ray from
	   [ray] (readtoml.c); ray.input of the keyword front end is read in
	   src/convert/readrayinput.c (rh_convert, Q-120).

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "state.h"

/* ------- begin -------------------------- rayDeriveCosines.c ------ */

void rayDeriveCosines(enum Topology topology, RayOptions *ray)
{
	double sumsq;

	switch (topology) {
	case TWO_D_PLANE:

		/* --- A sum of squares above one by rounding of the input
			   (mux written to 10 decimals, which exceeds 1 by up to
			   3e-10) is clamped: muy = 0, a ray in the x-z plane, is a
			   valid direction (B-34) -- ----------------------------- */

		sumsq    = SQ(ray->mux) + SQ(ray->muz);
		ray->muy = sqrt(fmax(0.0, 1.0 - sumsq));
		break;
	case THREE_D_PLANE:
		sumsq    = SQ(ray->mux) + SQ(ray->muy);
		ray->muz = sqrt(1.0 - sumsq);
		break;
	default:
		ray->mux = sqrt(1.0 - SQ(ray->muz));
		ray->muy = 0.0;
		break;
	}
}
/* ------- end ---------------------------- rayDeriveCosines.c ------ */

/* ------- begin -------------------------- rayCheckCosines.c ------- */

/* --- The rules of a direction, once (Q-80 b): which of the two inputs of
	   the geometry are out of range and whether their sum of squares is
	   out. A bit mask of RAY_FAULT_*; *sumsq is the sum of squares that
	   was tested (0 in 1-D). The inputs: 1-D muz, 2-D mux and muz, 3-D mux
	   and muy. The checks of ray.input (rayCheckCosines, below), of [ray]
	   and of [[output.rays]] (readtoml.c) word the faults themselves, with
	   what they know of the file -- ------------------------------- */

unsigned rayCosineFaults(enum Topology topology, const RayOptions *ray, double *sumsq)
{
	unsigned faults = 0;

	*sumsq = 0.0;
	switch (topology) {
	case TWO_D_PLANE:
		if (ray->mux <= -1.0 || ray->mux >= 1.0) faults |= RAY_FAULT_MUX;
		if (ray->muz <= 0.0 || ray->muz > 1.0) faults |= RAY_FAULT_MUZ;
		*sumsq = SQ(ray->mux) + SQ(ray->muz);
		if (*sumsq > 1.0 + MU_SUMSQ_TOL) faults |= RAY_FAULT_SUMSQ;
		break;
	case THREE_D_PLANE:
		if (ray->mux <= -1.0 || ray->mux >= 1.0) faults |= RAY_FAULT_MUX;
		if (ray->muy <= -1.0 || ray->muy >= 1.0) faults |= RAY_FAULT_MUY;
		*sumsq = SQ(ray->mux) + SQ(ray->muy);
		if (*sumsq >= 1.0) faults |= RAY_FAULT_SUMSQ;
		break;
	default:
		if (ray->muz <= 0.0 || ray->muz > 1.0) faults |= RAY_FAULT_MUZ;
		break;
	}
	return faults;
}

/* --- The checks of the direction read from ray.input and of a ray state
	   (the TOML reader words them with the position in the file), then the
	   cosines derived -- ----------------------------------------- */

rh_status rayCheckCosines(RHState *rh, const char *who, RayOptions *ray)
{
	double   sumsq;
	unsigned faults = rayCosineFaults(rh->model->topology, ray, &sumsq);

	if (faults & RAY_FAULT_MUX)
		return Fail(rh, RH_E_INPUT, who, "Value of mux = %f does not lie in interval <-1.0, 1.0>\n", ray->mux);
	if (faults & RAY_FAULT_MUY)
		return Fail(rh, RH_E_INPUT, who, "Value of muy = %f does not lie in interval <-1.0, 1.0>\n", ray->muy);
	if (faults & RAY_FAULT_MUZ)
		return Fail(rh, RH_E_INPUT, who, "Value of muz = %f does not lie in interval <0.0, 1.0]\n", ray->muz);
	if (faults & RAY_FAULT_SUMSQ) {
		if (rh->model->topology == TWO_D_PLANE)
			return Fail(rh, RH_E_INPUT, who,
						"mux = %.12g and muz = %.12g are inconsistent: mux^2 + muz^2 = %.12g exceeds 1\n", ray->mux,
						ray->muz, sumsq);
		return Fail(rh, RH_E_INPUT, who,
					"mux = %.12g and muy = %.12g leave no upward component: mux^2 + muy^2 = %.12g is not below 1\n",
					ray->mux, ray->muy, sumsq);
	}
	rayDeriveCosines(rh->model->topology, ray);
	return RH_OK;
}
/* ------- end ---------------------------- rayCheckCosines.c ------- */

/* ------- begin -------------------------- rayNames.c ------------- */

/* --- The file names of [[output.rays]] (Q-80 b). A name is at most
	   RAY_NAME_SIZE - 1 characters, has no path separator (the file goes
	   to output.dir) and is not the name of an output of the run: the
	   fixed ones and those the configuration names (configured: a NULL-
	   terminated list). The names derived from the species (atom.<ID>.out
	   and the like) are checked by the program, which has the species
	   -- ----------------------------------------------------------- */

static const char *const fixedOutputs[] = {"atmos.out", "geometry.out", "spectrum.out", "input.out",
										   "flux.out", "J20.out", "stats.toml", "brs.out",
										   "metals.out", MOLECULAR_CONCENTRATION_FILE, "background.dat", "Imu.dat",
										   "asrs.out", "Jgas.dat", NULL};

/* --- The names at the root of rays.h5 (the coordinates, the dimensions, the
	   provenance): a ray of that name could not have its group there.
	   h5rays says the run writes rays.h5 -- ----------------------- */

static bool_t isRaysH5Root(const char *name)
{
	static const char *const root[] = {"lambda", "lambda_air", "depth", "x", "y", "z", "ray", "element", "to_obs", "provenance", NULL};
	int                      n;

	for (n = 0; root[n] != NULL; n++)
		if (!strcmp(name, root[n])) return TRUE;
	return !strncmp(name, "wave_", 5) || !strncmp(name, "strlen_", 7);
}

const char *rayNameProblem(const char *name, const char *const *configured, bool_t h5rays)
{
	int n;

	if (name[0] == '\0') return "is an empty string: omit the key for the name of the direction";
	if (strlen(name) >= RAY_NAME_SIZE) return "is longer than 63 characters";
	if (strchr(name, '/') != NULL) return "has a '/': the file goes to output.dir, give a name without a path";
	if (h5rays && isRaysH5Root(name))
		return "is a name at the root of rays.h5 (lambda, depth, x, y, z, ray, element, to_obs, provenance, wave_*, strlen_*): the group of the ray could not have it";
	for (n = 0; fixedOutputs[n] != NULL; n++)
		if (!strcmp(name, fixedOutputs[n])) return "is the name of an output of the run";
	for (n = 0; configured != NULL && configured[n] != NULL; n++)
		if (!strcmp(name, configured[n])) return "is the name of an output of the run";
	return NULL;
}
/* ------- end ---------------------------- rayNames.c ------------- */

/* ------- end ---------------------------- readray.c --------------- */
