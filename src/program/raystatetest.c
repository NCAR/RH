/* ------- file: -------------------------- raystatetest.c -----------

	   Test driver of the ray state (Q-80 a; tests/e2e/ray_state.py).
	   Not installed.

	   --------------------------                      ----------RH-- */

/* --- rh (rhProgramMain, the same command line, the same run) with a
	   step after a completed run: ray states built from the main state
	   (rhRayStateFrom), one per direction, run (rhRunRayFrom), freed. The
	   directions come from the environment:

	   RH_RAYSTATE_DIRS    1-D: muz,muz,... ; 2-D: mux:muz,... ; 3-D:
						   mux:muy,... (the other cosine follows)
	   RH_RAYSTATE_OUTDIR  the directory the spectra are written to (the
						   output directory of the ray states; the working
						   directory if not set)
	   RH_RAYSTATE_ORDER   seq (default): each state is built, run and freed
						   before the next; overlap: all are built, then run
						   one after the other, then freed (the main state and
						   all the ray states alive at once)

	   Before the first ray and after the last the driver prints, to
	   stderr as the log does, "raystate: J checksum <hex>" of the J of the
	   main state: the rays borrow it and must leave it as it was. The
	   exit status is that of the main run; an error of a ray state ends the
	   program with 70 as an error of the run does.
	   --                                              -------------- */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "program.h"
#include "state.h"
#include "geometryprogram.h"

#define MAX_RAYS 32

static uint64_t checksumJ(const RHState *rh)
{
	/* FNV-1a over the bytes of J */

	uint64_t             h = 14695981039346656037ULL;
	const unsigned char *b;
	size_t               n, size = (size_t) rh->atmos.Nspace * sizeof(double);
	int                  la;

	for (la = 0; la < rh->model.spectrum.Nspect; la++) {
		b = (const unsigned char *) rh->solver.radiation.J[la];
		for (n = 0; n < size; n++) h = (h ^ b[n]) * 1099511628211ULL;
	}
	return h;
}

static int parseDirections(enum Topology topology, const char *text, RayOptions *dir)
{
	char  *copy = strdup(text), *save = NULL, *item;
	int    n = 0;
	double a, b;

	for (item = strtok_r(copy, ",", &save); item != NULL && n < MAX_RAYS; item = strtok_r(NULL, ",", &save), n++) {
		memset(&dir[n], 0, sizeof(RayOptions));
		dir[n].read = TRUE;
		if (topology == ONE_D_PLANE) {
			dir[n].muz = atof(item);
		} else {
			if (sscanf(item, "%lf:%lf", &a, &b) != 2) {
				fprintf(stderr, "raystate: direction %s is not a:b\n", item);
				exit(RH_EXIT_USAGE);
			}
			dir[n].mux = a;
			if (topology == TWO_D_PLANE)
				dir[n].muz = b;
			else
				dir[n].muy = b;
		}
		rayDeriveCosines(topology, &dir[n]);
	}
	free(copy);
	return n;
}

static rh_status rays(RHState *main, const GeometryProgram *gp, void *arg)
{
	const char *dirs    = getenv("RH_RAYSTATE_DIRS");
	const char *outdir  = getenv("RH_RAYSTATE_OUTDIR");
	const char *order   = getenv("RH_RAYSTATE_ORDER");
	bool_t      overlap = (order != NULL && !strcmp(order, "overlap"));
	RayOptions  dir[MAX_RAYS];
	RHState    *ray[MAX_RAYS];
	int         n, Nray;
	rh_status   status;

	(void) arg;
	if (dirs == NULL) return RH_OK;
	Nray = parseDirections(gp->topology, dirs, dir);
	fprintf(stderr, "raystate: J checksum %016llx\n", (unsigned long long) checksumJ(main));

	for (n = 0; n < Nray; n++) ray[n] = NULL;
	for (n = 0; n < Nray; n++) {
		ray[n] = (RHState *) calloc(1, sizeof(RHState));
		if (ray[n] == NULL) Error(main, ERROR_LEVEL_2, "raystatetest", "No memory for a ray state");
		status = rhRayStateFrom(ray[n], main, gp, &dir[n]);
		if (status != RH_OK) ExitOnError(ray[n], status);
		if (outdir != NULL) snprintf(ray[n]->model.input.outputDir, sizeof(ray[n]->model.input.outputDir), "%s", outdir);
		if (!overlap) {
			status = rhRunRayFrom(ray[n], main, gp);
			if (status != RH_OK) ExitOnError(ray[n], status);
			rhRayStateFree(ray[n], gp);
			free(ray[n]);
			ray[n] = NULL;
		}
	}
	if (overlap) {
		for (n = 0; n < Nray; n++) {
			status = rhRunRayFrom(ray[n], main, gp);
			if (status != RH_OK) ExitOnError(ray[n], status);
		}
		for (n = 0; n < Nray; n++) {
			rhRayStateFree(ray[n], gp);
			free(ray[n]);
		}
	}
	fprintf(stderr, "raystate: J checksum %016llx\n", (unsigned long long) checksumJ(main));
	return RH_OK;
}

int main(int argc, char *argv[])
{
	return rhProgramMainWith(argc, argv, rays, NULL);
}
