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
	   RH_RAYSTATE_OUTDIR  the directory the spectra are written to: spectrum_<mu> for a keyword run, rays_<n>.h5
						   (n: the index of the direction) for a TOML run (the
						   output directory of the ray states; the working
						   directory if not set)
	   RH_RAYSTATE_ORDER   seq (default): each state is built, run and freed
						   before the next; overlap: all are built, then run
						   one after the other, then freed (the main state and
						   all the ray states alive at once)

	   RH_RAYSTATE_BREAK   j | pops | rates: the negative control of the
						   test: the main state is changed by one percent in
						   its J, the populations of its ACTIVE atoms or
						   their rates (of the lines) after the writers and
						   before the rays, which must then differ from the
						   rays of the files the main run wrote. Not in the
						   program

	   RH_RAYSTATE_EXPECT  fail: rhRayStateFrom or rhRunRayFrom is expected
						   to fail (a direction that is not one, an output
						   directory that does not exist): the driver prints
						   "raystate: failed: <message>", frees the state and
						   goes on, so that the free path of a state that
						   failed is what the test runs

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
#include "h5writers.h"
#include "outputpath.h"

#define MAX_RAYS 32

static uint64_t checksumJ(const RHState *rh)
{
	/* FNV-1a over the bytes of J */

	uint64_t             h = 14695981039346656037ULL;
	const unsigned char *b;
	size_t               n, size = (size_t) rh->atmos->Nspace * sizeof(double);
	int                  la;

	for (la = 0; la < rh->model->spectrum.Nspect; la++) {
		b = (const unsigned char *) rh->solver->radiation.J[la];
		for (n = 0; n < size; n++) h = (h ^ b[n]) * 1099511628211ULL;
	}
	return h;
}

/* --- The negative controls (RH_RAYSTATE_BREAK): what a ray state takes
	   from the main state, changed in it by one percent -- ----------- */

static void breakState(RHState *rh, const char *what)
{
	size_t Nspace = (size_t) rh->atmos->Nspace, k;
	int    la, n, kr;

	if (!strcmp(what, "j")) {
		for (la = 0; la < rh->model->spectrum.Nspect; la++)
			for (k = 0; k < Nspace; k++) rh->solver->radiation.J[la][k] *= 1.01;
	} else if (!strcmp(what, "pops")) {
		for (n = 0; n < rh->model->Natom; n++) {
			Atom *atom = &rh->model->atoms[n];

			if (!atom->active) continue;
			for (k = 0; k < (size_t) atom->Nlevel * Nspace; k++) atomState(rh, atom)->n[0][k] *= 1.01;
		}
	} else if (!strcmp(what, "rates")) {
		for (n = 0; n < rh->model->Natom; n++) {
			Atom *atom = &rh->model->atoms[n];

			if (!atom->active) continue;
			for (kr = 0; kr < atom->Nline; kr++)
				for (k = 0; k < Nspace; k++) {
					lineState(rh, &atom->line[kr])->Rij[k] *= 1.01;
					lineState(rh, &atom->line[kr])->Rji[k] *= 1.01;
				}
		}
	} else {
		fprintf(stderr, "raystate: RH_RAYSTATE_BREAK = %s is not j, pops or rates\n", what);
		exit(RH_EXIT_USAGE);
	}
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

/* --- A TOML run writes no XDR ray file (Q-100) and a library client's ray state
	   writes no rays.h5 of its own: the driver makes one per ray, rays_<n>.h5 in the output directory of the
	   ray state, so that the rays of one run do not overwrite each other -- ------ */

static rh_status runRay(RHState *ray, const RHState *main, const GeometryProgram *gp, int n)
{
	rh_status status, ended;

	if (!ray->options->toml) return rhRunRayFrom(ray, main, gp);
	RH_TRY(rhCheckOutputDir(ray));
	snprintf(ray->options->input.raysFile, sizeof(ray->options->input.raysFile), "rays_%d.h5", n);
	RH_TRY(rhRaysH5Begin(ray));
	status = rhRunRayFrom(ray, main, gp);
	ended  = rhRaysH5End(ray, status == RH_OK);
	return (status != RH_OK) ? status : ended;
}

static rh_status rays(RHState *main, const GeometryProgram *gp, void *arg)
{
	const char *dirs       = getenv("RH_RAYSTATE_DIRS");
	const char *outdir     = getenv("RH_RAYSTATE_OUTDIR");
	const char *order      = getenv("RH_RAYSTATE_ORDER");
	bool_t      overlap    = (order != NULL && !strcmp(order, "overlap"));
	bool_t      expectFail = (getenv("RH_RAYSTATE_EXPECT") != NULL);
	RayOptions  dir[MAX_RAYS];
	RHState    *ray[MAX_RAYS];
	int         n, Nray;
	rh_status   status;

	(void) arg;
	if (dirs == NULL) return RH_OK;
	if (getenv("RH_RAYSTATE_BREAK") != NULL) breakState(main, getenv("RH_RAYSTATE_BREAK"));
	Nray = parseDirections(gp->topology, dirs, dir);
	fprintf(stderr, "raystate: J checksum %016llx\n", (unsigned long long) checksumJ(main));

	for (n = 0; n < Nray; n++) ray[n] = NULL;
	for (n = 0; n < Nray; n++) {
		if (rhStateCreate(main->model->topology, NULL, NULL, &ray[n]) != RH_OK) {
			fprintf(stderr, "raystate: no memory for a ray state\n");
			exit(RH_EXIT_FATAL);
		}
		status = rhRayStateFrom(ray[n], main, gp, &dir[n]);
		if (status != RH_OK && !expectFail) ExitOnError(ray[n], status);
		if (status == RH_OK && outdir != NULL)
			snprintf(ray[n]->options->input.outputDir, sizeof(ray[n]->options->input.outputDir), "%s", outdir);
		if (status != RH_OK || !overlap) {
			if (status == RH_OK) status = runRay(ray[n], main, gp, n);
			if (status != RH_OK) {
				if (!expectFail) ExitOnError(ray[n], status);
				fprintf(stderr, "raystate: failed: %s\n", ray[n]->error.message);
				ClearError(ray[n]);
			}
			rhRayStateFree(ray[n], gp);
			rhStateDestroy(ray[n]);
			ray[n] = NULL;
		}
	}
	if (overlap) {
		for (n = 0; n < Nray; n++) {
			if (ray[n] == NULL) continue;
			status = runRay(ray[n], main, gp, n);
			if (status != RH_OK) ExitOnError(ray[n], status);
		}
		for (n = 0; n < Nray; n++) {
			if (ray[n] == NULL) continue;
			rhRayStateFree(ray[n], gp);
			rhStateDestroy(ray[n]);
		}
	}
	fprintf(stderr, "raystate: J checksum %016llx\n", (unsigned long long) checksumJ(main));
	return RH_OK;
}

int main(int argc, char *argv[])
{
	return rhProgramMainWith(argc, argv, rays, NULL);
}
