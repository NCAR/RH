/* ------- file: -------------------------- test_raymodel.c --------

	   The ray clone of a model (Q-118 a, rhStateCreateOnRays): a state
	   on a shallow copy of the parent model that owns its own rays and
	   shares everything else, by reference. Checks: what is shared (the
	   same pointers), what is its own (the rays, parent unchanged), the
	   reference counts of the model, the options and the tables while the
	   clone lives and after it is destroyed (back to the start), a clone
	   of a clone, a clone that outlives the state that made the parent
	   model (the last holder frees the parent), and the fills of the core
	   that a ray state uses (rhRestartAtmosphere as the afterBuild hook of
	   rhSetAtmos). Run it under ASan: nothing leaks, nothing is freed twice.
	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atmos.h"
#include "state.h"
#include "options.h"
#include "raystaterestart.h"
#include "check.h"

static int refsOf(const RHState *st)
{
	return (int) atomic_load(&st->model->refs);
}

static RHState *makeParent(int Nrays)
{
	RHState *p = NULL;
	int      k;

	CHECK_OK(rhStateCreate(ONE_D_PLANE, NULL, NULL, &p));

	p->model->rays.Nrays = Nrays;
	p->model->rays.mux   = (double *) calloc((size_t) Nrays, sizeof(double));
	p->model->rays.muy   = (double *) calloc((size_t) Nrays, sizeof(double));
	p->model->rays.muz   = (double *) calloc((size_t) Nrays, sizeof(double));
	p->model->rays.wmu   = (double *) calloc((size_t) Nrays, sizeof(double));
	for (k = 0; k < Nrays; k++) {
		p->model->rays.muz[k] = 0.2 + 0.3 * k;
		p->model->rays.wmu[k] = 1.0 / Nrays;
	}
	p->model->spectrum.Nspect = 3;
	p->model->spectrum.lambda = (double *) calloc(3, sizeof(double));
	return p;
}

int main(void)
{
	RHState *P      = makeParent(3), *C, *C2, *C3;
	double   muz[2] = {0.35, 0.8}, mux[2] = {0.1, 0.2}, wmu[2] = {0.25, 0.75};
	int      o0, t0, m0;
	double  *muzParent;

	m0        = refsOf(P);
	o0        = (int) atomic_load(&P->options->refs);
	t0        = (int) atomic_load(&P->tables->refs);
	muzParent = P->model->rays.muz;
	CHECK(m0 == 1 && P->model->parent == NULL, "a model of its own: refs %d", m0);

	/* --- A clone with its own rays, sharing the rest -- -------------- */

	CHECK_OK(rhStateCreateOnRays(P->model, 2, mux, NULL, muz, wmu, &C));
	CHECK(C->model != P->model && C->model->parent == P->model, "clone and parent");
	CHECK(refsOf(P) == m0 + 1, "the parent model has %d references after one clone", refsOf(P));
	CHECK(refsOf(C) == 1, "the clone has one reference (the state's): %d", refsOf(C));
	CHECK(C->options == P->options && C->tables == P->tables && C->model->options == P->model->options &&
			  C->model->tables == P->model->tables,
		  "options and tables are shared");
	CHECK((int) atomic_load(&P->options->refs) == o0 + 2 && (int) atomic_load(&P->tables->refs) == t0 + 2,
		  "options %d (want %d), tables %d (want %d)", (int) atomic_load(&P->options->refs), o0 + 2,
		  (int) atomic_load(&P->tables->refs), t0 + 2);
	CHECK(C->model->spectrum.lambda == P->model->spectrum.lambda && C->model->spectrum.Nspect == 3 &&
			  C->model->topology == P->model->topology,
		  "the wavelength grid and the topology are the parent's");
	CHECK(C->model->rays.Nrays == 2 && P->model->rays.Nrays == 3, "ray counts %d, %d", C->model->rays.Nrays,
		  P->model->rays.Nrays);
	CHECK(C->model->rays.muz != P->model->rays.muz && C->model->rays.mux != P->model->rays.mux &&
			  C->model->rays.muy != P->model->rays.muy && C->model->rays.wmu != P->model->rays.wmu,
		  "the rays are the clone's own");
	CHECK(C->model->rays.muz[0] == 0.35 && C->model->rays.muz[1] == 0.8 && C->model->rays.mux[1] == 0.2 &&
			  C->model->rays.muy[0] == 0.0 && C->model->rays.wmu[1] == 0.75,
		  "the rays are the given ones (muy NULL is 0)");
	CHECK(P->model->rays.muz == muzParent && P->model->rays.muz[2] == 0.8 && P->model->rays.wmu[0] == 1.0 / 3.0,
		  "the parent's rays are as they were");

	/* --- A clone of a clone is a clone of the one that owns; wmu NULL is 1 -- */

	CHECK_OK(rhStateCreateOnRays(C->model, 1, NULL, NULL, muz, NULL, &C2));
	CHECK(C2->model->parent == P->model && refsOf(P) == m0 + 2 && refsOf(C) == 1, "clone of a clone: parent refs %d",
		  refsOf(P));
	CHECK(C2->model->rays.Nrays == 1 && C2->model->rays.wmu[0] == 1.0, "one ray, weight 1");

	/* --- The fills of the core: the afterBuild hook adopts n_e and n_Htot of the
		   main state (here the parent's state P); the ID is checked -- --------- */

	CHECK(rhRayAfterBuild(C, P) == RH_E_STATE, "no atmosphere in the main state: the hook refuses");
	{
		int    k;
		double neP[4], nHP[4], neC[4] = {0}, nHC[4] = {0};

		for (k = 0; k < 4; k++) {
			neP[k] = 1.0e18 * (k + 1);
			nHP[k] = 1.0e23 * (k + 1);
		}
		P->atmos->Nspace = C->atmos->Nspace = 4;
		P->atmos->ne                        = neP;
		P->atmos->nHtot                     = nHP;
		C->atmos->ne                        = neC;
		C->atmos->nHtot                     = nHC;
		strcpy(P->atmos->ID, "atmos A");
		strcpy(C->atmos->ID, "atmos B");
		CHECK(rhRayAfterBuild(C, P) == RH_E_INPUT, "another atmosphere ID: the hook refuses");
		strcpy(C->atmos->ID, "atmos A");
		CHECK_OK(rhRayAfterBuild(C, P));
		CHECK(memcmp(neC, neP, sizeof neP) == 0 && memcmp(nHC, nHP, sizeof nHP) == 0, "n_e and n_Htot adopted");
		P->atmos->ne = P->atmos->nHtot = C->atmos->ne = C->atmos->nHtot = NULL; /* the test's arrays */
		P->atmos->Nspace = C->atmos->Nspace = 0;
	}

	/* --- Free one clone: its references go, the others stay -- ------- */

	rhStateDestroy(C);
	CHECK(refsOf(P) == m0 + 1, "parent refs %d after one clone is destroyed", refsOf(P));
	CHECK(P->model->rays.Nrays == 3 && P->model->rays.muz == muzParent, "the parent's rays survive a clone");

	/* --- A clone outlives the state of the parent: the last holder frees it -- */

	CHECK_OK(rhStateCreateOnRays(P->model, 2, mux, NULL, muz, wmu, &C3));
	rhStateDestroy(P);
	CHECK(refsOf(C2) == 1 && C2->model->parent != NULL && C2->model->parent->refs == 2,
		  "the parent model is kept alive by its clones: %d", (int) atomic_load(&C2->model->parent->refs));
	CHECK(C2->model->spectrum.lambda != NULL && C2->model->spectrum.Nspect == 3, "its data is still there");
	rhStateDestroy(C3);
	rhStateDestroy(C2); /* the last reference on the parent model: it is freed here, with the options and tables */
	return check_summary("test_raymodel");
}
