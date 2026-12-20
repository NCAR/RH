/* ------- file: -------------------------- globals.c ---------------

	   The global variables that the RH programs define in their main
	   source file and that librh refers to, so that unit tests can link
	   against librh. geometry.h comes from the geometry directory of
	   the test, RH_TOPOLOGY from its CMake definition. The geometry is
	   selected from the topology for rh->ops, as the programs do
	   (rhSelectGeometry, Q-73); a test that wants other operations
	   sets rh->ops itself.
	   --                                              -------------- */

#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "statistics.h"
#include "inputs.h"
#include "state.h"
#include "geometryprogram.h"
#include "fileloader.h"

static Grid     grid_data;
static Geometry geometry_data;
RHState        *rh; /* rhStateCreate, in the constructor below */

/* --- Solver records for the atoms and elements a test makes by hand
	   (Q-66): a test that reads its models gets records of the right
	   size from readAtomicModels and readAbundance; one that sets up an
	   Atom or Element itself uses these, record 0 unless it sets the
	   index (two atoms of one test need different indices) -- ------ */

#define TEST_NATOM 8
#define TEST_NELEM 128
#define TEST_NMOL  8

__attribute__((constructor)) static void testSpeciesRecords(void)
{
	/* the geometry's pointers to the atmosphere's grid and the model's
	   rays, as linkGeometry sets them (the tests do not link the
	   geometry's anglequad.c) */
	if (rhStateCreate(RH_TOPOLOGY, &grid_data, &geometry_data, &rh) != RH_OK) abort();
	rhUseFileLoader(rh); /* the readers under test read files (the core opens none, Q-146) */
	geometry_data.grid = &grid_data;
	geometry_data.rays = &rh->model->rays;

	if (rhSelectGeometry(rh, NULL) != RH_OK) abort();

	rh->solver->species.atoms     = (AtomState *) calloc(TEST_NATOM, sizeof(AtomState));
	rh->solver->species.elements  = (ElementState *) calloc(TEST_NELEM, sizeof(ElementState));
	rh->solver->species.molecules = (MoleculeState *) calloc(TEST_NMOL, sizeof(MoleculeState));
	rh->solver->species.Natom     = TEST_NATOM;
	rh->solver->species.Nelem     = TEST_NELEM;
	rh->solver->species.Nmolecule = TEST_NMOL;
}
