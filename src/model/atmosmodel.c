/* ------- file: -------------------------- atmosmodel.c ------------

	   The model and the atmosphere (Q-65, LIBRARY.md 3.2): the grid
	   flags of the model, and the arrays of the model's species for an
	   atmosphere read after the model was built.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "sha256.h"
#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "spectrum.h"
#include "geometryprogram.h"
#include "background.h"
#include "statistics.h"

/* ------- begin -------------------------- atmosAsReadHash.c ----- */

static void hashDoubles(SHA256_CTX *c, const double *v, size_t n)
{
	if (v != NULL) sha256_update(c, (const BYTE *) v, n * sizeof(double));
}

static void atmosAsReadHash(RHState *rh)
{
	SHA256_CTX c;
	RHAtmos   *a = rh->atmos;
	int        n;

	/* --- What the atmosphere readers made of the file, before the
		   background solves for ne or the hydrostatic equilibrium
		   change any of it: a run that restarts from its own output
		   and a ray run get the same hash (the key of the scratch
		   files, Q-98) --                              ---------------- */

	sha256_init(&c);
	sha256_update(&c, (const BYTE *) a->ID, strnlen(a->ID, ATMOS_ID_WIDTH));
	sha256_update(&c, (const BYTE *) &a->Ndim, sizeof(a->Ndim));
	sha256_update(&c, (const BYTE *) &a->Nspace, sizeof(a->Nspace));
	sha256_update(&c, (const BYTE *) &a->NHydr, sizeof(a->NHydr));
	if (a->N != NULL) sha256_update(&c, (const BYTE *) a->N, (size_t) a->Ndim * sizeof(int));
	hashDoubles(&c, a->T, a->Nspace);
	hashDoubles(&c, a->ne, a->Nspace);
	hashDoubles(&c, a->vturb, a->Nspace);
	hashDoubles(&c, a->nHtot, a->Nspace);
	if (a->nH != NULL)
		for (n = 0; n < a->NHydr; n++) hashDoubles(&c, a->nH[n], a->Nspace);
	sha256_final(&c, a->asread_sha256);
}
/* ------- end ---------------------------- atmosAsReadHash.c ----- */

/* ------- begin -------------------------- rhGridSha256.c --------- */

/* --- The hash of the wavelength grid (Nspect and the wavelengths in
	   nm, vacuum), as grid_sha256 of the files has it (Q-100); the identity of the
	   grid in a checkpoint (Q-112) -- ----------------------------- */

void rhGridSha256(RHState *rh, unsigned char d[32])
{
	SHA256_CTX c;
	int        Nspect = rh->model->spectrum.Nspect;

	sha256_init(&c);
	sha256_update(&c, (const BYTE *) &Nspect, sizeof Nspect);
	if (Nspect > 0) sha256_update(&c, (const BYTE *) rh->model->spectrum.lambda, (size_t) Nspect * sizeof(double));
	sha256_final(&c, d);
}

/* --- What asread_sha256 does not cover: the velocities (the geometry
	   says where they are) and the magnetic field, as the atmosphere
	   has them now -- ---------------------------------------------- */

void rhAtmosFieldDigest(RHState *rh, unsigned char d[32])
{
	SHA256_CTX    c;
	RHAtmos      *a    = rh->atmos;
	const double *v[3] = {NULL, NULL, NULL};
	int           n, Nv = 0;

	sha256_init(&c);
	sha256_update(&c, (const BYTE *) &a->moving, sizeof a->moving);
	sha256_update(&c, (const BYTE *) &a->Stokes, sizeof a->Stokes);
	if (rh->solver->gprog != NULL && rh->solver->gprog->velocities != NULL) Nv = rh->solver->gprog->velocities(rh, v);
	for (n = 0; n < Nv; n++) hashDoubles(&c, v[n], a->Nspace);
	hashDoubles(&c, a->B, a->Nspace);
	hashDoubles(&c, a->gamma_B, a->Nspace);
	hashDoubles(&c, a->chi_B, a->Nspace);
	sha256_final(&c, d);
}
/* ------- end ---------------------------- rhGridSha256.c --------- */

/* ------- begin -------------------------- atmosGridFlags.c -------- */

rh_status atmosCheckFlags(RHState *rh, const char *ID, bool_t moving, bool_t polarized)
{
	const char routineName[] = "atmosGridFlags";

	/* --- An atmosphere (its ID, whether it has velocities and a
		   magnetic field) against the grid flags of the model: the
		   rules of atmosGridFlags below, for what rhSetAtmos knows
		   of a descriptor before it builds the atmosphere (Q-86) -- --- */

	if (moving && !rh->model->grid_moving)
		return Fail(rh, RH_E_DATA, routineName,
					"Atmosphere %s has velocities, but the model was built for a"
					" static atmosphere:\n its wavelength grid has no room for"
					" Doppler shifts",
					ID);
	if (polarized && !rh->model->grid_polarized)
		return Fail(rh, RH_E_DATA, routineName,
					"Atmosphere %s has a magnetic field, but the model was built"
					" without one:\n it has no polarizable lines and no Zeeman"
					" points in its wavelength grid",
					ID);
	if (!polarized && rh->model->grid_polarized)
		return Fail(rh, RH_E_DATA, routineName,
					"Atmosphere %s has no magnetic field, but the model was built"
					" with one:\n its polarizable lines need the field",
					ID);
	return RH_OK;
}

rh_status atmosGridFlags(RHState *rh)
{
	atmosAsReadHash(rh);

	/* --- Called by the atmosphere readers when an atmosphere has been
		   read (they count it in atmos->generation when they start, so
		   that the arrays of an earlier atmosphere are never taken for
		   this one, also when the reading fails). The first atmosphere
		   of an instance sets the model's grid flags, unless the model
		   was built before it (readAtomicModels fixes them then):
		   whether the wavelength grid allows for velocities (moving)
		   and for a magnetic field (polarized). The programs read the
		   atmosphere before the model, so the model is built with the
		   flags of the atmosphere, as LIBRARY.md 3.2 has it. Since
		   Q-86 the 1-D programs set the flags from the parsed
		   atmosphere (rhSetModelGridFlags) and build the atmosphere
		   after the model (rhSetAtmos), so that here, for them, it only
		   checks; ray mode and 2-D and 3-D still read the atmosphere
		   first.

		   A later atmosphere is checked against them. One with
		   velocities for a model built for a static atmosphere is
		   refused: the grid has no room for the Doppler shifts. A
		   static atmosphere for a moving model is accepted; its results
		   are those of the moving model's grid (asymmetric line
		   grids), not those of a run built for the static atmosphere.
		   The field must match both ways: the line opacities follow
		   the lines' polarizable flags, which the model set from
		   grid_polarized, so an atmosphere without a field for a
		   polarized model has no field to work with. The atmosphere is
		   inconsistent with the model, which is a fault of the data
		   (RH_E_DATA, as for any data file inconsistent with other
		   data) --                                      -------------- */

	if (!rh->model->grid_set) {
		rh->model->grid_moving    = rh->atmos->moving;
		rh->model->grid_polarized = rh->atmos->Stokes;
		rh->model->grid_set       = TRUE;
		return RH_OK;
	}
	return atmosCheckFlags(rh, rh->atmos->ID, rh->atmos->moving, rh->atmos->Stokes);
}
/* ------- end ---------------------------- atmosGridFlags.c -------- */

/* ------- begin -------------------------- atmosArraysCurrent.c ---- */

/* --- Whether the solver has its records of the species of the model
	   (solverSetup, Q-85 a4) -- ---------------------------------- */

static bool_t recordsMade(const RHState *rh)
{
	return rh->solver->species.atoms != NULL && rh->solver->species.Natom == rh->model->Natom &&
		   rh->solver->species.molecules != NULL && rh->solver->species.Nmolecule == rh->model->Nmolecule &&
		   rh->solver->species.elements != NULL && rh->solver->species.Nelem == rh->model->Nelem &&
		   (rh->model->Natom == 0 || rh->solver->species.atoms[0].line != NULL);
}

rh_status atmosArraysCurrent(RHState *rh)
{
	const char   routineName[] = "Background";
	register int n;

	/* --- Whether the arrays of the species that Background() does not
		   make itself were made for the current atmosphere: hydrogen,
		   the active atoms and molecules, H2 and the H^- densities
		   (Background() makes those of the passive species it frees,
		   Q-64). They are made by atmosArrays, after solverSetup made
		   the records (Q-85 a4) -- ----------------------------------- */

	const char *what = NULL;

	if (!recordsMade(rh))
		return Fail(rh, RH_E_STATE, routineName,
					"The solver has no records of the species of the model: call solverSetup and atmosArrays"
					" after the model is built and an atmosphere is read");
	if (rh->atmos->generation == 0)
		what = "the atmosphere (none has been read)";
	else if (rh->model->Natom > 0 && atomState(rh, &rh->model->atoms[0])->atmos_generation != rh->atmos->generation)
		what = "hydrogen";
	else if (rh->model->Nmolecule > 0 &&
			 moleculeState(rh, &rh->model->molecules[0])->atmos_generation != rh->atmos->generation)
		what = "the first molecule (H2)";
	else if (rh->model->Nmolecule > 0 && rh->solver->nHmin_generation != rh->atmos->generation)
		what = "the H- densities";
	for (n = 0; what == NULL && n < rh->model->Natom; n++)
		if (rh->model->atoms[n].active &&
			atomState(rh, &rh->model->atoms[n])->atmos_generation != rh->atmos->generation)
			what = "an active atom";
	for (n = 0; what == NULL && n < rh->model->Nmolecule; n++)
		if (rh->model->molecules[n].active &&
			moleculeState(rh, &rh->model->molecules[n])->atmos_generation != rh->atmos->generation)
			what = "an active molecule";
	if (what != NULL)
		return Fail(rh, RH_E_STATE, routineName,
					"The arrays of %s were not made for the current atmosphere:"
					" call atmosArrays after reading an atmosphere",
					what);
	return RH_OK;
}
/* ------- end ---------------------------- atmosArraysCurrent.c ---- */

/* ------- begin -------------------------- solverSetup.c ----------- */

rh_status solverSetup(RHState *rh)
{
	register int n, m;

	/* --- The solver's records of the species of the model (Q-66), made
		   for a state from the model's counts (Q-85 a4; the model build
		   made them before): one per atom, molecule and element, zeroed,
		   and for each atom the records of its lines and continua and,
		   for an active one, the per-thread slots (the number of threads
		   of this state). What the program read into the records of the
		   lists before (the populations of an earlier run,
		   rhReadPopsRestart) is kept. Records that exist with the
		   model's counts are kept as they are, so a second call changes
		   nothing. The depth arrays are not made here (atmosArrays) -- */

	if (rh->solver->species.atoms == NULL || rh->solver->species.Natom != rh->model->Natom) {
		AtomState *old  = rh->solver->species.atoms;
		int        Nold = rh->solver->species.Natom;

		rh->solver->species.atoms = (AtomState *) callocOrAbort(rh->model->Natom > 0 ? rh->model->Natom : 1, sizeof(AtomState));
		rh->solver->species.Natom = rh->model->Natom;
		for (n = 0; n < Nold; n++) {
			if (n < rh->model->Natom)
				rh->solver->species.atoms[n].pops_restart = old[n].pops_restart;
			else
				freePopsRestart(old[n].pops_restart);
		}
		free(old);
	}
	if (rh->solver->species.molecules == NULL || rh->solver->species.Nmolecule != rh->model->Nmolecule) {
		MoleculeState *old  = rh->solver->species.molecules;
		int            Nold = rh->solver->species.Nmolecule;

		rh->solver->species.molecules =
			(MoleculeState *) callocOrAbort(rh->model->Nmolecule > 0 ? rh->model->Nmolecule : 1, sizeof(MoleculeState));
		rh->solver->species.Nmolecule = rh->model->Nmolecule;
		for (m = 0; m < Nold; m++) {
			if (m < rh->model->Nmolecule)
				rh->solver->species.molecules[m].pops_restart = old[m].pops_restart;
			else
				freePopsRestart(old[m].pops_restart);
		}
		free(old);
	}
	if (rh->solver->species.elements == NULL || rh->solver->species.Nelem != rh->model->Nelem) {
		free(rh->solver->species.elements);
		rh->solver->species.elements = (ElementState *) callocOrAbort(rh->model->Nelem > 0 ? rh->model->Nelem : 1, sizeof(ElementState));
		rh->solver->species.Nelem    = rh->model->Nelem;
	}
	for (n = 0; n < rh->model->Natom; n++) {
		const Atom *atom = &rh->model->atoms[n];
		AtomState  *ast  = atomState(rh, atom);

		if (ast->line == NULL)
			ast->line = (TransitionState *) callocOrAbort(atom->Nline > 0 ? atom->Nline : 1, sizeof(TransitionState));
		if (ast->continuum == NULL)
			ast->continuum = (TransitionState *) callocOrAbort(atom->Ncont > 0 ? atom->Ncont : 1, sizeof(TransitionState));
		if (atom->active && ast->rhth == NULL) {
			ast->rhth  = (rhthread *) callocOrAbort(rh->run.Nthreads, sizeof(rhthread));
			ast->Nrhth = rh->run.Nthreads;
		}
	}
	for (m = 0; m < rh->model->Nmolecule; m++) {
		const Molecule *molecule = &rh->model->molecules[m];
		MoleculeState  *mst      = moleculeState(rh, molecule);

		/* --- The records of its lines, in the sorted order (Q-66), and
			   for an active molecule the per-thread slots -- -------- */

		if (mst->line == NULL && molecule->Nrt > 0)
			mst->line = (MolLineState *) callocOrAbort(molecule->Nrt, sizeof(MolLineState));
		if (molecule->active && mst->rhth == NULL) {
			mst->rhth  = (rhthread *) callocOrAbort(rh->run.Nthreads, sizeof(rhthread));
			mst->Nrhth = rh->run.Nthreads;
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- solverSetup.c ----------- */

/* ------- begin -------------------------- atmosArrays.c ----------- */

rh_status atmosArrays(RHState *rh)
{
	register int n;

	/* --- The arrays of the model's atoms and molecules for the
		   atmosphere the state has read, after the model is built and
		   solverSetup made the records (Q-85 a4; readAtomicModels and
		   readMolecularModels made them for the first atmosphere
		   before): the atoms, the hydrogen populations distributed over
		   hydrogen, the molecules, the H- densities. The switch to full
		   Stokes of a final solution on the previous atmosphere goes
		   with its profiles (Q-67) -- ------------------------------ */

	if (!recordsMade(rh))
		return Fail(rh, RH_E_STATE, "atmosArrays", "The solver has no records of the species of the model: call solverSetup first");
	if (rh->atmos->generation == 0)
		return Fail(rh, RH_E_STATE, "atmosArrays", "No atmosphere has been read");
	stageTimer(rh, 3, STAGE_START, NULL);
	rh->solver->radiation.stokesFull = FALSE;
	for (n = 0; n < rh->model->Natom; n++)
		RH_TRY(atomAtmosArrays(rh, &rh->model->atoms[n], TRUE));
	distribute_nH(rh);

	for (n = 0; n < rh->model->Nmolecule; n++)
		moleculeAtmosArrays(rh, &rh->model->molecules[n], TRUE);
	molecularAtmosArrays(rh);

	stageTimer(rh, 3, STAGE_POLL, "Atmosphere arrays");
	return RH_OK;
}
/* ------- end ---------------------------- atmosArrays.c ----------- */

/* --- The free path of the atmosphere, the model and the tables (Q-68;
	   the solver and freeRun are in freerun.c). In this file because the
	   programs that read an atmosphere and models without solving
	   (a client without the solver) link it without it --   -------------- */

/* ------- begin -------------------------- freeAtmosphere.c -------- */

void freeAtmosphere(RHState *rh)
{
	/* --- The input of one column (the geometry's own input, heights
		   or column mass and boundary radiation, is freed with the
		   geometry) --                                 -------------- */

	free(rh->atmos->T);
	free(rh->atmos->ne);
	free(rh->atmos->vturb);
	free(rh->atmos->nHtot);
	free(rh->atmos->B);
	free(rh->atmos->gamma_B);
	free(rh->atmos->chi_B);
	free(rh->atmos->N);
	if (rh->atmos->nH != NULL) freeMatrix(rh, (void **) rh->atmos->nH); /* distribute_nH */
	rh->atmos->nH = NULL;
	rh->atmos->T = rh->atmos->ne = rh->atmos->vturb = rh->atmos->nHtot = NULL;
	rh->atmos->B = rh->atmos->gamma_B = rh->atmos->chi_B = NULL;
	rh->atmos->N                                         = NULL;
}
/* ------- end ---------------------------- freeAtmosphere.c -------- */

/* ------- begin -------------------------- freeModel.c ------------- */

void freeModel(RHState *rh)
{
	register int n, nspect, nact;

	/* --- A ray clone (Q-118) owns its rays and nothing else: the rest
		   is the parent's, which modelRelease lets go of -- ---------- */

	if (rh->model->parent != NULL) {
		free(rh->model->rays.mux);
		free(rh->model->rays.muy);
		free(rh->model->rays.muz);
		free(rh->model->rays.wmu);
		rh->model->rays.mux = rh->model->rays.muy = rh->model->rays.muz = rh->model->rays.wmu = NULL;
		rh->model->rays.Nrays                                                                 = 0;
		return;
	}

	/* --- The rays (initRays) --                        -------------- */

	free(rh->model->rays.mux);
	free(rh->model->rays.muy);
	free(rh->model->rays.muz);
	free(rh->model->rays.wmu);
	rh->model->rays.mux   = NULL;
	rh->model->rays.muy   = NULL;
	rh->model->rays.muz   = NULL;
	rh->model->rays.wmu   = NULL;
	rh->model->rays.Nrays = 0;

	/* --- The wavelength grid and the active sets -- -------------- */

	if (rh->model->spectrum.as != NULL) {
		for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
			ActiveSet *as = &rh->model->spectrum.as[nspect];

			for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
				if (as->art != NULL) free(as->art[nact]);
				if (as->lower_levels != NULL) free(as->lower_levels[nact]);
				if (as->upper_levels != NULL) free(as->upper_levels[nact]);
			}
			for (nact = 0; nact < rh->model->Nactivemol; nact++)
				if (as->mrt != NULL) free(as->mrt[nact]);
			free(as->art);
			free(as->mrt);
			free(as->lower_levels);
			free(as->upper_levels);
			free(as->Nactiveatomrt);
			free(as->Nactivemolrt);
			free(as->Nlower);
			free(as->Nupper);
		}
		free(rh->model->spectrum.as);
		rh->model->spectrum.as = NULL;
	}

	/* --- Atoms, molecules, elements, Kurucz lines -- ------------- */

	if (rh->model->atoms != NULL) {
		for (n = 0; n < rh->model->Natom; n++) freeAtom(rh, &rh->model->atoms[n]);
		free(rh->model->atoms);
	}
	free(rh->model->activeatoms);
	rh->model->atoms       = NULL;
	rh->model->activeatoms = NULL;
	rh->model->H           = NULL;
	rh->model->Natom = rh->model->Nactiveatom = rh->model->NPRDactive = 0;

	if (rh->model->molecules != NULL) {
		for (n = 0; n < rh->model->Nmolecule; n++) freeMolecule(rh, &rh->model->molecules[n]);
		free(rh->model->molecules);
	}
	free(rh->model->activemols);
	rh->model->molecules  = NULL;
	rh->model->activemols = NULL;
	rh->model->H2 = rh->model->OH = rh->model->CH = NULL;
	rh->model->Nmolecule = rh->model->Nactivemol = 0;

	/* --- The wavelength grid, after the transitions that point into
		   it (SortLambda) --                           -------------- */

	free(rh->model->spectrum.lambda);
	rh->model->spectrum.lambda = NULL;
	rh->model->spectrum.Nspect = 0;

	if (rh->model->rlk_lines != NULL) {
		for (n = 0; n < rh->model->Nrlk; n++) freeZeeman(rh->model->rlk_lines[n].zm);
		free(rh->model->rlk_lines);
	}
	rh->model->rlk_lines          = NULL;
	rh->model->Nrlk               = 0;
	rh->model->kurucz.rlk_read    = FALSE;
	rh->model->kurucz.lines_built = FALSE;
	rh->model->built              = FALSE;

	if (rh->model->elements != NULL) {
		for (n = 0; n < rh->model->Nelem; n++) {
			free(rh->model->elements[n].ionpot);
			if (rh->model->elements[n].pf != NULL) freeMatrix(rh, (void **) rh->model->elements[n].pf);
			free(rh->model->elements[n].mol_index); /* model points into atoms */
		}
		free(rh->model->elements);
		rh->model->elements = NULL;
	}
	free(rh->model->Tpf);
	rh->model->Tpf   = NULL;
	rh->model->Nelem = 0;

	freeModelFiles(rh); /* what the program read (Q-74) */
}
/* ------- end ---------------------------- freeModel.c ------------- */

/* ------- begin -------------------------- freeTables.c ------------ */

void freeTables(void)
{
	/* --- What is left per process: the factorials of the Wigner
		   symbols are a static array (fact, wigner.c). The physics
		   tables are the state's (rh->tables, freed by freeRun, Q-74).
		   The background file map and the per-thread Jgas buffers of
		   readj.c stay until phase 5, which takes the scratch files
		   out of the core. The Jgas buffers are the solver's (Q-88) -- */
}
/* ------- end ---------------------------- freeTables.c ------------ */
