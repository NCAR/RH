/* ------- file: -------------------------- raystaterestart.c ----------

	   The fills of a ray state from the state of a main run in this
	   process (Q-80 a, moved from src/program/ by Q-118 a): what a ray
	   reads from restart files when it is made from files, a ray state
	   takes from the arrays of the main state: the populations of the
	   ACTIVE species, J and J20 (lent, not copied: the main run is done
	   with them), Jgas (copied: initSolution copies it itself), the
	   radiative rates, and n_e and n_Htot of the converged run. The main
	   state is read, not changed. Nothing here reads a file (C2): the
	   program's raystate.c (rh_program_main) and the library's own
	   calls both use these.

	   rhRayOptionsFrom is the options of such a state: a copy of the
	   main state's, patched.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "raystaterestart.h"
#include "geometryprogram.h"

/* ------- begin -------------------------- rhMakeSpeciesRecords.c - */

rh_status rhMakeSpeciesRecords(RHState *rh)
{
	/* --- The solver's records of the species of the lists, zeroed, if
		   there are none yet: the populations of an earlier run are read
		   before the model is built (the file names are the options',
		   the data is the solver's, Q-85 a3), and solverSetup, which makes
		   the records from the model's counts (Q-85 a4), keeps what is
		   in them. In the core since Q-118: a ray state fills them from
		   a state's arrays -- ----------------------------------------- */

	if (rh->solver->species.atoms == NULL && rh->options->atoms.count > 0) {
		RH_TRY(RH_CALLOC(rh, rh->solver->species.atoms, rh->options->atoms.count));
		rh->solver->species.Natom = rh->options->atoms.count; /* after the array */
	}
	if (rh->solver->species.molecules == NULL && rh->options->molecules.count > 0) {
		RH_TRY(RH_CALLOC(rh, rh->solver->species.molecules, rh->options->molecules.count));
		rh->solver->species.Nmolecule = rh->options->molecules.count;
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhMakeSpeciesRecords.c - */

/* ------- begin -------------------------- copySpeciesList.c ------- */

static char *copyString(const char *s)
{
	char *c;

	if (s == NULL) return NULL;
	c = (char *) mallocOrAbort(strlen(s) + 1);
	strcpy(c, s);
	return c;
}

static rh_status copyPopsRestart(RHState *rh, const RHPopsRestart *r, RHPopsRestart **out)
{
	RHPopsRestart *c;
	size_t         Npop;

	*out = NULL;
	if (r == NULL) return RH_OK;
	c          = (RHPopsRestart *) callocOrAbort(1, sizeof(RHPopsRestart));
	c->atmosID = copyString(r->atmosID);
	c->Nlevel  = r->Nlevel;
	c->Nspace  = r->Nspace;
	if (r->n != NULL) {
		Npop = (size_t) r->Nlevel * (size_t) r->Nspace;
		if (RH_MALLOC(rh, c->n, Npop) != RH_OK) {
			freePopsRestart(c);
			return RH_E_NOMEM;
		}
		memcpy(c->n, r->n, Npop * sizeof(double));
	}
	*out = c;
	return RH_OK;
}

/* --- An ACTIVE entry of the lists of a ray state starts from
	   OLD_POPULATIONS: rhRestartPops fills them from the state -- --- */

static void patchSpeciesList(SpeciesList *list)
{
	int n;

	for (n = 0; n < list->count; n++)
		if (list->entry[n].active) list->entry[n].initial = OLD_POPULATIONS;
}
/* ------- end ---------------------------- copySpeciesList.c ------- */

/* ------- begin -------------------------- rhRayOptionsFrom.c ------ */

/* --- The options of a ray state: a copy of those of main (optionsCopy:
	   the table holds offsets, the lists and strings are copied), then
	   the patches. The ray's own direction (options->ray, which the
	   program's ray mode reads) is the caller's. fromState: the patches
	   of a ray from the state of main (STARTING_J OLD_J, SOLVE_NE NONE (ITERATION stays),
	   ACTIVE entries OLD_POPULATIONS, the stores in memory, no restart
	   files); a ray of files (RESTART_FILES) keeps what the configuration
	   says -- --------------------------------------------------------- */

rh_status rhRayOptionsFrom(RHState *ray, const RHState *mstate, enum RestartKind kind)
{
	const char   routineName[] = "rhRayStateFrom";
	Options     *o             = ray->options;
	const bool_t fromState     = (kind == RESTART_STATE);
	int          n;

	if (mstate->options->kurucz.count > 0 && mstate->options->kurucz.file == NULL)
		return Fail(ray, RH_E_STATE, routineName, "The main run has %d Kurucz line lists but no file names",
					mstate->options->kurucz.count);
	RH_TRY(optionsCopy(ray, o, mstate->options));

	/* --- The rays of the main run are not those of a ray (Q-80 b) -- */

	for (n = 0; n < o->outputRays.count; n++) free(o->outputRays.entry[n].wave_index);
	free(o->outputRays.entry);
	o->outputRays.entry = NULL;
	o->outputRays.count = 0;
	if (fromState) {
		patchSpeciesList(&o->atoms);
		patchSpeciesList(&o->molecules);
	}
	o->outputStats = FALSE; /* the main state writes the statistics */
	if (!fromState) return RH_OK;

	{
		InputData *in = &ray->options->input;

		in->startJ = OLD_J;
		/* n_e is the main run's (rhRestartAtmosphere: ne_given), solved no more. With ITERATION the ray keeps the
		   setting, which says that the main run's background is the one of its populations (BackgroundOfState,
		   B-152: runRayBody) and keeps the depth arrays of the passive species for it (freePassiveDepthArrays);
		   ONCE and NONE have the background of the main run's setup, and are NONE here */
		if (in->solve_ne != ITERATION) in->solve_ne = NONE;
		in->old_background   = FALSE;
		in->background_store = BG_STORE_MEMORY;
		in->prd_store        = PRD_STORE_MEMORY; /* a file store of the PRD weights has file-level state per line (S7) */
		in->imu_store        = IMU_STORE_MEMORY;
		in->JFile[0] = in->JRestartFile[0] = in->ImuRestartFile[0] = in->JgasRestartFile[0] = in->JgasFile[0] = '\0';
		in->stateRestartFile[0]                                                                               = '\0';
		in->outputBRS = in->outputMetals = in->outputMolecules = FALSE;
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhRayOptionsFrom.c ------ */

/* ------- begin -------------------------- rhRestartAtmosphere.c --- */

rh_status rhRestartAtmosphere(RHState *ray, const RHState *from)
{
	const GeometryProgram *gp            = ray->solver->gprog;
	const char             routineName[] = "rhRestartAtmosphere";
	size_t                 Nspace        = (size_t) ray->atmos->Nspace;

	if (from->atmos->Nspace != ray->atmos->Nspace || from->atmos->ne == NULL || from->atmos->nHtot == NULL ||
		ray->atmos->ne == NULL || ray->atmos->nHtot == NULL)
		return Fail(ray, RH_E_STATE, routineName,
					"The atmosphere of the main run (%d points) does not fit that of the ray state (%d points)",
					from->atmos->Nspace, ray->atmos->Nspace);
	if (strcmp(ray->atmos->ID, from->atmos->ID) != 0)
		return Fail(ray, RH_E_INPUT, routineName,
					"The atmosphere of the ray state (ID \"%s\") is not that of the main run (ID \"%s\")",
					ray->atmos->ID, from->atmos->ID);
	memcpy(ray->atmos->ne, from->atmos->ne, Nspace * sizeof(double));
	memcpy(ray->atmos->nHtot, from->atmos->nHtot, Nspace * sizeof(double));
	ray->solver->background.ne_given = TRUE; /* as rhReadStateAtmosphere: Background() does not solve it */
	if (from->model->hydrostatic && gp != NULL && gp->adopt_depth_scale != NULL) RH_TRY(gp->adopt_depth_scale(ray, from));
	return RH_OK;
}
/* ------- end ---------------------------- rhRestartAtmosphere.c --- */

/* ------- begin -------------------------- rhRestartPops.c --------- */

/* --- What rhReadPopsRestart makes of the files, from the state: the
	   entries that start from OLD_POPULATIONS (the ACTIVE ones do:
	   rhRayOptionsFrom), ACTIVE atoms and molecules from the converged n
	   of the main run (what pops.<ID>.out holds; no file name is
	   involved), a passive atom from the main entry's own, which was
	   read -- ---------------------------------------------------- */

static rh_status popsOf(RHState *rh, const RHState *from, const double *n, int Nlevel, RHPopsRestart **out)
{
	RHPopsRestart *r    = (RHPopsRestart *) callocOrAbort(1, sizeof(RHPopsRestart));
	size_t         Npop = (size_t) Nlevel * (size_t) from->atmos->Nspace;

	*out       = NULL;
	r->atmosID = copyString(from->atmos->ID);
	r->Nlevel  = Nlevel;
	r->Nspace  = from->atmos->Nspace;
	if (RH_MALLOC(rh, r->n, Npop) != RH_OK) {
		freePopsRestart(r);
		return RH_E_NOMEM;
	}
	memcpy(r->n, n, Npop * sizeof(double));
	*out = r;
	return RH_OK;
}

rh_status rhRestartPops(RHState *ray, const RHState *from)
{
	const char    routineName[] = "rhRestartPops";
	int           n;
	SpeciesEntry *entry;
	RHState      *mstate = (RHState *) from; /* read only: the accessors take a non-const state */

	RH_TRY(rhMakeSpeciesRecords(ray));
	for (n = 0; n < ray->options->atoms.count; n++) {
		entry = &ray->options->atoms.entry[n];
		freePopsRestart(ray->solver->species.atoms[n].pops_restart);
		ray->solver->species.atoms[n].pops_restart = NULL;
		if (entry->initial != OLD_POPULATIONS) continue;
		if (!entry->active && n == 0) continue;
		if (entry->active) {
			const Atom *atom = (n < mstate->model->Natom) ? &mstate->model->atoms[n] : NULL;

			if (atom == NULL || !atom->active || atomState(mstate, atom)->n == NULL)
				return Fail(ray, RH_E_STATE, routineName, "Atom %d of the ray state is ACTIVE, but not in the main run", n);
			RH_TRY(popsOf(ray, from, atomState(mstate, atom)->n[0], atom->Nlevel, &ray->solver->species.atoms[n].pops_restart));
			ray->solver->species.atoms[n].restartPops = TRUE; /* the model's atom starts from its own initial_solution: not this state */
		} else if (n < mstate->solver->species.Natom)
			RH_TRY(copyPopsRestart(ray, mstate->solver->species.atoms[n].pops_restart, &ray->solver->species.atoms[n].pops_restart));
	}
	for (n = 0; n < ray->options->molecules.count; n++) {
		entry = &ray->options->molecules.entry[n];
		freePopsRestart(ray->solver->species.molecules[n].pops_restart);
		ray->solver->species.molecules[n].pops_restart = NULL;
		if (!entry->active || entry->initial != OLD_POPULATIONS) continue;
		{
			const Molecule *molecule = (n < mstate->model->Nmolecule) ? &mstate->model->molecules[n] : NULL;

			if (molecule == NULL || !molecule->active || moleculeState(mstate, molecule)->nv == NULL)
				return Fail(ray, RH_E_STATE, routineName, "Molecule %d of the ray state is ACTIVE, but not in the main run", n);
			RH_TRY(popsOf(ray, from, moleculeState(mstate, molecule)->nv[0], molecule->Nv,
						  &ray->solver->species.molecules[n].pops_restart));
			ray->solver->species.molecules[n].restartPops = TRUE;
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhRestartPops.c --------- */

/* ------- begin -------------------------- rhRestartJ.c ------------ */

/* --- J and J20 lent to the ray state (radiation.J_lent: nothing here
	   frees them, the ray's formal solution does not write them,
	   updateJ is FALSE), Jgas copied: initSolution copies Jgas_restart
	   into the Jgas of the state and frees it. The Imu of full
	   angle-dependent PRD is the main run's store, lent with its
	   quadrature (prd_in, imu_lent): Q-152 -- --------------------- */

rh_status rhRestartJ(RHState *ray, const RHState *from)
{
	const char       routineName[] = "rhRestartJ";
	Radiation       *r             = &ray->solver->radiation;
	const Radiation *f             = &from->solver->radiation;
	size_t           Nvalues       = (size_t) ray->model->spectrum.Nspect * (size_t) ray->atmos->Nspace;

	if (from->model->spectrum.Nspect != ray->model->spectrum.Nspect || from->atmos->Nspace != ray->atmos->Nspace)
		return Fail(ray, RH_E_STATE, routineName,
					"The wavelength grid (%d) or the atmosphere (%d points) of the main run is not that of the ray state"
					" (%d, %d)",
					from->model->spectrum.Nspect, from->atmos->Nspace, ray->model->spectrum.Nspect, ray->atmos->Nspace);
	if (f->J == NULL || (ray->options->input.backgr_pol && f->J20 == NULL))
		return Fail(ray, RH_E_STATE, routineName, "The main run has no mean intensity (J, J20) to lend");

	/* --- Full angle-dependent PRD (N-78, Q-152): the ray's direction is the outgoing one; the incoming ones are
		   the main run's, and their intensities its Imu store, which the ray state reads and does not touch -- */

	if (ray->model->NPRDactive > 0 && ray->options->input.PRD_angle_dep == PRD_ANGLE_DEP) {
		if (f->imu_store == NULL)
			return Fail(ray, RH_E_STATE, routineName, "The main run has no Imu (prd.angle_dependence = \"full\") to read");
		r->prd_in       = prdIncoming(from);
		r->prd_in.owned = FALSE;
		r->imu_store    = f->imu_store;
		r->imu_lent     = TRUE;
	}

	releaseJRestart(ray);
	r->J_lent      = TRUE;
	r->J_restart   = f->J;
	r->J20_restart = (ray->options->input.backgr_pol) ? f->J20 : NULL;

	freeMatrixClear(ray, (void ***) &r->Jgas_restart);
	if (ray->model->NPRDactive > 0 && ray->options->input.PRD_angle_dep == PRD_ANGLE_APPROX) {
		if (f->Jgas == NULL) return Fail(ray, RH_E_STATE, routineName, "The main run has no Jgas to copy");
		RH_TRY(allocMatrixDouble(ray, ray->model->spectrum.Nspect, ray->atmos->Nspace, &r->Jgas_restart));
		memcpy(&r->Jgas_restart[0][0], &f->Jgas[0][0], Nvalues * sizeof(double));
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhRestartJ.c ------------ */

/* ------- begin -------------------------- rhRestartRates.c -------- */

/* --- The rates rhReadRadrateRestart reads, copied from the main run in the
	   layout of radrate.<ID>.out (per line, then per continuum, Rij and
	   Rji), for the atoms radrateRestartNeeded names and that have PRD
	   lines (restoreRadRate asks no rates of the others, and a ray's solve
	   does not use them) -- --------------------------------------- */

rh_status rhRestartRates(RHState *ray, const RHState *from)
{
	const char routineName[] = "rhRestartRates";
	RHState   *mstate        = (RHState *) from; /* read only */
	Atom      *atom;
	size_t     Nspace = (size_t) ray->atmos->Nspace, Nvalues;
	int        n, kr;
	double    *to;

	for (n = 0; n < ray->model->Natom; n++) {
		atom = &ray->model->atoms[n];
		free(atomState(ray, atom)->radrate_restart);
		atomState(ray, atom)->radrate_restart = NULL;
		if (!radrateRestartNeeded(ray, atom) || atom->Nprd == 0) continue;

		{
			const Atom *fa = (n < mstate->model->Natom) ? &mstate->model->atoms[n] : NULL;

			if (fa == NULL || !fa->active || fa->Nline != atom->Nline || fa->Ncont != atom->Ncont ||
				from->atmos->Nspace != ray->atmos->Nspace)
				return Fail(ray, RH_E_STATE, routineName, "The rates of atom %s of the main run do not fit the ray state",
							atom->ID);
			Nvalues = 2 * ((size_t) atom->Nline + (size_t) atom->Ncont) * Nspace;
			to      = NULL;
			RH_TRY(RH_MALLOC(ray, to, Nvalues)); /* radrate_restart is NULL: freed above */
			atomState(ray, atom)->radrate_restart = to;
			for (kr = 0; kr < fa->Nline; kr++) {
				memcpy(to, lineState(mstate, &fa->line[kr])->Rij, Nspace * sizeof(double));
				to += Nspace;
				memcpy(to, lineState(mstate, &fa->line[kr])->Rji, Nspace * sizeof(double));
				to += Nspace;
			}
			for (kr = 0; kr < fa->Ncont; kr++) {
				memcpy(to, continuumState(mstate, &fa->continuum[kr])->Rij, Nspace * sizeof(double));
				to += Nspace;
				memcpy(to, continuumState(mstate, &fa->continuum[kr])->Rji, Nspace * sizeof(double));
				to += Nspace;
			}
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- rhRestartRates.c -------- */

/* ------- begin -------------------------- rhRayHooks.c ------------ */

/* --- The fills as the hooks of rhSetAtmos, with RHSetAtmosParams.user the
	   main state (const): afterBuild adopts n_e and n_Htot right after the
	   atmosphere is built, before the background is (setatmos.c), and
	   beforeArrays hands the populations to the solver's records -- -- */

rh_status rhRayAfterBuild(RHState *ray, void *from)
{
	return rhRestartAtmosphere(ray, (const RHState *) from);
}

rh_status rhRayBeforeArrays(RHState *ray, void *from)
{
	return rhRestartPops(ray, (const RHState *) from);
}
/* ------- end ---------------------------- rhRayHooks.c ------------ */

/* ------- end ---------------------------- raystaterestart.c ----------- */
