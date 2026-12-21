/* ------- file: -------------------------- raystate.c ---------------

	   The ray run as a state of its own (Q-80 a, phase 5 of the library
	   track): a ray of a converged main run, solved in a new RHState
	   that is built from the main state in this process instead of from
	   the files of the main run. It is ray mode's code (runRayBody,
	   ray.c) with RESTART_STATE as the source of what ray mode reads
	   from restart files: the populations of the ACTIVE species, J and
	   J20 (lent, not copied: the main run is done with them), Jgas
	   (copied: initSolution copies it itself), the radiative rates, and
	   n_e and n_Htot of the converged run. The main state is read, not
	   changed; the two states share no memory but the lent J, and the
	   log file.

	   The options are those of the main run, copied and patched (not
	   read again: the configuration is not kept, and a ray configuration
	   has its own rules): mode ray, STARTING_J = OLD_J, SOLVE_NE = NONE
	   (the atmosphere has the n_e of the main run; ITERATION stays, B-152), every ACTIVE species
	   OLD_POPULATIONS from the state, the stores in memory, nothing
	   written but the ray.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "statistics.h"
#include "inputs.h"
#include "error.h"
#include "program.h"
#include "build.h"
#include "state.h"
#include "store.h"
#include "tables.h"
#include "geometryprogram.h"
#include "atmosread.h"
#include "outputpath.h"
#include "options.h"
#include "raystaterestart.h"

/* The text of the populations file the entries of a ray state name:
   they are read from the main state, and a message that names the file
   says so */

#define POPS_FROM_STATE "(populations of the main run)"

/* ------- begin -------------------------- copyOptions.c ----------- */

/* --- The files a ray state's ACTIVE entries name. The fill takes the
	   populations from the state's arrays (rhRestartPops names no file),
	   but the readers of the species (readAtomicModels) want a name for an
	   entry that starts from OLD_POPULATIONS -- ---------------------- */

static void nameFromState(SpeciesList *list)
{
	int n;

	for (n = 0; n < list->count; n++) {
		SpeciesEntry *t = &list->entry[n];

		if (t->active && t->populations_file == NULL) {
			t->populations_file = (char *) mallocOrAbort(strlen(POPS_FROM_STATE) + 1);
			strcpy(t->populations_file, POPS_FROM_STATE);
		}
	}
}

/* --- The options of the ray state: the core's copy and patches
	   (rhRayOptionsFrom), then the direction of the ray -- ---------- */

static rh_status copyOptions(RHState *ray, const RHState *mstate, const RayOptions *dir, enum RestartKind kind)
{
	const char routineName[] = "rhRayStateFrom";
	Options   *o             = ray->options;

	RH_TRY(rhRayOptionsFrom(ray, mstate, kind));
	if (kind == RESTART_STATE) {
		nameFromState(&o->atoms);
		nameFromState(&o->molecules);
	}

	/* --- The ray: the direction and the wavelengths of dir -- ------- */

	free(o->ray.wave_index);
	o->ray            = *dir;
	o->ray.wave_index = NULL;
	RH_TRY(rayCheckCosines(ray, routineName, &o->ray)); /* the checks of ray.input, and the derived cosine */
	if (dir->Nspect < 0)
		return Fail(ray, RH_E_INPUT, routineName, "The number of wavelengths of the ray is %d: it cannot be negative",
					dir->Nspect);
	if (dir->Nspect > 0) {
		if (dir->wave_index == NULL)
			return Fail(ray, RH_E_INPUT, routineName, "The ray has %d wavelengths but no indices", dir->Nspect);
		o->ray.wave_index = (int *) mallocOrAbort((size_t) dir->Nspect * sizeof(int));
		memcpy(o->ray.wave_index, dir->wave_index, (size_t) dir->Nspect * sizeof(int));
	}
	o->ray.read = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- copyOptions.c ----------- */

/* ------- begin -------------------------- rhRayStateFrom.c -------- */

static rh_status rayStateWith(RHState *ray, const RHState *mstate, const GeometryProgram *gp, const RayOptions *dir,
							  enum RestartKind kind)
{
	const char             routineName[] = "rhRayStateFrom";
	const GeometryProgram *selected;

	ray->model->topology         = mstate->model->topology; /* ray is a fresh state (rhStateCreate) */
	ray->commandline             = mstate->commandline;     /* by value; the log file is shared */
	ray->readHooks               = mstate->readHooks;
	ray->loader                  = mstate->loader;
	ray->commandline.mode        = RUN_MODE_RAY;
	ray->commandline.restartJgas = FALSE;
	ray->stats.startWall         = wallClock();
	RH_TRY(rhSelectGeometry(ray, &selected));
	if (selected != gp) return Fail(ray, RH_E_INPUT, routineName, "The geometry program is not that of the main run");

	ray->atmos->grid      = (struct Grid *) calloc(1, gp->grid_size);
	ray->solver->geometry = (struct Geometry *) calloc(1, gp->geometry_size);
	if (ray->atmos->grid == NULL || ray->solver->geometry == NULL)
		return Fail(ray, RH_E_NOMEM, routineName, "No memory for the grid and the geometry");
	gp->link_geometry(ray);

	RH_TRY(copyOptions(ray, mstate, dir, kind));
	RH_TRY(optionsApply(ray)); /* the values derived from the options (the rays, H_LTE, the threads...) */

	/* --- The tables are read once: the ray state takes a reference on
		   those of the main state, when it has read them (Q-85 a4). Its
		   options are its own copy and its model its own, since its
		   rays differ -- ---------------------------------------------- */

	if (mstate->tables != NULL && mstate->tables->read) rhStateUseTables(ray, mstate->tables);
	return RH_OK;
}

rh_status rhRayStateFrom(RHState *ray, const RHState *mstate, const GeometryProgram *gp, const RayOptions *dir)
{
	return rayStateWith(ray, mstate, gp, dir, RESTART_STATE);
}

rh_status rhRayStateFromFiles(RHState *ray, const RHState *mstate, const GeometryProgram *gp, const RayOptions *dir)
{
	return rayStateWith(ray, mstate, gp, dir, RESTART_FILES);
}
/* ------- end ---------------------------- rhRayStateFrom.c -------- */

/* ------- begin -------------------------- rhRunRayFrom.c ---------- */

/* --- What a ray state reads before it is built: the model files and the
	   species, and the tables unless it shares those of the main state
	   (rayStateWith); rhReadData for a state that reads them itself -- */

static rh_status readRayData(RHState *ray)
{
	if (!ray->tables->read) RH_TRY(rhReadTables(ray));
	RH_TRY(rhReadModelFiles(ray));
	return rhReadSpecies(ray);
}

rh_status rhRunRayFrom(RHState *ray, const RHState *mstate, const GeometryProgram *gp)
{
	AtmosReader   ctx;
	RestartSource src = {RESTART_STATE, mstate};
	rh_status     status;

	RH_TRY(rhCheckOutputDir(ray)); /* before the work, as run mode */
	RH_TRY(rhCheckStorageDir(ray));
	atmosReaderInit(&ctx);
	status = readRayData(ray);
	if (status == RH_OK) status = rhAttachStores(ray);
	if (status == RH_OK) status = runRayBody(ray, gp, &ctx, &src);
	atmosReaderClose(&ctx);
	return status;
}

/* --- The same from the files of an earlier run (ray mode with [[output.rays]]),
	   in a state built by rhRayStateFromFiles -- ------------------- */

rh_status rhRunRayFiles(RHState *ray, const GeometryProgram *gp)
{
	AtmosReader   ctx;
	RestartSource src = {RESTART_FILES, NULL};
	rh_status     status;

	RH_TRY(rhCheckOutputDir(ray));
	RH_TRY(rhCheckStorageDir(ray));
	atmosReaderInit(&ctx);
	status = readRayData(ray);
	if (status == RH_OK) status = rhAttachStores(ray);
	if (status == RH_OK) status = runRayBody(ray, gp, &ctx, &src);
	atmosReaderClose(&ctx);
	return status;
}
/* ------- end ---------------------------- rhRunRayFrom.c ---------- */

/* ------- begin -------------------------- rhRayStateFree.c -------- */

void rhRayStateFree(RHState *ray, const GeometryProgram *gp)
{
	if (ray->ops == NULL) {
		freeRun(ray); /* no geometry was selected: nothing of it was made */
		return;
	}
	rhFreeProgramState(ray, gp); /* what a failed rhRayStateFrom did not make is NULL, and left alone */
}
/* ------- end ---------------------------- rhRayStateFree.c -------- */

/* ------- end ---------------------------- raystate.c -------------- */
