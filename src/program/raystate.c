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
	   (the atmosphere has the n_e of the main run), every ACTIVE species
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
#include "state.h"
#include "store.h"
#include "tables.h"
#include "geometryprogram.h"
#include "atmosread.h"
#include "outputpath.h"

/* The text of the populations file the entries of a ray state name:
   they are read from the main state, and a message that names the file
   says so */

#define POPS_FROM_STATE "(populations of the main run)"

/* ------- begin -------------------------- copySpeciesList.c ------- */

static char *copyString(const char *s)
{
	char *c;

	if (s == NULL) return NULL;
	c = (char *) mallocOrAbort(strlen(s) + 1);
	strcpy(c, s);
	return c;
}

static RHPopsRestart *copyPopsRestart(const RHPopsRestart *r)
{
	RHPopsRestart *c;
	size_t         Npop;

	if (r == NULL) return NULL;
	c          = (RHPopsRestart *) callocOrAbort(1, sizeof(RHPopsRestart));
	c->atmosID = copyString(r->atmosID);
	c->Nlevel  = r->Nlevel;
	c->Nspace  = r->Nspace;
	if (r->n != NULL) {
		Npop = (size_t) r->Nlevel * (size_t) r->Nspace;
		c->n = (double *) mallocOrAbort(Npop * sizeof(double));
		memcpy(c->n, r->n, Npop * sizeof(double));
	}
	return c;
}

/* --- The list of the main state, with its own copies of the strings, for
	   an ACTIVE entry what a restart needs (OLD_POPULATIONS from the
	   state), and the populations that a passive entry read from its file
	   (the entry owns what it read, the atoms borrow it) -- ---------- */

static void copySpeciesList(SpeciesList *to, const SpeciesList *from, bool_t fromState)
{
	int n;

	to->count = from->count;
	to->entry = (from->count > 0) ? (SpeciesEntry *) callocOrAbort(from->count, sizeof(SpeciesEntry)) : NULL;
	for (n = 0; n < from->count; n++) {
		const SpeciesEntry *f = &from->entry[n];
		SpeciesEntry       *t = &to->entry[n];

		*t                  = *f;
		t->file             = copyString(f->file);
		t->populations_file = copyString(f->populations_file);
		t->radrate_file     = copyString(f->radrate_file);
		t->restart          = NULL; /* rhRestartPops makes it */
		if (fromState && f->active) {
			t->initial = OLD_POPULATIONS;
			if (t->populations_file == NULL) t->populations_file = copyString(POPS_FROM_STATE);
		}
	}
}
/* ------- end ---------------------------- copySpeciesList.c ------- */

/* ------- begin -------------------------- copyOptions.c ----------- */

/* --- The memory a keyword can point into: the blocks of a state (the
	   state itself, and its model, atmosphere, solver and tables, which
	   are blocks of their own since Q-85). A target is moved to the same
	   offset in the same block of the ray state. The state comes last:
	   the parts are looked for first -- ------------------------------ */

typedef struct {
	const char *from;
	char       *to;
	size_t      size;
} Block;

#define NBLOCKS 5

static void addBlock(Block *b, int n, const void *from, void *to, size_t size)
{
	b[n].from = (const char *) from;
	b[n].to   = (char *) to;
	b[n].size = size;
}

static void stateBlocks(Block b[NBLOCKS], const RHState *mstate, RHState *ray)
{
	addBlock(b, 0, mstate->model, ray->model, sizeof(RHModel));
	addBlock(b, 1, mstate->atmos, ray->atmos, sizeof(RHAtmos));
	addBlock(b, 2, mstate->solver, ray->solver, sizeof(RHSolver));
	addBlock(b, 3, mstate->tables, ray->tables, sizeof(RHTables));
	addBlock(b, 4, mstate, ray, sizeof(RHState));
}

static char *retarget(const Block b[NBLOCKS], const void *pointer)
{
	const char *p = (const char *) pointer;
	int         n;

	for (n = 0; n < NBLOCKS; n++)
		if (p >= b[n].from && p < b[n].from + b[n].size) return b[n].to + (p - b[n].from);
	return NULL;
}

/* --- The options of the ray state: those of main, then the patches. The
	   keyword table points into the state that owns it: its targets are
	   shifted to the ray state, and the values of the targets are copied: the
	   whole of model.input and the few that are not in it (all listed, and
	   a keyword with another target is an error, so that a new one is
	   not forgotten) -- ---------------------------------------------- */

static rh_status copyKeywordTargets(RHState *ray, const RHState *mstate)
{
	const char  routineName[] = "rhRayStateFrom";
	const char *inputFrom     = (const char *) &mstate->model->input;
	Block       blocks[NBLOCKS];
	int         n;

	stateBlocks(blocks, mstate, ray);

	ray->model->input = mstate->model->input;
	ray->run          = mstate->run;

	/* --- The targets of keywords outside model.input -- ------------- */

	ray->model->rays.Nrays             = mstate->model->rays.Nrays;
	ray->model->rays.angleSet          = mstate->model->rays.angleSet;
	ray->model->hydrostatic            = mstate->model->hydrostatic;
	ray->model->vmicro_char            = mstate->model->vmicro_char;
	ray->model->vmacro_tresh           = mstate->model->vmacro_tresh;
	ray->model->lambda_ref             = mstate->model->lambda_ref;
	ray->model->spectrum.vacuum_to_air = mstate->model->spectrum.vacuum_to_air;
	ray->atmos->H_LTE                  = mstate->atmos->H_LTE;
	ray->atmos->B_char                 = mstate->atmos->B_char;
	ray->options.printCPU              = mstate->options.printCPU;

	for (n = 0; n < mstate->options.Nkeyword; n++) {
		const char *p = (const char *) mstate->options.keyword[n].pointer;

		if (retarget(blocks, p) == NULL)
			return Fail(ray, RH_E_INTERNAL, routineName, "The target of keyword %s is not in the state",
						mstate->options.keyword[n].keyword);
		if (p >= inputFrom && p < inputFrom + sizeof(InputData)) continue;
		if (p == (const char *) &mstate->model->rays.Nrays || p == (const char *) &mstate->model->rays.angleSet ||
			p == (const char *) &mstate->model->hydrostatic || p == (const char *) &mstate->model->vmicro_char ||
			p == (const char *) &mstate->model->vmacro_tresh || p == (const char *) &mstate->model->lambda_ref ||
			p == (const char *) &mstate->model->spectrum.vacuum_to_air || p == (const char *) &mstate->atmos->H_LTE ||
			p == (const char *) &mstate->atmos->B_char || p == (const char *) &mstate->options.printCPU ||
			p == (const char *) &mstate->run.Nthreads)
			continue;
		return Fail(ray, RH_E_INTERNAL, routineName,
					"Keyword %s has a target that a ray state does not copy: add it to copyKeywordTargets (raystate.c)",
					mstate->options.keyword[n].keyword);
	}
	return RH_OK;
}

static rh_status copyOptions(RHState *ray, const RHState *mstate, const RayOptions *dir, enum RestartKind kind)
{
	const char   routineName[] = "rhRayStateFrom";
	Options     *o             = &ray->options;
	const bool_t fromState     = (kind == RESTART_STATE);
	Block        blocks[NBLOCKS];
	int          n;

	RH_TRY(copyKeywordTargets(ray, mstate));

	/* --- The table of keywords: the values of main, the targets of the
		   ray state -- ----------------------------------------------- */

	*o = mstate->options;
	stateBlocks(blocks, mstate, ray);
	for (n = 0; n < o->Nkeyword; n++) {
		o->keyword[n].pointer = retarget(blocks, mstate->options.keyword[n].pointer);
		if (o->keyword[n].pointer == NULL)
			return Fail(ray, RH_E_INTERNAL, routineName, "The target of keyword %s is not in the state",
						o->keyword[n].keyword);
	}

	o->outputRays.entry = NULL; /* the rays of the main run are not those of a ray (Q-80 b) */
	o->outputRays.count = 0;
	copySpeciesList(&o->atoms, &mstate->options.atoms, fromState);
	copySpeciesList(&o->molecules, &mstate->options.molecules, fromState);
	o->kurucz.file = o->kurucz.line = NULL;
	if (mstate->options.kurucz.count > 0 && mstate->options.kurucz.file == NULL)
		return Fail(ray, RH_E_STATE, routineName, "The main run has %d Kurucz line lists but no file names",
					mstate->options.kurucz.count);
	if (mstate->options.kurucz.count > 0) {
		o->kurucz.file = (char **) callocOrAbort(mstate->options.kurucz.count, sizeof(char *));
		if (mstate->options.kurucz.line != NULL) o->kurucz.line = (char **) callocOrAbort(mstate->options.kurucz.count, sizeof(char *));
		for (n = 0; n < mstate->options.kurucz.count; n++) {
			o->kurucz.file[n] = copyString(mstate->options.kurucz.file[n]);
			if (o->kurucz.line != NULL) o->kurucz.line[n] = copyString(mstate->options.kurucz.line[n]);
		}
	}

	/* --- The ray: the direction and the wavelengths of dir -- ------- */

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

	/* --- What a ray from a state is: not what the file of the main run
		   says of restarts, stores and outputs. A ray of files (ray mode
		   with [[output.rays]]) is what the configuration says -- --- */

	InputData *in = &ray->model->input;

	o->outputStats = FALSE; /* the main state writes the statistics */
	if (!fromState) {
		in->grid_set = in->grid_moving = in->grid_polarized = FALSE;
		return RH_OK;
	}

	in->startJ           = OLD_J;
	in->solve_ne         = NONE; /* n_e is the main run's (rhRestartAtmosphere) */
	in->old_background   = FALSE;
	in->background_store = BG_STORE_MEMORY;
	in->prd_store        = PRD_STORE_MEMORY; /* a file store of the PRD weights has file-level state per line (S7) */
	in->imu_store        = IMU_STORE_MEMORY;
	in->JFile[0] = in->JRestartFile[0] = in->ImuRestartFile[0] = in->JgasRestartFile[0] = in->JgasFile[0] = '\0';
	in->outputBRS = in->outputMetals = in->outputMolecules = FALSE;
	in->grid_set = in->grid_moving = in->grid_polarized = FALSE; /* the first atmosphere sets them, as in a new state */
	o->outputStats                                      = FALSE;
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

	return copyOptions(ray, mstate, dir, kind);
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

rh_status rhRunRayFrom(RHState *ray, const RHState *mstate, const GeometryProgram *gp)
{
	AtmosReader   ctx;
	RestartSource src = {RESTART_STATE, mstate};
	rh_status     status;

	RH_TRY(rhCheckOutputDir(ray)); /* before the work, as run mode */
	atmosReaderInit(&ctx);
	status = rhReadData(ray);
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
	atmosReaderInit(&ctx);
	status = rhReadData(ray);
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

/* ------- begin -------------------------- rhRestartAtmosphere.c --- */

rh_status rhRestartAtmosphere(RHState *ray, const RHState *from, const GeometryProgram *gp)
{
	const char routineName[] = "rhRestartAtmosphere";
	size_t     Nspace        = (size_t) ray->atmos->Nspace;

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
	if (from->model->hydrostatic && gp->adopt_depth_scale != NULL) RH_TRY(gp->adopt_depth_scale(ray, from));
	return RH_OK;
}
/* ------- end ---------------------------- rhRestartAtmosphere.c --- */

/* ------- begin -------------------------- rhRestartPops.c --------- */

/* --- What rhReadPopsRestart makes of the files, from the state: the
	   entries that start from OLD_POPULATIONS and have a file (the ACTIVE
	   ones have one: copyOptions), ACTIVE atoms and molecules from the
	   converged n of the main run (what pops.<ID>.out holds), a passive
	   atom from the main entry's own, which was read -- ------------- */

static RHPopsRestart *popsOf(const RHState *from, const double *n, int Nlevel)
{
	RHPopsRestart *r    = (RHPopsRestart *) callocOrAbort(1, sizeof(RHPopsRestart));
	size_t         Npop = (size_t) Nlevel * (size_t) from->atmos->Nspace;

	r->atmosID = copyString(from->atmos->ID);
	r->Nlevel  = Nlevel;
	r->Nspace  = from->atmos->Nspace;
	r->n       = (double *) mallocOrAbort(Npop * sizeof(double));
	memcpy(r->n, n, Npop * sizeof(double));
	return r;
}

rh_status rhRestartPops(RHState *ray, const RHState *from)
{
	const char    routineName[] = "rhRestartPops";
	int           n;
	SpeciesEntry *entry;
	RHState      *mstate = (RHState *) from; /* read only: the accessors take a non-const state */

	for (n = 0; n < ray->options.atoms.count; n++) {
		entry = &ray->options.atoms.entry[n];
		freePopsRestart(entry->restart);
		entry->restart = NULL;
		if (entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		if (!entry->active && n == 0) continue;
		if (entry->active) {
			const Atom *atom = (n < mstate->model->Natom) ? &mstate->model->atoms[n] : NULL;

			if (atom == NULL || !atom->active || atomState(mstate, atom)->n == NULL)
				return Fail(ray, RH_E_STATE, routineName, "Atom %d of the ray state is ACTIVE, but not in the main run", n);
			entry->restart = popsOf(from, atomState(mstate, atom)->n[0], atom->Nlevel);
		} else
			entry->restart = copyPopsRestart(mstate->options.atoms.entry[n].restart);
	}
	for (n = 0; n < ray->options.molecules.count; n++) {
		entry = &ray->options.molecules.entry[n];
		freePopsRestart(entry->restart);
		entry->restart = NULL;
		if (!entry->active || entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		{
			const Molecule *molecule = (n < mstate->model->Nmolecule) ? &mstate->model->molecules[n] : NULL;

			if (molecule == NULL || !molecule->active || moleculeState(mstate, molecule)->nv == NULL)
				return Fail(ray, RH_E_STATE, routineName, "Molecule %d of the ray state is ACTIVE, but not in the main run", n);
			entry->restart = popsOf(from, moleculeState(mstate, molecule)->nv[0], molecule->Nv);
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
	   angle-dependent PRD is not taken from a state: N-78 -- --------- */

rh_status rhRestartJ(RHState *ray, const RHState *from)
{
	const char       routineName[] = "rhRestartJ";
	Radiation       *r             = &ray->solver->radiation;
	const Radiation *f             = &from->solver->radiation;
	size_t           Nvalues       = (size_t) ray->model->spectrum.Nspect * (size_t) ray->atmos->Nspace;

	if (ray->model->NPRDactive > 0 && ray->model->input.PRD_angle_dep == PRD_ANGLE_DEP)
		return Fail(ray, RH_E_INPUT, routineName,
					"A ray from the state of a main run with prd.angle_dependence = \"full\" and active PRD lines needs its"
					" angle-dependent intensities, which are not taken from the state yet (N-78)");
	if (from->model->spectrum.Nspect != ray->model->spectrum.Nspect || from->atmos->Nspace != ray->atmos->Nspace)
		return Fail(ray, RH_E_STATE, routineName,
					"The wavelength grid (%d) or the atmosphere (%d points) of the main run is not that of the ray state"
					" (%d, %d)",
					from->model->spectrum.Nspect, from->atmos->Nspace, ray->model->spectrum.Nspect, ray->atmos->Nspace);
	if (f->J == NULL || (ray->model->input.backgr_pol && f->J20 == NULL))
		return Fail(ray, RH_E_STATE, routineName, "The main run has no mean intensity (J, J20) to lend");

	releaseJRestart(ray);
	r->J_lent      = TRUE;
	r->J_restart   = f->J;
	r->J20_restart = (ray->model->input.backgr_pol) ? f->J20 : NULL;

	freeMatrixClear(ray, (void ***) &r->Jgas_restart);
	if (ray->model->NPRDactive > 0 && ray->model->input.PRD_angle_dep == PRD_ANGLE_APPROX) {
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
		free(atom->radrate_restart);
		atom->radrate_restart = NULL;
		if (!radrateRestartNeeded(ray, atom) || atom->Nprd == 0) continue;

		{
			const Atom *fa = (n < mstate->model->Natom) ? &mstate->model->atoms[n] : NULL;

			if (fa == NULL || !fa->active || fa->Nline != atom->Nline || fa->Ncont != atom->Ncont ||
				from->atmos->Nspace != ray->atmos->Nspace)
				return Fail(ray, RH_E_STATE, routineName, "The rates of atom %s of the main run do not fit the ray state",
							atom->ID);
			Nvalues               = 2 * ((size_t) atom->Nline + (size_t) atom->Ncont) * Nspace;
			to                    = (double *) mallocOrAbort(Nvalues * sizeof(double));
			atom->radrate_restart = to;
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

/* ------- end ---------------------------- raystate.c -------------- */
