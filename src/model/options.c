/* ------- file: -------------------------- options.c ---------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Sep 22 16:09:49 2025 --

	   --------------------------                      ----------RH-- */

/* --- The options object (Q-71, phase 5 of the library track; F-24):
	   rh->options (a block of its own, Q-85) holds the values of the
	   configuration, which the TOML reader (readtoml.c) writes.
	   optionsInit gives them their defaults, optionsFinish makes the
	   defaults that depend on other values (optionsDerive), and
	   optionsApply the values derived from them. The keyword table of
	   the legacy front end is rh-convert's (src/convert/legacykeywords.c,
	   F-24 Q-163) -- --------------------------------------------- */

#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "constant.h"
#include "statistics.h"
#include "inputs.h"
#include "anderson.h"
#include "error.h"
#include "state.h"
#include "options.h"

/* --- BACKGROUND_ITER_LIMIT by default, times min(ITER_LIMIT,
	   ERROR_LIMIT) (N-65) --                         -------------- */

#define BG_LIMIT_FACTOR 0.1

/* --- Function prototypes --                          -------------- */

static void inputDefaults(Options *options);

/* --- A key given in the input, not derived (F-24, Q-162) -- ------- */

static inline bool_t keyGiven(const Options *options, enum OptionKey key)
{
	return options->keySet[key] == KEY_SET;
}

/* ------- begin -------------------------- optionsInit ------------- */

/* --- The values at their defaults (as code), keySet all KEY_UNSET -- */

void optionsInit(RHState *rh)
{
	optionsFree(rh->options); /* the lists of an earlier read */
	{
		int refs = rh->options->refs; /* the references are not the table's */

		memset(rh->options, 0, sizeof(*rh->options));
		rh->options->refs = refs;
	}
	inputDefaults(rh->options);
}

/* --- The defaults of the values, as the setters of rh-convert make them of the default
	   strings of its keyword table (F-24, Q-162: the TOML reader writes the
	   values and runs no setter; tests/unit/test_config.c checks that the
	   two agree). What is not here is zero, FALSE or empty (memset in
	   optionsInit): the required keywords, and the keys that have no
	   keyword, whose defaults are the TOML reader's (readtoml.c) -- --- */

static void inputDefaults(Options *options)
{
	InputData *in = &options->input;

	in->Nrays = 0;
	initAngleSet(&in->angleSet);
	strcpy(in->Itop, "none");
	strcpy(in->wavetable_input, "none");
	in->NonICE = FALSE;

	in->NmaxScatter     = 5;
	in->bg_NmaxIter     = 50;
	in->bg_iterLimit    = 0.0;
	in->bg_depth        = 3;
	in->bg_operator     = BG_OPERATOR_TRIDIAGONAL;
	in->bg_linearAlbedo = 0.9;
	in->bg_linearTau    = 1.0;

	in->isum            = 0;
	in->iterLimit       = 0.0;
	in->errorLimit      = 0.0;
	in->Ngdelay         = 0;
	in->Ngorder         = 0;
	in->Ngperiod        = 1;
	in->accelerate_mols = FALSE;
	in->CR_Nstep        = 0;
	in->CR_factor       = 1.0;

	in->PRD_NmaxIter       = 3;
	in->PRDiterLimit       = 1.0E-2;
	in->PRD_damping        = 0.7;
	in->PRD_rebuild_factor = 1.0;
	in->PRD_angle_switch   = 10.0;
	in->PRD_Ngdelay        = 0;
	in->PRD_Ngorder        = 0;
	in->PRD_Ngperiod       = 1;
	in->PRD_angle_dep      = PRD_ANGLE_AVER;
	in->prdh_limit_mem     = FALSE;
	in->XRD                = FALSE;

	strcpy(in->background_ray_File, "background.ray");
	in->old_background    = FALSE;
	in->background_double = FALSE;
	in->H_LTE             = FALSE;
	in->hydrostatic       = FALSE;
	strcpy(in->KuruczData, "none");
	in->rlkscatter = FALSE;
	in->solve_ne   = NONE;

	in->solver                    = SOLVER_ANDERSON;
	in->Anderson_depth            = 10;
	in->Anderson_delay            = 2;
	in->Anderson_cond_max         = 1.0E+08;
	in->Anderson_safeguard        = 1.0;
	in->Anderson_safeguard_window = 10;
	in->Anderson_variables        = VARIABLES_LOG;
	in->Anderson_coefficients     = ANDERSON_GLOBAL;
	in->Anderson_extrapolate      = EXTRAPOLATE_POPULATIONS_RHO;
	in->Newton_noise              = 1.0E-10;
	in->Newton_krylov_max         = 20;
	in->Newton_eta_max            = 0.9;
	in->Newton_variables          = VARIABLES_LOG;
	strcpy(in->fudgeData, "none");
	in->metallicity = 0.0;

	strcpy(in->atmos_output, "atmos.out");
	strcpy(in->geometry_output, "geometry.out");
	strcpy(in->spectrum_output, "spectrum.out");
	strcpy(in->opac_output, "none");
	strcpy(in->radrateFile, "none");
	strcpy(in->collrateFile, "none");
	strcpy(in->dampingFile, "none");
	strcpy(in->coolingFile, "none");

	in->vmacro_tresh_kms = 0.0;
	in->lambda_ref       = 500.0;
	in->vacuum_to_air    = FALSE;

	strcpy(in->Stokes_input, "none");
	in->B_char                   = 0.0;
	in->StokesMode               = NO_STOKES;
	in->magneto_optical          = TRUE;
	in->backgr_pol               = FALSE;
	in->RLK_explicit             = FALSE;
	in->xdr_endian               = TRUE;
	in->S_interpolation          = S_BEZIER3;
	in->S_interpolation_stokes   = DELO_BEZIER3;
	in->S_interpolation_longchar = S_LINEAR;
	in->interpolate_2D           = BEZIER_2D;
	in->interpolate_3D           = BICUBIC_3D;

	options->printCPU    = FALSE;
	in->Nthreads         = 1;
	in->limit_memory     = FALSE;
	in->allow_passive_bb = TRUE;
}
/* ------- end ---------------------------- optionsInit ------------- */

/* ------- begin -------------------------- optionsFree ------------- */

static void freeSpeciesList(SpeciesList *list)
{
	int n;

	for (n = 0; n < list->count; n++) {
		free(list->entry[n].file);
		free(list->entry[n].populations_file);
		free(list->entry[n].radrate_file);
	}
	free(list->entry);
	list->entry = NULL;
	list->count = 0;
}

void optionsFree(Options *o)
{
	int n;

	freeSpeciesList(&o->atoms);
	freeSpeciesList(&o->molecules);
	for (n = 0; n < o->kurucz.count; n++) {
		free(o->kurucz.file[n]);
		if (o->kurucz.line != NULL) free(o->kurucz.line[n]);
	}
	free(o->kurucz.file);
	free(o->kurucz.line);
	o->kurucz.file  = NULL;
	o->kurucz.line  = NULL;
	o->kurucz.count = 0;
	o->kurucz.named = FALSE;
	free(o->ray.wave_index);
	o->ray.wave_index = NULL;
	o->ray.Nspect     = 0;
	free(o->convertedConfig);
	o->convertedConfig = NULL;
	for (n = 0; n < o->outputRays.count; n++) free(o->outputRays.entry[n].wave_index);
	free(o->outputRays.entry);
	o->outputRays.entry = NULL;
	o->outputRays.count = 0;
}
/* ------- end ---------------------------- optionsFree ------------- */

/* ------- begin -------------------------- optionsRetain ----------- */

Options *optionsRetain(Options *o)
{
	if (o != NULL) atomic_fetch_add_explicit(&o->refs, 1, memory_order_relaxed);
	return o;
}

void optionsRelease(Options *o)
{
	if (o == NULL) return;
	RH_ASSERT(NULL, atomic_load(&o->refs) > 0, "optionsRelease", "an options object is released more often than retained");
	if (atomic_fetch_sub_explicit(&o->refs, 1, memory_order_release) > 1) return;
	atomic_thread_fence(memory_order_acquire);
	optionsFree(o);
	free(o);
}
/* ------- end ---------------------------- optionsRetain ----------- */

/* ------- begin -------------------------- optionsCopy ------------- */

/* --- A deep copy (Q-85, part 2): the table holds offsets, so the
	   struct copy of dst is valid as it is; what src owns through
	   pointers is copied: the entries of the species lists (the strings
	   and the populations of an earlier run), the Kurucz list, the
	   wavelength indices of the ray and of the rays of the output -- */

static char *copyText(const char *s)
{
	char *c;

	if (s == NULL) return NULL;
	c = (char *) mallocOrAbort(strlen(s) + 1);
	strcpy(c, s);
	return c;
}

static rh_status copyIndices(RHState *rh, const int *w, int N, int **out)
{
	int *indices = NULL;

	*out = NULL;
	if (w == NULL || N <= 0) return RH_OK;
	RH_TRY(RH_MALLOC(rh, indices, N));
	memcpy(indices, w, (size_t) N * sizeof(int));
	*out = indices;
	return RH_OK;
}

static rh_status copySpecies(RHState *rh, SpeciesList *to, const SpeciesList *from)
{
	int n;

	to->entry = NULL;
	to->count = 0;
	if (from->count <= 0) return RH_OK;
	RH_TRY(RH_CALLOC(rh, to->entry, from->count));
	to->count = from->count; /* the entries are zeroed: a partly filled list is freeable */
	for (n = 0; n < to->count; n++) {
		const SpeciesEntry *f = &from->entry[n];
		SpeciesEntry       *t = &to->entry[n];

		*t                  = *f;
		t->file             = copyText(f->file);
		t->populations_file = copyText(f->populations_file);
		t->radrate_file     = copyText(f->radrate_file);
	}
	return RH_OK;
}

/* --- rh: the state that records a failure (RH_E_NOMEM); on failure dst
	   is partly built and freeable by optionsFree (no pointer of src
	   is left in it, no count claims an entry that does not exist) -- */

rh_status optionsCopy(RHState *rh, Options *dst, const Options *src)
{
	int n;

	RH_ASSERT(NULL, dst != src, "optionsCopy", "an options object is copied to itself");
	optionsFree(dst);
	{
		int refs = dst->refs; /* the references are those of dst */

		*dst      = *src;
		dst->refs = refs;
	}

	/* --- What dst took from src by the struct copy belongs to src -- */

	dst->atoms.entry = dst->molecules.entry = NULL;
	dst->atoms.count = dst->molecules.count = 0;
	dst->kurucz.file = dst->kurucz.line = NULL;
	dst->kurucz.count                   = 0;
	dst->ray.wave_index                 = NULL;
	dst->outputRays.entry               = NULL;
	dst->outputRays.count               = 0;
	dst->convertedConfig                = copyText(src->convertedConfig);

	RH_TRY(copySpecies(rh, &dst->atoms, &src->atoms));
	RH_TRY(copySpecies(rh, &dst->molecules, &src->molecules));
	if (src->kurucz.count > 0) {
		if (src->kurucz.file != NULL) RH_TRY(RH_CALLOC(rh, dst->kurucz.file, src->kurucz.count));
		if (src->kurucz.line != NULL) {
			rh_status status = RH_CALLOC(rh, dst->kurucz.line, src->kurucz.count);

			if (status != RH_OK) {
				free(dst->kurucz.file);
				dst->kurucz.file = NULL;
				return status;
			}
		}
		dst->kurucz.count = src->kurucz.count; /* the arrays are zeroed: the loop may stop anywhere */
		for (n = 0; n < src->kurucz.count; n++) {
			if (dst->kurucz.file != NULL) dst->kurucz.file[n] = copyText(src->kurucz.file[n]);
			if (dst->kurucz.line != NULL) dst->kurucz.line[n] = copyText(src->kurucz.line[n]);
		}
	}
	RH_TRY(copyIndices(rh, src->ray.wave_index, src->ray.Nspect, &dst->ray.wave_index));
	if (src->outputRays.count > 0) {
		RH_TRY(RH_CALLOC(rh, dst->outputRays.entry, src->outputRays.count));
		dst->outputRays.count = src->outputRays.count; /* zeroed entries: freeable at any point */
		for (n = 0; n < src->outputRays.count; n++) {
			dst->outputRays.entry[n]            = src->outputRays.entry[n];
			dst->outputRays.entry[n].wave_index = NULL;
			RH_TRY(copyIndices(rh, src->outputRays.entry[n].wave_index, src->outputRays.entry[n].Nspect,
							   &dst->outputRays.entry[n].wave_index));
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- optionsCopy ------------- */

/* ------- begin -------------------------- optionsDerive ----------- */

/* --- The defaults that depend on other values, and the unit conversion:
	   what every run needs after the values are in the options, whatever
	   front end put them there. Reads keySet of the keys that the rules
	   need (given in the input); writes solver_default,
	   Anderson_extrapolate_default, iterLimit_set, bg_NmaxIter_set and
	   given, marks the keys it derives KEY_DERIVED, and makes
	   vmicro_char and vmacro_tresh in m/s from the values in km/s. Runs
	   once, after the values are in (optionsFinish; rh-convert's
	   legacyFinish).
	   topology: the geometry of the model (the 1-D rule of NRAYS, the
	   default formal solver of 2-D and 3-D) -- --- */

rh_status optionsDerive(Options *options, enum Topology topology)
{
	options->given.Nrays             = options->input.Nrays;
	options->given.background_double = options->input.background_double;

	/* --- 1-D plane parallel: one ray with SET_VERTICAL (muz = 1) and
		   with SET_EDDINGTON (muz = 1/sqrt(3)), whatever NRAYS says -- */

	if (topology == ONE_D_PLANE &&
		(options->input.angleSet.set == SET_VERTICAL ||
		 options->input.angleSet.set == SET_EDDINGTON))
		options->input.Nrays = 1;

	/* --- The formal solver of the source function: the G2 step
		   ("bezier2_path", N-92) in 2-D and 3-D, the Bezier step
		   ("bezier3") elsewhere (N-94) -- ------------------------- */

	if ((topology == TWO_D_PLANE || topology == THREE_D_PLANE) && !keyGiven(options, KEY_FORMAL_SOLUTION_SOURCE)) {
		options->input.S_interpolation              = S_BEZIER2_PATH;
		options->keySet[KEY_FORMAL_SOLUTION_SOURCE] = KEY_DERIVED;
	}

	/* --- The messages of the solver checks say when the solver is the
		   default, so that a keyword file written for the old default
		   (NG) explains itself (S-10) -- ------------------------- */

	options->input.solver_default               = !keyGiven(options, KEY_SOLVER_METHOD);
	options->input.Anderson_extrapolate_default = !keyGiven(options, KEY_SOLVER_ANDERSON_EXTRAPOLATE);

	/* --- ITER_LIMIT and ERROR_LIMIT (N-3, docs/SOLVER.md). ITER_LIMIT
		   tests the residual of the populations, ERROR_LIMIT the
		   estimated error of the state (ANDERSON and NEWTON_KRYLOV
		   only). ERROR_LIMIT alone: ITER_LIMIT (also the limit of the
		   background-scattering iterations) takes its value; ERROR_LIMIT
		   unset is 0 -- ---------------------------------------- */

	options->input.iterLimit_set = keyGiven(options, KEY_SOLVER_ITER_LIMIT);
	if (!keyGiven(options, KEY_SOLVER_ERROR_LIMIT))
		options->input.errorLimit = 0.0;
	if (!options->input.iterLimit_set && options->input.errorLimit > 0.0) {
		options->input.iterLimit               = options->input.errorLimit;
		options->keySet[KEY_SOLVER_ITER_LIMIT] = KEY_DERIVED;
	}

	/* --- Background scattering at each wavelength (N-51, bgscatter.c):
		   BACKGROUND_ITER_LIMIT defaults to BG_LIMIT_FACTOR times the
		   tighter of ITER_LIMIT and ERROR_LIMIT, so that the J it leaves
		   is well inside what the solver tests; ERROR_LIMIT alone used
		   to set it, which loosened it when ERROR_LIMIT was added
		   (N-65). With NEWTON_KRYLOV at most NEWTON_NOISE: the finite
		   differences of Newton assume G that smooth, and an inner
		   iteration that stops on a limit makes G noisy at that level
		   (N-65, N-66) -- --                             -------------- */

	options->input.bg_NmaxIter_set = keyGiven(options, KEY_BACKGROUND_SCATTERING_N_MAX_ITER);
	if (!keyGiven(options, KEY_BACKGROUND_SCATTERING_ITER_LIMIT)) {
		double target = options->input.iterLimit;

		if (options->input.errorLimit > 0.0 && !(target > 0.0 && target <= options->input.errorLimit))
			target = options->input.errorLimit;
		options->input.bg_iterLimit = BG_LIMIT_FACTOR * target;
		if (options->input.solver == SOLVER_NEWTON_KRYLOV &&
			options->input.Newton_noise < options->input.bg_iterLimit)
			options->input.bg_iterLimit = options->input.Newton_noise;
		options->keySet[KEY_BACKGROUND_SCATTERING_ITER_LIMIT] = KEY_DERIVED;
	}

	/* --- PRD_DAMPING defaults to 0.7, but to 1.0 (no damping) with
		   SOLVER = NG, which damping slows by 1-29 % and whose results
		   stay as they were (N-38) --                     -------------- */

	if (options->input.solver == SOLVER_NG && !keyGiven(options, KEY_PRD_DAMPING)) {
		options->input.PRD_damping       = 1.0;
		options->keySet[KEY_PRD_DAMPING] = KEY_DERIVED;
	}

	if (options->input.solver != SOLVER_NG) {
		/* --- The default PRD_ITER_LIMIT 1.0E-2 is the NG solver's; the
			   map of the other solvers does PRD_N_MAX_ITER
			   sub-iterations -- ------------------------------- */
		if (!keyGiven(options, KEY_SOLVER_NG_PRD_ITER_LIMIT)) {
			options->input.PRDiterLimit                   = 0.0;
			options->keySet[KEY_SOLVER_NG_PRD_ITER_LIMIT] = KEY_DERIVED;
		}
		/* --- With ne in the state the background is stored in double
			   (docs/SOLVER.md §9 Q11, decided 2026-11-08): the float
			   file makes G a step function of ne, which limits
			   finite-difference Jacobian products to ~3e-3. -- -- */
		if (options->input.solve_ne == ITERATION) {
			options->input.background_double = TRUE;
			if (!keyGiven(options, KEY_STORAGE_BACKGROUND_DOUBLE_PRECISION))
				options->keySet[KEY_STORAGE_BACKGROUND_DOUBLE_PRECISION] = KEY_DERIVED;
		}
	}

	/* --- Convert to MKSA units where necessary --       ------------- */

	options->input.vmicro_char  = options->input.vmicro_char_kms * KM_TO_M;
	options->input.vmacro_tresh = options->input.vmacro_tresh_kms * KM_TO_M;

	return RH_OK;
}
/* ------- end ---------------------------- optionsDerive ----------- */

/* ------- begin -------------------------- optionsFinish ----------- */

/* --- After the values are in (the TOML reader has written them): the
	   defaults that depend on others and the unit conversion
	   (optionsDerive), once per options object. The checks of the values
	   are the reader's own (docs/CONFIG.md section 5); the keyword file of
	   rh-convert has its own finish (legacyFinish, src/convert) -- --- */

rh_status optionsFinish(RHState *rh)
{
	const char routineName[] = "readInput";

	if (rh->options->finished)
		return Fail(rh, RH_E_STATE, routineName,
					"optionsFinish runs once per options object: a second run would parse every target again"
					" and undo the edits made since");
	RH_TRY(optionsDerive(rh->options, rh->model->topology));
	rh->options->finished = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- optionsFinish ----------- */

/* ------- begin -------------------------- optionsApply ------------ */

/* --- The values derived from the options (Q-85, part 2): the model,
	   the atmosphere and the run keep their fields (the readers read
	   them), the options are the one source. This is the only writer of
	   the ten, and of the solver's StokesMode and background_File (the
	   two that ray mode edits, Q-85 a3), from a finished options
	   object; readInput calls it after
	   optionsFinish, and a ray state after it copied and patched its
	   own options. The code that runs before it (the checks of
	   optionsFinish, --show-config, --convert) reads the options. Later
	   edits of a derived field (initRays of a multi-D geometry computes
	   the number of rays, an atmosphere without n_H makes the hydrogen
	   LTE) stay what they are: it runs once. A client that makes its
	   state without readInput sets the derived fields itself -- ---- */

rh_status optionsApply(RHState *rh)
{
	const InputData *in = &rh->options->input;

	if (!rh->options->finished) return Fail(rh, RH_E_STATE, "optionsApply", "the options are not finished (optionsFinish)");
	rh->model->rays.Nrays             = in->Nrays;
	rh->model->rays.angleSet          = in->angleSet;
	rh->model->hydrostatic            = in->hydrostatic;
	rh->model->vmicro_char            = in->vmicro_char;
	rh->model->vmacro_tresh           = in->vmacro_tresh;
	rh->model->lambda_ref             = in->lambda_ref;
	rh->model->B_char                 = in->B_char;
	rh->model->spectrum.vacuum_to_air = in->vacuum_to_air;
	return optionsApplyState(rh);
}

/* --- The state's own derived values, which a state made on an existing
	   model (rhStateCreateOn, Q-85 a4) sets without touching the
	   model's: the hydrogen LTE flag of its atmosphere, its number of threads, and the solver's copies of
	   what ray mode edits (Q-85 a3) -- ------------------------------ */

rh_status optionsApplyState(RHState *rh)
{
	const InputData *in = &rh->options->input;

	if (!rh->options->finished) return Fail(rh, RH_E_STATE, "optionsApplyState", "the options are not finished (optionsFinish)");
	rh->atmos->H_LTE = in->H_LTE;
	rh->run.Nthreads = in->Nthreads;

	rh->solver->StokesMode = in->StokesMode;
	strcpy(rh->solver->background_File, in->background_File);
	return RH_OK;
}
/* ------- end ---------------------------- optionsApply ------------ */

/* ------- begin -------------------------- initAngleSet ------------ */

void initAngleSet(AngleSet *angleSet)
{
	angleSet->set          = NO_SET;
	angleSet->Ninclination = 0;
	angleSet->Nazimuth     = 0;
}
/* ------- end ---------------------------- initAngleSet ------------ */

/* ------- begin -------------------------- solverName -------------- */

/* --- The keyword value of a solver, for the messages -- ----------- */

const char *solverName(enum solver_type solver)
{
	switch (solver) {
	case SOLVER_FIXED_POINT:
		return "FIXED_POINT";
	case SOLVER_ANDERSON:
		return "ANDERSON";
	case SOLVER_NEWTON_KRYLOV:
		return "NEWTON_KRYLOV";
	default:
		return "NG";
	}
}
/* ------- end ---------------------------- solverName -------------- */

/* ------- begin -------------------------- solverTomlName ---------- */

/* --- The TOML value of solver.method for a solver, for the messages:
	   the string without the quotes. The core cannot read the table of
	   keys (tomlkeys.c is in rh_io_read); test_config.c compares the
	   two -- ------------------------------------------------------ */

const char *solverTomlName(enum solver_type solver)
{
	switch (solver) {
	case SOLVER_FIXED_POINT:
		return "fixed_point";
	case SOLVER_ANDERSON:
		return "anderson";
	case SOLVER_NEWTON_KRYLOV:
		return "newton_krylov";
	default:
		return "ng";
	}
}
/* ------- end ---------------------------- solverTomlName ---------- */
