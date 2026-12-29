/* ------- file: -------------------------- options.c ---------------

	   Version:       rh2.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Sep 22 16:09:49 2025 --

	   --------------------------                      ----------RH-- */

/* --- The keyword schema as an options object (Q-71, phase 5 of the
	   library track): rh->options (a block of its own, Q-85) holds the table of keywords with
	   their defaults, types, setters and the variables they set.
	   optionsInit fills it, optionsSet records one keyword = value
	   pair, optionsFinish checks and converts the values and the
	   keywords against each other. The file is read by readInput
	   (src/io/readkeywords.c, rh_io), which calls them -- ------- */

#include <math.h>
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

/* --- ANGLE_SET = SET_EDDINGTON (one ray at muz = 1/sqrt(3)) exists in
	   1-D plane geometry only; the columnwise solver of 2-D was retired
	   (Q-41) --                                        -------------- */

#define EDDINGTON_1D_ONLY                                                \
	"ANGLE_SET = SET_EDDINGTON is available in 1-D plane geometry only"  \
	" (Q-41):\n use another angle set, or run the columns one by one in" \
	" 1-D"

/* --- Global variables --                             -------------- */

/* --- Function prototypes --                          -------------- */

static bool_t keywordSet(const Options *options, const char *name);
static void   setKeywordValue(Options *options, const char *name, const char *value);
static void   inputDefaults(Options *options);
static void   markKeyword(Options *options, const char *name, const char *value, enum KeyState state);

/* --- A key given in the input, not derived (F-24, Q-162) -- ------- */

static inline bool_t keyGiven(const Options *options, enum OptionKey key)
{
	return options->keySet[key] == KEY_SET;
}

/* ------- begin -------------------------- optionsInit ------------- */

/* --- The table of keywords, in the order in which they are checked
	   and set; the pointers are into this rh. All unset -- ------- */

void optionsInit(RHState *rh)
{
	Keyword theKeywords[] = {
		{"ATMOS_FILE", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.atmos_input),
		 setcharValue},
		{"ABUND_FILE", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.abund_input),
		 setcharValue},

		{"NRAYS", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.Nrays), setintValue},
		{"ANGLE_SET", "NO_SET", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.angleSet),
		 setAngleSet},

		{"ATMOS_ITOP", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.Itop), setcharValue},

		{"WAVETABLE", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.wavetable_input),
		 setcharValue},
		{"ATOMS_FILE", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.atoms_input),
		 setcharValue},
		{"MOLECULES_FILE", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.molecules_input),
		 setcharValue},
		{"NON_ICE", "FALSE", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.NonICE),
		 setboolValue},

		{"N_MAX_SCATTER", "5", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.NmaxScatter),
		 setintValue},
		/* --- Background scattering per wavelength (N-51) -- -- */
		{"BACKGROUND_N_MAX_ITER", "50", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.bg_NmaxIter),
		 setintValue},
		{"BACKGROUND_ITER_LIMIT", "0.0", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.bg_iterLimit), setdoubleValue},
		{"BACKGROUND_ANDERSON_DEPTH", "3", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.bg_depth),
		 setintValue},
		{"BACKGROUND_OPERATOR", "TRIDIAGONAL", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.bg_operator), setBgOperator},
		{"BACKGROUND_LINEAR_ALBEDO", "0.9", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.bg_linearAlbedo), setdoubleValue},
		{"BACKGROUND_LINEAR_TAU", "1.0", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.bg_linearTau), setdoubleValue},

		{"I_SUM", "0", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.isum), setintValue},
		{"N_MAX_ITER", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.NmaxIter),
		 setintValue},
		/* --- At least one of the two, see below (N-3) -- ---------- */
		{"ITER_LIMIT", "0.0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.iterLimit),
		 setdoubleValue},
		{"ERROR_LIMIT", "0.0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.errorLimit),
		 setdoubleValue},
		{"NG_DELAY", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.Ngdelay), setintValue},
		{"NG_ORDER", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.Ngorder), setintValue},
		{"NG_PERIOD", "1", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.Ngperiod),
		 setintValue},
		{"NG_MOLECULES", "FALSE", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.accelerate_mols),
		 setboolValue},
		{"COLL_RELAX_NSTEP", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.CR_Nstep),
		 setintValue},
		{"COLL_RELAX_FACTOR", "1.0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.CR_factor),
		 setdoubleValue},

		{"PRD_N_MAX_ITER", "3", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.PRD_NmaxIter),
		 setintValue},
		{"PRD_ITER_LIMIT", "1.0E-2", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.PRDiterLimit),
		 setdoubleValue},
		{"PRD_DAMPING", "0.7", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.PRD_damping),
		 setdoubleValue},
		{"PRD_REBUILD_FACTOR", "1.0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.PRD_rebuild_factor),
		 setdoubleValue},
		{"PRD_ANGLE_SWITCH", "10.0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.PRD_angle_switch),
		 setdoubleValue},
		{"PRD_NG_DELAY", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.PRD_Ngdelay),
		 setintValue},
		{"PRD_NG_ORDER", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.PRD_Ngorder),
		 setintValue},
		{"PRD_NG_PERIOD", "1", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.PRD_Ngperiod),
		 setintValue},
		{"PRD_ANGLE_DEP", "FALSE", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.PRD_angle_dep), setPRDangle},
		{"PRDH_LIMIT_MEM", "FALSE", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.prdh_limit_mem),
		 setboolValue},
		{"XRD", "FALSE", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.XRD), setboolValue},

		{"J_FILE", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.JFile), setcharValue},
		{"BACKGROUND_FILE", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.background_File),
		 setcharValue},
		{"BACKGROUND_RAY_FILE", "background.ray", FALSE,
		 KEYWORD_OPTIONAL, offsetof(Options, input.background_ray_File),
		 setcharValue},
		{"OLD_BACKGROUND", "FALSE", FALSE, KEYWORD_OPTIONAL,
		 offsetof(Options, input.old_background), setboolValue},
		{"BACKGROUND_DOUBLE", "FALSE", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.background_double), setboolValue},
		{"STARTING_J", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.startJ),
		 setstartValue},
		{"HYDROGEN_LTE", "FALSE", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.H_LTE),
		 setboolValue},
		{"HYDROSTATIC", "FALSE", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.hydrostatic),
		 setboolValue},
		{"KURUCZ_DATA", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.KuruczData),
		 setcharValue},
		{"RLK_SCATTER", "FALSE", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.rlkscatter),
		 setboolValue},
		/* --- The paths of the physics tables have no default in the
			   core (Q-74 a): "" is not named, and the front ends apply
			   their own (dataLegacyDefaults, the TOML reader's data.dir)
			   --                                     -------------- */
		{"KURUCZ_PF_DATA", "", FALSE,
		 KEYWORD_REQUIRED, offsetof(Options, input.pfData), setcharValue},
		{"HMINUS_BF_DATA", "", FALSE,
		 KEYWORD_DEFAULT, offsetof(Options, input.HminusBfData), setcharValue},
		{"GAUNT_FF_DATA", "", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.GauntFfData), setcharValue},
		{"SOLVE_NE", "NONE", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.solve_ne),
		 setnesolution},
		/* --- ANDERSON in every geometry (S-10, S-11) -- -- */
		{"SOLVER", "ANDERSON", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.solver), setsolver},
		{"ANDERSON_DEPTH", "10", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.Anderson_depth),
		 setintValue},
		{"ANDERSON_DELAY", "2", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.Anderson_delay),
		 setintValue},
		{"ANDERSON_COND_MAX", "1.0E+08", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.Anderson_cond_max), setdoubleValue},
		{"ANDERSON_SAFEGUARD", "1.0", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.Anderson_safeguard), setdoubleValue},
		{"ANDERSON_SAFEGUARD_WINDOW", "10", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.Anderson_safeguard_window), setintValue},
		{"ANDERSON_VARIABLES", "LOG", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.Anderson_variables), setSolverVariables},
		{"ANDERSON_COEFFICIENTS", "GLOBAL", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.Anderson_coefficients), setAndersonCoefficients},
		/* --- POPULATIONS_RHO in every geometry (S-11, S-16) -- */
		{"ANDERSON_EXTRAPOLATE", "POPULATIONS_RHO", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.Anderson_extrapolate), setAndersonExtrapolate},
		{"NEWTON_NOISE", "1.0E-10", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.Newton_noise),
		 setdoubleValue},
		{"NEWTON_KRYLOV_MAX", "20", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.Newton_krylov_max), setintValue},
		{"NEWTON_ETA_MAX", "0.9", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.Newton_eta_max),
		 setdoubleValue},
		{"NEWTON_VARIABLES", "LOG", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.Newton_variables), setSolverVariables},
		{"OPACITY_FUDGE", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.fudgeData),
		 setcharValue},
		{"METALLICITY", "0.0", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.metallicity),
		 setdoubleValue},

		{"ATMOS_OUTPUT", "atmos.out", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.atmos_output),
		 setcharValue},
		{"GEOMETRY_OUTPUT", "geometry.out", FALSE, KEYWORD_OPTIONAL,
		 offsetof(Options, input.geometry_output), setcharValue},
		{"SPECTRUM_OUTPUT", "spectrum.out", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.spectrum_output), setcharValue},
		{"OPACITY_OUTPUT", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.opac_output),
		 setcharValue},
		{"RADRATE_OUTPUT", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.radrateFile),
		 setcharValue},
		{"COLLRATE_OUTPUT", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.collrateFile),
		 setcharValue},
		{"DAMPING_OUTPUT", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.dampingFile),
		 setcharValue},
		{"COOLING_OUTPUT", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.coolingFile),
		 setcharValue},

		{"VMICRO_CHAR", "", FALSE, KEYWORD_REQUIRED, offsetof(Options, input.vmicro_char_kms),
		 setdoubleValue},
		{"VMACRO_TRESH", "0.0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.vmacro_tresh_kms),
		 setdoubleValue},
		{"LAMBDA_REF", "500.0", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.lambda_ref),
		 setdoubleValue},
		{"VACUUM_TO_AIR", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.vacuum_to_air),
		 setboolValue},

		/* --- Magnetic field related inputs go here --     ------------- */

		{"STOKES_INPUT", "none", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.Stokes_input),
		 setcharValue},
		{"B_STRENGTH_CHAR", "0.0", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.B_char),
		 setdoubleValue},
		{"STOKES_MODE", "NO_STOKES", FALSE, KEYWORD_OPTIONAL,
		 offsetof(Options, input.StokesMode), setStokesMode},
		{"MAGNETO_OPTICAL", "TRUE", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.magneto_optical), setboolValue},
		{"BACKGROUND_POLARIZATION", "FALSE", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.backgr_pol), setboolValue},
		{"RLK_EXPLICIT", "FALSE", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.RLK_explicit), setboolValue},

		{"XDR_ENDIAN", "TRUE", FALSE, KEYWORD_OPTIONAL,
		 offsetof(Options, input.xdr_endian), setboolValue},

		{"S_INTERPOLATION", "S_BEZIER3", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.S_interpolation), set_S_Interpolation},
		{"S_INTERPOLATION_STOKES", "DELO_BEZIER3", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.S_interpolation_stokes), set_S_interpolation_stokes},
		{"S_INTERPOLATION_LONGCHAR", "S_LINEAR", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.S_interpolation_longchar), set_S_interpolation_longchar},

		{"INTERPOLATE_2D", "BEZIER_2D", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.interpolate_2D), setInterpolate_2D},
		{"INTERPOLATE_3D", "BICUBIC_3D", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.interpolate_3D), setInterpolate_3D},

		{"PRINT_CPU", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, printCPU),
		 setboolValue},
		{"N_THREADS", "0", FALSE, KEYWORD_OPTIONAL, offsetof(Options, input.Nthreads),
		 setThreadValue},

		{"LIMIT_MEMORY", "FALSE", FALSE, KEYWORD_DEFAULT, offsetof(Options, input.limit_memory),
		 setboolValue},
		{"ALLOW_PASSIVE_BB", "TRUE", FALSE, KEYWORD_DEFAULT,
		 offsetof(Options, input.allow_passive_bb), setboolValue}};

	_Static_assert(sizeof(theKeywords) / sizeof(theKeywords[0]) <= RH_N_OPTIONS,
				   "RH_N_OPTIONS (inputs.h) is too small for the keyword table");

	optionsFree(rh->options); /* the lists of an earlier read */
	{
		int refs = rh->options->refs; /* the references are not the table's */

		memset(rh->options, 0, sizeof(*rh->options));
		rh->options->refs = refs;
	}
	memcpy(rh->options->keyword, theKeywords, sizeof(theKeywords));
	rh->options->Nkeyword = (int) (sizeof(theKeywords) / sizeof(theKeywords[0]));
	inputDefaults(rh->options);
}

/* --- The defaults of the values, as the setters make them of the default
	   strings of the table above (F-24, Q-162: the TOML reader writes the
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

/* ------- begin -------------------------- optionsSet -------------- */

/* --- One keyword = value pair of the keyword file: the value string
	   is recorded, the setters run in optionsFinish -- ----------- */

static rh_status setOption(RHState *rh, const char *keyword, const char *value, bool_t warn,
						   bool_t synthesised)
{
	const char routineName[] = "readValues";
	Keyword   *theKeywords   = rh->options->keyword;
	int        Nkeyword      = rh->options->Nkeyword;
	int        n;

	for (n = 0; n < Nkeyword; n++) {
		if (!strcmp(keyword, theKeywords[n].keyword)) {
			if (strlen(value) >= MAX_VALUE_LENGTH) {
				return Fail(rh, RH_E_INPUT, "optionsSet",
							"Value of keyword %s is longer than %d characters",
							keyword, MAX_VALUE_LENGTH - 1);
			}
			if (warn && theKeywords[n].type == KEYWORD_DEFAULT) {
				Warning(rh, routineName, "Overriding default value %s for keyword %s with %s",
						theKeywords[n].value, theKeywords[n].keyword, value);
			}
			strcpy(theKeywords[n].value, value);
			theKeywords[n].set = TRUE;
			markKeyword(rh->options, keyword, value, (synthesised) ? KEY_DERIVED : KEY_SET);
			return RH_OK;
		}
	}
	Warning(rh, routineName, "Did not recognize keyword %s with value %s",
			keyword, value);
	return RH_OK;
}

rh_status optionsSet(RHState *rh, const char *keyword, const char *value)
{
	return setOption(rh, keyword, value, TRUE, FALSE);
}

rh_status optionsSetSynthesised(RHState *rh, const char *keyword, const char *value)
{
	return setOption(rh, keyword, value, FALSE, TRUE);
}

const Keyword *optionsFind(const RHState *rh, const char *keyword)
{
	int n;

	for (n = 0; n < rh->options->Nkeyword; n++)
		if (!strcmp(keyword, rh->options->keyword[n].keyword)) return &rh->options->keyword[n];
	return NULL;
}
/* ------- end ---------------------------- optionsSet -------------- */

/* ------- begin -------------------------- optionsDerive ----------- */

/* --- The defaults that depend on other values, and the unit conversion:
	   what every run needs after the values are in the options, whatever
	   front end put them there. Reads keySet of the keys that the rules
	   need (given in the input); writes solver_default,
	   Anderson_extrapolate_default, iterLimit_set, bg_NmaxIter_set and
	   given, marks the keys it derives KEY_DERIVED (and rewrites their
	   value strings in the keyword table, for --show-keywords), and makes
	   vmicro_char and vmacro_tresh in m/s from the values in km/s. Runs
	   once, after the values are in (optionsFinish).
	   topology: the geometry of the model (the 1-D rule of NRAYS) -- --- */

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
		char value[32];

		options->input.iterLimit               = options->input.errorLimit;
		options->keySet[KEY_SOLVER_ITER_LIMIT] = KEY_DERIVED;
		snprintf(value, sizeof(value), "%.6E", options->input.errorLimit);
		setKeywordValue(options, "ITER_LIMIT", value);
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
		char   value[32];
		double target = options->input.iterLimit;

		if (options->input.errorLimit > 0.0 && !(target > 0.0 && target <= options->input.errorLimit))
			target = options->input.errorLimit;
		options->input.bg_iterLimit = BG_LIMIT_FACTOR * target;
		if (options->input.solver == SOLVER_NEWTON_KRYLOV &&
			options->input.Newton_noise < options->input.bg_iterLimit)
			options->input.bg_iterLimit = options->input.Newton_noise;
		options->keySet[KEY_BACKGROUND_SCATTERING_ITER_LIMIT] = KEY_DERIVED;
		snprintf(value, sizeof(value), "%.6E", options->input.bg_iterLimit);
		setKeywordValue(options, "BACKGROUND_ITER_LIMIT", value);
	}

	/* --- PRD_DAMPING defaults to 0.7, but to 1.0 (no damping) with
		   SOLVER = NG, which damping slows by 1-29 % and whose results
		   stay as they were (N-38) --                     -------------- */

	if (options->input.solver == SOLVER_NG && !keyGiven(options, KEY_PRD_DAMPING)) {
		options->input.PRD_damping       = 1.0;
		options->keySet[KEY_PRD_DAMPING] = KEY_DERIVED;
		setKeywordValue(options, "PRD_DAMPING", "1.0");
	}

	if (options->input.solver != SOLVER_NG) {
		/* --- The default PRD_ITER_LIMIT 1.0E-2 is the NG solver's; the
			   map of the other solvers does PRD_N_MAX_ITER
			   sub-iterations -- ------------------------------- */
		if (!keyGiven(options, KEY_SOLVER_NG_PRD_ITER_LIMIT)) {
			options->input.PRDiterLimit                   = 0.0;
			options->keySet[KEY_SOLVER_NG_PRD_ITER_LIMIT] = KEY_DERIVED;
			setKeywordValue(options, "PRD_ITER_LIMIT", "0.0");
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

/* --- After the last pair: the required keywords, the setters, the
	   defaults that depend on others and the unit conversion (the part
	   every run needs, whatever front end filled the table:
	   optionsDerive, above), and for a keyword file optionsCheckLegacy,
	   the checks of the keywords against each other. The TOML reader makes those checks itself, with
	   messages in TOML terms (docs/CONFIG.md section 5.1), so a TOML run
	   skips them; with RH_CHECK_TOML_LEGACY=1 in the environment (the
	   ctest of the TOML runs) it makes them too and any message they
	   give is an error: the TOML reader has missed a check (Q-119) -- */

static rh_status optionsCheckLegacy(RHState *rh, const GivenValues *given, int *Nmessages);

rh_status optionsFinish(RHState *rh)
{
	const char routineName[] = "readInput";

	Keyword *theKeywords = rh->options->keyword;
	int      Nkeyword    = rh->options->Nkeyword;
	int      n;
	bool_t   crossCheck;

	if (rh->options->finished)
		return Fail(rh, RH_E_STATE, routineName,
					"optionsFinish runs once per options object: a second run would parse every target again"
					" and undo the edits made since");

	/* --- A keyword file: go through all possible keywords and set their
		   values. The TOML reader has written the values itself (F-24,
		   Q-162): for it this is optionsDerive and, on request, the
		   legacy checks -- --------------------------------------------- */

	for (n = 0; n < Nkeyword && !rh->options->toml; n++) {
		if ((!theKeywords[n].set) &&
			(theKeywords[n].type == KEYWORD_REQUIRED)) {
			return Fail(rh, RH_E_INPUT, "readValues", "Missing input value for required keyword %s",
						theKeywords[n].keyword);
		}
		RH_TRY((*theKeywords[n].setValue)(rh, theKeywords[n].value,
										  keywordTarget(rh->options, &theKeywords[n])));
	}

	RH_TRY(optionsDerive(rh->options, rh->model->topology));

	/* --- The checks of a keyword file; a TOML run has made them
		   already, unless RH_CHECK_TOML_LEGACY=1 asks for the
		   cross-check of the TOML reader -- ------------------------ */

	{
		const char *env = getenv("RH_CHECK_TOML_LEGACY");

		crossCheck = rh->options->toml && env != NULL && !strcmp(env, "1");
	}
	if (!rh->options->toml || crossCheck) {
		int       Nmessages = 0;
		rh_status status    = optionsCheckLegacy(rh, &rh->options->given, &Nmessages);

		if (crossCheck) {
			if (status != RH_OK) {
				Warning(rh, "optionsCheckLegacy", "RH_CHECK_TOML_LEGACY: the refusal above is the legacy check's;"
												  " the TOML reader should have made it");
				return status;
			}
			if (Nmessages > 0)
				return Fail(rh, RH_E_INPUT, "optionsCheckLegacy",
							"RH_CHECK_TOML_LEGACY: the legacy checks gave %d warning%s on a TOML configuration;"
							" the TOML reader should have made them",
							Nmessages, (Nmessages > 1) ? "s" : "");
		} else if (status != RH_OK)
			return status;
	}

	rh->options->finished = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- optionsFinish ----------- */

/* ------- begin -------------------------- optionsCheckLegacy ------ */

/* --- The cross-checks of a keyword file: refusals and warnings, no
	   edits of the options. It runs after the shared part of
	   optionsFinish, so what the defaults have replaced is in given. The
	   TOML reader re-makes each in TOML terms (CONFIG.md section 5.1;
	   the table of a1-split.md says which). Nmessages counts the
	   warnings -- --------------------------------------------- */

#define LegacyWarning(...)                     \
	do {                                       \
		Warning(rh, routineName, __VA_ARGS__); \
		(*Nmessages)++;                        \
	} while (0)

/* --- The PRD sub-iterations update rho by the fraction PRD_DAMPING of
	   the change (N-38); 0 would freeze rho. The weights of
	   angle-dependent PRD are kept while the damping moved by at most
	   PRD_REBUILD_FACTOR times the change of the populations (F-31); 0
	   rebuilds at every change. PRD_ANGLE_SWITCH (F-33) is the factor of
	   ITER_LIMIT below which the angle-dependent PRD takes over from the
	   angle-averaged one; 0 is angle-dependent from the start -- ------ */

static rh_status checkPrdFactors(RHState *rh)
{
	const char routineName[] = "readInput";

	if (!(rh->options->input.PRD_damping > 0.0 && rh->options->input.PRD_damping <= 1.0)) {
		return Fail(rh, RH_E_INPUT, routineName, "Value of PRD_DAMPING should be in (0, 1], not %g",
					rh->options->input.PRD_damping);
	}
	if (!(rh->options->input.PRD_rebuild_factor >= 0.0) || !isfinite(rh->options->input.PRD_rebuild_factor)) {
		return Fail(rh, RH_E_INPUT, routineName, "Value of PRD_REBUILD_FACTOR should be a finite number of at least 0, not %g",
					rh->options->input.PRD_rebuild_factor);
	}
	if (!(rh->options->input.PRD_angle_switch >= 0.0) || !isfinite(rh->options->input.PRD_angle_switch)) {
		return Fail(rh, RH_E_INPUT, routineName, "Value of PRD_ANGLE_SWITCH should be a finite number of at least 0, not %g",
					rh->options->input.PRD_angle_switch);
	}
	return RH_OK;
}

static rh_status optionsCheckLegacy(RHState *rh, const GivenValues *given, int *Nmessages)
{
	const char routineName[] = "readInput";
	char       errorStr[MAX_MESSAGE_LENGTH];

	Keyword         *theKeywords = rh->options->keyword;
	int              Nkeyword    = rh->options->Nkeyword;
	int              Nconflict, n, p;
	char             sname[MAX_KEYWORD_LENGTH + 16];
	const char      *prefix;
	enum solver_type owner;

	/* --- LIMIT_MEMORY is gone (Q-76 a): J and the line profiles are
		   always kept in memory. The field stays, set and unused -- -- */

	if (rh->options->input.limit_memory)
		LegacyWarning("LIMIT_MEMORY is ignored: J and the line profiles are kept in memory");

	/* --- Perform some sanity checks --                 -------------- */

	switch (rh->model->topology) {
	case ONE_D_PLANE:
		if (given->Nrays == 0)
			return Fail(rh, RH_E_INPUT, routineName,
						"Must set keyword NRAYS in 1-D plane parallel geometry");

		switch (rh->options->input.angleSet.set) {
		case SET_VERTICAL:
			if (given->Nrays != 1) {
				LegacyWarning("Ignoring value of NRAYS in 1-D plane geometry when"
							  " SET_VERTICAL is specified\n. Setting NRAYS = 1");
			}
			break;

		case SET_GAUSS_LOBATTO:
			if (given->Nrays != NRO_GLOB_4 && given->Nrays != NRO_GLOB_6) {
				sprintf(errorStr, "NRAYS must be %d or %d for SET_GAUSS_LOBATTO",
						NRO_GLOB_4, NRO_GLOB_6);
				return Fail(rh, RH_E_INPUT, routineName, "%s", errorStr);
			}
			break;

		case SET_EDDINGTON:
			/* --- One ray at muz = 1/sqrt(3) --         -------------- */
			if (given->Nrays != 0 && given->Nrays != 1) {
				LegacyWarning("Ignoring value of NRAYS in 1-D plane geometry when"
							  " SET_EDDINGTON is specified.\n Setting NRAYS = 1 and"
							  " muz = 1/sqrt(3)");
			}
			break;

		default:
			/* --- (NO_SET is the Gauss-Legendre quadrature of a TOML run
				   too: only another set is something the TOML reader
				   refuses, CONFIG.md 5.1 row 6) -- ------------ */
			Warning(rh, routineName, "Ignoring value of keyword ANGLE_SET in 1-D plane geometry");
			if (rh->options->input.angleSet.set != NO_SET) (*Nmessages)++;
			break;
		}
		break;

	case TWO_D_PLANE:
		if (rh->options->input.angleSet.set == SET_EDDINGTON)
			return Fail(rh, RH_E_INPUT, routineName, EDDINGTON_1D_ONLY);
		break;

	case THREE_D_PLANE:
		if (rh->options->input.angleSet.set == NO_SET)
			return Fail(rh, RH_E_INPUT, routineName,
						"Must set keyword ANGLE_SET in multi-D plane geometry");
		if (rh->options->input.angleSet.set == SET_EDDINGTON)
			return Fail(rh, RH_E_INPUT, routineName, EDDINGTON_1D_ONLY);
		if (rh->options->input.Nrays > 0)
			LegacyWarning("Ignoring value of keyword NRAYS in multi-D plane geometry");
		break;

	default: /* SPHERICAL_SYMMETRIC: retired (Q-43), no program sets it */
		break;
	}

	/* --- Ng orders and delays are counts (B-45: with order + 2 <= 0
		   the history allocation is corrupted or, at -2, Accelerate
		   divides by zero; a negative delay means nothing), and Ng
		   acceleration is applied every N_PERIOD iterations, so the
		   period must be at least 1 --                  -------------- */

	if (rh->options->input.Ngorder < 0 || rh->options->input.Ngdelay < 0)
		return Fail(rh, RH_E_INPUT, routineName,
					"Values of NG_ORDER and NG_DELAY should be at least 0");
	if (rh->options->input.PRD_Ngorder < 0 || rh->options->input.PRD_Ngdelay < 0)
		return Fail(rh, RH_E_INPUT, routineName,
					"Values of PRD_NG_ORDER and PRD_NG_DELAY should be at least 0");
	if (rh->options->input.Ngorder > 0 && rh->options->input.Ngperiod < 1)
		return Fail(rh, RH_E_INPUT, routineName,
					"Value of NG_PERIOD should be at least 1 when NG_ORDER > 0");
	if (rh->options->input.PRD_Ngorder > 0 && rh->options->input.PRD_Ngperiod < 1)
		return Fail(rh, RH_E_INPUT, routineName,
					"Value of PRD_NG_PERIOD should be at least 1 when PRD_NG_ORDER > 0");

	RH_TRY(checkPrdFactors(rh));

	/* --- Lambda_ref should be positive since it is used for the conversion
		   of depth scales in routine convertScales --    ------------- */

	switch (rh->model->topology) {
	case ONE_D_PLANE:
		if (!isfinite(rh->options->input.lambda_ref) || rh->options->input.lambda_ref <= 0.0) /* NaN too: a comparison would trap (B-93) */
			return Fail(rh, RH_E_INPUT, routineName,
						"Value of LAMBDA_REF should be larger than 0.0");
		break;
	default:
		if (!isfinite(rh->options->input.lambda_ref) || rh->options->input.lambda_ref < 0.0)
			return Fail(rh, RH_E_INPUT, routineName,
						"Value of LAMBDA_REF should be larger than or equal 0.0");
		break;
	}

	if (strcmp(rh->options->input.Stokes_input, "none")) {

		/* --- Magnetic field is specified --              -------------- */

		switch (rh->model->topology) {
		case ONE_D_PLANE:
		case TWO_D_PLANE:
		case THREE_D_PLANE:
			/* --- (The TOML reader gives this warning itself, row 13 of CONFIG.md 5.1:
				   not repeated for it, the cross-check would count it twice) -- */
			if (rh->options->input.B_char == 0.0 && !rh->options->toml) {
				LegacyWarning(
					"Parameter atmos.B_char not set or set to zero\n"
					" Wavelength grids of line profiles do not take account "
					" of Zeeman splitting");
			}
			if (rh->options->input.StokesMode == NO_STOKES) {
				return Fail(rh, RH_E_INPUT, routineName, "%s",
							"Keyword STOKES_MODE == NO_STOKES.\n"
							" Set to FIELD_FREE or FULL_STOKES\n"
							" when doing polarization calculations");
			}
			break;
		default:
			break;
		}
	} else {

		/* --- No magnetic field input specified --        -------------- */

		if (rh->options->input.B_char != 0.0) {
			LegacyWarning(
				"Ignoring value of keyword B_STRENGTH_CHAR when no "
				"magnetic field is read");
		}
		if ((rh->options->input.StokesMode == FIELD_FREE ||
			 rh->options->input.StokesMode == FULL_STOKES) &&
			rh->options->input.backgr_pol == FALSE) {
			return Fail(rh, RH_E_INPUT, routineName,
						"Should not run STOKES_MODE == FIELD_FREE or FULL_STOKES\n "
						"when no magnetic field is read and "
						"BACKGROUND_POLARIZATION == FALSE");
		}
	}
	/* --- Hydrostatic equilibrium only in 1-D plane parallel -- ------ */

	switch (rh->model->topology) {
	case ONE_D_PLANE:
		break;
	default:
		if (rh->options->input.hydrostatic)
			return Fail(rh, RH_E_INPUT, routineName,
						"Can only perform hydrostatic equilibrium calculation"
						" in 1-D Cartesian geometry");
		break;
	}

	/* --- ANDERSON_* keywords are read by SOLVER = ANDERSON only,
		   NEWTON_* by SOLVER = NEWTON_KRYLOV only; set with another
		   solver they would be ignored silently -- ---------------- */

	sprintf(sname, "%s%s", solverName(rh->options->input.solver),
			rh->options->input.solver_default ? " (the default)" : "");
	for (p = 0; p < 2; p++) {
		prefix = (p == 0) ? "ANDERSON_" : "NEWTON_";
		owner  = (p == 0) ? SOLVER_ANDERSON : SOLVER_NEWTON_KRYLOV;
		if (rh->options->input.solver == owner) continue;
		Nconflict = 0;
		for (n = 0; n < Nkeyword; n++) {
			if (!strncmp(theKeywords[n].keyword, prefix, strlen(prefix)) &&
				keywordSet(rh->options, theKeywords[n].keyword)) {
				LegacyWarning("%s is set, but SOLVER = %s does not use it. Set"
							  " SOLVER = %s\n or remove the keyword.",
							  theKeywords[n].keyword, sname, solverName(owner));
				Nconflict++;
			}
		}
		if (Nconflict) {
			return Fail(rh, RH_E_INPUT, routineName, "%s* keywords without SOLVER = %s; see the"
													 " warnings above.",
						prefix, solverName(owner));
		}
	}

	/* --- ERROR_LIMIT needs a solver with an error estimate and must be
		   positive. Every solver needs ITER_LIMIT, except that ANDERSON
		   and NEWTON_KRYLOV take ERROR_LIMIT alone (N-3); with both set,
		   both must pass -- ----------------------------------- */

	if (keywordSet(rh->options, "ERROR_LIMIT")) {
		if (rh->options->input.solver != SOLVER_ANDERSON &&
			rh->options->input.solver != SOLVER_NEWTON_KRYLOV) {
			return Fail(rh, RH_E_INPUT, routineName, "ERROR_LIMIT is set, but SOLVER = %s has no error"
													 " estimate. Set SOLVER =\n ANDERSON or NEWTON_KRYLOV, or"
													 " remove the keyword and use ITER_LIMIT.",
						sname);
		}
		if (!(rh->options->input.errorLimit > 0.0)) {
			return Fail(rh, RH_E_INPUT, routineName, "ERROR_LIMIT = %g: must be positive.",
						rh->options->input.errorLimit);
		}
	}
	if (!rh->options->input.iterLimit_set && !(rh->options->input.errorLimit > 0.0)) {
		if (rh->options->input.solver == SOLVER_ANDERSON ||
			rh->options->input.solver == SOLVER_NEWTON_KRYLOV) {
			return Fail(rh, RH_E_INPUT, routineName, "SOLVER = %s: set ITER_LIMIT (the residual of the"
													 " populations),\n ERROR_LIMIT (their estimated error, and"
													 " that of rho, ne and J), or both.",
						sname);
		} else {
			return Fail(rh, RH_E_INPUT, routineName, "Missing input value for required keyword ITER_LIMIT"
													 " (SOLVER = %s)",
						sname);
		}
	}

	if (rh->options->input.bg_NmaxIter < 0 || rh->options->input.bg_depth < 0 || rh->options->input.bg_depth > 50 ||
		(rh->options->input.bg_NmaxIter > 0 && !(rh->options->input.bg_iterLimit > 0.0)) ||
		!(rh->options->input.bg_linearAlbedo >= 0.0) || !(rh->options->input.bg_linearTau >= 0.0)) {
		return Fail(rh, RH_E_INPUT, routineName, "BACKGROUND_N_MAX_ITER = %d (>= 0, 0 = lambda iteration),"
												 " BACKGROUND_ANDERSON_DEPTH = %d\n (0 .. 50),"
												 " BACKGROUND_ITER_LIMIT = %g (> 0),\n"
												 " BACKGROUND_LINEAR_ALBEDO = %g (>= 0, >= 1 = never),"
												 " BACKGROUND_LINEAR_TAU = %g (>= 0): a value is out of range.",
					rh->options->input.bg_NmaxIter, rh->options->input.bg_depth, rh->options->input.bg_iterLimit,
					rh->options->input.bg_linearAlbedo, rh->options->input.bg_linearTau);
	}

	/* --- SOLVER = FIXED_POINT, ANDERSON and NEWTON_KRYLOV iterate the
		   map G of docs/SOLVER.md (S-2, S-3, S-4): one MALI step as a
		   function of an explicit state, with a fixed number of PRD
		   sub-iterations and no acceleration inside. Every keyword that
		   is set is checked against the solver, whatever the atoms
		   (SOLVER.md, Anderson as the default solver, item 2): a setting
		   the solver would not honour stops the run here, before any
		   work is done. A default is never a conflict. -- ------------- */

	if (rh->options->input.solver != SOLVER_NG) {
		/* --- Keywords without an "off" value: an error when set.
			   FIXED_POINT keeps Ng for the "Ng on G" control. (An
			   "off" value states what the solver does and is
			   accepted: NG_ORDER, PRD_NG_ORDER, PRD_ITER_LIMIT and
			   COLL_RELAX_NSTEP 0, COLL_RELAX_FACTOR 1.) -- -- */
		static const struct {
			const char *name;
			bool_t      ng;
		} noOff[] = {{"NG_DELAY", TRUE},
					 {"NG_PERIOD", TRUE},
					 {"PRD_NG_DELAY", FALSE},
					 {"PRD_NG_PERIOD", FALSE}};

		Nconflict = 0;
		for (n = 0; n < (int) (sizeof(noOff) / sizeof(noOff[0])); n++) {
			if (noOff[n].ng && rh->options->input.solver == SOLVER_FIXED_POINT) continue;
			if (keywordSet(rh->options, noOff[n].name)) {
				LegacyWarning("%s is set, but SOLVER = %s does not use it. Set"
							  " SOLVER = NG\n or remove the keyword.",
							  noOff[n].name, sname);
				Nconflict++;
			}
		}
		if ((rh->options->input.solver == SOLVER_ANDERSON ||
			 rh->options->input.solver == SOLVER_NEWTON_KRYLOV) &&
			rh->options->input.Ngorder != 0) {
			LegacyWarning("SOLVER = %s: NG_ORDER = %d would extrapolate the"
						  " populations a second\n time after the solver's step."
						  " Set SOLVER = NG, or remove the keyword or set it\n to 0.",
						  sname, rh->options->input.Ngorder);
			Nconflict++;
		}
		if (rh->options->input.solver == SOLVER_ANDERSON &&
			(rh->options->input.Anderson_depth < 0 || rh->options->input.Anderson_depth > 50 ||
			 rh->options->input.Anderson_delay < 0 || !(rh->options->input.Anderson_cond_max > 1.0) ||
			 !(rh->options->input.Anderson_safeguard >= 0.0) ||
			 rh->options->input.Anderson_safeguard_window < 1 ||
			 rh->options->input.Anderson_safeguard_window > ANDERSON_WINDOW_MAX)) {
			LegacyWarning("SOLVER = ANDERSON: ANDERSON_DEPTH = %d (0 .. 50),"
						  " ANDERSON_DELAY = %d (>= 0),\n ANDERSON_COND_MAX = %g"
						  " (> 1), ANDERSON_SAFEGUARD = %g (>= 0, 0 = off),\n"
						  " ANDERSON_SAFEGUARD_WINDOW = %d (1 .. %d):"
						  " a value is out of range.",
						  rh->options->input.Anderson_depth, rh->options->input.Anderson_delay,
						  rh->options->input.Anderson_cond_max, rh->options->input.Anderson_safeguard,
						  rh->options->input.Anderson_safeguard_window, ANDERSON_WINDOW_MAX);
			Nconflict++;
		}
		if (rh->options->input.solver == SOLVER_NEWTON_KRYLOV &&
			(!(rh->options->input.Newton_noise > 0.0 && rh->options->input.Newton_noise < 1.0) ||
			 rh->options->input.Newton_krylov_max < 1 || rh->options->input.Newton_krylov_max > 200 ||
			 !(rh->options->input.Newton_eta_max > 0.0 && rh->options->input.Newton_eta_max < 1.0))) {
			LegacyWarning("SOLVER = NEWTON_KRYLOV: NEWTON_NOISE = %g (0 .. 1),"
						  " NEWTON_KRYLOV_MAX = %d (1 .. 200),\n NEWTON_ETA_MAX"
						  " = %g (0 .. 1): a value is out of range.",
						  rh->options->input.Newton_noise, rh->options->input.Newton_krylov_max,
						  rh->options->input.Newton_eta_max);
			Nconflict++;
		}
		/* --- (The default 1.0E-2 is the NG solver's; unset, optionsFinish
			   makes it 0 and the map does PRD_N_MAX_ITER sub-iterations.) -- */
		if (keywordSet(rh->options, "PRD_ITER_LIMIT") && rh->options->input.PRDiterLimit != 0.0) {
			LegacyWarning("SOLVER = %s: PRD_ITER_LIMIT = %g lets the PRD"
						  " sub-iterations stop early,\n which makes the map"
						  " discontinuous. Set SOLVER = NG, or remove the keyword\n or"
						  " set it to 0 (G then does PRD_N_MAX_ITER sub-iterations).",
						  sname, rh->options->input.PRDiterLimit);
			Nconflict++;
		}
		if (rh->options->input.PRD_Ngorder != 0) {
			LegacyWarning("SOLVER = %s: PRD_NG_ORDER = %d, but there is no"
						  " acceleration inside\n the map. Set SOLVER = NG, or remove"
						  " the keyword or set it to 0.",
						  sname, rh->options->input.PRD_Ngorder);
			Nconflict++;
		}
		if (keywordSet(rh->options, "COLL_RELAX_FACTOR") &&
			rh->options->input.CR_factor != 1.0) {
			LegacyWarning("SOLVER = %s: COLL_RELAX_FACTOR = %g, but the map has no"
						  " collisional\n relaxation. Set SOLVER = NG, or remove the"
						  " keyword or set it to 1.",
						  sname, rh->options->input.CR_factor);
			Nconflict++;
		}
		if (rh->options->input.CR_Nstep != 0) {
			LegacyWarning("SOLVER = %s: COLL_RELAX_NSTEP = %d makes the map"
						  " depend on the\n iteration number. Set SOLVER = NG, or"
						  " remove the keyword or set it to 0.",
						  sname, rh->options->input.CR_Nstep);
			Nconflict++;
		}
		if (rh->options->input.hydrostatic) {
			LegacyWarning("SOLVER = %s: HYDROSTATIC = TRUE changes the"
						  " atmosphere between\n iterations. Set SOLVER = NG or"
						  " HYDROSTATIC = FALSE.",
						  sname);
			Nconflict++;
		}
		if (rh->options->input.solve_ne == ITERATION && rh->options->input.old_background) {
			LegacyWarning("SOLVER = %s with SOLVE_NE = ITERATION recomputes the"
						  " background\n from the state. Set SOLVER = NG or"
						  " OLD_BACKGROUND = FALSE.",
						  sname);
			Nconflict++;
		}
		if (rh->options->input.solve_ne == ITERATION && rh->options->input.NonICE) {
			LegacyWarning("SOLVER = %s with SOLVE_NE = ITERATION computes the"
						  " chemical\n equilibrium from the state. Set SOLVER = NG or"
						  " NON_ICE = FALSE.",
						  sname);
			Nconflict++;
		}
		/* --- (With ne in the state the background is stored in double,
			   docs/SOLVER.md §9 Q11: optionsFinish makes it so; a keyword
			   file that sets it to FALSE is the conflict.) -- ------ */
		if (rh->options->input.solve_ne == ITERATION) {
			if (keywordSet(rh->options, "BACKGROUND_DOUBLE") && !given->background_double) {
				LegacyWarning("SOLVER = %s with SOLVE_NE = ITERATION has ne in"
							  " the state, and\n the background must then be stored"
							  " in double. Set BACKGROUND_DOUBLE = TRUE\n or leave it"
							  " out.",
							  sname);
				Nconflict++;
			}
		}
		if (Nconflict) {
			return Fail(rh, RH_E_INPUT, routineName, "SOLVER = %s: %d keyword setting%s conflict with"
													 " it; see the\n warning%s above. docs/SOLVER.md describes"
													 " the solvers and their keywords.",
						sname, Nconflict, (Nconflict > 1) ? "s" : "",
						(Nconflict > 1) ? "s" : "");
		}
	}
	return RH_OK;
}
#undef LegacyWarning
/* ------- end ---------------------------- optionsCheckLegacy ------ */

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

/* ------- begin -------------------------- optionsShow ------------- */

/* --- The keyword table (the value strings as read) for --show-keywords
	   (-s) to stderr; readInput calls it after optionsFinish, and the
	   program ends after readInput (Q-60; it used to end there) -- - */

void optionsShow(const RHState *rh)
{
	const Keyword *theKeywords = rh->options->keyword;
	int            Nkeyword    = rh->options->Nkeyword;
	int            n;

	char        typeStr[MAX_VALUE_LENGTH];
	const char *value;
	int         length;

	fprintf(stderr, "\n  %-20s = %-30.30s %-18.18s %s\n\n",
			"KEYWORD", "VALUE", "(KEYWORD_TYPE)", "SET");

	for (n = 0; n < Nkeyword; n++) {
		switch (theKeywords[n].type) {
		case KEYWORD_REQUIRED: strcpy(typeStr, "(KEYWORD_REQUIRED)"); break;
		case KEYWORD_DEFAULT: strcpy(typeStr, "(KEYWORD_DEFAULT)"); break;
		case KEYWORD_OPTIONAL: strcpy(typeStr, "(KEYWORD_OPTIONAL)"); break;
		}
		/* --- Display end rather than begin of keyword value if string is
			   too long --                                 -------------- */

		if ((length = strlen(theKeywords[n].value)) > 30)
			value = theKeywords[n].value + (length - 30);
		else
			value = theKeywords[n].value;

		fprintf(stderr, "  %-20s = %-30.30s %-18.18s  %s\n",
				theKeywords[n].keyword, value, typeStr,
				(theKeywords[n].set) ? "X" : "");
	}
}
/* ------- end ---------------------------- optionsShow ------------- */

/* ------- begin -------------------------- keywordSet -------------- */

/* --- The keys of the keywords (F-24, Q-162): the keys of the TOML
	   configuration that a keyword sets, for the marks of Options.keySet
	   of a keyword file (markKeywords) and for the legacy checks, which
	   ask whether a keyword was given (keywordSet). A keyword with
	   several keys has a row for each (the first is the one
	   keywordSet asks about); a keyword without a key (ATMOS_OUTPUT,
	   ..., ATOMS_FILE) has none -- ---------------------------------- */

static const struct {
	const char    *keyword;
	enum OptionKey key;
	const char    *when; /* the key only for a value that starts with this (NULL: any): the counts of the
							Gauss-Legendre sets, restart.j for OLD_J (NEW_J is its default, false) */
} keywordKeys[] = {
	{"N_THREADS", KEY_RUN_THREADS, NULL},
	{"BACKGROUND_RAY_FILE", KEY_RAY_BACKGROUND_FILE, NULL},
	{"ATMOS_FILE", KEY_ATMOSPHERE_FILE, NULL},
	{"ATMOS_ITOP", KEY_ATMOSPHERE_ITOP_FILE, NULL},
	{"HYDROSTATIC", KEY_ATMOSPHERE_HYDROSTATIC, NULL},
	{"ABUND_FILE", KEY_ABUNDANCES_FILE, NULL},
	{"METALLICITY", KEY_ABUNDANCES_METALLICITY_DEX, NULL},
	{"WAVETABLE", KEY_WAVELENGTHS_TABLE_FILE, NULL},
	{"LAMBDA_REF", KEY_WAVELENGTHS_REFERENCE_NM, NULL},
	{"VACUUM_TO_AIR", KEY_WAVELENGTHS_VACUUM_TO_AIR, NULL},
	{"VMICRO_CHAR", KEY_LINES_VMICRO_KMS, NULL},
	{"VMACRO_TRESH", KEY_LINES_VMACRO_THRESHOLD_KMS, NULL},
	{"SOLVE_NE", KEY_CHEMISTRY_SOLVE_NE, NULL},
	{"NON_ICE", KEY_CHEMISTRY_NON_ICE, NULL},
	{"HYDROGEN_LTE", KEY_BACKGROUND_HYDROGEN_LTE, NULL},
	{"ALLOW_PASSIVE_BB", KEY_BACKGROUND_ALLOW_PASSIVE_BB, NULL},
	{"OPACITY_FUDGE", KEY_BACKGROUND_OPACITY_FUDGE_FILE, NULL},
	{"RLK_SCATTER", KEY_BACKGROUND_KURUCZ_SCATTER, NULL},
	{"RLK_EXPLICIT", KEY_BACKGROUND_KURUCZ_EXPLICIT_LABELS, NULL},
	{"N_MAX_SCATTER", KEY_BACKGROUND_SCATTERING_N_MAX_SCATTER, NULL},
	{"BACKGROUND_N_MAX_ITER", KEY_BACKGROUND_SCATTERING_N_MAX_ITER, NULL},
	{"BACKGROUND_ITER_LIMIT", KEY_BACKGROUND_SCATTERING_ITER_LIMIT, NULL},
	{"BACKGROUND_ANDERSON_DEPTH", KEY_BACKGROUND_SCATTERING_ANDERSON_DEPTH, NULL},
	{"BACKGROUND_OPERATOR", KEY_BACKGROUND_SCATTERING_OPERATOR, NULL},
	{"BACKGROUND_LINEAR_ALBEDO", KEY_BACKGROUND_SCATTERING_LINEAR_ALBEDO, NULL},
	{"BACKGROUND_LINEAR_TAU", KEY_BACKGROUND_SCATTERING_LINEAR_TAU, NULL},
	{"KURUCZ_PF_DATA", KEY_DATA_KURUCZ_PF, NULL},
	{"HMINUS_BF_DATA", KEY_DATA_HMINUS_BF, NULL},
	{"GAUNT_FF_DATA", KEY_DATA_GAUNT_FF, NULL},
	{"S_INTERPOLATION", KEY_FORMAL_SOLUTION_SOURCE, NULL},
	{"S_INTERPOLATION_STOKES", KEY_FORMAL_SOLUTION_SOURCE_STOKES, NULL},
	{"S_INTERPOLATION_LONGCHAR", KEY_FORMAL_SOLUTION_SOURCE_LONGCHAR, NULL},
	{"INTERPOLATE_2D", KEY_FORMAL_SOLUTION_INTERP_2D, NULL},
	{"INTERPOLATE_3D", KEY_FORMAL_SOLUTION_INTERP_3D, NULL},
	{"STOKES_MODE", KEY_POLARIZATION_MODE, NULL},
	{"STOKES_INPUT", KEY_POLARIZATION_FIELD_FILE, NULL},
	{"B_STRENGTH_CHAR", KEY_POLARIZATION_B_CHAR_TESLA, NULL},
	{"MAGNETO_OPTICAL", KEY_POLARIZATION_MAGNETO_OPTICAL, NULL},
	{"BACKGROUND_POLARIZATION", KEY_POLARIZATION_BACKGROUND_POLARIZATION, NULL},
	{"PRD_N_MAX_ITER", KEY_PRD_N_MAX_ITER, NULL},
	{"PRD_DAMPING", KEY_PRD_DAMPING, NULL},
	{"PRD_REBUILD_FACTOR", KEY_PRD_REBUILD_FACTOR, NULL},
	{"PRD_ANGLE_SWITCH", KEY_PRD_ANGLE_SWITCH, NULL},
	{"PRD_ANGLE_DEP", KEY_PRD_ANGLE_DEPENDENCE, NULL},
	{"XRD", KEY_PRD_XRD, NULL},
	{"PRDH_LIMIT_MEM", KEY_PRD_HYBRID_LIMIT_MEMORY, NULL},
	{"SOLVER", KEY_SOLVER_METHOD, NULL},
	{"N_MAX_ITER", KEY_SOLVER_N_MAX_ITER, NULL},
	{"ITER_LIMIT", KEY_SOLVER_ITER_LIMIT, NULL},
	{"ERROR_LIMIT", KEY_SOLVER_ERROR_LIMIT, NULL},
	{"I_SUM", KEY_SOLVER_I_SUM, NULL},
	{"ANDERSON_DEPTH", KEY_SOLVER_ANDERSON_DEPTH, NULL},
	{"ANDERSON_DELAY", KEY_SOLVER_ANDERSON_DELAY, NULL},
	{"ANDERSON_COND_MAX", KEY_SOLVER_ANDERSON_COND_MAX, NULL},
	{"ANDERSON_SAFEGUARD", KEY_SOLVER_ANDERSON_SAFEGUARD, NULL},
	{"ANDERSON_SAFEGUARD_WINDOW", KEY_SOLVER_ANDERSON_SAFEGUARD_WINDOW, NULL},
	{"ANDERSON_VARIABLES", KEY_SOLVER_ANDERSON_VARIABLES, NULL},
	{"ANDERSON_COEFFICIENTS", KEY_SOLVER_ANDERSON_COEFFICIENTS, NULL},
	{"ANDERSON_EXTRAPOLATE", KEY_SOLVER_ANDERSON_EXTRAPOLATE, NULL},
	{"NEWTON_NOISE", KEY_SOLVER_NEWTON_NOISE, NULL},
	{"NEWTON_KRYLOV_MAX", KEY_SOLVER_NEWTON_KRYLOV_MAX, NULL},
	{"NEWTON_ETA_MAX", KEY_SOLVER_NEWTON_ETA_MAX, NULL},
	{"NEWTON_VARIABLES", KEY_SOLVER_NEWTON_VARIABLES, NULL},
	{"NG_DELAY", KEY_SOLVER_NG_DELAY, NULL},
	{"NG_ORDER", KEY_SOLVER_NG_ORDER, NULL},
	{"NG_PERIOD", KEY_SOLVER_NG_PERIOD, NULL},
	{"NG_MOLECULES", KEY_SOLVER_NG_MOLECULES, NULL},
	{"PRD_ITER_LIMIT", KEY_SOLVER_NG_PRD_ITER_LIMIT, NULL},
	{"PRD_NG_DELAY", KEY_SOLVER_NG_PRD_NG_DELAY, NULL},
	{"PRD_NG_ORDER", KEY_SOLVER_NG_PRD_NG_ORDER, NULL},
	{"PRD_NG_PERIOD", KEY_SOLVER_NG_PRD_NG_PERIOD, NULL},
	{"COLL_RELAX_NSTEP", KEY_SOLVER_NG_COLLISIONAL_RELAXATION_N_STEP, NULL},
	{"COLL_RELAX_FACTOR", KEY_SOLVER_NG_COLLISIONAL_RELAXATION_FACTOR, NULL},
	{"BACKGROUND_FILE", KEY_STORAGE_BACKGROUND_FILE, NULL},
	{"OLD_BACKGROUND", KEY_STORAGE_BACKGROUND_REUSE, NULL},
	{"BACKGROUND_DOUBLE", KEY_STORAGE_BACKGROUND_DOUBLE_PRECISION, NULL},
	{"NRAYS", KEY_ANGLES_N_RAYS, NULL},
	{"ANGLE_SET", KEY_ANGLES_SET, NULL},
	{"ANGLE_SET", KEY_ANGLES_N_INCLINATION, "SET_GL_"},
	{"ANGLE_SET", KEY_ANGLES_N_AZIMUTH, "SET_GL_"},
	{"STARTING_J", KEY_RESTART_J, "OLD_J"},
	{"J_FILE", KEY_OUTPUT_J, NULL},
	{"XDR_ENDIAN", KEY_POLARIZATION_FIELD_FORMAT, NULL},
	{"OPACITY_OUTPUT", KEY_OUTPUT_OPACITY, NULL},
	{"RADRATE_OUTPUT", KEY_OUTPUT_RADRATE, NULL},
	{"COLLRATE_OUTPUT", KEY_OUTPUT_COLLRATE, NULL},
	{"DAMPING_OUTPUT", KEY_OUTPUT_DAMPING, NULL},
	{"KURUCZ_DATA", KEY_BACKGROUND_KURUCZ_LINE_LISTS, NULL}};

#define N_KEYWORD_KEYS ((int) (sizeof(keywordKeys) / sizeof(keywordKeys[0])))

/* --- Whether the keyword was given in the input: its key, for a TOML
	   file (its default is never a conflict) -- ------------------- */

static bool_t keywordSet(const Options *options, const char *name)
{
	int n;

	for (n = 0; n < N_KEYWORD_KEYS; n++)
		if (!strcmp(keywordKeys[n].keyword, name)) return keyGiven(options, keywordKeys[n].key);
	return FALSE;
}

/* --- The keys of a keyword the keyword file sets: given, or derived
	   for a keyword the front end set itself (optionsSetSynthesised) -- */

static void markKeyword(Options *options, const char *name, const char *value, enum KeyState state)
{
	int n;

	for (n = 0; n < N_KEYWORD_KEYS; n++) {
		const char *when = keywordKeys[n].when;

		if (!strcmp(keywordKeys[n].keyword, name) && (when == NULL || !strncmp(value, when, strlen(when))))
			options->keySet[keywordKeys[n].key] = state;
	}
}
/* ------- end ---------------------------- keywordSet -------------- */

/* ------- begin -------------------------- setKeywordValue --------- */

/* --- Change the value string of a keyword before or after reading:
	   a default that depends on the program, or the value in use for
	   --show-keywords -- ----------------------------------------- */

static void setKeywordValue(Options *options, const char *name, const char *value)
{
	Keyword *theKeywords = options->keyword;
	int      Nkeyword    = options->Nkeyword;
	int      n;

	for (n = 0; n < Nkeyword; n++) {
		if (!strcmp(theKeywords[n].keyword, name)) {
			strcpy(theKeywords[n].value, value);
			return;
		}
	}
}
/* ------- end ---------------------------- setKeywordValue --------- */
