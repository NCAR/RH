/* ------- file: -------------------------- legacykeywords.c --------

	   The keyword table of rh-convert (F-24, Q-163; legacykeywords.h):
	   the keywords with their defaults, types, setters (readvalue.c) and
	   the fields of the options object they set; one keyword = value pair
	   recorded at a time (legacySet), then the setters, the derived
	   defaults of the core (optionsDerive) and the checks of the keywords
	   against each other (legacyFinish, optionsCheckLegacy in
	   legacycheck.c). Moved from the core (src/model/options.c), which
	   keeps the options object and no keyword table -- ------------- */

#include <stddef.h>
#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "datapaths.h"
#include "legacydata.h"
#include "legacykeywords.h"

/* --- Function prototypes --                          -------------- */

static void markKeyword(Options *options, const char *name, const char *value, enum KeyState state);
static void setKeywordValue(LegacyKeywords *lk, const char *name, const char *value);

/* --- A key given in the input, not derived (F-24, Q-162) -- ------- */

static inline bool_t keyGiven(const Options *options, enum OptionKey key)
{
	return options->keySet[key] == KEY_SET;
}

/* ------- begin -------------------------- legacyKeywordsInit ------ */

/* --- The table of keywords, in the order in which they are checked
	   and set; the targets are offsets into the options. All unset -- */

void legacyKeywordsInit(LegacyKeywords *lk)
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
				   "RH_N_OPTIONS (legacykeywords.h) is too small for the keyword table");

	memset(lk, 0, sizeof(*lk));
	memcpy(lk->keyword, theKeywords, sizeof(theKeywords));
	lk->Nkeyword = (int) (sizeof(theKeywords) / sizeof(theKeywords[0]));
}
/* ------- end ---------------------------- legacyKeywordsInit ------ */

/* ------- begin -------------------------- legacySet --------------- */

/* --- One keyword = value pair of the keyword file: the value string
	   is recorded, the setters run in legacyFinish -- ------------ */

static rh_status setOption(RHState *rh, LegacyKeywords *lk, const char *keyword, const char *value, bool_t warn,
						   bool_t synthesised)
{
	const char routineName[] = "readValues";
	Keyword   *theKeywords   = lk->keyword;
	int        Nkeyword      = lk->Nkeyword;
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

rh_status legacySet(RHState *rh, LegacyKeywords *lk, const char *keyword, const char *value)
{
	return setOption(rh, lk, keyword, value, TRUE, FALSE);
}

rh_status legacySetSynthesised(RHState *rh, LegacyKeywords *lk, const char *keyword, const char *value)
{
	return setOption(rh, lk, keyword, value, FALSE, TRUE);
}

const Keyword *legacyFind(const LegacyKeywords *lk, const char *keyword)
{
	int n;

	for (n = 0; n < lk->Nkeyword; n++)
		if (!strcmp(keyword, lk->keyword[n].keyword)) return &lk->keyword[n];
	return NULL;
}
/* ------- end ---------------------------- legacySet --------------- */

/* ------- begin -------------------------- legacyFinish ------------ */

/* --- After the last pair: the required keywords, the setters (each
	   keyword, set or not, in table order), the derived defaults of the
	   core (optionsDerive) and the checks of the keywords against each
	   other (optionsCheckLegacy). The value strings of the keywords whose
	   default optionsDerive made are the values in use, for
	   --show-keywords -- ------------------------------------------- */

rh_status legacyFinish(RHState *rh, LegacyKeywords *lk)
{
	const char routineName[] = "readInput";

	Keyword *theKeywords = lk->keyword;
	int      Nkeyword    = lk->Nkeyword;
	int      n, Nmessages = 0;
	Options *options = rh->options;

	if (options->finished)
		return Fail(rh, RH_E_STATE, routineName,
					"optionsFinish runs once per options object: a second run would parse every target again"
					" and undo the edits made since");

	for (n = 0; n < Nkeyword; n++) {
		if ((!theKeywords[n].set) &&
			(theKeywords[n].type == KEYWORD_REQUIRED)) {
			return Fail(rh, RH_E_INPUT, "readValues", "Missing input value for required keyword %s",
						theKeywords[n].keyword);
		}
		RH_TRY((*theKeywords[n].setValue)(rh, theKeywords[n].value,
										  keywordTarget(options, &theKeywords[n])));
	}

	RH_TRY(optionsDerive(options, rh->model->topology));
	if (options->keySet[KEY_SOLVER_ITER_LIMIT] == KEY_DERIVED) {
		char value[32];

		snprintf(value, sizeof(value), "%.6E", options->input.errorLimit);
		setKeywordValue(lk, "ITER_LIMIT", value);
	}
	if (options->keySet[KEY_BACKGROUND_SCATTERING_ITER_LIMIT] == KEY_DERIVED) {
		char value[32];

		snprintf(value, sizeof(value), "%.6E", options->input.bg_iterLimit);
		setKeywordValue(lk, "BACKGROUND_ITER_LIMIT", value);
	}
	if (options->keySet[KEY_PRD_DAMPING] == KEY_DERIVED) setKeywordValue(lk, "PRD_DAMPING", "1.0");
	if (options->keySet[KEY_SOLVER_NG_PRD_ITER_LIMIT] == KEY_DERIVED) setKeywordValue(lk, "PRD_ITER_LIMIT", "0.0");
	if (options->keySet[KEY_FORMAL_SOLUTION_SOURCE] == KEY_DERIVED)
		setKeywordValue(lk, "S_INTERPOLATION", "bezier2_path"); /* (the TOML value: it has no legacy spelling, N-94) */

	RH_TRY(optionsCheckLegacy(rh, lk, &options->given, &Nmessages));
	options->finished = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- legacyFinish ------------ */

/* ------- begin -------------------------- legacyShow -------------- */

/* --- The keyword table (the value strings as read) for --show-keywords
	   (-s) to stderr; readInputKeywords calls it after legacyFinish, and
	   rh-convert ends after it (Q-60) -- ---------------------------- */

void legacyShow(const LegacyKeywords *lk)
{
	const Keyword *theKeywords = lk->keyword;
	int            Nkeyword    = lk->Nkeyword;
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
/* ------- end ---------------------------- legacyShow -------------- */

/* ------- begin -------------------------- legacyKeywordGiven ------ */

/* --- The keys of the keywords (F-24, Q-162): the keys of the TOML
	   configuration that a keyword sets, for the marks of Options.keySet
	   of a keyword file (markKeyword) and for the legacy checks, which
	   ask whether a keyword was given (legacyKeywordGiven). A keyword with
	   several keys has a row for each (the first is the one
	   legacyKeywordGiven asks about); a keyword without a key (ATMOS_OUTPUT,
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

/* --- Whether the keyword was given in the input: its first key -- */

bool_t legacyKeywordGiven(const Options *options, const char *name)
{
	int n;

	for (n = 0; n < N_KEYWORD_KEYS; n++)
		if (!strcmp(keywordKeys[n].keyword, name)) return keyGiven(options, keywordKeys[n].key);
	return FALSE;
}

/* --- The keys of a keyword the keyword file sets: given, or derived
	   for a keyword the front end set itself (legacySetSynthesised) -- */

static void markKeyword(Options *options, const char *name, const char *value, enum KeyState state)
{
	int n;

	for (n = 0; n < N_KEYWORD_KEYS; n++) {
		const char *when = keywordKeys[n].when;

		if (!strcmp(keywordKeys[n].keyword, name) && (when == NULL || !strncmp(value, when, strlen(when))))
			options->keySet[keywordKeys[n].key] = state;
	}
}
/* ------- end ---------------------------- legacyKeywordGiven ------ */

/* ------- begin -------------------------- setKeywordValue --------- */

/* --- Change the value string of a keyword before or after reading:
	   a default that depends on the program, or the value in use for
	   --show-keywords -- ----------------------------------------- */

static void setKeywordValue(LegacyKeywords *lk, const char *name, const char *value)
{
	Keyword *theKeywords = lk->keyword;
	int      Nkeyword    = lk->Nkeyword;
	int      n;

	for (n = 0; n < Nkeyword; n++) {
		if (!strcmp(theKeywords[n].keyword, name)) {
			strcpy(theKeywords[n].value, value);
			return;
		}
	}
}
/* ------- end ---------------------------- setKeywordValue --------- */

/* ------- begin -------------------------- legacyDataDefaults ------ */

void legacyDataDefaults(RHState *rh, LegacyKeywords *lk)
{
	/* --- What the legacy front end always did: HMINUS_BF_DATA and
		   GAUNT_FF_DATA default to the files of ../../Atoms (the
		   default value of the keyword, so that overriding it warns
		   as before), the Barklem tables are there too (there is no
		   keyword), KURUCZ_PF_DATA is required -- ---------------- */

	int n;

	snprintf(rh->options->data.dir, sizeof(rh->options->data.dir), "%s", dataLegacyDir());

	/* --- NON_ICE reads the file a run writes, in the working directory
		   (B-105: the legacy front end has no keyword for the name) -- */

	snprintf(rh->options->input.nonIceFile, sizeof(rh->options->input.nonIceFile), "%s", MOLECULAR_CONCENTRATION_FILE);
	for (n = 0; n < DATA_NPATHS; n++) {
		const DataPath *p = &dataPaths[n];
		char           *path;

		if (p->keyword != NULL && !strcmp(p->keyword, "KURUCZ_PF_DATA")) continue;
		path = (p->keyword != NULL) ? ((Keyword *) legacyFind(lk, p->keyword))->value : dataPathField(rh, p);
		(void) dataJoin(dataLegacyDir(), p->name, path);
	}
}
/* ------- end ---------------------------- legacyDataDefaults ------ */

/* ------- end ---------------------------- legacykeywords.c -------- */
