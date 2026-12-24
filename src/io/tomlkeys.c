/* ------- file: -------------------------- tomlkeys.c --------------

	   The table of keys of the TOML configuration, from
	   docs/CONFIG.md section 3 (see tomlkeys.h). The keys are in
	   the order of the tables there, which is the order
	   --show-config prints them in.

	   --------------------------                      ----------RH-- */

#include <string.h>

#include "rh.h"
#include "atmos.h"
#include "inputs.h"
#include "tomlkeys.h"

/* --- The enumerations: TOML value, legacy value, code of the field */

static const EnumVal eSolveNe[]      = {{"none", "NONE", NONE},
										{"once", "ONCE", ONCE},
										{"iteration", "ITERATION", ITERATION},
										{NULL, NULL, 0}};
static const EnumVal eBgOperator[]   = {{"tridiagonal", "TRIDIAGONAL", BG_OPERATOR_TRIDIAGONAL},
										{"diagonal", "DIAGONAL", BG_OPERATOR_DIAGONAL},
										{NULL, NULL, 0}};
static const EnumVal eSource[]       = {{"linear", "S_LINEAR", S_LINEAR},
										{"bezier3", "S_BEZIER3", S_BEZIER3},
										{NULL, NULL, 0}};
static const EnumVal eSourceStokes[] = {{"delo_bezier3", "DELO_BEZIER3", DELO_BEZIER3},
										{NULL, NULL, 0}};
static const EnumVal eInterp2D[]     = {{"linear", "LINEAR_2D", LINEAR_2D},
										{"bezier", "BEZIER_2D", BEZIER_2D},
										{NULL, NULL, 0}};
static const EnumVal eInterp3D[]     = {{"linear", "LINEAR_3D", LINEAR_3D},
										{"bicubic", "BICUBIC_3D", BICUBIC_3D},
										{NULL, NULL, 0}};
static const EnumVal eStokesMode[]   = {{"none", "NO_STOKES", NO_STOKES},
										{"field_free", "FIELD_FREE", FIELD_FREE},
										{"full_stokes", "FULL_STOKES", FULL_STOKES},
										{NULL, NULL, 0}};
static const EnumVal eFieldFormat[]  = {{"xdr", "TRUE", 1}, {"native", "FALSE", 0}, {NULL, NULL, 0}};
static const EnumVal ePrdAngle[]     = {{"averaged", "PRD_ANGLE_AVER", PRD_ANGLE_AVER},
										{"approximate", "PRD_ANGLE_APPROX", PRD_ANGLE_APPROX},
										{"full", "PRD_ANGLE_DEP", PRD_ANGLE_DEP},
										{NULL, NULL, 0}};
static const EnumVal eMethod[]       = {{"anderson", "ANDERSON", SOLVER_ANDERSON},
										{"ng", "NG", SOLVER_NG},
										{"fixed_point", "FIXED_POINT", SOLVER_FIXED_POINT},
										{"newton_krylov", "NEWTON_KRYLOV", SOLVER_NEWTON_KRYLOV},
										{NULL, NULL, 0}};
static const EnumVal eVariables[]    = {{"log", "LOG", VARIABLES_LOG},
										{"relative", "RELATIVE", VARIABLES_RELATIVE},
										{NULL, NULL, 0}};
static const EnumVal eCoefficients[] = {{"global", "GLOBAL", ANDERSON_GLOBAL},
										{"per_block", "PER_BLOCK", ANDERSON_PER_BLOCK},
										{NULL, NULL, 0}};
static const EnumVal eExtrapolate[]  = {{"all", "ALL", EXTRAPOLATE_ALL},
										{"populations", "POPULATIONS", EXTRAPOLATE_POPULATIONS},
										{"populations_rho", "POPULATIONS_RHO",
										 EXTRAPOLATE_POPULATIONS_RHO},
										{NULL, NULL, 0}};

/* --- The keys, table by table (CONFIG.md section 3). The keys that
	   later steps add (Q-73 to Q-79) are not in it: tomlLater below -- */

const KeyDef tomlKeys[] = {
	/* [run] */
	{"run.geometry", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"run.mode", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"run.threads", K_INT, "N_THREADS", NULL, 0, 0},
	{"run.stop_file", K_STRING, NULL, NULL, 0, KF_SPECIAL},

	/* --- [columns]: the geometry "columns" only (Q-89); the order of COLUMNS_KEY_* of inputs.h --- */
	{"columns.snapshot", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.x_start", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.x_end", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.x_step", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.y_start", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.y_end", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.y_step", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.gravity", K_FLOAT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.vturb_multiplier", K_FLOAT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.warm_start", K_BOOL, NULL, NULL, G1, KF_SPECIAL},
	{"columns.precision", K_STRING, NULL, NULL, G1, KF_SPECIAL},
	{"columns.write_populations", K_BOOL, NULL, NULL, G1, KF_SPECIAL},
	{"columns.max_failures", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"columns.rerun", K_BOOL, NULL, NULL, G1, KF_SPECIAL},
	/* [ray]: the table of ray mode, written after [run] (Q-73 c); the order of ray.input */
	{"ray.mux", K_FLOAT, NULL, NULL, G2 | G3, KF_SPECIAL},
	{"ray.muy", K_FLOAT, NULL, NULL, G3, KF_SPECIAL},
	{"ray.muz", K_FLOAT, NULL, NULL, G1 | G2, KF_SPECIAL},
	{"ray.wavelengths", K_INTLIST, NULL, NULL, 0, KF_SPECIAL},
	{"ray.background_file", K_STRING, "BACKGROUND_RAY_FILE", NULL, 0, 0},
	{"ray.ascii_table", K_BOOL, NULL, NULL, G1, KF_SPECIAL},
	/* [atmosphere] */
	{"atmosphere.file", K_STRING, "ATMOS_FILE", NULL, 0, 0},
	{"atmosphere.itop_file", K_STRING, "ATMOS_ITOP", NULL, G1, KF_ABSENT_NONE},
	{"atmosphere.hydrostatic", K_BOOL, "HYDROSTATIC", NULL, 0, 0},
	/* [abundances] */
	{"abundances.file", K_STRING, "ABUND_FILE", NULL, 0, 0},
	{"abundances.metallicity_dex", K_FLOAT, "METALLICITY", NULL, 0, 0},
	/* [angles] */
	{"angles.set", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"angles.n_rays", K_INT, NULL, NULL, G1, KF_SPECIAL},
	{"angles.n_inclination", K_INT, NULL, NULL, G2 | G3, KF_SPECIAL},
	{"angles.n_azimuth", K_INT, NULL, NULL, G2 | G3, KF_SPECIAL},
	/* [wavelengths] */
	{"wavelengths.table_file", K_STRING, "WAVETABLE", NULL, 0, KF_ABSENT_NONE},
	{"wavelengths.reference_nm", K_FLOAT, "LAMBDA_REF", NULL, 0, 0},
	{"wavelengths.vacuum_to_air", K_BOOL, "VACUUM_TO_AIR", NULL, 0, 0},
	/* [lines] */
	{"lines.vmicro_kms", K_FLOAT, "VMICRO_CHAR", NULL, 0, KF_KMS},
	{"lines.vmacro_threshold_kms", K_FLOAT, "VMACRO_TRESH", NULL, 0, KF_KMS},
	/* [chemistry] */
	{"chemistry.solve_ne", K_ENUM, "SOLVE_NE", eSolveNe, 0, 0},
	{"chemistry.non_ice", K_BOOL, "NON_ICE", NULL, 0, 0},
	{"chemistry.non_ice_file", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	/* [background] */
	{"background.hydrogen_lte", K_BOOL, "HYDROGEN_LTE", NULL, 0, 0},
	{"background.allow_passive_bb", K_BOOL, "ALLOW_PASSIVE_BB", NULL, 0, 0},
	{"background.opacity_fudge_file", K_STRING, "OPACITY_FUDGE", NULL, 0, KF_ABSENT_NONE},
	/* [background.kurucz] */
	{"background.kurucz.line_lists", K_STRLIST, NULL, NULL, 0, KF_SPECIAL},
	{"background.kurucz.scatter", K_BOOL, "RLK_SCATTER", NULL, 0, 0},
	{"background.kurucz.explicit_labels", K_BOOL, "RLK_EXPLICIT", NULL, 0, 0},
	/* [background.scattering] */
	{"background.scattering.n_max_scatter", K_INT, "N_MAX_SCATTER", NULL, 0, 0},
	{"background.scattering.n_max_iter", K_INT, "BACKGROUND_N_MAX_ITER", NULL, 0, 0},
	{"background.scattering.iter_limit", K_FLOAT, "BACKGROUND_ITER_LIMIT", NULL, 0, 0},
	{"background.scattering.anderson_depth", K_INT, "BACKGROUND_ANDERSON_DEPTH", NULL, 0, 0},
	{"background.scattering.operator", K_ENUM, "BACKGROUND_OPERATOR", eBgOperator, 0, 0},
	{"background.scattering.linear_albedo", K_FLOAT, "BACKGROUND_LINEAR_ALBEDO", NULL, 0, 0},
	{"background.scattering.linear_tau", K_FLOAT, "BACKGROUND_LINEAR_TAU", NULL, 0, 0},
	/* [data]: the paths are made from dir where they are not given (datapaths.c) */
	{"data.dir", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"data.kurucz_pf", K_STRING, "KURUCZ_PF_DATA", NULL, 0, 0},
	{"data.hminus_bf", K_STRING, "HMINUS_BF_DATA", NULL, 0, 0},
	{"data.gaunt_ff", K_STRING, "GAUNT_FF_DATA", NULL, 0, 0},
	{"data.barklem_sp", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"data.barklem_pd", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"data.barklem_df", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	/* [formal_solution] */
	{"formal_solution.source", K_ENUM, "S_INTERPOLATION", eSource, 0, 0},
	{"formal_solution.source_stokes", K_ENUM, "S_INTERPOLATION_STOKES", eSourceStokes, 0, 0},
	{"formal_solution.source_longchar", K_ENUM, "S_INTERPOLATION_LONGCHAR", eSource, G2 | G3, 0},
	{"formal_solution.interp_2d", K_ENUM, "INTERPOLATE_2D", eInterp2D, G2, 0},
	{"formal_solution.interp_3d", K_ENUM, "INTERPOLATE_3D", eInterp3D, G3, 0},
	/* [polarization] */
	{"polarization.mode", K_ENUM, "STOKES_MODE", eStokesMode, 0, 0},
	{"polarization.field_file", K_STRING, "STOKES_INPUT", NULL, 0, KF_ABSENT_NONE},
	{"polarization.field_format", K_ENUM, NULL, eFieldFormat, 0, KF_SPECIAL},
	{"polarization.b_char_tesla", K_FLOAT, "B_STRENGTH_CHAR", NULL, 0, 0},
	{"polarization.magneto_optical", K_BOOL, "MAGNETO_OPTICAL", NULL, 0, 0},
	{"polarization.background_polarization", K_BOOL, "BACKGROUND_POLARIZATION", NULL, 0, 0},
	/* [prd] */
	{"prd.n_max_iter", K_INT, "PRD_N_MAX_ITER", NULL, 0, 0},
	{"prd.damping", K_FLOAT, "PRD_DAMPING", NULL, 0, 0},
	{"prd.rebuild_factor", K_FLOAT, "PRD_REBUILD_FACTOR", NULL, 0, 0},
	{"prd.angle_switch", K_FLOAT, "PRD_ANGLE_SWITCH", NULL, 0, 0},
	{"prd.angle_dependence", K_ENUM, "PRD_ANGLE_DEP", ePrdAngle, 0, 0},
	{"prd.xrd", K_BOOL, "XRD", NULL, 0, 0},
	{"prd.hybrid_limit_memory", K_BOOL, "PRDH_LIMIT_MEM", NULL, 0, 0},
	/* [solver] */
	{"solver.method", K_ENUM, "SOLVER", eMethod, 0, 0},
	{"solver.n_max_iter", K_INT, "N_MAX_ITER", NULL, 0, 0},
	{"solver.iter_limit", K_FLOAT, "ITER_LIMIT", NULL, 0, 0},
	{"solver.error_limit", K_FLOAT, "ERROR_LIMIT", NULL, 0, 0},
	{"solver.i_sum", K_INT, "I_SUM", NULL, 0, 0},
	/* [solver.anderson] */
	{"solver.anderson.depth", K_INT, "ANDERSON_DEPTH", NULL, 0, 0},
	{"solver.anderson.delay", K_INT, "ANDERSON_DELAY", NULL, 0, 0},
	{"solver.anderson.cond_max", K_FLOAT, "ANDERSON_COND_MAX", NULL, 0, 0},
	{"solver.anderson.safeguard", K_FLOAT, "ANDERSON_SAFEGUARD", NULL, 0, 0},
	{"solver.anderson.safeguard_window", K_INT, "ANDERSON_SAFEGUARD_WINDOW", NULL, 0, 0},
	{"solver.anderson.variables", K_ENUM, "ANDERSON_VARIABLES", eVariables, 0, 0},
	{"solver.anderson.coefficients", K_ENUM, "ANDERSON_COEFFICIENTS", eCoefficients, 0, 0},
	{"solver.anderson.extrapolate", K_ENUM, "ANDERSON_EXTRAPOLATE", eExtrapolate, 0, 0},
	/* [solver.newton] */
	{"solver.newton.noise", K_FLOAT, "NEWTON_NOISE", NULL, 0, 0},
	{"solver.newton.krylov_max", K_INT, "NEWTON_KRYLOV_MAX", NULL, 0, 0},
	{"solver.newton.eta_max", K_FLOAT, "NEWTON_ETA_MAX", NULL, 0, 0},
	{"solver.newton.variables", K_ENUM, "NEWTON_VARIABLES", eVariables, 0, 0},
	/* [solver.ng] */
	{"solver.ng.delay", K_INT, "NG_DELAY", NULL, 0, 0},
	{"solver.ng.order", K_INT, "NG_ORDER", NULL, 0, 0},
	{"solver.ng.period", K_INT, "NG_PERIOD", NULL, 0, 0},
	{"solver.ng.molecules", K_BOOL, "NG_MOLECULES", NULL, 0, 0},
	/* [solver.ng.prd] */
	{"solver.ng.prd.iter_limit", K_FLOAT, "PRD_ITER_LIMIT", NULL, 0, 0},
	{"solver.ng.prd.ng_delay", K_INT, "PRD_NG_DELAY", NULL, 0, 0},
	{"solver.ng.prd.ng_order", K_INT, "PRD_NG_ORDER", NULL, 0, 0},
	{"solver.ng.prd.ng_period", K_INT, "PRD_NG_PERIOD", NULL, 0, 0},
	/* [solver.ng.collisional_relaxation] */
	{"solver.ng.collisional_relaxation.n_step", K_INT, "COLL_RELAX_NSTEP", NULL, 0, 0},
	{"solver.ng.collisional_relaxation.factor", K_FLOAT, "COLL_RELAX_FACTOR", NULL, 0, 0},
	/* [storage]: the directory of the scratch files (Q-98) */
	{"storage.dir", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	/* [storage.background] */
	{"storage.background.store", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"storage.background.file", K_STRING, "BACKGROUND_FILE", NULL, 0, 0},
	{"storage.background.reuse", K_BOOL, "OLD_BACKGROUND", NULL, 0, 0},
	{"storage.background.double_precision", K_BOOL, "BACKGROUND_DOUBLE", NULL, 0, 0},
	/* [storage.prd_weights], [storage.imu] (Q-76) */
	{"storage.prd_weights.store", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"storage.imu.store", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	/* [restart] */
	{"restart.state_file", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"restart.j", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"restart.jgas", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"restart.imu_file", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	/* [checkpoint] (Q-113, level and level_on_stop Q-115) */
	{"checkpoint.file", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"checkpoint.every_iterations", K_INT, NULL, NULL, 0, KF_SPECIAL},
	{"checkpoint.level", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"checkpoint.level_on_stop", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	/* [output] */
	{"output.dir", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"output.result_file", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"output.state_file", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"output.diagnostics_file", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"output.rays_file", K_STRING, NULL, NULL, 0, KF_SPECIAL},
	{"output.columns_file", K_STRING, NULL, NULL, G1, KF_SPECIAL}, /* the geometry "columns" only (Q-89) */
	{"output.j", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"output.jgas", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"output.opacity", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"output.radrate", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"output.collrate", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"output.damping", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"output.metals", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"output.background", K_BOOL, NULL, NULL, 0, KF_SPECIAL},
	{"output.stats", K_BOOL, NULL, NULL, 0, KF_SPECIAL}};

const int tomlNkeys = (int) (sizeof(tomlKeys) / sizeof(tomlKeys[0]));

/* --- The tables. [species] holds the two arrays and has no key of
	   the table above; [storage] only the table background -- ----- */

const TableDef tomlTables[] = {{"run", 0, 0},
							   {"ray", 0, 0},
							   {"atmosphere", 0, 0},
							   {"abundances", 0, 0},
							   {"angles", 0, 0},
							   {"wavelengths", 0, 0},
							   {"lines", 0, 0},
							   {"chemistry", 0, 0},
							   {"background", 0, 0},
							   {"background.kurucz", 0, 0},
							   {"background.scattering", 0, 0},
							   {"data", 0, 0},
							   {"formal_solution", 0, 0},
							   {"polarization", 0, 0},
							   {"prd", 0, 0},
							   {"solver", 0, 0},
							   {"solver.anderson", 0, MET_ANDERSON},
							   {"solver.newton", 0, MET_NEWTON},
							   {"solver.ng", 0, MET_NG | MET_FIXED},
							   {"solver.ng.prd", 0, MET_NG},
							   {"solver.ng.collisional_relaxation", 0, MET_NG},
							   {"storage", 0, 0},
							   {"storage.background", 0, 0},
							   {"storage.prd_weights", 0, 0},
							   {"storage.imu", 0, 0},
							   {"restart", 0, 0},
							   {"checkpoint", 0, 0},
							   {"output", 0, 0},
							   {"species", 0, 0},
							   {"columns", G1, 0}};

const int tomlNtables = (int) (sizeof(tomlTables) / sizeof(tomlTables[0]));

/* --- Keys and tables of the later steps of the library track, which
	   the schema has and the reader does not accept yet (CONFIG.md
	   section 2, "Steps") -- ---------------------------------------- */

const LaterDef tomlLater[] = {{"abundances.scale", "step F-14"},
							  {"abundances.override", "step F-13"},
							  {"profile", "a later step"},
							  {NULL, NULL}};

/* ------- begin -------------------------- tomlKeyIndex.c ---------- */

int tomlKeyIndex(const char *key)
{
	int n;

	for (n = 0; n < tomlNkeys; n++)
		if (!strcmp(tomlKeys[n].key, key)) return n;
	return -1;
}
/* ------- end ---------------------------- tomlKeyIndex.c ---------- */

/* ------- begin -------------------------- tomlTable.c ------------- */

const TableDef *tomlTable(const char *name)
{
	int n;

	for (n = 0; n < tomlNtables; n++)
		if (!strcmp(tomlTables[n].name, name)) return &tomlTables[n];
	return NULL;
}
/* ------- end ---------------------------- tomlTable.c ------------- */

/* ------- begin -------------------------- tomlEnumByCode.c -------- */

const EnumVal *tomlEnumByCode(const KeyDef *key, int code)
{
	const EnumVal *e;

	for (e = key->enums; e && e->toml; e++)
		if (e->code == code) return e;
	return NULL;
}

int tomlEnumLegacyCode(const KeyDef *key, const char *legacy)
{
	const EnumVal *e;

	for (e = key->enums; e && e->toml; e++)
		if (!strcmp(e->legacy, legacy)) return e->code;
	return key->enums[0].code;
}
/* ------- end ---------------------------- tomlEnumByCode.c -------- */
