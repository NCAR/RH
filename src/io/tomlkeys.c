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
										{"bezier2_path", NULL, S_BEZIER2_PATH}, /* N-92: TOML only */
										{NULL, NULL, 0}};
static const EnumVal eSourceLong[]   = {{"linear", "S_LINEAR", S_LINEAR},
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
	[KEY_RUN_GEOMETRY]  = {"run.geometry", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_RUN_MODE]      = {"run.mode", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_RUN_THREADS]   = {"run.threads", K_INT, "N_THREADS", NULL, 0, 0, TARGET(input.Nthreads)},
	[KEY_RUN_STOP_FILE] = {"run.stop_file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},

	/* --- [columns]: the geometry "columns" only (Q-89); the order of COLUMNS_KEY_* of inputs.h --- */
	[KEY_COLUMNS_SNAPSHOT]          = {"columns.snapshot", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_X_START]           = {"columns.x_start", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_X_END]             = {"columns.x_end", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_X_STEP]            = {"columns.x_step", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_Y_START]           = {"columns.y_start", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_Y_END]             = {"columns.y_end", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_Y_STEP]            = {"columns.y_step", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_GRAVITY]           = {"columns.gravity", K_FLOAT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_VTURB_MULTIPLIER]  = {"columns.vturb_multiplier", K_FLOAT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_WARM_START]        = {"columns.warm_start", K_BOOL, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_PRECISION]         = {"columns.precision", K_STRING, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_WRITE_POPULATIONS] = {"columns.write_populations", K_BOOL, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_MAX_FAILURES]      = {"columns.max_failures", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_COLUMNS_RERUN]             = {"columns.rerun", K_BOOL, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	/* [ray]: the table of ray mode, written after [run] (Q-73 c); the order of ray.input */
	[KEY_RAY_MUX]             = {"ray.mux", K_FLOAT, NULL, NULL, G2 | G3, KF_SPECIAL, NO_TARGET},
	[KEY_RAY_MUY]             = {"ray.muy", K_FLOAT, NULL, NULL, G3, KF_SPECIAL, NO_TARGET},
	[KEY_RAY_MUZ]             = {"ray.muz", K_FLOAT, NULL, NULL, G1 | G2, KF_SPECIAL, NO_TARGET},
	[KEY_RAY_WAVELENGTHS]     = {"ray.wavelengths", K_INTLIST, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_RAY_BACKGROUND_FILE] = {"ray.background_file", K_STRING, "BACKGROUND_RAY_FILE", NULL, 0, 0, TARGET(input.background_ray_File)},
	[KEY_RAY_ASCII_TABLE]     = {"ray.ascii_table", K_BOOL, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	/* [atmosphere] */
	[KEY_ATMOSPHERE_FILE]        = {"atmosphere.file", K_STRING, "ATMOS_FILE", NULL, 0, 0, TARGET(input.atmos_input)},
	[KEY_ATMOSPHERE_ITOP_FILE]   = {"atmosphere.itop_file", K_STRING, "ATMOS_ITOP", NULL, G1, KF_ABSENT_NONE, TARGET(input.Itop)},
	[KEY_ATMOSPHERE_HYDROSTATIC] = {"atmosphere.hydrostatic", K_BOOL, "HYDROSTATIC", NULL, 0, 0, TARGET(input.hydrostatic)},
	/* (TOML only, no legacy keyword: Q-171; the target is NaN when absent) */
	[KEY_ATMOSPHERE_DEPTH_CUT_T_MAX] = {"atmosphere.depth_cut.t_max", K_FLOAT, NULL, NULL, G1, KF_SPECIAL, TARGET(input.depthCutTmax)},
	/* (TOML only, no legacy keyword: Q-172) */
	[KEY_ATMOSPHERE_DEPTH_REFINE_ENABLED]  = {"atmosphere.depth_refine.enabled", K_BOOL, NULL, NULL, G1, KF_SPECIAL, TARGET(input.depthRefine)},
	[KEY_ATMOSPHERE_DEPTH_REFINE_POINTS]   = {"atmosphere.depth_refine.points", K_INT, NULL, NULL, G1, KF_SPECIAL, TARGET(input.depthRefinePoints)},
	[KEY_ATMOSPHERE_DEPTH_REFINE_TAU_MAX]  = {"atmosphere.depth_refine.tau_max", K_FLOAT, NULL, NULL, G1, KF_SPECIAL, TARGET(input.depthRefineTauMax)},
	[KEY_ATMOSPHERE_DEPTH_REFINE_T_WEIGHT] = {"atmosphere.depth_refine.t_weight", K_FLOAT, NULL, NULL, G1, KF_SPECIAL, TARGET(input.depthRefineTWeight)},
	/* [abundances] */
	[KEY_ABUNDANCES_FILE]            = {"abundances.file", K_STRING, "ABUND_FILE", NULL, 0, 0, TARGET(input.abund_input)},
	[KEY_ABUNDANCES_METALLICITY_DEX] = {"abundances.metallicity_dex", K_FLOAT, "METALLICITY", NULL, 0, 0, TARGET(input.metallicity)},
	/* [angles] */
	[KEY_ANGLES_SET]           = {"angles.set", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_ANGLES_N_RAYS]        = {"angles.n_rays", K_INT, NULL, NULL, G1, KF_SPECIAL, NO_TARGET},
	[KEY_ANGLES_N_INCLINATION] = {"angles.n_inclination", K_INT, NULL, NULL, G2 | G3, KF_SPECIAL, NO_TARGET},
	[KEY_ANGLES_N_AZIMUTH]     = {"angles.n_azimuth", K_INT, NULL, NULL, G2 | G3, KF_SPECIAL, NO_TARGET},
	/* [wavelengths] */
	[KEY_WAVELENGTHS_TABLE_FILE]    = {"wavelengths.table_file", K_STRING, "WAVETABLE", NULL, 0, KF_ABSENT_NONE, TARGET(input.wavetable_input)},
	[KEY_WAVELENGTHS_REFERENCE_NM]  = {"wavelengths.reference_nm", K_FLOAT, "LAMBDA_REF", NULL, 0, 0, TARGET(input.lambda_ref)},
	[KEY_WAVELENGTHS_VACUUM_TO_AIR] = {"wavelengths.vacuum_to_air", K_BOOL, "VACUUM_TO_AIR", NULL, 0, 0, TARGET(input.vacuum_to_air)},
	/* [lines] */
	[KEY_LINES_VMICRO_KMS]           = {"lines.vmicro_kms", K_FLOAT, "VMICRO_CHAR", NULL, 0, KF_KMS, TARGET(input.vmicro_char_kms)},
	[KEY_LINES_VMACRO_THRESHOLD_KMS] = {"lines.vmacro_threshold_kms", K_FLOAT, "VMACRO_TRESH", NULL, 0, KF_KMS, TARGET(input.vmacro_tresh_kms)},
	/* [chemistry] */
	[KEY_CHEMISTRY_SOLVE_NE]     = {"chemistry.solve_ne", K_ENUM, "SOLVE_NE", eSolveNe, 0, 0, TARGET(input.solve_ne)},
	[KEY_CHEMISTRY_NON_ICE]      = {"chemistry.non_ice", K_BOOL, "NON_ICE", NULL, 0, 0, TARGET(input.NonICE)},
	[KEY_CHEMISTRY_NON_ICE_FILE] = {"chemistry.non_ice_file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	/* [background] */
	[KEY_BACKGROUND_HYDROGEN_LTE]       = {"background.hydrogen_lte", K_BOOL, "HYDROGEN_LTE", NULL, 0, 0, TARGET(input.H_LTE)},
	[KEY_BACKGROUND_ALLOW_PASSIVE_BB]   = {"background.allow_passive_bb", K_BOOL, "ALLOW_PASSIVE_BB", NULL, 0, 0, TARGET(input.allow_passive_bb)},
	[KEY_BACKGROUND_OPACITY_FUDGE_FILE] = {"background.opacity_fudge_file", K_STRING, "OPACITY_FUDGE", NULL, 0, KF_ABSENT_NONE, TARGET(input.fudgeData)},
	/* [background.kurucz] */
	[KEY_BACKGROUND_KURUCZ_LINE_LISTS]      = {"background.kurucz.line_lists", K_STRLIST, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_BACKGROUND_KURUCZ_SCATTER]         = {"background.kurucz.scatter", K_BOOL, "RLK_SCATTER", NULL, 0, 0, TARGET(input.rlkscatter)},
	[KEY_BACKGROUND_KURUCZ_EXPLICIT_LABELS] = {"background.kurucz.explicit_labels", K_BOOL, "RLK_EXPLICIT", NULL, 0, 0, TARGET(input.RLK_explicit)},
	/* [background.scattering] */
	[KEY_BACKGROUND_SCATTERING_N_MAX_SCATTER]  = {"background.scattering.n_max_scatter", K_INT, "N_MAX_SCATTER", NULL, 0, 0, TARGET(input.NmaxScatter)},
	[KEY_BACKGROUND_SCATTERING_N_MAX_ITER]     = {"background.scattering.n_max_iter", K_INT, "BACKGROUND_N_MAX_ITER", NULL, 0, 0, TARGET(input.bg_NmaxIter)},
	[KEY_BACKGROUND_SCATTERING_ITER_LIMIT]     = {"background.scattering.iter_limit", K_FLOAT, "BACKGROUND_ITER_LIMIT", NULL, 0, 0, TARGET(input.bg_iterLimit)},
	[KEY_BACKGROUND_SCATTERING_ANDERSON_DEPTH] = {"background.scattering.anderson_depth", K_INT, "BACKGROUND_ANDERSON_DEPTH", NULL, 0, 0, TARGET(input.bg_depth)},
	[KEY_BACKGROUND_SCATTERING_OPERATOR]       = {"background.scattering.operator", K_ENUM, "BACKGROUND_OPERATOR", eBgOperator, 0, 0, TARGET(input.bg_operator)},
	[KEY_BACKGROUND_SCATTERING_LINEAR_ALBEDO]  = {"background.scattering.linear_albedo", K_FLOAT, "BACKGROUND_LINEAR_ALBEDO", NULL, 0, 0, TARGET(input.bg_linearAlbedo)},
	[KEY_BACKGROUND_SCATTERING_LINEAR_TAU]     = {"background.scattering.linear_tau", K_FLOAT, "BACKGROUND_LINEAR_TAU", NULL, 0, 0, TARGET(input.bg_linearTau)},
	/* [data]: the paths are made from dir where they are not given (datapaths.c) */
	[KEY_DATA_DIR]        = {"data.dir", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_DATA_KURUCZ_PF]  = {"data.kurucz_pf", K_STRING, "KURUCZ_PF_DATA", NULL, 0, 0, TARGET(input.pfData)},
	[KEY_DATA_HMINUS_BF]  = {"data.hminus_bf", K_STRING, "HMINUS_BF_DATA", NULL, 0, 0, TARGET(input.HminusBfData)},
	[KEY_DATA_GAUNT_FF]   = {"data.gaunt_ff", K_STRING, "GAUNT_FF_DATA", NULL, 0, 0, TARGET(input.GauntFfData)},
	[KEY_DATA_BARKLEM_SP] = {"data.barklem_sp", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_DATA_BARKLEM_PD] = {"data.barklem_pd", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_DATA_BARKLEM_DF] = {"data.barklem_df", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	/* [formal_solution] */
	[KEY_FORMAL_SOLUTION_SOURCE]          = {"formal_solution.source", K_ENUM, "S_INTERPOLATION", eSource, 0, 0, TARGET(input.S_interpolation)},
	[KEY_FORMAL_SOLUTION_SOURCE_STOKES]   = {"formal_solution.source_stokes", K_ENUM, "S_INTERPOLATION_STOKES", eSourceStokes, 0, 0, TARGET(input.S_interpolation_stokes)},
	[KEY_FORMAL_SOLUTION_SOURCE_LONGCHAR] = {"formal_solution.source_longchar", K_ENUM, "S_INTERPOLATION_LONGCHAR", eSourceLong, G2 | G3, 0, TARGET(input.S_interpolation_longchar)},
	[KEY_FORMAL_SOLUTION_INTERP_2D]       = {"formal_solution.interp_2d", K_ENUM, "INTERPOLATE_2D", eInterp2D, G2, 0, TARGET(input.interpolate_2D)},
	[KEY_FORMAL_SOLUTION_INTERP_3D]       = {"formal_solution.interp_3d", K_ENUM, "INTERPOLATE_3D", eInterp3D, G3, 0, TARGET(input.interpolate_3D)},
	/* [polarization] */
	[KEY_POLARIZATION_MODE]                    = {"polarization.mode", K_ENUM, "STOKES_MODE", eStokesMode, 0, 0, TARGET(input.StokesMode)},
	[KEY_POLARIZATION_FIELD_FILE]              = {"polarization.field_file", K_STRING, "STOKES_INPUT", NULL, 0, KF_ABSENT_NONE, TARGET(input.Stokes_input)},
	[KEY_POLARIZATION_FIELD_FORMAT]            = {"polarization.field_format", K_ENUM, NULL, eFieldFormat, 0, KF_SPECIAL, NO_TARGET},
	[KEY_POLARIZATION_B_CHAR_TESLA]            = {"polarization.b_char_tesla", K_FLOAT, "B_STRENGTH_CHAR", NULL, 0, 0, TARGET(input.B_char)},
	[KEY_POLARIZATION_MAGNETO_OPTICAL]         = {"polarization.magneto_optical", K_BOOL, "MAGNETO_OPTICAL", NULL, 0, 0, TARGET(input.magneto_optical)},
	[KEY_POLARIZATION_BACKGROUND_POLARIZATION] = {"polarization.background_polarization", K_BOOL, "BACKGROUND_POLARIZATION", NULL, 0, 0, TARGET(input.backgr_pol)},
	/* [prd] */
	[KEY_PRD_N_MAX_ITER]          = {"prd.n_max_iter", K_INT, "PRD_N_MAX_ITER", NULL, 0, 0, TARGET(input.PRD_NmaxIter)},
	[KEY_PRD_DAMPING]             = {"prd.damping", K_FLOAT, "PRD_DAMPING", NULL, 0, 0, TARGET(input.PRD_damping)},
	[KEY_PRD_REBUILD_FACTOR]      = {"prd.rebuild_factor", K_FLOAT, "PRD_REBUILD_FACTOR", NULL, 0, 0, TARGET(input.PRD_rebuild_factor)},
	[KEY_PRD_ANGLE_SWITCH]        = {"prd.angle_switch", K_FLOAT, "PRD_ANGLE_SWITCH", NULL, 0, 0, TARGET(input.PRD_angle_switch)},
	[KEY_PRD_ANGLE_DEPENDENCE]    = {"prd.angle_dependence", K_ENUM, "PRD_ANGLE_DEP", ePrdAngle, 0, 0, TARGET(input.PRD_angle_dep)},
	[KEY_PRD_XRD]                 = {"prd.xrd", K_BOOL, "XRD", NULL, 0, 0, TARGET(input.XRD)},
	[KEY_PRD_HYBRID_LIMIT_MEMORY] = {"prd.hybrid_limit_memory", K_BOOL, "PRDH_LIMIT_MEM", NULL, 0, 0, TARGET(input.prdh_limit_mem)},
	/* [solver] */
	[KEY_SOLVER_METHOD]      = {"solver.method", K_ENUM, "SOLVER", eMethod, 0, 0, TARGET(input.solver)},
	[KEY_SOLVER_N_MAX_ITER]  = {"solver.n_max_iter", K_INT, "N_MAX_ITER", NULL, 0, 0, TARGET(input.NmaxIter)},
	[KEY_SOLVER_ITER_LIMIT]  = {"solver.iter_limit", K_FLOAT, "ITER_LIMIT", NULL, 0, 0, TARGET(input.iterLimit)},
	[KEY_SOLVER_ERROR_LIMIT] = {"solver.error_limit", K_FLOAT, "ERROR_LIMIT", NULL, 0, 0, TARGET(input.errorLimit)},
	[KEY_SOLVER_I_SUM]       = {"solver.i_sum", K_INT, "I_SUM", NULL, 0, 0, TARGET(input.isum)},
	/* [solver.anderson] */
	[KEY_SOLVER_ANDERSON_DEPTH]            = {"solver.anderson.depth", K_INT, "ANDERSON_DEPTH", NULL, 0, 0, TARGET(input.Anderson_depth)},
	[KEY_SOLVER_ANDERSON_DELAY]            = {"solver.anderson.delay", K_INT, "ANDERSON_DELAY", NULL, 0, 0, TARGET(input.Anderson_delay)},
	[KEY_SOLVER_ANDERSON_COND_MAX]         = {"solver.anderson.cond_max", K_FLOAT, "ANDERSON_COND_MAX", NULL, 0, 0, TARGET(input.Anderson_cond_max)},
	[KEY_SOLVER_ANDERSON_SAFEGUARD]        = {"solver.anderson.safeguard", K_FLOAT, "ANDERSON_SAFEGUARD", NULL, 0, 0, TARGET(input.Anderson_safeguard)},
	[KEY_SOLVER_ANDERSON_SAFEGUARD_WINDOW] = {"solver.anderson.safeguard_window", K_INT, "ANDERSON_SAFEGUARD_WINDOW", NULL, 0, 0, TARGET(input.Anderson_safeguard_window)},
	[KEY_SOLVER_ANDERSON_VARIABLES]        = {"solver.anderson.variables", K_ENUM, "ANDERSON_VARIABLES", eVariables, 0, 0, TARGET(input.Anderson_variables)},
	[KEY_SOLVER_ANDERSON_COEFFICIENTS]     = {"solver.anderson.coefficients", K_ENUM, "ANDERSON_COEFFICIENTS", eCoefficients, 0, 0, TARGET(input.Anderson_coefficients)},
	[KEY_SOLVER_ANDERSON_EXTRAPOLATE]      = {"solver.anderson.extrapolate", K_ENUM, "ANDERSON_EXTRAPOLATE", eExtrapolate, 0, 0, TARGET(input.Anderson_extrapolate)},
	/* [solver.newton] */
	[KEY_SOLVER_NEWTON_NOISE]      = {"solver.newton.noise", K_FLOAT, "NEWTON_NOISE", NULL, 0, 0, TARGET(input.Newton_noise)},
	[KEY_SOLVER_NEWTON_KRYLOV_MAX] = {"solver.newton.krylov_max", K_INT, "NEWTON_KRYLOV_MAX", NULL, 0, 0, TARGET(input.Newton_krylov_max)},
	[KEY_SOLVER_NEWTON_ETA_MAX]    = {"solver.newton.eta_max", K_FLOAT, "NEWTON_ETA_MAX", NULL, 0, 0, TARGET(input.Newton_eta_max)},
	[KEY_SOLVER_NEWTON_VARIABLES]  = {"solver.newton.variables", K_ENUM, "NEWTON_VARIABLES", eVariables, 0, 0, TARGET(input.Newton_variables)},
	/* [solver.ng] */
	[KEY_SOLVER_NG_DELAY]     = {"solver.ng.delay", K_INT, "NG_DELAY", NULL, 0, 0, TARGET(input.Ngdelay)},
	[KEY_SOLVER_NG_ORDER]     = {"solver.ng.order", K_INT, "NG_ORDER", NULL, 0, 0, TARGET(input.Ngorder)},
	[KEY_SOLVER_NG_PERIOD]    = {"solver.ng.period", K_INT, "NG_PERIOD", NULL, 0, 0, TARGET(input.Ngperiod)},
	[KEY_SOLVER_NG_MOLECULES] = {"solver.ng.molecules", K_BOOL, "NG_MOLECULES", NULL, 0, 0, TARGET(input.accelerate_mols)},
	/* [solver.ng.prd] */
	[KEY_SOLVER_NG_PRD_ITER_LIMIT] = {"solver.ng.prd.iter_limit", K_FLOAT, "PRD_ITER_LIMIT", NULL, 0, 0, TARGET(input.PRDiterLimit)},
	[KEY_SOLVER_NG_PRD_NG_DELAY]   = {"solver.ng.prd.ng_delay", K_INT, "PRD_NG_DELAY", NULL, 0, 0, TARGET(input.PRD_Ngdelay)},
	[KEY_SOLVER_NG_PRD_NG_ORDER]   = {"solver.ng.prd.ng_order", K_INT, "PRD_NG_ORDER", NULL, 0, 0, TARGET(input.PRD_Ngorder)},
	[KEY_SOLVER_NG_PRD_NG_PERIOD]  = {"solver.ng.prd.ng_period", K_INT, "PRD_NG_PERIOD", NULL, 0, 0, TARGET(input.PRD_Ngperiod)},
	/* [solver.ng.collisional_relaxation] */
	[KEY_SOLVER_NG_COLLISIONAL_RELAXATION_N_STEP] = {"solver.ng.collisional_relaxation.n_step", K_INT, "COLL_RELAX_NSTEP", NULL, 0, 0, TARGET(input.CR_Nstep)},
	[KEY_SOLVER_NG_COLLISIONAL_RELAXATION_FACTOR] = {"solver.ng.collisional_relaxation.factor", K_FLOAT, "COLL_RELAX_FACTOR", NULL, 0, 0, TARGET(input.CR_factor)},
	/* [storage]: the directory of the scratch files (Q-98) */
	[KEY_STORAGE_DIR] = {"storage.dir", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	/* [storage.background] */
	[KEY_STORAGE_BACKGROUND_STORE]            = {"storage.background.store", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_STORAGE_BACKGROUND_FILE]             = {"storage.background.file", K_STRING, "BACKGROUND_FILE", NULL, 0, 0, TARGET(input.background_File)},
	[KEY_STORAGE_BACKGROUND_REUSE]            = {"storage.background.reuse", K_BOOL, "OLD_BACKGROUND", NULL, 0, 0, TARGET(input.old_background)},
	[KEY_STORAGE_BACKGROUND_DOUBLE_PRECISION] = {"storage.background.double_precision", K_BOOL, "BACKGROUND_DOUBLE", NULL, 0, 0, TARGET(input.background_double)},
	/* [storage.prd_weights], [storage.imu] (Q-76) */
	[KEY_STORAGE_PRD_WEIGHTS_STORE] = {"storage.prd_weights.store", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_STORAGE_IMU_STORE]         = {"storage.imu.store", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	/* [restart] */
	[KEY_RESTART_STATE_FILE] = {"restart.state_file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_RESTART_J]          = {"restart.j", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_RESTART_JGAS]       = {"restart.jgas", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_RESTART_IMU_FILE]   = {"restart.imu_file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	/* [checkpoint] (Q-113, level and level_on_stop Q-115) */
	[KEY_CHECKPOINT_FILE]             = {"checkpoint.file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_CHECKPOINT_EVERY_ITERATIONS] = {"checkpoint.every_iterations", K_INT, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_CHECKPOINT_LEVEL]            = {"checkpoint.level", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_CHECKPOINT_LEVEL_ON_STOP]    = {"checkpoint.level_on_stop", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	/* [output] */
	[KEY_OUTPUT_DIR]              = {"output.dir", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_RESULT_FILE]      = {"output.result_file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_STATE_FILE]       = {"output.state_file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_DIAGNOSTICS_FILE] = {"output.diagnostics_file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_RAYS_FILE]        = {"output.rays_file", K_STRING, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_COLUMNS_FILE]     = {"output.columns_file", K_STRING, NULL, NULL, G1, KF_SPECIAL, NO_TARGET}, /* the geometry "columns" only (Q-89) */
	[KEY_OUTPUT_J]                = {"output.j", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_JGAS]             = {"output.jgas", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_OPACITY]          = {"output.opacity", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_RADRATE]          = {"output.radrate", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_COLLRATE]         = {"output.collrate", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_DAMPING]          = {"output.damping", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_METALS]           = {"output.metals", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_BACKGROUND]       = {"output.background", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET},
	[KEY_OUTPUT_STATS]            = {"output.stats", K_BOOL, NULL, NULL, 0, KF_SPECIAL, NO_TARGET}};

const int tomlNkeys = (int) (sizeof(tomlKeys) / sizeof(tomlKeys[0]));

_Static_assert(sizeof(tomlKeys) / sizeof(tomlKeys[0]) == N_TOML_KEYS,
			   "tomlKeys has a row for every key of enum OptionKey (optionkeys.h), in its order");

/* --- The targets of the K_ENUM keys hold the code of the enumeration
	   as an int (the reader writes it, --show-config reads it, both
	   through an int) -- -------------------------------------------- */

_Static_assert(sizeof(enum ne_solution) == sizeof(int) && sizeof(enum bg_operator) == sizeof(int) &&
				   sizeof(enum S_interpol) == sizeof(int) && sizeof(enum S_interpol_stokes) == sizeof(int) &&
				   sizeof(enum order_2D) == sizeof(int) && sizeof(enum order_3D) == sizeof(int) &&
				   sizeof(enum StokesMode) == sizeof(int) && sizeof(enum PRDangle) == sizeof(int) &&
				   sizeof(enum solver_type) == sizeof(int) && sizeof(enum solver_variables) == sizeof(int) &&
				   sizeof(enum anderson_coefficients) == sizeof(int) &&
				   sizeof(enum anderson_extrapolate) == sizeof(int) && sizeof(bool_t) == sizeof(int),
			   "an enumeration (or bool_t) target of a key is an int");

/* --- The tables. [species] holds the two arrays and has no key of
	   the table above; [storage] only the table background -- ----- */

const TableDef tomlTables[] = {{"run", 0, 0},
							   {"ray", 0, 0},
							   {"atmosphere", 0, 0},
							   {"atmosphere.depth_cut", G1, 0},
							   {"atmosphere.depth_refine", G1, 0},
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

/* ------- begin -------------------------- tomlKeyTarget.c --------- */

void *tomlKeyTarget(Options *o, const KeyDef *key)
{
	return (key->size == 0) ? NULL : (char *) o + key->offset;
}

const void *tomlKeyTargetConst(const Options *o, const KeyDef *key)
{
	return (key->size == 0) ? NULL : (const char *) o + key->offset;
}
/* ------- end ---------------------------- tomlKeyTarget.c --------- */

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
/* ------- end ---------------------------- tomlEnumByCode.c -------- */
