/* ------- file: -------------------------- test_roundtrip.c -------

	   The two ways to the options (F-24, Q-161): a keyword file read by
	   the keyword reader (readInputKeywords: setters, legacyFinish,
	   optionsApply: path K), and the same keyword file converted
	   (readInputKeywords with the conversion on, which is what
	   rh-convert does: the TOML document goes to standard output,
	   here redirected to a file) and read by the TOML reader
	   (readConfigTomlText, optionsApply: path T). Both options objects
	   are dumped with the dumper of --dump-options (optionsDump) and the
	   dumps compared line by line. Where they must differ the
	   difference is in the table `intended` below, with the reason; any
	   other difference fails the test, and so does a refusal of the
	   TOML reader of what the converter wrote. A difference that is a
	   bug of the converter (or the reader) and is not fixed yet is
	   listed with the prefix "TODO(bug)" in its reason: the test passes,
	   and prints them at the end.

	   The corpus (about 150 keyword files, each in a scratch directory
	   with its list files; the files that the keywords name are not
	   opened by the readers, so none is needed):
	   -- the regression cases of tests/run_tests.py (Suite.cases(): the
		  example keyword file of the geometry with the keyword edits of
		  the case; the table `regression` below is that list: change
		  both together) and the three examples as they are;
	   -- one file per keyword (94: the table `perKeyword`): a minimal
		  keyword file of the geometry, and the keyword set to a value
		  that is not its default (the note says what else the value
		  needs, e.g. SOLVER = NG for NG_ORDER);
	   -- the triggers of the derived defaults (optionsDerive): ITER_LIMIT
		  against ERROR_LIMIT, BACKGROUND_ITER_LIMIT with the solvers,
		  PRD_DAMPING and PRD_ITER_LIMIT with NG and with the others,
		  BACKGROUND_DOUBLE with SOLVE_NE = ITERATION, vertical and
		  Eddington angle sets in 1-D and the angle set shapes (the
		  table `triggers`).
	   Keywords that have no TOML key (ATMOS_OUTPUT, GEOMETRY_OUTPUT,
	   SPECTRUM_OUTPUT, COOLING_OUTPUT, PRINT_CPU, LIMIT_MEMORY: docs/CONFIG.md) have a
	   rule each in `intended`.

	   The scratch directory is made under $TMPDIR (else the working directory) and
	   removed at the end, unless RH_KEEP_TEST_DIRS is set.
	   --                                              -------------- */

#define _GNU_SOURCE
#include <ctype.h>
#include <dirent.h>
#include <fcntl.h>
#include <fnmatch.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "options.h"
#include "readkeywords.h"
#include "error.h"
#include "check.h"
#include "state.h"
#include "fileloader.h"

#ifndef RH_SOURCE_DIR
#error "RH_SOURCE_DIR: the source tree, for examples/ (CMake defines it)"
#endif

/* ---------------------------------------------------------------- the corpus */

typedef struct {
	const char   *name;
	const char   *example; /* examples/<dir> whose keyword.input and list files are the base; NULL: the minimal file */
	enum Topology topology;
	const char   *edits;  /* "KEY=VALUE;KEY=VALUE": setkw of each, in order; VALUE "-": the keyword commented out */
	const char   *fixups; /* "H6_ACTIVE", "CAII_XRD", "KURUCZ_LIST": the edits of run_tests.py that are not keywords */
} Case;

/* --- The regression cases of tests/run_tests.py, Suite.cases(), with the N_THREADS = 1 and
	   N_MAX_ITER = 4 of Suite.prepare. The 2-D and 3-D cases name the field file in the
	   working directory (the run uses one in the work directory: it is not opened here) -- */

#define PREP "N_THREADS=1;N_MAX_ITER=4;"
static const Case regression[] = {
	{"1d_nostokes", "rhf1d", ONE_D_PLANE, PREP "STOKES_MODE=NO_STOKES;STOKES_INPUT=none", NULL},
	{"1d_fieldfree", "rhf1d", ONE_D_PLANE, PREP "STOKES_MODE=FIELD_FREE", NULL},
	{"1d_fullstokes", "rhf1d", ONE_D_PLANE, PREP "STOKES_MODE=FULL_STOKES", NULL},
	{"1d_fullstokes_kurucz", "rhf1d", ONE_D_PLANE, PREP "STOKES_MODE=FULL_STOKES", "KURUCZ_LIST"},
	{"1d_fieldfree_kurucz", "rhf1d", ONE_D_PLANE, PREP "STOKES_MODE=FIELD_FREE", "KURUCZ_LIST"},
	{"1d_crd", "rhf1d", ONE_D_PLANE, PREP "STOKES_MODE=NO_STOKES;STOKES_INPUT=none;PRD_N_MAX_ITER=0", NULL},
	{"1d_twoactive", "rhf1d", ONE_D_PLANE, PREP "STOKES_MODE=NO_STOKES;STOKES_INPUT=none", "H6_ACTIVE"},
	{"2d_small", "rhsc2d", TWO_D_PLANE, PREP, NULL},
	{"3d_small", "rhsc3d", THREE_D_PLANE, "N_THREADS=1;N_MAX_ITER=2", NULL},
	{"2d_fieldfree", "rhsc2d", TWO_D_PLANE, PREP "STOKES_INPUT=./field_2d.B;STOKES_MODE=FIELD_FREE", NULL},
	{"3d_fieldfree", "rhsc3d", THREE_D_PLANE, "N_THREADS=1;N_MAX_ITER=2;STOKES_INPUT=./field_3d.B;STOKES_MODE=FIELD_FREE", NULL},
	{"2d_lcbezier", "rhsc2d", TWO_D_PLANE,
	 PREP "STOKES_INPUT=./field_2d.B;STOKES_MODE=FIELD_FREE;S_INTERPOLATION_LONGCHAR=S_BEZIER3", NULL},
	{"2d_fullstokes", "rhsc2d", TWO_D_PLANE, PREP "STOKES_INPUT=./field_2d.B;STOKES_MODE=FULL_STOKES", NULL},
	{"1d_prdangledep", "rhf1d", ONE_D_PLANE,
	 PREP "STOKES_MODE=NO_STOKES;STOKES_INPUT=none;NRAYS=3;PRD_ANGLE_DEP=PRD_ANGLE_DEP", NULL},
	{"1d_xrd", "rhf1d", ONE_D_PLANE, PREP "STOKES_MODE=NO_STOKES;STOKES_INPUT=none;XRD=TRUE", "CAII_XRD"},
	{"1d_hydrostatic", "rhf1d", ONE_D_PLANE,
	 PREP "STOKES_MODE=NO_STOKES;STOKES_INPUT=none;SOLVER=NG;HYDROSTATIC=TRUE;NG_ORDER=2;NG_DELAY=0;NG_PERIOD=1",
	 "H6_ACTIVE"},
	/* the examples as they are */
	{"example_1d", "rhf1d", ONE_D_PLANE, "", NULL},
	{"example_2d", "rhsc2d", TWO_D_PLANE, "", NULL},
	{"example_3d", "rhsc3d", THREE_D_PLANE, "", NULL},
};

/* --- One file per keyword: the minimal keyword file of the geometry with the keyword set to
	   a value that is not its default. base: '1', '2' or '3' (the geometry of the file); more:
	   what else the value needs (the same syntax as edits); note: why -- ----------------- */

typedef struct {
	const char *keyword, *value;
	char        geometry;
	const char *more, *note;
} KeywordCase;

static const KeywordCase perKeyword[] = {
	{"ATMOS_FILE", "../../Atmos/other.atmos", '1', NULL, "required; another name"},
	{"ABUND_FILE", "../../Atoms/other.input", '1', NULL, "required; another name"},
	{"NRAYS", "3", '1', NULL, "1-D: the number of rays of the default angle set"},
	{"ANGLE_SET", "SET_GL_2X3", '2', NULL, "2-D: the Gauss-Legendre set with two counts"},
	{"ATMOS_ITOP", "itop.dat", '1', NULL, "1-D only"},
	{"WAVETABLE", "wave.table", '1', NULL, "not opened at read"},
	{"ATOMS_FILE", "atoms2.input", '1', NULL, "another list file (written by the test)"},
	{"MOLECULES_FILE", "molecules2.input", '1', NULL, "another list file (written by the test)"},
	{"NON_ICE", "TRUE", '1', NULL, "molecular concentrations from a file"},
	{"N_MAX_SCATTER", "7", '1', NULL, ""},
	{"BACKGROUND_N_MAX_ITER", "20", '1', NULL, "1-D only"},
	{"BACKGROUND_ITER_LIMIT", "1.0E-4", '1', NULL, "1-D only; otherwise derived"},
	{"BACKGROUND_ANDERSON_DEPTH", "5", '1', NULL, "1-D only"},
	{"BACKGROUND_OPERATOR", "DIAGONAL", '1', NULL, "1-D only"},
	{"BACKGROUND_LINEAR_ALBEDO", "0.8", '1', NULL, "1-D only"},
	{"BACKGROUND_LINEAR_TAU", "2.0", '1', NULL, "1-D only"},
	{"I_SUM", "1", '1', NULL, "required; not -1"},
	{"N_MAX_ITER", "5", '1', NULL, "required"},
	{"ITER_LIMIT", "1.0E-3", '1', NULL, "set: iterLimit_set"},
	{"ERROR_LIMIT", "1.0E-4", '1', NULL, "with ITER_LIMIT of the base file: both given"},
	{"NG_DELAY", "2", '1', "SOLVER=NG", "the NG keywords need SOLVER = NG"},
	{"NG_ORDER", "2", '1', "SOLVER=NG", ""},
	{"NG_PERIOD", "3", '1', "SOLVER=NG", ""},
	{"NG_MOLECULES", "TRUE", '1', "SOLVER=NG", ""},
	{"COLL_RELAX_NSTEP", "2", '1', "SOLVER=NG", "collisional relaxation needs SOLVER = NG"},
	{"COLL_RELAX_FACTOR", "0.5", '1', "SOLVER=NG;COLL_RELAX_NSTEP=2", "the factor is used with steps"},
	{"PRD_N_MAX_ITER", "5", '1', NULL, ""},
	{"PRD_ITER_LIMIT", "1.0E-3", '1', "SOLVER=NG", "not 0 with the solvers other than NG"},
	{"PRD_DAMPING", "0.5", '1', NULL, "set: not derived (NG: 1.0)"},
	{"PRD_REBUILD_FACTOR", "0.5", '1', "PRD_ANGLE_DEP=PRD_ANGLE_DEP;NRAYS=3", "angle-dependent PRD"},
	{"PRD_ANGLE_SWITCH", "5.0", '1', "PRD_ANGLE_DEP=PRD_ANGLE_APPROX;NRAYS=3", ""},
	{"PRD_NG_DELAY", "1", '1', "SOLVER=NG", ""},
	{"PRD_NG_ORDER", "2", '1', "SOLVER=NG", ""},
	{"PRD_NG_PERIOD", "2", '1', "SOLVER=NG", ""},
	{"PRD_ANGLE_DEP", "PRD_ANGLE_APPROX", '1', "NRAYS=3", ""},
	{"PRDH_LIMIT_MEM", "TRUE", '1', NULL, ""},
	{"XRD", "TRUE", '1', NULL, "cross redistribution"},
	{"J_FILE", "J2.dat", '1', NULL, "required"},
	{"BACKGROUND_FILE", "bg2.dat", '1', NULL, "required"},
	{"BACKGROUND_RAY_FILE", "bgray2.dat", '1', NULL, "no TOML key? (rule if so)"},
	{"OLD_BACKGROUND", "TRUE", '1', NULL, ""},
	{"BACKGROUND_DOUBLE", "TRUE", '1', NULL, "with SOLVER = ANDERSON: as given"},
	{"STARTING_J", "OLD_J", '1', NULL, "restart"},
	{"HYDROGEN_LTE", "TRUE", '1', NULL, ""},
	{"HYDROSTATIC", "TRUE", '1', "SOLVER=NG", "needs the NG solver"},
	{"KURUCZ_DATA", "kurucz.input", '1', NULL, "a list file of two names (written by the test)"},
	{"RLK_SCATTER", "TRUE", '1', NULL, ""},
	{"KURUCZ_PF_DATA", "../../Atoms/pf2.input", '1', NULL, "required; another name"},
	{"HMINUS_BF_DATA", "../../Atoms/hm_bf2.ecsv", '1', NULL, ""},
	{"GAUNT_FF_DATA", "../../Atoms/gaunt2.dat", '1', NULL, ""},
	{"SOLVE_NE", "ITERATION", '1', NULL, "derives BACKGROUND_DOUBLE with a solver other than NG"},
	{"SOLVER", "NEWTON_KRYLOV", '1', NULL, ""},
	{"ANDERSON_DEPTH", "5", '1', NULL, ""},
	{"ANDERSON_DELAY", "3", '1', NULL, ""},
	{"ANDERSON_COND_MAX", "1.0E+06", '1', NULL, ""},
	{"ANDERSON_SAFEGUARD", "2.0", '1', NULL, ""},
	{"ANDERSON_SAFEGUARD_WINDOW", "5", '1', NULL, ""},
	{"ANDERSON_VARIABLES", "RELATIVE", '1', NULL, ""},
	{"ANDERSON_COEFFICIENTS", "PER_BLOCK", '1', NULL, ""},
	{"ANDERSON_EXTRAPOLATE", "POPULATIONS", '1', NULL, ""},
	{"NEWTON_NOISE", "1.0E-8", '1', "SOLVER=NEWTON_KRYLOV", ""},
	{"NEWTON_KRYLOV_MAX", "30", '1', "SOLVER=NEWTON_KRYLOV", ""},
	{"NEWTON_ETA_MAX", "0.5", '1', "SOLVER=NEWTON_KRYLOV", ""},
	{"NEWTON_VARIABLES", "RELATIVE", '1', "SOLVER=NEWTON_KRYLOV", ""},
	{"OPACITY_FUDGE", "fudge.dat", '1', NULL, ""},
	{"METALLICITY", "0.2", '1', NULL, ""},
	{"ATMOS_OUTPUT", "atmos2.out", '1', NULL, "no TOML key"},
	{"GEOMETRY_OUTPUT", "geometry2.out", '1', NULL, "no TOML key"},
	{"SPECTRUM_OUTPUT", "spectrum2.out", '1', NULL, "no TOML key"},
	{"OPACITY_OUTPUT", "opacity.out", '1', NULL, "TOML: output.opacity (a switch)"},
	{"RADRATE_OUTPUT", "radrate.out", '1', NULL, "TOML: output.radrate"},
	{"COLLRATE_OUTPUT", "collrate.out", '1', NULL, "TOML: output.collrate"},
	{"DAMPING_OUTPUT", "damping.out", '1', NULL, "TOML: output.damping"},
	{"COOLING_OUTPUT", "cooling.out", '1', NULL, "no TOML key"},
	{"VMICRO_CHAR", "4.0", '1', NULL, "required, km/s"},
	{"VMACRO_TRESH", "0.5", '1', NULL, "km/s"},
	{"LAMBDA_REF", "600.0", '1', NULL, ""},
	{"VACUUM_TO_AIR", "TRUE", '1', NULL, ""},
	{"STOKES_INPUT", "./field.B", '1', "STOKES_MODE=FIELD_FREE", "a field file with a Stokes mode"},
	{"B_STRENGTH_CHAR", "0.05", '1', "STOKES_MODE=FIELD_FREE;STOKES_INPUT=./field.B", ""},
	{"STOKES_MODE", "FULL_STOKES", '1', "STOKES_INPUT=./field.B", ""},
	{"MAGNETO_OPTICAL", "FALSE", '1', "STOKES_MODE=FULL_STOKES;STOKES_INPUT=./field.B", ""},
	{"BACKGROUND_POLARIZATION", "TRUE", '1', "STOKES_MODE=FULL_STOKES;STOKES_INPUT=./field.B", ""},
	{"RLK_EXPLICIT", "TRUE", '1', NULL, ""},
	{"XDR_ENDIAN", "FALSE", '1', "STOKES_MODE=FULL_STOKES;STOKES_INPUT=./field.B", "the format of the field file"},
	{"S_INTERPOLATION", "S_LINEAR", '1', NULL, ""},
	{"S_INTERPOLATION_STOKES", "DELO_BEZIER3", '1', NULL, "the only value (DELO_PARABOLIC was removed): set, equal to the default"},
	{"S_INTERPOLATION_LONGCHAR", "S_BEZIER3", '2', NULL, "2-D"},
	{"INTERPOLATE_2D", "LINEAR_2D", '2', NULL, "2-D"},
	{"INTERPOLATE_3D", "LINEAR_3D", '3', NULL, "3-D"},
	{"PRINT_CPU", "TRUE", '1', NULL, "no TOML key; only a warning"},
	{"N_THREADS", "3", '1', NULL, ""},
	{"LIMIT_MEMORY", "TRUE", '1', NULL, "no TOML key"},
	{"ALLOW_PASSIVE_BB", "FALSE", '1', NULL, ""},
};

/* --- The triggers of the derived defaults (optionsDerive) and other combinations. edits on
	   the minimal file of the geometry; "-" removes a keyword of the base -- -------------- */

typedef struct {
	const char *name;
	char        geometry;
	const char *edits;
} Trigger;

static const Trigger triggers[] = {
	{"limits_error_only", '1', "ITER_LIMIT=-;ERROR_LIMIT=1.0E-4"},
	{"limits_iter_only", '1', "ITER_LIMIT=1.0E-3"},
	{"limits_both", '1', "ITER_LIMIT=1.0E-3;ERROR_LIMIT=1.0E-5"},
	{"limits_error_smaller", '1', "ITER_LIMIT=1.0E-3;ERROR_LIMIT=1.0E-6"},
	{"limits_error_larger", '1', "ITER_LIMIT=1.0E-3;ERROR_LIMIT=1.0E-1"},
	{"bgiter_default_anderson", '1', "SOLVER=ANDERSON"},
	{"bgiter_default_ng", '1', "SOLVER=NG"},
	{"bgiter_default_newton", '1', "SOLVER=NEWTON_KRYLOV"},
	{"bgiter_default_newton_noise", '1', "SOLVER=NEWTON_KRYLOV;NEWTON_NOISE=1.0E-4"},
	{"bgiter_default_fixed_point", '1', "SOLVER=FIXED_POINT"},
	{"bgiter_error_newton", '1', "ITER_LIMIT=-;ERROR_LIMIT=1.0E-4;SOLVER=NEWTON_KRYLOV"},
	{"bgiter_set_ng", '1', "SOLVER=NG;BACKGROUND_ITER_LIMIT=1.0E-5"},
	{"bgiter_set_newton", '1', "SOLVER=NEWTON_KRYLOV;BACKGROUND_ITER_LIMIT=1.0E-5"},
	{"bgmaxiter_set_zero", '1', "BACKGROUND_N_MAX_ITER=0"},
	{"damping_default_ng", '1', "SOLVER=NG"},
	{"damping_set_ng", '1', "SOLVER=NG;PRD_DAMPING=0.7"},
	{"damping_set_ng_other", '1', "SOLVER=NG;PRD_DAMPING=0.5"},
	{"damping_default_anderson", '1', "SOLVER=ANDERSON"},
	{"damping_set_anderson", '1', "SOLVER=ANDERSON;PRD_DAMPING=0.7"},
	{"prdlimit_default_anderson", '1', "SOLVER=ANDERSON"},
	{"prdlimit_zero_anderson", '1', "SOLVER=ANDERSON;PRD_ITER_LIMIT=0.0"},
	{"prdlimit_default_newton", '1', "SOLVER=NEWTON_KRYLOV"},
	{"prdlimit_default_ng", '1', "SOLVER=NG"},
	{"prdlimit_set_ng", '1', "SOLVER=NG;PRD_ITER_LIMIT=1.0E-2"},
	{"bgdouble_ne_iteration_anderson", '1', "SOLVE_NE=ITERATION"},
	{"bgdouble_ne_iteration_ng", '1', "SOLVE_NE=ITERATION;SOLVER=NG"},
	{"bgdouble_ne_iteration_ng_set_false", '1', "SOLVE_NE=ITERATION;SOLVER=NG;BACKGROUND_DOUBLE=FALSE"},
	{"bgdouble_ne_once", '1', "SOLVE_NE=ONCE"},
	{"bgdouble_set_true", '1', "BACKGROUND_DOUBLE=TRUE"},
	{"solver_default_set_anderson", '1', "SOLVER=ANDERSON"},
	{"solver_fixed_point", '1', "SOLVER=FIXED_POINT"},
	{"extrapolate_set_default_value", '1', "ANDERSON_EXTRAPOLATE=POPULATIONS_RHO"},
	{"angles_vertical_1d", '1', "NRAYS=1;ANGLE_SET=SET_VERTICAL"},
	{"angles_vertical_1d_nrays3", '1', "NRAYS=3;ANGLE_SET=SET_VERTICAL"},
	{"angles_eddington_1d", '1', "NRAYS=1;ANGLE_SET=SET_EDDINGTON"},
	{"angles_eddington_1d_nrays3", '1', "NRAYS=3;ANGLE_SET=SET_EDDINGTON"},
	{"angles_a4_1d", '1', "NRAYS=4;ANGLE_SET=SET_A4"},
	{"angles_lobatto2_1d", '1', "NRAYS=2;ANGLE_SET=SET_GAUSS_LOBATTO"},
	{"angles_lobatto3_1d", '1', "NRAYS=3;ANGLE_SET=SET_GAUSS_LOBATTO"},
	{"angles_gl_1d", '1', "NRAYS=4;ANGLE_SET=SET_GL_4X1"},
	{"angles_nrays_only_1d", '1', "NRAYS=4"},
	{"angles_gl_2d", '2', "ANGLE_SET=SET_GL_2X2"},
	{"angles_a4_2d", '2', "ANGLE_SET=SET_A4"},
	{"angles_gl_3d", '3', "ANGLE_SET=SET_GL_1X1"},
	{"angles_b4_3d", '3', "ANGLE_SET=SET_B4"},
	{"threads_default", '1', "N_THREADS=-"},
	{"threads_zero", '1', "N_THREADS=0"},
	{"threads_one", '1', "N_THREADS=1"},
	{"vmacro_unset", '1', "VMACRO_TRESH=-"},
	{"vacuum_default", '1', "VACUUM_TO_AIR=-"},
	{"ne_none_explicit", '1', "SOLVE_NE=NONE"},
	{"starting_new_j", '1', "STARTING_J=NEW_J"},
};

/* ------------------------------------------------- what the two ways must differ in */

/* --- Differences that are intended, each for the lines whose name matches a pattern (fnmatch,
	   on the name before " = ") in the cases whose name matches a pattern. A reason that starts
	   with "TODO(bug)" is a difference that should not be there: it is listed and reported, not
	   accepted as design. The two ways fill the options at different stages: the keyword reader
	   sets the output and restart names of the legacy front end after the conversion (legacyOutputNames,
	   legacyRestartNames, popsRestartForce), the stop file and the statistics (finishInput), and
	   keySet (F-24, Q-162) is the keys of the keywords the file names, where the TOML reader
	   marks the keys of the document -- ---------------------------------------------- */

typedef struct {
	const char *name; /* of the dump line */
	const char *cases;
	const char *reason;
	int         used;
} Rule;

#define NO_STOKES_CASES "1d_nostokes|1d_crd|1d_twoactive|1d_prdangledep|1d_xrd|1d_hydrostatic"

static Rule intended[] = {
	/* --- the front end, and what the keyword front end sets after the conversion (finishInput) -- */
	{"toml", "*", "the flag of the front end: 0 for the keyword reader, 1 for the TOML reader", 0},
	{"input.background_store", "@multid", "Q-160: rh-convert writes memory stores for a 2-D or 3-D conversion that uses background.dat without OLD_BACKGROUND; the keyword path keeps the file stores", 0},
	{"input.prd_store", "@multid", "as background_store", 0},
	{"input.imu_store", "@multid", "as background_store", 0},
	/* --- keySet: the keys the converter writes that no keyword of the file names (the document has them, --show-config says 'set') --- */
	{"keySet.run.[gs]*", "*", "run.geometry and run.stop_file (STOP_RH): the converter writes them, the keyword file has no keyword", 0},
	{"keySet.storage.*.store", "*", "the stores: the converter writes them, the keyword file has no keyword", 0},
	{"keySet.storage.background.file", "@multid",
	 "Q-160: with the memory stores the converter does not write storage.background.file (the reader derives it); the "
	 "keyword file has BACKGROUND_FILE",
	 0},
	{"keySet.output.[mb]*", "*", "output.metals and output.background: the converter writes them (a keyword run writes the files), no keyword", 0},
	{"keySet.output.stats", "*", "as output.metals (a keyword run writes stats.toml)", 0},
	{"keySet.output.jgas", "kw_PRD_ANGLE_DEP|kw_PRD_ANGLE_SWITCH", "the converter writes output.jgas with the angle-dependent PRD (a keyword run writes Jgas.dat), no keyword", 0},
	{"keySet.chemistry.non_ice_file", "kw_NON_ICE", "the converter names the molecules file with NON_ICE (molecules.out), no keyword", 0},
	{"keySet.restart.state_file", "kw_STARTING_J", "STARTING_J = OLD_J: the converter writes restart.state_file = state.h5, no keyword", 0},
	{"keySet.data.*", "*", "TOML: the converter writes data.dir (set), the reader makes the other paths from it (derived); keyword: KURUCZ_PF_DATA given, the others the legacy defaults (unset)", 0},
	/* --- the lists --- */
	{"input.atoms_input", "*", "TOML: the species are in the document (species.atoms), not in a list file", 0},
	{"input.molecules_input", "*", "as atoms_input", 0},
	{"atoms\\[*\\].populations_file", "*", "TOML: populations come from restart.state_file, not from a file per atom; the converter writes restart.* only for old_populations", 0},
	{"input.KuruczData", "*", "TOML: the list of line lists is in the document, not in a list file", 0},
	{"kurucz.named", "*", "a list file that names no line list (the example's kurucz.input): the document has no background.kurucz.line_lists", 0},
	{"keySet.background.kurucz.line_lists", "*", "as kurucz.named: KURUCZ_DATA names a list file with no line list, the document has no line_lists", 0},
	{"kurucz.line\\[*\\]", "*", "the text of the line of the list file (the log prints it) is not in the document", 0},
	/* --- the names of the files of the legacy front end (legacyOutputNames, legacyRestartNames, finishInput) --- */
	{"input.JRestartFile", "*", "the legacy restart names (J.dat, Imu.dat, Jgas.dat) are set after the conversion; the document has restart.*", 0},
	{"input.ImuRestartFile", "*", "as JRestartFile", 0},
	{"input.JgasRestartFile", "*", "as JRestartFile", 0},
	{"input.stateRestartFile", "kw_STARTING_J", "STARTING_J = OLD_J: the converter writes restart.state_file = state.h5 (--to-state makes it from the files)", 0},
	{"input.nonIceFile", "*", "legacy: molecules.out; TOML: chemistry.non_ice_file (the converter writes it with NON_ICE only)", 0},
	{"input.JgasFile", "*", "legacy: Jgas.dat; TOML: output.jgas (not written by the converter)", 0},
	{"input.resultFile", "*", "no HDF5 output for a keyword run (empty); the document has output.result_file (the converter writes the defaults)", 0},
	{"input.stateFile", "*", "as resultFile", 0},
	{"input.diagnosticsFile", "*", "as resultFile", 0},
	{"input.raysFile", "*", "as resultFile", 0},
	{"checkpoint.file", "*", "the keyword front end has no checkpoint; the TOML reader gives the default name", 0},
	{"input.JFile", "kw_J_FILE", "TOML: output.j is a switch, the file is always J.dat: the name of J_FILE is lost (by design)", 0},
	/* --- keywords that have no key (docs/CONFIG.md; the converter drops them with a warning or silently) --- */
	{"input.atmos_output", "kw_ATMOS_OUTPUT", "ATMOS_OUTPUT: no TOML key", 0},
	{"input.geometry_output", "kw_GEOMETRY_OUTPUT", "GEOMETRY_OUTPUT: no TOML key", 0},
	{"input.spectrum_output", "kw_SPECTRUM_OUTPUT", "SPECTRUM_OUTPUT: no TOML key", 0},
	{"input.coolingFile", "kw_COOLING_OUTPUT", "COOLING_OUTPUT: no TOML key", 0},
	{"printCPU", "kw_PRINT_CPU", "PRINT_CPU: no TOML key (a warning only)", 0},
	{"input.limit_memory", "kw_LIMIT_MEMORY", "LIMIT_MEMORY: no TOML key", 0},
	{"input.background_ray_File", "kw_BACKGROUND_RAY_FILE", "BACKGROUND_RAY_FILE is ray.background_file, a key of ray mode: not written for a run", 0},
	{"keySet.ray.background_file", "kw_BACKGROUND_RAY_FILE", "as background_ray_File", 0},
	/* --- the angle sets: the TOML says what the run uses --- */
	{"given.Nrays", "trigger_angles_vertical_1d_nrays3|trigger_angles_eddington_1d_nrays3", "SET_VERTICAL and SET_EDDINGTON in 1-D use one ray whatever NRAYS says: the converter writes the effective n_rays = 1, given.Nrays (what the file said) is 1", 0},
	{"input.angleSet.*", "trigger_angles_a4_1d|trigger_angles_gl_1d", "in 1-D the keyword reader ignores an ANGLE_SET other than SET_VERTICAL, SET_EDDINGTON, SET_GAUSS_LOBATTO (a warning); the TOML has the default Gauss-Legendre (NO_SET) from n_rays", 0},
	{"keySet.angles.*", "trigger_angles_a4_1d|trigger_angles_gl_1d", "as angleSet: the ignored ANGLE_SET is not written", 0},
	{"keySet.angles.n_rays", "trigger_angles_vertical_1d*|trigger_angles_eddington_1d*", "one ray: the converter does not write n_rays (NRAYS given), the TOML reader derives it", 0},
	/* --- what the converter leaves out because it is without effect --- */
	{"input.B_char", NO_STOKES_CASES, "B_STRENGTH_CHAR with STOKES_MODE = NO_STOKES: [polarization] is not written, the value is not used", 0},
	{"keySet.polarization.b_char_tesla", NO_STOKES_CASES, "as B_char", 0},
	{"keySet.polarization.field_file", NO_STOKES_CASES, "STOKES_INPUT = none is no field file: no key", 0},
	{"keySet.run.threads", "*", "N_THREADS = 0 (the default: all cores) is not written", 0},
	{"keySet.solver.ng.prd.iter_limit", "trigger_prdlimit_zero_anderson", "PRD_ITER_LIMIT = 0.0 with a solver other than NG is the derived default: not written (TOML: derived)", 0},
};

/* ---------------------------------------------------------------- the checks */

static char           scratch[700];
static LegacyKeywords keywords; /* the keyword table of the keyword reader (rh-convert's, F-24 Q-163) */
static FILE          *devnull;

static void writeFile(const char *name, const char *text)
{
	char  path[1100];
	FILE *fp;

	snprintf(path, sizeof(path), "%s/%s", scratch, name);
	fp = fopen(path, "w");
	CHECK(fp != NULL, "cannot write %s", path);
	if (fp == NULL) return;
	fputs(text, fp);
	fclose(fp);
}

static char *readFile(const char *path, size_t *length)
{
	FILE  *fp = fopen(path, "r");
	char  *buf;
	long   n;
	size_t got;

	if (fp == NULL) return NULL;
	fseek(fp, 0, SEEK_END);
	n = ftell(fp);
	rewind(fp);
	buf      = malloc((size_t) n + 1);
	got      = fread(buf, 1, (size_t) n, fp);
	buf[got] = '\0';
	fclose(fp);
	if (length != NULL) *length = got;
	return buf;
}

/* --- setkw of tests/rhtest/keywords.py: the first uncommented setting of key replaced (value "-":
	   commented out), else appended -- ------------------------------------------------------ */

static char *setkw(const char *text, const char *key, const char *value)
{
	size_t      size = strlen(text) + strlen(key) + strlen(value) + 64;
	char       *out = malloc(size), *o = out;
	const char *p    = text;
	int         done = 0, remove = !strcmp(value, "-");

	while (*p != '\0') {
		const char *eol = strchr(p, '\n');
		size_t      len = (eol != NULL) ? (size_t) (eol - p) : strlen(p);
		const char *s   = p;
		const char *eq;

		while (s < p + len && isspace((unsigned char) *s)) s++;
		eq = memchr(s, '=', (size_t) (p + len - s));
		if (!done && s < p + len && *s != '#' && eq != NULL) {
			const char *e = eq;

			while (e > s && isspace((unsigned char) e[-1])) e--;
			if ((size_t) (e - s) == strlen(key) && !strncmp(s, key, strlen(key))) {
				if (remove)
					o += sprintf(o, "# %.*s", (int) (p + len - s), s);
				else
					o += sprintf(o, "  %s = %s", key, value);
				done = 1;
			} else {
				memcpy(o, p, len);
				o += len;
			}
		} else {
			memcpy(o, p, len);
			o += len;
		}
		*o++ = '\n';
		p += len + (eol != NULL);
	}
	if (!done && !remove) o += sprintf(o, "  %s = %s\n", key, value);
	*o = '\0';
	return out;
}

static char *applyEdits(char *text, const char *edits)
{
	char *copy, *tok, *save;

	if (edits == NULL || *edits == '\0') return text;
	copy = strdup(edits);
	for (tok = strtok_r(copy, ";", &save); tok != NULL; tok = strtok_r(NULL, ";", &save)) {
		char *eq = strchr(tok, '=');
		char *next;

		CHECK(eq != NULL, "an edit without '=': %s", tok);
		if (eq == NULL) continue;
		*eq  = '\0';
		next = setkw(text, tok, eq + 1);
		free(text);
		text = next;
	}
	free(copy);
	return text;
}

/* --- The list of atoms and molecules the minimal files use (the paths are not opened) -- */

#define LIST_ATOMS \
	"2\n  ../../Atoms/H_6.atom  PASSIVE  LTE_POPULATIONS\n  ../../Atoms/CaII.atom  ACTIVE  ZERO_RADIATION  pops.CA.out\n"
#define LIST_ATOMS_2D \
	"2\n  ../../Atoms/H.atom  PASSIVE  LTE_POPULATIONS\n  ../../Atoms/CaII.atom  ACTIVE  ZERO_RADIATION  pops.CA.out\n"
#define LIST_MOLECULES "2\n  ../../Molecules/H2.molecule  PASSIVE  LTE_POPULATIONS\n  ../../Molecules/CO.molecule  PASSIVE  LTE_POPULATIONS\n"

static const char minimal1d[] =
	"ATMOS_FILE = ../../Atmos/FALC_82.atmos\n"
	"ABUND_FILE = ../../Atoms/abundance.input\n"
	"NRAYS = 5\n"
	"ATOMS_FILE = atoms.input\n"
	"MOLECULES_FILE = molecules.input\n"
	"I_SUM = -1\n"
	"N_MAX_ITER = 3\n"
	"ITER_LIMIT = 1.0E-2\n"
	"J_FILE = J.dat\n"
	"STARTING_J = NEW_J\n"
	"BACKGROUND_FILE = background.dat\n"
	"KURUCZ_PF_DATA = ../../Atoms/pf_Kurucz.input\n"
	"VMICRO_CHAR = 3.0\n";

static const char minimal2d[] =
	"ATMOS_FILE = ../../Atmos/FALC_03x82.atmos\n"
	"ABUND_FILE = ../../Atoms/abundance.input\n"
	"ANGLE_SET = SET_GL_3X2\n"
	"ATOMS_FILE = atoms.input\n"
	"MOLECULES_FILE = molecules.input\n"
	"I_SUM = -1\n"
	"N_MAX_ITER = 3\n"
	"ITER_LIMIT = 1.0E-2\n"
	"J_FILE = J.dat\n"
	"STARTING_J = NEW_J\n"
	"BACKGROUND_FILE = background.dat\n"
	"KURUCZ_PF_DATA = ../../Atoms/pf_Kurucz.input\n"
	"VMICRO_CHAR = 3.0\n";

static const char minimal3d[] =
	"ATMOS_FILE = ../../Atmos/FALC_04x04x82.atmos\n"
	"ABUND_FILE = ../../Atoms/abundance.input\n"
	"ANGLE_SET = SET_GL_3X2\n"
	"ATOMS_FILE = atoms.input\n"
	"MOLECULES_FILE = molecules.input\n"
	"I_SUM = -1\n"
	"N_MAX_ITER = 3\n"
	"ITER_LIMIT = 1.0E-2\n"
	"J_FILE = J.dat\n"
	"STARTING_J = NEW_J\n"
	"BACKGROUND_FILE = background.dat\n"
	"KURUCZ_PF_DATA = ../../Atoms/pf_Kurucz.input\n"
	"VMICRO_CHAR = 3.0\n";

/* --- The files of a case into the scratch directory; returns the keyword text of keyword.input -- */

static void copyExample(const char *dir, const char *name)
{
	char   path[1100];
	char  *text;
	size_t n;

	snprintf(path, sizeof(path), "%s/examples/%s/%s", RH_SOURCE_DIR, dir, name);
	text = readFile(path, &n);
	if (text == NULL) return; /* an example without this file */
	writeFile(name, text);
	free(text);
}

static void fixupFile(const char *name, const char *from, const char *to)
{
	char   path[1100];
	char  *text, *at, *out;
	size_t n;

	snprintf(path, sizeof(path), "%s/%s", scratch, name);
	text = readFile(path, &n);
	CHECK(text != NULL, "no %s", path);
	if (text == NULL) return;
	at = strstr(text, from);
	CHECK(at != NULL, "%s: no '%s' to replace", name, from);
	if (at != NULL) {
		out = malloc(n + strlen(to) + 1);
		snprintf(out, n + strlen(to) + 1, "%.*s%s%s", (int) (at - text), text, to, at + strlen(from));
		writeFile(name, out);
		free(out);
	}
	free(text);
}

static void clearScratch(void)
{
	DIR           *d = opendir(scratch);
	struct dirent *e;

	if (d == NULL) return;
	while ((e = readdir(d)) != NULL) {
		char path[1100];

		if (!strcmp(e->d_name, ".") || !strcmp(e->d_name, "..")) continue;
		snprintf(path, sizeof(path), "%s/%s", scratch, e->d_name);
		unlink(path);
	}
	closedir(d);
}

/* --- A state of the geometry, as rh-convert makes it (without the geometry operations: the
	   readers use the topology only) -- ------------------------------------------------ */

static RHState *makeState(enum Topology topology)
{
	RHState *st = NULL;

	if (rhStateCreate(topology, NULL, NULL, &st) != RH_OK) {
		CHECK(0, "rhStateCreate failed");
		return NULL;
	}
	rhUseFileLoader(st);
	st->commandline.logfile = devnull;
	st->commandline.quiet   = TRUE;
	st->commandline.mode    = RUN_MODE_RUN;
	snprintf(st->commandline.inputFile, sizeof(st->commandline.inputFile), "%s", "keyword.input");
	return st;
}

static char *dumpOf(const Options *o)
{
	char  *buf  = NULL;
	size_t size = 0;
	FILE  *fp   = open_memstream(&buf, &size);

	optionsDump(o, fp);
	fclose(fp);
	return buf;
}

static const char *errorText(RHState *st)
{
	return (st->error.message != NULL) ? st->error.message : "(no message)";
}

/* --- The lines of a dump: pointers to "name = value" -- ------------ */

typedef struct {
	char **line;
	int    count;
} Lines;

static Lines splitLines(char *text)
{
	Lines l   = {NULL, 0};
	char *p   = text;
	int   cap = 0;

	while (*p != '\0') {
		char *eol = strchr(p, '\n');

		if (l.count == cap) {
			cap    = cap ? 2 * cap : 512;
			l.line = realloc(l.line, (size_t) cap * sizeof(char *));
		}
		l.line[l.count++] = p;
		if (eol == NULL) break;
		*eol = '\0';
		p    = eol + 1;
	}
	return l;
}

static int sameName(const char *a, const char *b)
{
	const char *ea = strstr(a, " = "), *eb = strstr(b, " = ");

	return ea != NULL && eb != NULL && (ea - a) == (eb - b) && !strncmp(a, b, (size_t) (ea - a));
}

static int findName(const Lines *l, const char *line, int hint)
{
	int n;

	if (hint < l->count && sameName(l->line[hint], line)) return hint;
	for (n = 0; n < l->count; n++)
		if (sameName(l->line[n], line)) return n;
	return -1;
}

static int  nTodo;
static char todoLog[100][300];
static int  nCompared, nDifferent;
static long nLines;

/* --- A rule's cases: globs separated by '|'; "@multid" matches every 2-D and 3-D case ---- */

static enum Topology caseTopology; /* of the case being compared (runCase) */

static int caseMatches(const char *list, const char *name)
{
	char copy[400], *tok, *save;
	int  found = 0;

	snprintf(copy, sizeof(copy), "%s", list);
	for (tok = strtok_r(copy, "|", &save); tok != NULL && !found; tok = strtok_r(NULL, "|", &save))
		found = !strcmp(tok, "@multid") ? caseTopology != ONE_D_PLANE : fnmatch(tok, name, 0) == 0;
	return found;
}

static Rule *ruleFor(const char *line, const char *caseName)
{
	const char *eq = strstr(line, " = ");
	char        name[200];
	size_t      i;

	snprintf(name, sizeof(name), "%.*s", (int) (eq - line), line);
	for (i = 0; i < sizeof(intended) / sizeof(intended[0]); i++)
		if (fnmatch(intended[i].name, name, 0) == 0 && caseMatches(intended[i].cases, caseName))
			return &intended[i];
	return NULL;
}

static void difference(const char *caseName, const char *kline, const char *tline)
{
	Rule *r = ruleFor(kline != NULL ? kline : tline, caseName);

	nDifferent++;
	if (getenv("RH_ROUNDTRIP_VERBOSE") != NULL)
		printf("DIFF %s%s | %s | K %s | T %s\n", r != NULL ? "(listed) " : "", caseName, r != NULL ? r->name : "-",
			   kline ? kline : "(absent)", tline ? tline : "(absent)");
	if (r != NULL) {
		r->used++;
		if (!strncmp(r->reason, "TODO(bug)", 9) && nTodo < 100)
			snprintf(todoLog[nTodo++], sizeof(todoLog[0]), "%s: K %s | T %s", caseName, kline ? kline : "(absent)",
					 tline ? tline : "(absent)");
		return;
	}
	CHECK(0, "%s: keyword path: %s; TOML path: %s", caseName, kline ? kline : "(absent)", tline ? tline : "(absent)");
}

static void compareDumps(const char *caseName, char *kdump, char *tdump)
{
	Lines K = splitLines(kdump), T = splitLines(tdump);
	int   n, m;
	char *seen = calloc((size_t) T.count + 1, 1);

	nCompared++;
	nLines += K.count;
	for (n = 0; n < K.count; n++) {
		m = findName(&T, K.line[n], n);
		if (m < 0) {
			difference(caseName, K.line[n], NULL);
			continue;
		}
		seen[m] = 1;
		if (strcmp(K.line[n], T.line[m]) != 0) difference(caseName, K.line[n], T.line[m]);
	}
	for (m = 0; m < T.count; m++)
		if (!seen[m]) difference(caseName, NULL, T.line[m]);
	free(seen);
	free(K.line);
	free(T.line);
}

/* --- One case: the files are in the scratch directory, cwd is there -- */

static const char *mustBeSet; /* the keyword of a one-keyword case: its set flag must be 1 and the dump must differ from the base file's */
static char       *baseDump[3];

static void runCase(const char *caseName, enum Topology topology)
{
	RHState  *k, *d, *t;
	rh_status status;
	char     *kdump, *tdump, *doc;
	size_t    docLength = 0;
	int       saved, fd;

	/* --- Path K: the keyword reader -- ------------------------- */

	k = makeState(topology);
	if (k == NULL) return;
	status = readInputKeywords(k, &keywords);
	if (status != RH_OK) {
		CHECK(0, "%s: the keyword reader refused the file: %s", caseName, errorText(k));
		rhStateDestroy(k);
		return;
	}
	kdump = dumpOf(k->options);
	if (mustBeSet != NULL) {
		const Keyword *kw = legacyFind(&keywords, mustBeSet);

		CHECK(kw != NULL && kw->set, "%s: %s is not set after the keyword file was read", caseName, mustBeSet);
	}
	rhStateDestroy(k);
	if (mustBeSet != NULL) {
		int g = (topology == ONE_D_PLANE) ? 0 : (topology == TWO_D_PLANE) ? 1
																		  : 2;

		CHECK(baseDump[g] == NULL || strcmp(baseDump[g], kdump) != 0,
			  "%s: the file has no effect on the options (the value is the base file's)", caseName);
	}

	/* --- The document, as rh-convert writes it (standard output, here a file) -- */

	d = makeState(topology);
	if (d == NULL) return;
	d->commandline.convert       = TRUE;
	d->commandline.geometryGiven = TRUE;
	d->commandline.geometry      = topology;
	fflush(stdout);
	saved = dup(1);
	fd    = open("document.toml", O_WRONLY | O_CREAT | O_TRUNC, 0600);
	dup2(fd, 1);
	close(fd);
	status = readInputKeywords(d, &keywords);
	fflush(stdout);
	dup2(saved, 1);
	close(saved);
	if (status != RH_OK) {
		CHECK(0, "%s: the converter refused the file: %s", caseName, errorText(d));
		rhStateDestroy(d);
		free(kdump);
		return;
	}
	rhStateDestroy(d);
	doc = readFile("document.toml", &docLength);

	/* --- Path T: the TOML reader -- ---------------------------- */

	t = makeState(topology);
	if (t == NULL) return;
	status = readConfigTomlText(t, "document.toml", doc, docLength);
	if (status == RH_OK) status = optionsApply(t);
	if (status != RH_OK) {
		CHECK(0, "%s: the TOML reader refused the converter's document: %s", caseName, errorText(t));
		rhStateDestroy(t);
		free(kdump);
		free(doc);
		return;
	}
	tdump = dumpOf(t->options);
	rhStateDestroy(t);
	caseTopology = topology;
	compareDumps(caseName, kdump, tdump);
	free(kdump);
	free(tdump);
	free(doc);
}

static void listFiles(enum Topology topology)
{
	writeFile("atoms.input", topology == ONE_D_PLANE ? LIST_ATOMS : LIST_ATOMS_2D);
	writeFile("atoms2.input", topology == ONE_D_PLANE ? LIST_ATOMS : LIST_ATOMS_2D);
	writeFile("molecules.input", LIST_MOLECULES);
	writeFile("molecules2.input", LIST_MOLECULES);
	writeFile("kurucz.input", "# Kurucz line lists\n\n../../Atoms/Kurucz/gf0400.10\n  ../../Atoms/Kurucz/gbandlines.kur   # more\n");
}

static void runRegression(const Case *c)
{
	char  path[1100];
	char *text;
	char *edited;

	clearScratch();
	copyExample(c->example, "keyword.input");
	copyExample(c->example, "atoms.input");
	copyExample(c->example, "molecules.input");
	copyExample(c->example, "kurucz.input");
	snprintf(path, sizeof(path), "%s/keyword.input", scratch);
	text   = readFile(path, NULL);
	edited = applyEdits(text, c->edits);
	if (c->fixups != NULL && !strcmp(c->fixups, "KURUCZ_LIST")) {
		char *a = setkw(edited, "WAVETABLE", "wave_caiik.xdr"), *b = setkw(a, "RLK_SCATTER", "TRUE"),
			 *e = setkw(b, "MAGNETO_OPTICAL", "TRUE");

		free(edited);
		free(a);
		free(b);
		edited = e;
		writeFile("kurucz.input", "../../Atoms/Kurucz/gf0400.10\n");
	}
	if (c->fixups != NULL && !strcmp(c->fixups, "H6_ACTIVE"))
		fixupFile("atoms.input", "PASSIVE     LTE_POPULATIONS", "ACTIVE     ZERO_RADIATION    pops.H.out");
	if (c->fixups != NULL && !strcmp(c->fixups, "CAII_XRD")) fixupFile("atoms.input", "CaII.atom", "CaII_XRD.atom");
	writeFile("keyword.input", edited);
	free(edited);
	runCase(c->name, c->topology);
}

static void runMinimal(const char *name, char geometry, const char *edits, const char *more)
{
	enum Topology topology = geometry == '1' ? ONE_D_PLANE : geometry == '2' ? TWO_D_PLANE
																			 : THREE_D_PLANE;
	const char   *base     = geometry == '1' ? minimal1d : geometry == '2' ? minimal2d
																		   : minimal3d;
	char         *text     = strdup(base);

	clearScratch();
	listFiles(topology);
	text = applyEdits(text, more);
	text = applyEdits(text, edits);
	writeFile("keyword.input", text);
	free(text);
	runCase(name, topology);
}

/* --- The options of the minimal file of each geometry, for the check that one keyword changes them -- */

static void baseDumps(void)
{
	static const char geometry[3] = {'1', '2', '3'};
	int               g;

	for (g = 0; g < 3; g++) {
		RHState *k;

		clearScratch();
		listFiles(g == 0 ? ONE_D_PLANE : g == 1 ? TWO_D_PLANE
												: THREE_D_PLANE);
		writeFile("keyword.input", g == 0 ? minimal1d : g == 1 ? minimal2d
															   : minimal3d);
		k = makeState(g == 0 ? ONE_D_PLANE : g == 1 ? TWO_D_PLANE
													: THREE_D_PLANE);
		if (k != NULL && readInputKeywords(k, &keywords) == RH_OK) baseDump[g] = dumpOf(k->options);
		CHECK(baseDump[g] != NULL, "the minimal keyword file of geometry %c is not read", geometry[g]);
		if (k != NULL) rhStateDestroy(k);
	}
}

int main(void)
{
	char        cwd[600];
	char        tmpl[700];
	size_t      n;
	const char *tmp = getenv("TMPDIR");

	if (getcwd(cwd, sizeof(cwd)) == NULL) return 1;
	devnull = fopen("/dev/null", "w");
	snprintf(tmpl, sizeof(tmpl), "%s/test_roundtrip_XXXXXX", (tmp != NULL && *tmp != '\0') ? tmp : cwd);
	if (mkdtemp(tmpl) == NULL) {
		fprintf(stderr, "test_roundtrip: no scratch directory under %s\n", tmpl);
		return 1;
	}
	snprintf(scratch, sizeof(scratch), "%s", tmpl);
	if (chdir(scratch) != 0) return 1;

	for (n = 0; n < sizeof(regression) / sizeof(regression[0]); n++) runRegression(&regression[n]);
	baseDumps();
	for (n = 0; n < sizeof(perKeyword) / sizeof(perKeyword[0]); n++) {
		char edit[400], name[120];

		snprintf(edit, sizeof(edit), "%s=%s", perKeyword[n].keyword, perKeyword[n].value);
		snprintf(name, sizeof(name), "kw_%s", perKeyword[n].keyword);
		mustBeSet = perKeyword[n].keyword;
		runMinimal(name, perKeyword[n].geometry, edit, perKeyword[n].more);
		mustBeSet = NULL;
	}
	for (n = 0; n < sizeof(triggers) / sizeof(triggers[0]); n++) {
		char name[120];

		snprintf(name, sizeof(name), "trigger_%s", triggers[n].name);
		runMinimal(name, triggers[n].geometry, triggers[n].edits, NULL);
	}

	printf("test_roundtrip: %d cases, %ld lines of the keyword path compared, %d differences, all intended\n", nCompared,
		   nLines, nDifferent);
	for (n = 0; n < sizeof(intended) / sizeof(intended[0]); n++)
		printf("  rule %-28s %-22s %5d  %s\n", intended[n].name, intended[n].cases, intended[n].used, intended[n].reason);
	for (n = 0; n < sizeof(intended) / sizeof(intended[0]); n++)
		CHECK(intended[n].used > 0, "the intended difference '%s' (cases %s) matched nothing: remove it", intended[n].name,
			  intended[n].cases);
	if (nTodo > 0) printf("known bugs (TODO(bug) rules): %d lines\n", nTodo);
	for (int i = 0; i < nTodo; i++) printf("  %s\n", todoLog[i]);

	clearScratch();
	if (chdir(cwd) == 0 && getenv("RH_KEEP_TEST_DIRS") == NULL) rmdir(scratch);
	return check_summary("test_roundtrip");
}
