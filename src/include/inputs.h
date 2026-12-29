/* ------- file: -------------------------- inputs.h ----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 09:34:35 2024 --

	   --------------------------                      ----------RH-- */

#ifndef RH_INPUTS_H
#define RH_INPUTS_H

#include "rh.h"
#include <sys/types.h>

/* --- Include file for command line options and keyword input
	   parameters. --                                  -------------- */

#include <stdatomic.h>

#include "atmos.h"

#define MAX_KEYWORD_LENGTH 32
#define MAX_VALUE_LENGTH   160

enum keywordtype { KEYWORD_REQUIRED,
				   KEYWORD_DEFAULT,
				   KEYWORD_OPTIONAL };

enum S_interpol { S_LINEAR,
				  S_BEZIER3 };
enum S_interpol_stokes { DELO_BEZIER3 };

enum order_2D { LINEAR_2D,
				BEZIER_2D };
enum order_3D { LINEAR_3D,
				BICUBIC_3D };
enum ne_solution { NONE,
				   ONCE,
				   ITERATION };
/* --- Where the background records are kept (Q-75): the file store of
	   the legacy front end (the zero value, so that every state that
	   does not choose is a file state), or the memory store, which
	   the TOML front end makes the default -- ---------------------- */

enum BackgroundStore { BG_STORE_FILE,
					   BG_STORE_MEMORY };

/* --- The same for the PRD weights (Q-76 b): the file per line of the
	   legacy front end, or the memory of the TOML default -- ------- */

enum PrdStore { PRD_STORE_FILE,
				PRD_STORE_MEMORY };

/* --- And for the specific intensities of angle-dependent PRD (Q-76 c) -- */

enum ImuStore { IMU_STORE_FILE,
				IMU_STORE_MEMORY };

enum solver_type { SOLVER_NG,
				   SOLVER_FIXED_POINT,
				   SOLVER_ANDERSON,
				   SOLVER_NEWTON_KRYLOV };
enum solver_variables { VARIABLES_LOG,
						VARIABLES_RELATIVE };
enum bg_operator { BG_OPERATOR_DIAGONAL,
				   BG_OPERATOR_TRIDIAGONAL }; /* N-51 */
enum anderson_coefficients { ANDERSON_GLOBAL,
							 ANDERSON_PER_BLOCK };
enum anderson_extrapolate { EXTRAPOLATE_ALL,
							EXTRAPOLATE_POPULATIONS,
							EXTRAPOLATE_POPULATIONS_RHO };

/* --- What a run does (Q-73): the mode of the program (run.mode of a TOML
	   configuration, --mode of rh): run, gcheck, or ray (one ray of a
	   converged model, Q-73 c) -- -------------------------------- */

enum RunMode { RUN_MODE_RUN,
			   RUN_MODE_GCHECK,
			   RUN_MODE_RAY,
			   RUN_MODE_TOSTATE }; /* rh --convert --to-state: the files of a keyword run to state.h5 (Q-107) */

typedef struct {
	char   inputFile[MAX_VALUE_LENGTH]; /* -i/--input: the TOML configuration of rh (default run.toml); the keyword file of rh-convert (default keyword.input) */
	bool_t quiet, showkeywords, showconfig, convert;
	bool_t dumpOptions; /* --dump-options (internal, F-24): print every value of the options, like --show-config */

	/* --- --to-state[=FILE] and --force (Q-107, with --convert of a keyword
		   file): the files of the keyword run that a restart reads are read as the
		   restart reads them and written to state.h5 (FILE, converted_state.h5 by
		   default); --force goes on after a failed check of the files against the
		   inputs, and the file records it -- ---------------------------- */

	bool_t toState, toStateForce, toStateResultsOnly;                                                   /* results only: no restart files (J.dat is not there) or PRD_ANGLE_DEP, which needs the Imu (F-17) */
	int    convertStore;                                                                                /* rh-convert --store (Q-160): 0 not given, 1 memory, 2 file */
	char   outputFile[MAX_VALUE_LENGTH];                                                                /* rh-convert -o/--output: the TOML document goes there, not to standard output */
	char   toStateFile[MAX_VALUE_LENGTH], toResultFile[MAX_VALUE_LENGTH], toRaysFile[MAX_VALUE_LENGTH]; /* the state file, and converted_result.h5 and converted_rays.h5 (Q-110) in its directory */

	/* --- The geometry and the mode of the program (Q-73 b, c). rh takes
		   them from --geometry and --mode or from run.geometry and
		   run.mode of a TOML file and settles them before readInput
		   (rh->model->topology, mode), so the reader does not check
		   run.geometry and run.mode against anything. geometryGiven and
		   modeGiven: they were given on the command line (--show-config
		   shows them as set).
		   gcheckOption: the first gcheck option on the command line,
		   NULL if none -- ---------------------------------------------- */

	enum RunMode  mode;
	enum Topology geometry; /* --geometry, valid when geometryGiven */
	bool_t        geometryGiven, modeGiven;
	bool_t        columns; /* the geometry "columns" (Q-89): a cube of columns, each solved as plane_1d; with geometryGiven
							  from --geometry=columns, else from run.geometry (settled by rh before readInput) */
	const char *gcheckOption;
	const char *program; /* argv[0]: the routine name of the messages that
							named the program (ray mode, Q-73 c); NULL in a
							client of the library */
	bool_t restartJgas;  /* the legacy front end: Jgas.dat of the working directory is read if it
							is there, and the core says if it is not (set by readInputKeywords for a keyword
							file; TOML reads the Jgas of restart.state_file when restart.jgas is set,
							Q-100; a library solve does not, Q-67) */
	FILE       *logfile;
	const char *logName; /* -l/--logfile=FILE as given (argv), NULL: none */

	/* --- --restart[=FILE] (Q-113): continue from a checkpoint instead of starting; FILE is the checkpoint,
		   empty for the bare form, which takes [checkpoint] file (in output.dir) -- --------------- */

	bool_t restart;
	char   restartFile[MAX_VALUE_LENGTH];
} CommandLine;

typedef struct {
	char             keyword[MAX_KEYWORD_LENGTH], value[MAX_VALUE_LENGTH];
	bool_t           set;
	enum keywordtype type;
	size_t           offset; /* of the target in Options (offsetof): the table holds no address, so that Options is relocatable */
	rh_status (*setValue)(RHState *rh, char *value, void *pointer);
} Keyword;

/* --- The lists of the options (Q-72 b1): one entry per atom or
	   molecule of the model, as atoms.input and molecules.input
	   name them, and the Kurucz line-list files. The front end fills
	   them (the legacy one in readSpeciesLists, src/io/readlists.c);
	   the core builds the model from them. initial is UNKNOWN for a
	   field that names no initial solution (the core reports it with
	   the atom ID); populations_file is NULL when the list line has
	   no fourth field -- ------------------------------------------ */

typedef struct {
	char         *file;
	bool_t        active;
	enum solution initial;
	char         *populations_file;
	char         *radrate_file; /* atoms: the radiative rates of an earlier run (always NULL for TOML: they come
								   from restart.state_file), NULL: none named (the legacy front end derives radrate.XX.out from the atom ID) */
} SpeciesEntry;

typedef struct {
	int           count; /* the count line of the list file: can be < 1 */
	SpeciesEntry *entry; /* max(count, 0) entries */
} SpeciesList;

typedef struct {
	bool_t named; /* a list file was named (legacy: KURUCZ_DATA is not "none") */
	int    count;
	char **file; /* the line-list files */
	char **line; /* the line of the list file each name was read from, as read
					(the log prints it: leading blanks, comment, newline) */
} KuruczList;

/* --- The one ray of ray mode (Q-73 c): the direction cosines, the
	   wavelength indices for which chi and S are also written, and
	   whether the 1-D program writes the ASCII table. The input of
	   the ray (ray.input of the keyword front end, [ray] of a TOML
	   file) is read into it with the rest of the input and checked
	   there (the ranges of the cosines; the indices against the
	   wavelength grid when it exists, ray.c). mux, muy and muz are
	   all set: the two that the input gives, and the third, which
	   follows from them (1-D: mux from muz; 2-D: muy; 3-D: muz).
	   wave_index is owned (optionsFree). asciiInFile and
	   wavelengthsInFile: the TOML file has the key (--show-config) -- */

#define RAY_NAME_SIZE 64     /* the name of a ray file: at most 63 characters */
#define MU_SUMSQ_TOL  1.0E-9 /* 2-D: mux^2 + muz^2 may exceed 1 by this (B-34) */

typedef struct {
	bool_t read;
	double mux, muy, muz;
	int    Nspect;
	int   *wave_index;
	bool_t ascii_table;
	bool_t asciiInFile, wavelengthsInFile;
	char   name[RAY_NAME_SIZE]; /* [[output.rays]]: the file name (Q-80 b); empty: the name of the direction */
} RayOptions;

/* --- The rays of a run (Q-80 b, [[output.rays]]): one entry per
	   direction, in the order of the file. Each entry owns its
	   wave_index (optionsFree) -- ---------------------------------- */

typedef struct {
	int         count;
	RayOptions *entry;
} RayList;

typedef struct {
	char atmos_input[MAX_VALUE_LENGTH],
		abund_input[MAX_VALUE_LENGTH],
		wavetable_input[MAX_VALUE_LENGTH],
		atoms_input[MAX_VALUE_LENGTH],
		molecules_input[MAX_VALUE_LENGTH],
		Stokes_input[MAX_VALUE_LENGTH],
		KuruczData[MAX_VALUE_LENGTH],
		pfData[MAX_VALUE_LENGTH],
		fudgeData[MAX_VALUE_LENGTH],
		atmos_output[MAX_VALUE_LENGTH],
		spectrum_output[MAX_VALUE_LENGTH],
		geometry_output[MAX_VALUE_LENGTH],
		opac_output[MAX_VALUE_LENGTH],
		JFile[MAX_VALUE_LENGTH],
		JRestartFile[MAX_VALUE_LENGTH],     /* the J file of an earlier run, read with STARTING_J = OLD_J:
											   JFile for the legacy front end; unused for TOML, which reads J from
											   restart.state_file (Q-100) */
		ImuRestartFile[MAX_VALUE_LENGTH],   /* its Imu (angle-dependent PRD): Imu.dat for the legacy front end,
											   restart.imu_file, empty if not named */
		JgasRestartFile[MAX_VALUE_LENGTH],  /* its Jgas (hybrid PRD): Jgas.dat for the legacy front end (which
											   probes for it, restartJgas); for TOML (Q-100) the state file with
											   restart.jgas, empty: none */
		stateRestartFile[MAX_VALUE_LENGTH], /* TOML (Q-100): the state.h5 of an earlier run (restart.state_file) that the
											  populations, J, Jgas and the rates are read from; JRestartFile and
											  JgasRestartFile are this file when restart.j and restart.jgas are set;
											  empty: none (and always for a keyword file) */
		background_File[MAX_VALUE_LENGTH],
		background_ray_File[MAX_VALUE_LENGTH],
		H_atom[MAX_VALUE_LENGTH],
		H2_molecule[MAX_VALUE_LENGTH],
		radrateFile[MAX_VALUE_LENGTH],
		collrateFile[MAX_VALUE_LENGTH],
		dampingFile[MAX_VALUE_LENGTH],
		coolingFile[MAX_VALUE_LENGTH],
		Itop[MAX_VALUE_LENGTH],
		HminusBfData[MAX_VALUE_LENGTH],
		GauntFfData[MAX_VALUE_LENGTH];

	/* --- The paths of the physics tables (Q-74 a). The core's defaults
		   are empty ("not named"): each front end applies its own
		   (rh_io, datapaths.c). The three Barklem tables (data.barklem_sp,
		   _pd and _df, by enum Barklemtype) have no legacy keyword --- */

	char BarklemData[3][MAX_VALUE_LENGTH];

	/* --- The molecular concentrations NON_ICE reads (Q-74 b, B-105):
		   the legacy front end names molecules.out, the file a run writes
		   (MOLECULAR_CONCENTRATION_FILE); a TOML run names it
		   (chemistry.non_ice_file). Empty: none named -- ------------- */

	char nonIceFile[MAX_VALUE_LENGTH];

	/* --- Where and which outputs a run writes (Q-78 c). outputDir
		   ([output] dir): in front of the name of every output file
		   (outputpath.h); empty: the working directory, as the keyword
		   file front end has it. JFile (J.dat with output.j) empty: J is not
		   written. JgasFile: the name of the Jgas of the hybrid PRD,
		   Jgas.dat for the keyword file front end, empty: not written.
		   The analysis files, metals.out, molecules.out and the copy of
		   the background index (brs.out) in outputDir, are written for
		   the keyword file front end and on request in a TOML run; an
		   input made by neither (a library client) asks for none -- --- */

	char   outputDir[MAX_VALUE_LENGTH];
	char   storageDir[MAX_VALUE_LENGTH]; /* [storage] dir: in front of the scratch files of the stores (Q-98); empty for the keyword file front end */
	char   JgasFile[MAX_VALUE_LENGTH];
	bool_t outputMetals, outputMolecules, outputBRS;

	/* --- The HDF5 files of a TOML run (Q-99; docs/OUTPUT.md), names in
		   outputDir: output.result_file, state_file, diagnostics_file,
		   rays_file (defaults result.h5, state.h5, diagnostics.h5,
		   rays.h5). Empty: the file is not written ("none" in the
		   configuration, and every run that has no [output] table of
		   its own: keyword files, library clients) -- ---------------- */

	char resultFile[MAX_VALUE_LENGTH], stateFile[MAX_VALUE_LENGTH], diagnosticsFile[MAX_VALUE_LENGTH], raysFile[MAX_VALUE_LENGTH];

	/* --- output.columns_file of the geometry "columns" (Q-89): empty when none; not one of the four above, which
		   are renamed by the run, each when it is complete (the columns file is published by the column loop) -- --------- */

	char columnsFile[MAX_VALUE_LENGTH];

	bool_t magneto_optical, XRD,
		backgr_pol, limit_memory, allow_passive_bb, NonICE,
		rlkscatter, xdr_endian, old_background, accelerate_mols,
		background_double,
		RLK_explicit, prdh_limit_mem;
	enum BackgroundStore background_store;
	enum PrdStore        prd_store;
	enum ImuStore        imu_store;
	enum solution        startJ;

	enum StokesMode        StokesMode;
	enum S_interpol        S_interpolation;
	enum S_interpol        S_interpolation_longchar; /* N-39 */
	enum S_interpol_stokes S_interpolation_stokes;
	enum PRDangle          PRD_angle_dep;
	enum order_2D          interpolate_2D;
	enum order_3D          interpolate_3D;
	enum ne_solution       solve_ne;
	enum solver_type       solver;
	bool_t                 solver_default;               /* SOLVER not set in the file */
	bool_t                 Anderson_extrapolate_default; /* ANDERSON_EXTRAPOLATE not set */

	enum solver_variables      Anderson_variables;
	enum anderson_coefficients Anderson_coefficients;
	enum anderson_extrapolate  Anderson_extrapolate;
	int                        Anderson_depth, Anderson_delay;
	int                        Anderson_safeguard_window;
	double                     Anderson_cond_max, Anderson_safeguard;

	enum solver_variables Newton_variables;
	int                   Newton_krylov_max;
	double                Newton_noise, Newton_eta_max;

	int isum, Ngdelay, Ngorder, Ngperiod, NmaxIter,
		PRD_NmaxIter, PRD_Ngdelay, PRD_Ngorder, PRD_Ngperiod,
		NmaxScatter, CR_Nstep;
	double iterLimit, PRDiterLimit, PRD_damping, PRD_rebuild_factor, PRD_angle_switch, metallicity, CR_factor;

	/* --- Background scattering per wavelength (N-51, bgscatter.c) -- */
	int              bg_NmaxIter, bg_depth;
	double           bg_iterLimit;
	enum bg_operator bg_operator;
	bool_t           bg_NmaxIter_set;               /* BACKGROUND_N_MAX_ITER in the file */
	double           bg_linearAlbedo, bg_linearTau; /* N-52 */

	/* --- ERROR_LIMIT (N-3): the estimated error at which ANDERSON and
		   NEWTON_KRYLOV stop, 0 = not set. Without ITER_LIMIT,
		   iterLimit takes its value -- ------------------------------ */

	double errorLimit;
	bool_t iterLimit_set; /* ITER_LIMIT set in the file */

	/* --- The keywords whose targets were outside InputData (Q-85, part 2):
		   they are values of the options like the rest. The model,
		   the atmosphere and the run have these as derived values
		   (rh->model->rays, rh->model->hydrostatic, vmicro_char,
		   vmacro_tresh, lambda_ref, B_char, spectrum.vacuum_to_air,
		   rh->atmos->H_LTE, rh->run.Nthreads), which
		   optionsApply sets from the options; and vmicro_char and
		   vmacro_tresh are in m/s here (optionsFinish converts them) -- */

	int      Nrays;    /* NRAYS */
	AngleSet angleSet; /* ANGLE_SET */
	bool_t   H_LTE;    /* HYDROGEN_LTE */
	bool_t   hydrostatic;
	double   B_char; /* B_STRENGTH_CHAR */
	double   vmicro_char, vmacro_tresh, lambda_ref;
	bool_t   vacuum_to_air;
	int      Nthreads; /* N_THREADS, at least 1 */
} InputData;

/* --- The options of an instance (Q-71, rh->options; Q-85, part 2: a
	   block of its own, with the input): the table made by optionsInit
	   (model/options.c), with the keyword file's value strings once
	   optionsSet recorded them, and the values the keywords set (input).
	   The table holds offsets into the object (keywordTarget,
	   options.h), so that optionsCopy can copy it. Owns the three
	   lists, which optionsFree (and optionsInit) free -- ---------- */

#define RH_N_OPTIONS 96

/* --- [data] of the TOML front end (Q-74 a): the directory of the
	   physics tables, and which of the Barklem paths the file names
	   (the other paths are made from the directory). The legacy front
	   end has the directory of its defaults (datapaths.c).
	   The paths of the tables are in InputData -- ----------------- */

typedef struct {
	char   dir[MAX_VALUE_LENGTH];
	bool_t dirInFile, barklemInFile[3];
} DataOptions;

/* --- The [columns] table of the geometry "columns" (Q-89, docs/CONFIG.md): which columns of the cube of an
	   RH 1.5D atmosphere, and how. xEnd, yEnd: -1 for all (Python's end, exclusive, when given). set: which of the
	   keys (COLUMNS_KEY_*) the document names, for --show-config -- ---------------------------------- */

enum { COLUMNS_KEY_SNAPSHOT,
	   COLUMNS_KEY_X_START,
	   COLUMNS_KEY_X_END,
	   COLUMNS_KEY_X_STEP,
	   COLUMNS_KEY_Y_START,
	   COLUMNS_KEY_Y_END,
	   COLUMNS_KEY_Y_STEP,
	   COLUMNS_KEY_GRAVITY,
	   COLUMNS_KEY_VTURB_MULTIPLIER,
	   COLUMNS_KEY_WARM_START,
	   COLUMNS_KEY_PRECISION,
	   COLUMNS_KEY_WRITE_POPULATIONS,
	   COLUMNS_KEY_MAX_FAILURES,
	   COLUMNS_KEY_RERUN,
	   COLUMNS_N_KEYS };

typedef struct {
	int    snapshot;
	int    xStart, xEnd, xStep, yStart, yEnd, yStep;
	double gravity;         /* log10 of g in cm s^-2, as the 1-D atmosphere files */
	double vturbMultiplier; /* of the microturbulent velocity of the cube */
	bool_t warmStart, singlePrecision, writePopulations;
	bool_t rerun;       /* solve again the columns of the existing columns file that did not converge (Q-89 part 4) */
	int    maxFailures; /* 0: no limit */
	bool_t set[COLUMNS_N_KEYS];
	bool_t columnsFileInFile;
} ColumnsOptions;

/* --- The [checkpoint] table (Q-113, Q-115, docs/CONFIG.md) -- */

typedef struct {
	bool_t present; /* the table, or one of its keys, is in the file */
	bool_t fileInFile, everyInFile, levelInFile, levelOnStopInFile;
	char   file[MAX_VALUE_LENGTH]; /* default checkpoint.h5 */
	int    everyIterations;        /* 0: off */
	int    level;                  /* of the periodic checkpoints: 0 exact (the default), 1 compact (rh_checkpoint_level) */
	int    levelOnStop;            /* of the checkpoint of a stop request: the level unless level_on_stop is given */
} CheckpointOptions;

/* --- The values that optionsDerive replaces and the checks of a keyword
	   file need as they were given -- ------------------------------- */

typedef struct {
	int    Nrays;
	bool_t background_double;
} GivenValues;

typedef struct {
	/* --- Reference count (Q-85 a4): the state and the model built from
		   the options each hold one; optionsRetain, optionsRelease
		   (options.h). Atomic (Q-88): the states of one model may
		   run in threads of their own.
		   Not part of the checksum, and kept by optionsInit and
		   optionsCopy -- -------------------------------------------- */

	atomic_int refs;

	Keyword     keyword[RH_N_OPTIONS];
	int         Nkeyword;
	InputData   input; /* the values of the keywords (Q-85, part 2) */
	SpeciesList atoms, molecules;
	KuruczList  kurucz;

	/* --- Which front end filled the table (Q-72 b2): the TOML reader
		   (readConfigToml) has made every check of optionsFinish
		   itself, with messages in TOML terms, so optionsFinish keeps
		   quiet for it; and which keywords it set for the legacy code
		   that requires them without the file naming them
		   (synthesised, shown as derived by --show-config) -- ------- */

	bool_t toml;
	bool_t synthesised[RH_N_OPTIONS];

	/* --- optionsFinish has run on this object (it runs once: a second
		   run would parse every target from its string again and undo
		   the edits made since; optionsInit clears the flag) -- ----- */

	bool_t finished;

	/* --- data.dir and what follows from it (Q-74 a) -- ------------- */

	DataOptions data;

	/* --- run.geometry and run.mode are in the TOML file (--show-config
		   shows them as set) -- ------------------------------------ */

	bool_t runGeometryInFile, runModeInFile;

	/* --- storage.background.store is in the TOML file (--show-config) -- */

	bool_t backgroundStoreInFile, prdStoreInFile, imuStoreInFile;
	bool_t storageDirInFile, outputDirInFile, outputMetalsInFile, outputBRSInFile, jgasInFile, jInFile; /* --show-config (Q-78 c) */
	bool_t raysH5Open;                                                                                  /* rays.h5.tmp has been begun by this program (rhRaysH5Begin) and the rays add to it (Q-99) */
	bool_t h5NameInFile[4];                                                                             /* result, state, diagnostics, rays file named in the document (Q-99) */

	/* --- What the program does besides the computation (Q-79), filled
		   by the front end: outputStats, the run writes stats.toml
		   (output.stats; always for a keyword file); printCPU, the
		   legacy PRINT_CPU, which does nothing but warn (a TRUE value
		   in the file) --  ------------------------------------------- */

	bool_t outputStats, statsInFile;
	bool_t printCPU;

	/* --- The stop file (Q-79 b, run.stop_file): the run stops at the
		   next iteration boundary when a file of this name (relative
		   to the working directory) exists; empty: none. A keyword file
		   run has STOP_RH -- ------------------------------------------ */

	char stopFile[MAX_VALUE_LENGTH];

	/* --- The ray of ray mode (Q-73 c), read with the input by either
		   front end (ray.input or [ray]); read is FALSE in the other
		   modes -- ------------------------------------------------ */

	RayOptions ray;

	/* --- The rays after a run (Q-80 b): [[output.rays]] of a TOML file,
		   one ray state each (run mode), or one ray run each (ray mode);
		   count 0 if there is none -- ------------------------------- */

	RayList outputRays;

	/* --- The geometry "columns" (Q-89): [columns] -- ------------- */

	ColumnsOptions columns;

	/* --- [checkpoint] (Q-113): the file of the checkpoints (a name in output.dir) and how often a run writes one
		   (every_iterations, 0: never); present: the table is in the file (--show-config prints it only then) -- */

	CheckpointOptions checkpoint;

	/* --- Set by optionsDerive (F-24) -- ---------------------------- */

	GivenValues given;
} Options;

/* --- Associated function prototypes --               -------------- */

/* --- Lines of the input files (getline.c): file is the name of the
	   file for the messages. A line has at most MAX_LINE_SIZE - 1
	   characters: a longer comment line is skipped, any other is an
	   error (B-106). getLineOrEOF gives the length of the line in
	   *length, or EOF at the end of the file (*length may be NULL);
	   getLine takes the end of the file for an error -- ---------- */

RH_NODISCARD rh_status getLineOrEOF(RHState *rh, FILE *inputFile, const char *file,
									const char *commentChar, char *line, int *length);
RH_NODISCARD rh_status getLine(RHState *rh, FILE *inputFile, const char *file,
							   const char *commentChar, char *line);

/* --- The text fields of the readers that fit a fixed buffer (B-95).
	   SCAN_TOKEN(size) is the sscanf conversion "%<size>s". In the
	   data readers a token is read with SCAN_FIELD into a scratch
	   buffer of FIELD_SCRATCH_SIZE characters, as long as a line (a
	   line is at most MAX_LINE_SIZE - 1 characters, B-106), so that
	   the whole token is always read, however long, and copyToken
	   checks it against the field and copies it, or fails with the
	   file, the field and the limit -- --------------------------- */

#define SCAN_TOKEN_STR_(w) #w
#define SCAN_TOKEN_STR(w)  SCAN_TOKEN_STR_(w)
#define SCAN_TOKEN(size)   "%" SCAN_TOKEN_STR(size) "s"

#define FIELD_SCRATCH_SIZE MAX_LINE_SIZE
#define SCAN_FIELD         SCAN_TOKEN(511)
_Static_assert(MAX_LINE_SIZE == 512, "SCAN_FIELD is %511s: the width of a line buffer less one");

RH_NODISCARD rh_status copyToken(RHState *rh, const char *routineName, const char *file,
								 const char *field, char *dest, size_t size, const char *token);
/* The input of a run: the TOML configuration named by -i/--input (src/io/readinput.c, rh_io_read), whatever the
   name of the file (Q-123). A file that is not TOML is an error (RH_E_INPUT), which for a file that looks like a keyword
   file (its first line is KEYWORD = value) says to convert it with rh-convert. With showconfig the configuration is
   printed (--show-config). The keyword file is read by rh-convert only: readInputKeywords (src/convert/readkeywords.h) */
RH_NODISCARD rh_status readInput(RHState *rh);

/* The HDF5 files of a run that the output options ask for (result.h5, state.h5, diagnostics.h5), written after the
   solve, each renamed when it is complete, in the order state.h5, result.h5, diagnostics.h5, as rh does (run.c). A
   failure of state.h5 or result.h5 is the status of the call (state.h5 stays when result.h5 fails); a failure of
   diagnostics.h5 is a warning and the call returns RH_OK. The entry
   point for a program that uses the library and writes what rh writes (the test drivers, Q-122): call it after the
   final formal solution, with the analysis writer attached (rhAttachAnalysisWriter) when diagnostics are wanted. */
RH_NODISCARD rh_status rhWriteOutputsH5(RHState *rh);

/* Gives back what the HDF5 library holds for the process after the last file is closed (H5close): for a client that
   checks its heap, e.g. twosolves under AddressSanitizer. No HDF5 call is valid after it in the process. */
void rhReleaseH5(void);

RH_NODISCARD rh_status readSpeciesLists(RHState *rh);

/* --- The populations of an earlier run (Q-77 a), popsrestart.c:
	   rhReadPopsRestart reads the file of every atom and molecule of the
	   lists that starts from OLD_POPULATIONS (a passive molecule and
	   passive hydrogen never read it) into the solver's record of the atom
	   or molecule (pops_restart; the options keep the file names only,
	   Q-85 a3); the programs call it after the atmosphere is read, before
	   readAtomicModels. rhReadPopsRestart makes the solver's records of the
	   species of the lists (rhMakeSpeciesRecords), which solverSetup keeps
	   when it makes the records of the model (Q-85 a4).
	   rhRereadPopsRestart reads the files of the ACTIVE ones again before
	   a second solve in the process (the first rewrote them). popsRestartForce is the legacy front end's rule: with
	   STARTING_J = OLD_J an ACTIVE atom starts from OLD_POPULATIONS. The
	   decoder reads the file of xdr_populations (core: writePopulations,
	   writeMolPops) --  ------------------------------------------- */

RH_NODISCARD rh_status rhReadPopsRestart(RHState *rh);
RH_NODISCARD rh_status rhRereadPopsRestart(RHState *rh);  /* ACTIVE entries again: before a second solve */
RH_NODISCARD rh_status rhMakeSpeciesRecords(RHState *rh); /* the solver's records of the lists' species, if there are none */
void                   popsRestartForce(RHState *rh);

/* --- A TOML run reads all of it from the state.h5 of restart.state_file (Q-100, staterestart.c):
	   rhReadPopsRestart does nothing for it, and rhReadStatePopsRestart, which the programs call after the model
	   is built (the levels of the atoms are checked against the file's), puts the populations into the same records.
	   rhReadStateJ, rhReadStateJgas and rhReadStateRates are what rhReadRestart, jgasReadRestart and
	   rhReadRadrateRestart call for a TOML run. All do nothing for a keyword file (rhReadStatePopsRestart) --- */

RH_NODISCARD rh_status rhReadStatePopsRestart(RHState *rh);
RH_NODISCARD rh_status rhReadStateJ(RHState *rh);

/* A ray run (run.mode = "ray") whose main run changed the atmosphere (chemistry.solve_ne "once" or "iteration", or
   atmosphere.hydrostatic) takes n_e and n_Htot of the main run from restart.state_file, and the column mass of a
   hydrostatic one into *cmass (to be freed; NULL otherwise), and has Background() leave n_e alone (solver->background.ne_given; input.solve_ne stays, it is part of the key of the
   background file): after the atmosphere is read,
   before anything uses n_e (B-112, staterestart.c). Nothing for a keyword file or without a state file */
RH_NODISCARD rh_status rhReadStateAtmosphere(RHState *rh, double **cmass);
RH_NODISCARD rh_status rhReadStateJgas(RHState *rh);
RH_NODISCARD rh_status rhRestartPrdRays(RHState *rh); /* ray mode, full angle-dependent PRD: prd_in from /radiation/prd_rays (N-78) */
RH_NODISCARD rh_status rhReadStateRates(RHState *rh);
RH_NODISCARD rh_status readPopsFile(RHState *rh, const char *routineName, const char *file,
									RHPopsRestart **restart);

/* --- The other files of an earlier run (Q-77 b), restartfiles.c:
	   rhReadRestart (Jgas, J and J20 into radiation.*_restart, the
	   Imu into a memory store) and rhReadRadrateRestart (radrate_restart of the
	   active atoms' solver records that radrateRestartNeeded names), both after
	   rhSetAtmos and before rhInit (initScatter copies the rates). readRadrateFile is the decoder of the file
	   writeRadRate writes; preadFull (filestore.c) reads count bytes
	   at offset, in pieces, retrying: count, or 0 with errno set -- --- */

void                   legacyRestartNames(RHState *rh);
void                   legacyOutputNames(RHState *rh); /* rh_io, outputpath.c (Q-78 c) */
RH_NODISCARD rh_status legacyRadrateFile(RHState *rh, const char *atomFile, char **radrateFile);
RH_NODISCARD rh_status legacyRadrateFiles(RHState *rh);

/* --- rh --convert --to-state (Q-107): what the front end of a keyword file sets for it. toStateLists (after the
	   lists are read, before --convert prints): an ACTIVE atom's line without a populations file names
	   pops.<ID>.out, as the writer does; a passive atom's OLD_POPULATIONS is dropped (state.h5 has the active
	   species only). toStateOptions (after the names of a keyword run): the state file named, nothing written into the
	   directory of the old run (the analysis files, the stores, the statistics, a reuse of the background) -- */

RH_NODISCARD rh_status toStateLists(RHState *rh);
void                   toStateOptions(RHState *rh);
RH_NODISCARD rh_status rhReadRestart(RHState *rh);
RH_NODISCARD rh_status rhReadRadrateRestart(RHState *rh);
RH_NODISCARD rh_status readRadrateFile(RHState *rh, const char *file, size_t Nvalues, double **rates);
size_t                 preadFull(int fd, void *buffer, size_t count, off_t offset);
RH_NODISCARD rh_status readConfigToml(RHState *rh);

/* the legacy front end's defaults of the table paths (rh_io, datapaths.c), applied
   after optionsInit; phase 6 retires them with the legacy front end */
void dataLegacyDefaults(RHState *rh);

/* --- Ray mode (Q-73 c), readray.c: ray.input of the keyword front end
	   into rh->options->ray (the program's name in the messages, as
	   solveray had it), and the third direction cosine from the two
	   that are given, for either front end: 1-D from muz, 2-D muy
	   from mux and muz (a sum of squares up to MU_SUMSQ_TOL above 1 is
	   clamped), 3-D muz from mux and muy. The ranges are checked by
	   the readers, each with its own messages -- ------------------ */

RH_NODISCARD rh_status readRayInput(RHState *rh);
void                   rayDeriveCosines(enum Topology topology, RayOptions *ray);
rh_status              rayCheckCosines(RHState *rh, const char *who, RayOptions *ray);

/* The faults of a direction (rayCosineFaults, readray.c), a bit mask */

#define RAY_FAULT_MUX   1u
#define RAY_FAULT_MUY   2u
#define RAY_FAULT_MUZ   4u
#define RAY_FAULT_SUMSQ 8u

unsigned rayCosineFaults(enum Topology topology, const RayOptions *ray, double *sumsq);

/* What is wrong with the file name of a ray of [[output.rays]] (NULL if
   nothing): the text goes after "name = ...". configured: the names of
   the outputs the configuration gives (NULL-terminated, may be NULL) */

const char *rayNameProblem(const char *name, const char *const *configured, bool_t h5rays);

/* --- run.geometry and run.mode of a TOML file (Q-73 b), which the one
	   program needs before it can make the state; the file is read in
	   full by readConfigToml later. A key that is not in the file has
	   its has-flag FALSE -- ---------------------------------------- */

typedef struct {
	bool_t        hasGeometry, hasMode;
	bool_t        columns; /* run.geometry = "columns" (geometry is then ONE_D_PLANE) */
	enum Topology geometry;
	enum RunMode  mode;
} RunTable;

RH_NODISCARD rh_status readRunTable(RHState *rh, const char *file, RunTable *run);
RH_NODISCARD rh_status readConfigTomlText(RHState *rh, const char *name, const char *text,
										  size_t length);
RH_NODISCARD rh_status printConfig(RHState *rh, FILE *out);

/* --dump-options (F-24, optionsdump.c): every value of the options, one "name = value" line each, doubles as %.17g,
   for the comparison of two readers (tests/compare_options.py, tests/unit/test_roundtrip.c). optionsDumpUncovered: the
   bytes of the structure `which` ("Options", "InputData", ...) that the tables of the dumper do not cover (padding
   only, tests/unit/test_options_dump.c), -1 for a name it does not know */
void optionsDump(const Options *options, FILE *out);
long optionsDumpUncovered(const char *which);

/* --list-keys (Q-136, listkeys.c): every key of the configuration as JSON, with its type, default, geometries and
   solver methods; the output is docs/user/keys.json. The caller checks out for a write error */
RH_NODISCARD rh_status tomlListKeys(FILE *out);
RH_NODISCARD rh_status convertConfig(RHState *rh, FILE *out);

RH_NODISCARD rh_status setAngleSet(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setcharValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setboolValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setintValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setdoubleValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setstartValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setnesolution(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setsolver(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setStokesMode(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setPRDangle(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setThreadValue(RHState *rh, char *value, void *pointer);

RH_NODISCARD rh_status setSolverVariables(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setAndersonCoefficients(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setBgOperator(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setAndersonExtrapolate(RHState *rh, char *value, void *pointer);
const char            *solverName(enum solver_type solver);

RH_NODISCARD rh_status setInterpolate_2D(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setInterpolate_3D(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status set_S_Interpolation(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status set_S_interpolation_longchar(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status set_S_interpolation_stokes(RHState *rh, char *value, void *pointer);

void UpperCase(char *string);

RH_NODISCARD rh_status writeInput(RHState *rh);

#endif /* RH_INPUTS_H */

/* ------- end ---------------------------- inputs.h ---------------- */
