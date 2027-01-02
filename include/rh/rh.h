/* ------- file: -------------------------- rh.h --------------------

	   The public C API of the RH library (Q-87 b, docs/LIBRARY.md 4):
	   a client builds a model once, and any number of solvers on it,
	   gives each solver atmospheres as descriptors in SI units, and
	   reads the results back as views. Nothing here opens a file but
	   the model files that rh_tables_create_from_files and
	   rh_model_create read; a solver writes none (the stores are in
	   memory), installs no signal handler and never calls exit.

	   This header includes <stddef.h> only, and uses only names that
	   start with rh_ or RH_.

	   CONVENTIONS

	   Every call that can fail returns an rh_status and, if its last
	   argument err is not NULL, fills *err (the code, the routine in
	   which the problem was found, a message; truncated to the sizes of
	   rh_error). err is written on success too (code RH_OK). A call
	   that returns void cannot fail. Every call checks its arguments
	   (NULL, the size field of a descriptor, ranges) and answers
	   RH_E_INPUT for a bad one; a call made in the wrong order answers
	   RH_E_STATE; files or data that do not read or make no sense are
	   RH_E_DATA; RH_E_NUMERIC is a failure of the numerics (a solve that
	   did not hold together); RH_E_STOPPED a stop that the env's poll
	   asked for. After a failed call the object is as it was before it,
	   except where a call says otherwise.

	   MEMORY AND ABORTS (Q-134). An allocation whose size grows with the
	   model or the atmosphere (arrays over depth points, wavelengths,
	   rays, levels, lines, species, the rows of a file, the entries of a
	   configuration) returns RH_E_NOMEM when it fails, with the routine
	   and the number of bytes in err. Two things end the process (abort;
	   the call does not return): an allocation of a small, fixed size
	   that fails (a struct, a handful of pointers, a short string; with
	   overcommit the system's out-of-memory handling acts long before
	   one does), or a mutex that cannot be made; and a broken internal
	   invariant (an assertion: a bug in RH, not something the input or
	   the caller can cause). The two-dimensional arrays of a size that
	   grows with the model (populations, rate matrices, projections,
	   boundaries) are made with allocMatrixDouble, allocMatrixFloat and
	   allocMatrixInt and return RH_E_NOMEM; the matrix_* of the core
	   remain for small, fixed sizes. After RH_E_NOMEM the process goes on: no
	   crash, no leak, the error in err, and the object as after any
	   failure of that call: a failed rh_*_create gives no object and
	   may be called again; a failed rh_options_set or
	   rh_options_load_toml leaves the options to be set again; a
	   failed rh_solver_set_atmos, rh_solver_init, rh_solver_solve or
	   rh_solver_synthesize leaves the solver to be set up again from
	   rh_solver_set_atmos, which then gives, at the same thread count,
	   the same results bit for bit as a solver that never failed.

	   Every descriptor struct starts with its size, which the caller
	   sets to sizeof the struct; a descriptor with a smaller size is
	   refused.

	   OWNERSHIP

	   Objects are opaque. rh_options, rh_atmos and rh_solver have one
	   owner and are freed with rh_*_destroy. rh_tables, rh_model and
	   rh_env are reference counted: rh_*_create gives the caller one
	   reference; whatever uses them (a model, a solver) holds one of its
	   own, so the caller may release its reference at once;
	   rh_*_release drops one. The caller owns every array that it passes
	   in; the library copies what it keeps. A view (rh_array,
	   rh_spectrum, the pointers of rh_model_info) points into the
	   library: it is read-only and is valid until the next call that
	   changes the object it came from (for a solver view: any call on
	   that solver other than rh_solver_view; for a model: until the
	   model is released) and until the solver is destroyed.

	   THREADS

	   A model, its tables, options and an env may be shared by solvers
	   that run in several client threads (Q-88): their reference counts
	   are atomic, and nothing writes the model or the tables during a
	   solve. A solver itself, and any object that is changed (an
	   options object being set, a model being built), belongs to one
	   thread at a time. The library may start worker threads of its
	   own inside rh_solver_solve and rh_solver_synthesize
	   (rh_env_desc.nthreads); the log function of the env and the stop
	   poll may be called from them, and must not call back into the
	   library. With one env shared by solvers on several threads the
	   log function and the stop poll are called concurrently, by
	   different solvers (each solver calls them from its own threads,
	   the poll from one thread at a time), so a client's functions must
	   be thread-safe.

	   UNITS

	   The units of the atmosphere descriptor and of the views are SI,
	   except where a field says otherwise: m, m/s, m^-3, kg m^-2, K, T,
	   rad, W m^-2 Hz^-1 sr^-1; the wavelengths are in nm.

	   --------------------------                      ----------RH-- */

#ifndef RH_RH_H
#define RH_RH_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifdef __has_attribute
#if __has_attribute(warn_unused_result)
#define RH_NODISCARD __attribute__((warn_unused_result))
#endif
#endif
#ifndef RH_NODISCARD
#define RH_NODISCARD
#endif

/* Export of the public calls from the shared library (Q-87 c), which is built with
   -fvisibility=hidden: every call below carries RH_API. The version script of the
   library (src/api/librh.map) exports rh_* and nothing else. */
#if defined(__GNUC__) || defined(__clang__)
#define RH_API __attribute__((visibility("default")))
#else
#define RH_API
#endif

/* --- The version (Q-128) ---------------------------------------
   One version for the program and the library, MAJOR.MINOR.PATCH. A new MAJOR
   breaks the ABI (the SONAME of the shared library is librh.so.MAJOR); a MINOR
   adds to it (new calls, new fields at the end of a sized struct); a PATCH
   changes neither. RH_VERSION is the version of this header; rh_version() is the
   one the library was built with: a client compares the two, or the major
   numbers, at start-up. */
#define RH_VERSION_MAJOR 3
#define RH_VERSION_MINOR 0
#define RH_VERSION_PATCH 0
#define RH_VERSION       (RH_VERSION_MAJOR * 10000 + RH_VERSION_MINOR * 100 + RH_VERSION_PATCH)

/* The RH_VERSION the library was built with */
RH_API int rh_version(void);

/* "MAJOR.MINOR.PATCH", followed by " (<git describe>)" when the build knows it ("3.0.0 (v3-12-gabc123)"). Static,
   valid as long as the library is loaded. */
RH_API const char *rh_version_string(void);

/* --- Status codes -- ------------------------------------------- */

typedef enum {
	RH_OK = 0,
	RH_E_INPUT,   /* a bad argument, option or descriptor */
	RH_E_DATA,    /* a file or data that cannot be used */
	RH_E_NUMERIC, /* the numerics failed */
	RH_E_TRIAL,   /* internal to the solvers: never returned by the API (mapped to RH_E_NUMERIC) */
	RH_E_NOMEM,   /* memory */
	RH_E_STOPPED, /* stopped on request, through the env's poll */
	RH_E_STATE,   /* the call is not allowed in the object's state */
	RH_E_INTERNAL /* a bug in the library */
} rh_status;

typedef struct rh_error {
	rh_status code;
	char      where[64];    /* the routine that found the problem */
	char      message[960]; /* what is wrong, truncated */
} rh_error;

/* The name of a status code ("RH_E_INPUT"); "RH_E_UNKNOWN" for any other value */
RH_API const char *rh_status_name(rh_status status);

/* --- Stopping a solve: the env's poll is called at these points and
	   answers what to do. A stop at the boundary ends the solve after
	   the iteration in flight (rh_solve_info.outcome is RH_OUTCOME_STOPPED,
	   the call returns RH_OK); a stop now drops the sweep in flight and
	   the call returns RH_E_STOPPED. Either way the populations are
	   those of the last completed iteration. A solve that stopped is not
	   continued by another rh_solver_solve (rh_solver_init starts again);
	   to continue it, save it (rh_solver_save) and restore the checkpoint
	   in a solver (rh_solver_restore). With a stop now the solver goes back
	   to the last iteration boundary, so a checkpoint is the same after
	   either stop.

   The env has also an atomic stop request, set and cleared by the
   client from any thread, and from a signal handler (the request is
   a lock-free atomic int: ATOMIC_INT_LOCK_FREE is 2, checked at
   compile time). Every solver made with the env reads it at each
   point before it calls the poll; the stronger of the request and the
   poll's answer wins, and the poll is not called at a boundary when
   the request is set. The request stays until rh_env_clear_stop, so
   all solvers that share the env stop. The poll may be called
   concurrently from different solvers that share the env (each
   solver calls it from its own thread only): it must be thread-safe.
   -- ------------------------------------------------------------ */

typedef enum { RH_STOP_BOUNDARY,  /* between iterations */
			   RH_STOP_BETWEEN_G, /* before an evaluation of G */
			   RH_STOP_IN_SWEEP   /* between the wavelengths of a sweep */
} rh_stop_point;
typedef enum { RH_RUN,
			   RH_STOP_AT_BOUNDARY, /* at the next iteration boundary */
			   RH_STOP_NOW          /* drop the sweep or G in flight */
} rh_stop_request;
typedef rh_stop_request (*rh_stop_poll)(void *data, rh_stop_point where);

/* --- Log: level RH_LOG_MESSAGE passes a fragment of a message as the
	   library formats it (tag NULL; a newline only where the message
	   has one, so one line may arrive in several calls); RH_LOG_WARNING
	   and RH_LOG_ERROR a whole text without header, tag = the routine.
	   The strings are valid during the call -- ------------------- */

#define RH_LOG_MESSAGE 0
#define RH_LOG_WARNING 1
#define RH_LOG_ERROR   2
typedef void (*rh_log_fn)(void *data, int level, const char *tag, const char *fragment);

/* --- Loader (Q-146): the library opens no file. The files that the options
	   name (the tables of data.*, abundances, atoms, molecules and their line
	   lists, wavelength table, Kurucz line lists, ...) are asked for from the
	   loader of the env, by name, as the library resolves it: the string of the
	   options (relative to the client's working directory), the file of data.dir
	   for the tables. rh_load_fn gives the bytes of name in *data and their
	   number in *size and returns 0, or an errno value (ENOENT for a name that
	   does not exist: the library then says so as for a missing file). The
	   bytes need no terminating NUL and stay valid until rh_release_fn(user,
	   data, size) is called, which the library does when it has parsed them
	   (release may be NULL: the client keeps them). The loader is called from
	   the thread of the rh_tables_create_from_files or rh_model_create call, and
	   never after it returns. */

typedef int (*rh_load_fn)(void *user, const char *name, const void **data, size_t *size);
typedef void (*rh_release_fn)(void *user, const void *data, size_t size);

/* --- Opaque objects -- ----------------------------------------- */

typedef struct rh_options rh_options;
typedef struct rh_tables  rh_tables;
typedef struct rh_model   rh_model;
typedef struct rh_atmos   rh_atmos;
typedef struct rh_env     rh_env;
typedef struct rh_solver  rh_solver;

/* ================================================================
   Env: how the library runs, shared by what is made with it
   ================================================================ */

typedef struct rh_env_desc {
	size_t size; /* sizeof(rh_env_desc) */
	/* threads of a solve; 0: the options' run.threads (default 1). A run is
	   bit for bit repeatable at a fixed thread count; another count sums in
	   another order and changes the results in the last digits (up to about
	   4e-13 relative in the test spectra). Neither is closer to the truth.
	   For bit-for-bit comparisons, use the same thread count. */
	int          nthreads;
	rh_log_fn    log; /* NULL: the library is silent */
	void        *log_data;
	rh_stop_poll stop; /* NULL: never stop */
	void        *stop_data;
} rh_env_desc;

RH_API RH_NODISCARD rh_status rh_env_create(const rh_env_desc *desc, rh_env **env, rh_error *err);
RH_API void                   rh_env_release(rh_env *env);

/* Sets the loader of the env (see rh_load_fn); NULL load removes it. Without a
   loader rh_tables_create_from_files and rh_model_create fail with RH_E_STATE
   ("no loader"): the library does not open files itself. The loader is used by
   the create calls that get the env, and must be set before them (not while
   one runs on another thread). The C helper of rh_io (rh/fileloader.h) is a
   loader that reads files. RH_E_INPUT for a NULL env. */
RH_API RH_NODISCARD rh_status rh_env_set_loader(rh_env *env, rh_load_fn load, rh_release_fn release, void *user);

/* Ask every solver made with the env to stop (rh_stop_request: RH_RUN
   clears the request, RH_STOP_AT_BOUNDARY and RH_STOP_NOW as the
   poll's answers). Safe from any thread and from a signal handler.
   The request stays until it is changed: the solvers that start
   later stop as well. RH_E_INPUT for a NULL env or a value that is not
   an rh_stop_request. */
RH_API RH_NODISCARD rh_status rh_env_request_stop(rh_env *env, rh_stop_request req);

/* The same as rh_env_request_stop(env, RH_RUN) */
RH_API RH_NODISCARD rh_status rh_env_clear_stop(rh_env *env);

/* ================================================================
   Options: a TOML document in memory (docs/CONFIG.md)
   ================================================================ */

/* An empty document: every key has its default */
RH_API RH_NODISCARD rh_status rh_options_create(rh_options **opt, rh_error *err);
RH_API void                   rh_options_destroy(rh_options *opt);

/* Set the key (dotted, as in the TOML file: "solver.n_max_iter") to a
   TOML literal ("25", "1.0e-2", "true", "\"anderson\"", "[1, 2]"):
   inserts the key or replaces its value. A key that the configuration
   does not have, and a literal that is not one TOML value, are RH_E_INPUT
   at once, and leave the document as it was. The other checks (the
   values of enumerations, the rules between keys) are those of the
   reader of a TOML file and are made, with its messages, by
   rh_model_create and rh_tables_create_from_files. The lists of
   species are the keys species.atoms and species.molecules, with an
   array of inline tables as value. */
RH_API RH_NODISCARD rh_status rh_options_set(rh_options *opt, const char *key, const char *literal, rh_error *err);

/* Merge a TOML document (text, len bytes, need not be NUL-terminated):
   every key of it is set as by rh_options_set, in the document's order,
   replacing a key that is there. A document that is not valid TOML or
   has a key or table the configuration does not have is RH_E_INPUT and
   changes nothing. Dates and times are not values of the configuration */
RH_API RH_NODISCARD rh_status rh_options_load_toml(rh_options *opt, const char *text, size_t len, rh_error *err);

/* The keys that the library does not take, because it writes no file and
   is for one atmosphere column at a time: the file keys atmosphere.file,
   atmosphere.itop_file, polarization.field_file, run.stop_file and
   storage.dir (RH_E_INPUT at rh_options_set and when a document with
   one is loaded; the atmosphere and the radiation at the top come as
   a descriptor, a stop as the env's poll), run.threads above 4096 and
   angles.n_rays above 1000 (at rh_model_create), the output.*, restart.* and
   ray.* settings except where they say "no output" (false, "none"), the
   file stores of the background, the PRD weights and the Imu, geometry
   other than plane_1d, a mode other than "run", chemistry.non_ice. They
   are RH_E_INPUT at rh_model_create */

/* ================================================================
   Tables: the physics tables (partition functions, Barklem, H-
   minus, Gaunt), read once, shared by models
   ================================================================ */

/* Reads the six files that the options name (data.*), through the loader of
   the env (rh_env_set_loader): an env without a loader, or NULL, is RH_E_STATE.
   The env is not kept */
RH_API RH_NODISCARD rh_status rh_tables_create_from_files(const rh_options *opt, const rh_env *env, rh_tables **tables,
														  rh_error *err);
RH_API void                   rh_tables_release(rh_tables *tables);

/* ================================================================
   Model: atoms, molecules, wavelength grid, rays, abundances
   ================================================================ */

#define RH_MODEL_MOVING    1u /* the atmospheres have velocities above the threshold of the model */
#define RH_MODEL_POLARIZED 2u /* the atmospheres have a magnetic field; needs polarization.mode "field_free" or "full_stokes" \
								  (and polarization.b_char_tesla, the largest field, for the line grids) */

/* Reads the files that the options name (abundances, species, wavelength
   table, Kurucz lists, ...), through the loader of the env, and builds the
   model for 1-D atmospheres.
   The flags say what the atmospheres of its solvers are: the wavelength
   grid has room for velocities and for the Zeeman splitting only if they
   are set. The options are parsed as a copy, and may be changed and
   used again. env needs a loader (RH_E_STATE without) and is not kept. The tables are
   those of the model, whatever data.* says */
RH_API RH_NODISCARD rh_status rh_model_create(const rh_options *opt, rh_tables *tables, const rh_env *env, unsigned flags,
											  rh_model **model, rh_error *err);
RH_API void                   rh_model_release(rh_model *model);

/* Fills *info (set info->size first): the shape of the model's results and
   the ray angles. The pointers are views, valid until the model is released */
typedef struct rh_model_info {
	size_t        size;    /* set by the caller: sizeof(rh_model_info) */
	int           nspect;  /* number of wavelengths */
	int           nrays;   /* number of rays (angles) */
	int           nactive; /* active atoms, the index of the population views */
	unsigned      flags;   /* RH_MODEL_* as made */
	const double *mu;      /* [nrays] the cosines of the ray angles */
	const double *wmu;     /* [nrays] their quadrature weights  */
} rh_model_info;

RH_API RH_NODISCARD rh_status rh_model_info_get(const rh_model *model, rh_model_info *info, rh_error *err);

/* ================================================================
   Atmosphere: a 1-D column, the descriptor in SI units
   ================================================================ */

typedef enum {
	RH_SCALE_COLUMN_MASS = 1, /* depth: column mass [kg m^-2], > 0, strictly increasing */
	RH_SCALE_TAU500      = 2, /* depth: optical depth at 500 nm, > 0, strictly increasing */
	RH_SCALE_HEIGHT      = 3  /* depth: height [m], strictly decreasing */
} rh_scale;

#define RH_ID_SIZE 200

/* Depth point 0 is the top of the atmosphere. All arrays have ndep
   values, except nH (6 x ndep), itop (itop_nspect x itop_nrays) and the
   ID. Required: ndep, id, scale, depth, gravity, T, ne, vel, vturb.
   nH (the populations of the six levels of hydrogen, row-major
   nH[level * ndep + k]) may be NULL, then the scale must be
   RH_SCALE_COLUMN_MASS (the hydrogen is taken in LTE from the pressure,
   as MULTI does). The field B, gamma, chi is all or none. itop, the
   radiation incident at the top, NULL for none: its sizes must be those
   of the model (rh_model_info nspect and nrays), row-major
   itop[wavelength * itop_nrays + ray], in W m^-2 Hz^-1 sr^-1 (the unit
   of the emergent intensity). */

typedef struct rh_atmos_desc {
	size_t        size;           /* sizeof(rh_atmos_desc) */
	int           ndep;           /* 3 to 100000: the formal solution looks one point to each side */
	char          id[RH_ID_SIZE]; /* NUL-terminated name, kept in the output */
	int           scale;          /* rh_scale */
	const double *depth;          /* the depth scale, in the unit of the scale */
	double        gravity;        /* [m s^-2], > 0 (linear, not log g) */
	const double *T;              /* [K], > 0 */
	const double *ne;             /* electron density [m^-3], > 0 */
	const double *vel;            /* line-of-sight velocity [m s^-1], positive up: the sign of the V column
									   of a MULTI atmosphere file, as rh uses it (checked against rh) */
	const double *vturb;          /* microturbulence [m s^-1], >= 0 */
	const double *nH;             /* NULL or [6][ndep], [m^-3], >= 0 */
	const double *B;              /* NULL, or the magnetic field strength [T], >= 0 */
	const double *gamma;          /* inclination of the field to the vertical [rad] */
	const double *chi;            /* azimuth of the field [rad] */
	const double *itop;           /* NULL or the incident radiation */
	int           itop_nspect, itop_nrays;
} rh_atmos_desc;

/* Checks the descriptor (sizes, every value finite, T > 0, ne > 0, nH >= 0,
   vturb >= 0, gravity > 0, the depth scale strictly monotonic in its
   direction, the ID terminated, all of the field or none, the sizes of itop)
   and keeps a copy. Not RH_E_INPUT: what depends on the model (the velocities
   and the field against the model's flags, the sizes of itop), which
   rh_solver_set_atmos checks */
RH_API RH_NODISCARD rh_status rh_atmos_create(const rh_atmos_desc *desc, rh_atmos **atmos, rh_error *err);
RH_API void                   rh_atmos_destroy(rh_atmos *atmos);

/* ================================================================
   Solver: one atmosphere at a time on a model
   ================================================================ */

/* A solver of a model, in a state of its own (its populations, radiation
   field and background). env may be NULL (one thread of options, silent).
   Both are held. Many solvers may share a model. */
RH_API RH_NODISCARD rh_status rh_solver_create(rh_model *model, rh_env *env, rh_solver **solver, rh_error *err);
RH_API void                   rh_solver_destroy(rh_solver *solver);

/* Keep the departure coefficients b = n / n* of the solve that this call
   replaces, for rh_solver_init(RH_START_WARM): memory of the order of
   (levels x depth points) per active atom, made only when asked. The b of
   the last completed solve replaces an older one; this flag without
   a completed solve keeps what is there. Without it the b is released */
#define RH_KEEP_FOR_WARM 1u

/* Sets the atmosphere (a copy is converted, the descriptor stays the
   client's), and builds everything that depends on it: the background
   opacities, the profiles, the boundary. The solver has no state to solve
   from until rh_solver_init. A refused descriptor (RH_E_INPUT, RH_E_DATA for
   a velocity or a field the model was not built for) keeps the atmosphere
   that was set; an error after the build begins leaves the solver without
   an atmosphere (RH_E_STATE from the next steps) */
RH_API RH_NODISCARD rh_status rh_solver_set_atmos(rh_solver *solver, const rh_atmos *atmos, unsigned flags, rh_error *err);

typedef enum { RH_START_COLD, /* LTE populations and J = 0, as a program starts */
			   RH_START_WARM  /* the b of the solve kept by RH_KEEP_FOR_WARM, on the LTE of this atmosphere, and its J (moved onto its depth grid if that is another) */
} rh_start;

/* The starting solution for the iteration. A refused call (a mode that
   is not there, a warm start without kept data, or one whose column mass
   or the kept one is not finite, above 0 and strictly increasing)
   leaves the solver as it was, solve included. A warm start on an
   atmosphere of another number of depth points, or of other depth
   points, moves the kept b, PRD rho and J onto its column mass (PCHIP in
   log10 of it, the end values outside the old range); with the same
   depth points it uses them as they are */
RH_API RH_NODISCARD rh_status rh_solver_init(rh_solver *solver, rh_start start, rh_error *err);

/* n_max_iter and iter_limit: 0 takes the value of the options
   (solver.n_max_iter and solver.iter_limit) */
typedef struct rh_solve_params {
	size_t size;       /* sizeof(rh_solve_params) */
	int    n_max_iter; /* >= 0 */
	double iter_limit; /* >= 0, finite */
} rh_solve_params;

typedef enum {
	RH_OUTCOME_NOT_RUN,   /* no solve since the atmosphere or the init */
	RH_OUTCOME_CONVERGED, /* the change measure fell below the limit */
	RH_OUTCOME_LIMIT,     /* the iteration limit was reached */
	RH_OUTCOME_STOPPED,   /* a stop request of the env */
	RH_OUTCOME_FAILED     /* an error: the status of the call says which */
} rh_outcome;

typedef struct rh_solve_info {
	size_t size;        /* set by the caller: sizeof(rh_solve_info) */
	int    outcome;     /* rh_outcome */
	int    converged;   /* 1 if RH_OUTCOME_CONVERGED */
	int    niter;       /* complete iterations */
	double last_change; /* the relative change of the populations of the last measured iteration */
	double seconds;     /* wall time of the iteration */
	long   n_sweeps;    /* sweeps over the wavelengths, all phases of the solve */
	long   n_formal;    /* formal solutions (wavelength solves) */
} rh_solve_info;

/* Iterates the populations to the limit. Needs an atmosphere and rh_solver_init
   (or rh_solver_restore) since it was set (RH_E_STATE); one solve per init,
   except that the solve of a restored solver goes on from the checkpoint, with
   n_max_iter the total as in the solve that saved it. Not converging in
   the iteration limit is RH_OK with outcome RH_OUTCOME_LIMIT. info
   may be NULL; it is filled also when the solve fails (outcome FAILED),
   and describes the last solve: RH_OUTCOME_NOT_RUN until there is one */
RH_API RH_NODISCARD rh_status rh_solver_solve(rh_solver *solver, const rh_solve_params *params, rh_solve_info *info,
											  rh_error *err);

/* The timing and the work of the last solve (Q-131), as `rh` writes them in
   stats.toml. The stages are those the library times, each summed over its
   polls: name (cut to fit), level (their nesting: a stage of level 2 is inside
   the one of level 1, so the times of different levels must not be added),
   count (how often it was timed), wall seconds and CPU seconds (of the
   process, all threads, as the CPU time of `rh`). They are listed by level,
   the outermost first, and in order of first use within a level; the labels
   of the finest level include one per PRD line, so if the array is too small
   it is those that are left out (n_stage_dropped). The solver keeps them from
   the start of the last rh_solver_solve call on: that solve, and the
   synthesis that follows it (the time of rh_solver_set_atmos and
   rh_solver_init before the solve is not in them). */
#define RH_STAGE_NAME_LENGTH 64
#define RH_STATS_MAX_STAGES  32

typedef struct rh_stage_time {
	char   name[RH_STAGE_NAME_LENGTH];
	int    level;
	long   count;
	double wall;
	double cpu;
} rh_stage_time;

/* size: set by the caller to sizeof(rh_solve_stats), as for rh_solve_info: a
   size below that of this first version is an error, a larger one (a client
   built against a later header) gets the members this library knows.
   The work counts are those of rh_solve_info (n_sweeps, n_formal, niter), and
   the rest of the counters of the solve that `rh` has in stats.toml. More
   members may come at the end in later versions; a client built against this
   one passes its size and gets what it knows. */
typedef struct rh_solve_stats {
	size_t        size;                       /* set by the caller: sizeof(rh_solve_stats) */
	int           n_stage;                    /* entries of stage[] that are filled (at most RH_STATS_MAX_STAGES) */
	int           n_stage_dropped;            /* stages timed that did not fit: they are left out */
	int           niter;                      /* complete iterations, as in rh_solve_info */
	long          n_sweeps;                   /* as in rh_solve_info */
	long          n_formal;                   /* as in rh_solve_info */
	long          n_rates;                    /* statistical equilibrium systems solved */
	long          n_rates_lu;                 /* of them, solved with an LU decomposition */
	long          n_background;               /* calls of the background opacities, those of the atmosphere's setup included */
	double        background_seconds;         /* their wall time */
	rh_stage_time stage[RH_STATS_MAX_STAGES]; /* by level, then in order of first use */
} rh_solve_stats;

/* The statistics of the last rh_solver_solve (and the synthesis after it, if
   timed), as above; all zero (n_stage = 0) while there is none: before the
   first solve, and after rh_solver_init or rh_solver_restore. Also
   after a failed or stopped solve, as far as it got. stats->size must be at least sizeof(rh_solve_stats) (RH_E_INPUT otherwise). Reading it does not change the solver. */
RH_API RH_NODISCARD rh_status rh_solver_stats(const rh_solver *solver, rh_solve_stats *stats, rh_error *err);

/* The request of rh_solver_synthesize. The first two members are the first
   version of the struct; the others (Q-125) are at offsets >= 16, each is
   read only if size covers it (a client built against the first version
   passes its smaller size and gets n_mu = 0), and a client built against a
   later version, with a larger size, is accepted if the bytes beyond what
   this library knows are zero (RH_E_INPUT otherwise).

   n_mu = 0: the synthesis at the model's rays, as ever; mu, I, Q, U, V are
   not read. n_mu > 0 (1-D atmospheres only): in addition, one formal solution
   at each of the n_mu directions mu[] (cosines, 0 < mu <= 1, towards the
   observer, in any order, repeats allowed), written to the buffers of the
   client: I, and Q, U, V, each [nspect][n_mu] contiguous, row-major (wavelength
   of rh_spectrum.lambda first), nspect of rh_model_info. Q, U and V are all
   given or all NULL; with stokes_full they are required. If the Stokes
   equations were not solved they are filled with zeros and rh_spectrum.stokes
   is 0. The call needs what the synthesis needs (rh_solver_init or restore)
   and keeps the atmosphere given to rh_solver_set_atmos.

   What it does: the synthesis at the model's rays runs first, unless one has
   run (with the same stokes_full) since the last solve, init, restore or
   set_atmos; so repeated calls with n_mu > 0 give the same numbers whatever
   mu they ask for, and the intensity views of the model's rays are those of
   that synthesis. Then a state of its own on a clone of the model with the
   n_mu rays takes the populations, n_e, J and the rates of the solver, makes
   one formal solution with the J of the solver (not iterated) and is freed.
   The numbers are therefore at the model's own mu those of the model's ray
   to about iter_limit (the last change of J), not bit for bit. The solver is
   not changed by the second step. The incident radiation at the top,
   if the atmosphere has it, is interpolated in mu from the model's rays,
   per wavelength: piecewise linear between the nodes, the value of the
   nearest node outside them (once per call a message to the log says so).

   Refused with RH_E_INPUT before anything is changed: n_mu < 0, mu not
   finite or outside (0, 1], I (or Q, U, V as above) NULL, a model that is not
   1-D, a hydrostatic run (F-23).
   RH_E_STATE as the synthesis, and when the atmosphere was not given to this
   solver by rh_solver_set_atmos (or its last set failed). RH_E_STOPPED: a
   stop in the synthesis or the sweep; the buffers are then undefined. RH_E_NOMEM.
   After a failure in the second step the solver is as the first left it.
   Threads: as every call, one thread per solver; solvers of one model may
   call it concurrently. */
typedef struct rh_synth_request {
	size_t        size;        /* sizeof(rh_synth_request) */
	int           stokes_full; /* solve the full Stokes equations if the atmosphere has a field */
	const double *mu;          /* [n_mu] */
	int           n_mu;        /* 0: the model's rays only */
	double       *I;           /* [nspect][n_mu] */
	double       *Q, *U, *V;   /* [nspect][n_mu], or NULL */
} rh_synth_request;

/* The emergent radiation: lambda [nm] (nspect), and I, Q, U, V
   [nspect][nrays] in W m^-2 Hz^-1 sr^-1, row-major. Q, U and V are NULL
   unless the Stokes equations were solved. A view of the solver's
   arrays. After a solve that was stopped (RH_OUTCOME_STOPPED) a
   synthesis is still allowed (it takes a spectrum of the state the stop
   left); after a failed solve it is refused with RH_E_STATE until the
   solver is initialised again. Any solve invalidates the previous
   intensity views until the next synthesis */
typedef struct rh_spectrum {
	size_t        size; /* set by the caller to sizeof(rh_spectrum); a smaller one (up to V) is filled up to what it holds */
	int           nspect, nrays;
	const double *lambda, *I, *Q, *U, *V;
	int           stokes; /* 1 if the Stokes equations were solved (Q, U, V then are not NULL; Q-125) */
} rh_spectrum;

/* --- Checkpoint and restart (Q-93): the state of a solve that stopped
	   (the outcome RH_OUTCOME_STOPPED, at a boundary or now), written to a
	   client's function and read back into another solver of the same
	   model and atmosphere, which then goes on with rh_solver_solve and
	   gets, at the same thread count and on the same platform, bit for bit
	   what a solve that did not stop gets.

	   The blob is the library's own (magic RHCK, version, byte order, the
	   sizes, the solver and its options that change what the iteration
	   means, the thread count, and the identity of the wavelength grid
	   and the atmosphere: its hash, and a digest of the velocities and
	   the magnetic field); the library writes no file: the client's
	   write_fn gets it in pieces and its read_fn delivers them again. The
	   client adds what it knows of the run that the library does not
	   (the options, the model files) around it.

	   write_fn(user, buf, n) takes n bytes and returns 0, or non-zero to
	   abort the save (RH_E_DATA, "the write callback failed"); read_fn(user,
	   buf, n) delivers exactly n bytes and returns 0, or non-zero when it
	   cannot (RH_E_DATA, "truncated"). They are called from the calling
	   thread, in order.

	   Two levels (Q-115). RH_CHECKPOINT_EXACT is above: the whole iteration
	   state, a bit for bit continuation. RH_CHECKPOINT_COMPACT holds only
	   the populations of the active atoms and molecules, rho of the PRD
	   lines and ne (the blocks of the state that are not J), with the
	   same identity header and checksum, and no solver history: a blob a
	   small fraction of the size when J is large (multi-D). The restore of
	   it sets those, makes the background that depends on ne again when
	   ne is solved, and makes one formal solution with the populations
	   fixed for J (not iterated); the solve that follows starts afresh
	   (its iteration count from 1, n_max_iter the budget of that solve,
	   the history of the solver empty). It reaches the same solution to
	   within the iteration limit in a few more iterations, not the same
	   bits, and at any thread count. The level is in the blob: a restore
	   takes whichever it is given. As for the exact level the solve must
	   have stopped (RH_E_STATE otherwise).

	   Only the solvers ANDERSON, NEWTON_KRYLOV and FIXED_POINT can be
	   saved; NG, PRD_ANGLE_DEP = FULL and HYDROSTATIC are refused
	   (RH_E_INPUT, saying which). -- ------------------------------ */

typedef enum { RH_CHECKPOINT_EXACT   = 0, /* the continuation is bit for bit that of the solve that did not stop */
			   RH_CHECKPOINT_COMPACT = 1  /* the populations, rho and ne only (no J, no solver history): see below */
} rh_checkpoint_level;

typedef int (*rh_write_fn)(void *user, const void *buf, size_t n);
typedef int (*rh_read_fn)(void *user, void *buf, size_t n);

/* Writes the checkpoint of the solve that stopped on this solver (RH_E_STATE
   if there is none: no solve, a solve that converged, reached its limit or
   failed, or the solver was initialised again since). The solver is not
   changed; it can be saved again, or restored itself */
RH_API RH_NODISCARD rh_status rh_solver_save(rh_solver *solver, rh_checkpoint_level level, rh_write_fn write_fn,
											 void *user, rh_error *err);

/* Replaces rh_solver_init: the solver needs an atmosphere (RH_E_STATE) and gets
   the state of the checkpoint, so that rh_solver_solve goes on from it. The
   atmosphere, the model and the options must be those of the saver:
   the checks of the blob that the library can make (the identity above, the
   solver, the sizes) refuse a blob of another run with RH_E_DATA, a blob that is
   truncated, damaged or from another platform (byte order, sizeof(double))
   too; a refused restore leaves the solver not initialised. A restore at a
   thread count other than the saver's goes on with a warning to the log: the
   continuation then agrees with the solve that did not stop only to rounding */
RH_API RH_NODISCARD rh_status rh_solver_restore(rh_solver *solver, rh_read_fn read_fn, void *user, rh_error *err);

/* The final formal solutions at the model's rays and, if req->n_mu > 0, at
   the client's mu (see rh_synth_request: with n_mu > 0 out->I, Q, U, V are the
   client's buffers and out->nrays = n_mu); needs rh_solver_init,
   not a solve (a spectrum of the starting state is allowed); may be repeated:
   the synthesis at the model's rays runs once after each solve, init, restore
   or set_atmos (and again for another stokes_full), and a repeated call gives
   the same numbers bit for bit (B-147). out may be NULL */
RH_API RH_NODISCARD rh_status rh_solver_synthesize(rh_solver *solver, const rh_synth_request *req, rh_spectrum *out,
												   rh_error *err);

typedef enum {
	RH_Q_WAVELENGTH, /* [nspect] nm; the model's, valid after rh_solver_create */
	RH_Q_INTENSITY,  /* [nspect][nrays]: the emergent I, W m^-2 Hz^-1 sr^-1 (after synthesize) */
	RH_Q_STOKES_Q,   /* [nspect][nrays]: after synthesize with stokes_full on an atmosphere with a field */
	RH_Q_STOKES_U,
	RH_Q_STOKES_V,
	RH_Q_J,               /* [nspect][ndep] mean intensity, W m^-2 Hz^-1 sr^-1 (after init) */
	RH_Q_POPULATION,      /* [nlevel][ndep] m^-3, of active atom `index` (after init) */
	RH_Q_POPULATION_LTE,  /* the same, in LTE */
	RH_Q_ELECTRON_DENSITY /* [ndep] m^-3 (after set_atmos) */
} rh_quantity;

/* Q, U, V have the unit of I. The ray index follows rh_model_info mu */
typedef struct rh_array {
	size_t        size; /* sizeof(rh_array), filled by the library */
	const double *data; /* row-major */
	int           ndim; /* 1, 2 */
	size_t        shape[2];
} rh_array;

/* A read-only view of a result. index: the active atom of the population
   quantities, else 0. RH_E_STATE if the solver has not got that far yet,
   RH_E_INPUT for a quantity or an index that is not there */
RH_API RH_NODISCARD rh_status rh_solver_view(const rh_solver *solver, rh_quantity q, int index, rh_array *view,
											 rh_error *err);

#ifdef __cplusplus
}
#endif

#endif /* !RH_RH_H */

/* ------- end ---------------------------- rh.h -------------------- */
