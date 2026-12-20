# RH as a library (library track)

Design document for turning RH from four monolithic programs into a library
that a stand-alone program, inversion codes and Python bindings all use. It
records the requirements, the target design, how the current code maps onto
it, and a migration plan that keeps every step verifiable.

- **Status:** accepted 2026-11-24 (#569); revised 2026-11-24 with the
  decisions below, the revision for review. Written against `modernize`
  at `9885adb` (end of plan step 4). Statements about the current code come
  from a survey of that commit, spot-checked against the source; the
  evidence (survey notes, profile) is in
  `/hao/solar1/dwijn/claude/RH/evidence/lib-codemap-profile/`.
- **Companion pages:** the illustrated version of this document,
  <https://claude.ai/artifact/FgTtZN6epAUVuKwE8Si46T>, and the *RH code map*
  (how the code is put together today),
  <https://claude.ai/artifact/UXA2hsvfBEMVFQEzBCLPFW>.
- **Labels used below.** **Decided**: settled with the user. **Proposed**:
  the design as drafted here; changes on review. **Open**: undecided; the
  implementer reports options and measurements rather than choosing
  silently.
- **Decided (user, 2026-11-23):** the core stays in C. The library is
  agnostic of file formats and does not read or write files where it can be
  avoided. MPI stays out, at least for now. The design leaves room for
  response functions. The target design comes first; it may break with the
  current structure where there is a good reason, and the migration reuses
  what fits.
- **Decided (user, 2026-11-24):** the work happens on the integration
  branch `chrysalis` while `modernize` carries on with other work (§6.1).
  The sources move into directories as soon as that is feasible, not at the
  end (phase 0, §6.2). One `rh` program selects its geometry with a
  configuration parameter. The run configuration moves to a structured
  format (F-5). Runs are self-contained: no hard-coded data paths.
  `solve1d`, `solve2d`, `formal2d` and `formal3d` are retired; full backward
  compatibility is not a goal. The stand-alone program gets checkpointing
  (§3.8). Timing and stopping (`PRINT_CPU`, `STOP_RH`) are redone (§3.9).
  What is specific to solar conditions moves out of the library into
  run-time input where that is cheap (§3.10).
- **Decided (user, 2026-11-24, on review):** the breaking changes of §7 as
  proposed. Run-time configuration is preferred wherever it is possible,
  including the checkpoint level (§3.8) and the profiling probes (§3.9).
  TOML for the configuration. Validity limits of built-in data are reported
  only when a run exceeds them (§3.10). A5 of §3.10 is logged as N-69, to be
  fixed on `modernize`.

Contents: §1 the clients and what they need, §2 requirements, §3 the
design (objects, geometry, threads, errors, memory, derivatives,
checkpoints, timing, solar assumptions), §4 the API in outline, §5 how
today's code maps onto it, §6 the branch, the layout and the migration plan,
§7 breaking changes, §8 open questions.

---

## 1. Three clients

| Client | Typical use | What it needs from RH |
|---|---|---|
| **Stand-alone program** (`rh`; formerly `rhf1d`, `rhsc2d`, `rhsc3d`, `rhsphere`) | One atmosphere per run, the geometry chosen in the configuration; long 2-D and 3-D runs on HPC systems that preempt or time-limit jobs | Every current configuration, with the results of the current programs; a structured configuration; self-contained run directories; checkpoint and restart; file formats handled outside the core |
| **Inversion codes** (STIC-like) | Thousands to millions of 1-D (1.5-D) syntheses per process, same atoms and wavelength grid, a different atmosphere each time; many columns at once on threads; response functions | Set up the atoms and the wavelength grid once; per column: new atmosphere, warm start, solve, emergent spectrum at the observed angles; a failing column returns an error and the process carries on |
| **Python bindings** | Interactive work and scripts: build or load an atmosphere, solve, inspect populations and J, change a keyword, solve again | Arrays in, arrays out; exceptions instead of exits; warnings into Python's logging; interrupt with Ctrl-C; no files left behind |

What the current code does against these needs (from the code map):

- The library defines no global variables, but every program defines eight
  (`atmos`, `spectrum`, `input`, `geometry`, `commandline`, `stats`,
  `messageStr`, `topology`) and the library uses seven of them through
  `extern`; about 60 file-level `static` variables hold the rest.
- About 600 call sites end the process with `exit(70)`.
- Atom arrays are sized with `Nspace` when the atom file is read, and
  `Background()` frees the passive atoms, partition functions and Kurucz
  lines halfway through a run. The wavelength grid depends on whether the
  atmosphere moves and whether it has a magnetic field. So atoms and grid
  cannot be reused for a second atmosphere.
- Nothing is freed at the end of a run (`freeAtmos` and `freeSpectrum` are
  never called), and several static arrays are sized by the first run and
  never reset. A second run in the same process would read stale data.
- Scratch data goes to fixed-name files in the current directory
  (background opacity, PRD weights, `Jgas.dat`, `Imu.dat`), which are never
  removed.
- The four programs each carry a copy of the per-wavelength driver
  `Formal()` (about 300 shared lines each in 1-D, 2-D and 3-D).

---

## 2. Requirements

Each requirement is a test the design and the finished library must pass.

**Cross-cutting**

| ID | Requirement |
|---|---|
| C1 | **No process-wide side effects.** The library never calls `exit`, installs signal handlers, changes the floating-point environment, writes to the current directory, changes stdout/stderr, or keeps mutable global state. |
| C2 | **No file I/O in the core.** Inputs arrive as in-memory data; scratch data lives in memory or in a store the client supplies. Reading and writing RH's file formats is a separate I/O library that clients may use. *As agreed 2026-12-19 (Q-133): the core opens no file; it parses the input formats from bytes that a loader of the client supplies by name (the default loader reads files, outside the core); writing the formats is the I/O library's.* *Done 2026-12-20 (Q-133: Q-146 to Q-149, #1142, #1143, #1153, #1154); `librh_so_no_files` checks that `librh.so` uses no file functions.* |
| C3 | **Re-entrant.** Independent solver instances can run at the same time on different threads. Immutable data (physical tables, the model) is shared between them without locks. |
| C4 | **Repeatable.** Create, solve, destroy, any number of times in one process, with no leaks and no state carried over (valgrind and ASan clean). |
| C5 | **Errors return.** Every failure comes back to the caller as a status code and a message; non-convergence is a result, not an error. Warnings go to a callback. *Done 2026-12-20 (Q-134: Q-140 to Q-145, Q-153).* As built: every allocation sized by the model or the atmosphere returns `RH_E_NOMEM`, the two-dimensional arrays too (`allocMatrixDouble`, `allocMatrixFloat`, `allocMatrixInt`; `matrix_double` and the others of `runtime/matrix.c` remain for small, fixed sizes); under the contract in `rh.h` only a small or fixed-size allocation (and `pthread_mutex_init`) and a broken internal invariant (`RH_ASSERT`) still abort. The ctest `librh_no_abort_growth` holds the line (the aborting sites per file, the `matrix_*` calls included, against `tests/librh_abort_allowlist.txt`, each with its reason), `e2e_alloc_nomem_<variant>` fails each converted allocation through the API and the program, and the codemap tool (`rh-codemap`) lists the remaining sites for review, not as the gate. |
| C6 | **One library for all geometries.** The geometry is chosen at run time. One per-wavelength transfer driver serves all geometries; geometry-specific code is limited to grids, rays, boundary conditions and ray solvers. |
| C7 | **Deterministic.** The map G stays bit-reproducible at a fixed thread count (as now). Deterministic at equal provenance (§3.11); the thread count is part of the provenance. Not a goal: the same bits for any thread count (*revised 2026-12-10, user*). |
| C8 | **Memory trade-offs stay open.** Nothing in the design forces per-thread copies of large arrays or storage of quantities that can be recomputed; plan steps 5 and 6 plug in here. |
| C9 | **C11 with a stable C API** (*was C17; the build is C11, and C17 adds no feature, 2026-12-17*). Opaque handles, a version number, no dependencies beyond libm and POSIX threads in the core (XDR only in the I/O library). |
| C10 | **Testable in pieces.** Every module can be unit-tested without globals. |
| C11 | **Prompt stop.** A stop request ends a solve within seconds (one block of wavelengths) and leaves the solver at its last completed iterate, from which it can continue or be checkpointed. |
| C12 | **Timing built in.** Every solve reports wall-clock and CPU time per stage and its work counts; finer profiling is a compile-time option. |
| C13 | **No built-in solar assumptions.** Properties of the star (abundances and the others of §3.10) come from run-time input; a run that uses built-in data outside its validity range says so. |

**Stand-alone**

| ID | Requirement |
|---|---|
| S1 | Runs every current configuration (1-D, 2-D, 3-D, all keywords that survive §7; spherical symmetry is retired, Q-43) with the results of the current programs, checked with `run_tests.py --exact` at every migration step that should not change results. |
| S2 | Writes its output through the I/O library: RH's XDR files for now, so `rhanalyze` keeps working (a structured output format is open, §8). |
| S3 | Runs too large for memory remain possible through a file-backed store that the program, not the core, provides. |
| S4 | **Self-contained runs.** Every input file is named in the configuration, relative to the run directory or absolute; no hard-coded paths such as `../../Atoms`. |
| S5 | **Structured configuration** (F-5): one file with sections, the geometry selected by a parameter, with a converter from `keyword.input` and its companion files. |
| S6 | **Checkpoint and restart.** On SIGTERM, SIGINT or SIGUSR1, and periodically, the program writes a checkpoint and exits cleanly within the grace period of the batch system (10 minutes on NCAR's `preempt` queue); a restart from it continues the run (§3.8). |

**Inversions**

| ID | Requirement |
|---|---|
| I1 | One model (atoms, molecules, background lines, wavelength grid, options), built once, serves any number of atmospheres. |
| I2 | Per column: set a new atmosphere, start from LTE, from given populations or departure coefficients, or from the previous solution; solve; synthesize. Buffers are reused when the grid size does not change. |
| I3 | Many columns at once: one solver per thread, all sharing one model, with no locks on the hot path. |
| I4 | Synthesis on request: emergent I (and Q, U, V) at the angles the client asks for, with the populations of the NLTE solution, of LTE, or given by the client. |
| I5 | A failing column (bad atmosphere, solver breakdown) returns an error; the solver can be reused for the next column. |
| I6 | Room for response functions (§3.7): explicit state, G as a function of state and atmosphere, Jacobian products and linear solves. |

**Python**

| ID | Requirement |
|---|---|
| P1 | Atmospheres, atom data and options can be given from Python objects and numpy arrays, or read with the I/O library. |
| P2 | Populations, J, rates and spectra are returned as numpy arrays (views where safe, copies otherwise). |
| P3 | Errors become exceptions, warnings go to `logging`, and Ctrl-C stops a solve through the stop callback. |
| P4 | Solves release the GIL. |

---

## 3. Design

### 3.1 Layers

```mermaid
flowchart TB
  subgraph Clients
    CLI["rh (stand-alone)"]
    INV["inversion code"]
    PY["Python package"]
  end
  IO["librh_io: configuration (TOML), atom / molecule / line-list readers,\natmosphere readers, checkpoints (the XDR writers: `rh_convert`, Q-123)"]
  API["rh.h: public C API (opaque handles, status codes)"]
  subgraph Core["librh (no files, no globals)"]
    MOD["model builder:\natoms, molecules, wavelength grid, active sets"]
    SOL["solver: per-atmosphere setup, map G, outer solvers, synthesis"]
    TRN["transfer driver + geometry ops\n(plane 1-D, Cartesian 2-D, 3-D)"]
    PHY["physics: opacity, profiles, background, chemistry, collisions, PRD"]
    NUM["numerics: formal-solution kernels, Voigt, GTH, Anderson, GMRES"]
    RT["runtime: thread pool, errors, log, stop, stats"]
  end
  CLI --> IO
  PY --> IO
  CLI --> API
  INV --> API
  PY --> API
  IO -->|"descriptors (plain structs)"| API
  API --> MOD
  API --> SOL
  SOL --> TRN
  SOL --> PHY
  TRN --> NUM
  PHY --> NUM
  SOL --> RT
```

- **Proposed.** The I/O library turns files into the same plain descriptor
  structs that an inversion code or Python fills in directly. The core never
  sees a file name.
- **Proposed.** Keyword parsing is split: the keyword *schema* (names,
  types, defaults, the cross-checks of `readInput`) stays in the core as an
  options object that accepts `set("iteration.limit", "1e-4")`; reading
  the configuration *file* moves to the I/O library. One schema, three front
  ends.
- **Decided: TOML for the configuration** (F-5): tables and arrays of
  tables give the solver blocks and the per-atom options their structure
  (`[solver.anderson]`, `[[atoms]] file = ... active = true`), so most of
  today's keyword conflicts cannot be written at all; no indentation rules;
  a small MIT-licensed C parser can be vendored into `librh_io`. A converter
  turns `keyword.input`, `atoms.input`, `molecules.input` and `ray.input`
  into one file. The geometry is a parameter there
  (`geometry = "1d-plane"`).

### 3.2 Objects and lifetimes

Today the fields of `Atmosphere`, `Atom`, `AtomicLine` and `Spectrum` mix
five lifetimes (code map, *State*). The design gives each lifetime its own
object.

| Object | Holds | Lifetime | Shared? |
|---|---|---|---|
| `rh_tables` | physical data tables: van Hoof Gaunt factors, H⁻ cross-sections, Barklem tables, Kurucz partition functions | process, or as long as any model uses it | yes, immutable, reference-counted |
| `rh_model` | options; atoms and molecules (levels, transitions, collision data parsed into memory, no `Nspace` arrays); abundances; background line lists; Zeeman patterns; the wavelength grid and the active set at each wavelength | built once; immutable | yes, by any number of solvers on any threads; reference-counted |
| `rh_atmos` | topology, grid (heights or column mass or τ, x, y, radii), T, n_e, v_turb, velocities, n_H, optional B, optional boundary radiation | client-owned input; immutable once created | may be reused by several solvers |
| `rh_solver` | everything that changes: geometry built for the atmosphere (rays, stencils, depth scales); derived quantities (LTE populations, collision rates, chemistry, background opacity, profiles); iterated state (populations, J, ρ, n_e); solver history (Anderson); per-worker workspaces; results; statistics; the last error | one per concurrent user; reused across atmospheres | no: one thread at a time |
| `rh_env` | thread pool, log callback, stop callback, user data | as long as the client wants | by solvers used one after another |

```mermaid
flowchart LR
  T["rh_tables\n(immutable)"] --> M["rh_model\n(immutable)"]
  M --> S1["rh_solver A"]
  M --> S2["rh_solver B"]
  A1["rh_atmos 1"] -. set_atmos .-> S1
  A2["rh_atmos 2"] -. set_atmos .-> S2
  E["rh_env\n(threads, log, stop)"] --> S1
```

- **Proposed, agreed 2026-11-30 (Q-65): the wavelength grid belongs to the model.** Two model flags,
  *moving* (asymmetric line grids) and *polarized* (Zeeman points for
  polarizable lines), replace today's dependence on `atmos.moving` and
  `atmos.Stokes`. The stand-alone program sets them from the atmosphere
  before building the model, so its results do not change; an inversion sets
  them once. `set_atmos` refuses an atmosphere the model was not built for
  (a moving atmosphere with a static model), with a message, as the keyword
  checks do now.
- **Proposed: per-atmosphere arrays live in the solver.** `nstar`, `n`, `C`,
  `Γ`, `φ`, `ρ`, rates and their per-worker accumulators move out of the
  atom structs into the solver, indexed by atom and transition. Passive
  atoms and partition functions stay in the model, so nothing needs to be
  freed halfway through a run.
- **Proposed: options that change during a run become requests.**
  `adjustStokesMode` (switch to full Stokes for the final solution) becomes
  a field of the synthesis request; the decision that background scattering
  cannot be iterated in a geometry becomes a solver property instead of a
  write to `input.bg_NmaxIter`.

### 3.3 Inside a solver

```mermaid
flowchart LR
  SA["set_atmos\n(derived data)"] --> IN["init\n(starting state)"] --> SO["solve\n(outer solver around G)"] --> SY["synthesize\n(angles, Stokes, wavelengths)"]
  SY -. next column .-> SA
```

1. **`set_atmos`**: copy the atmosphere; build the geometry (rays,
   stencils, long characteristics); n_e if asked; LTE populations; collision
   and fixed rates from the model's collision data; chemical equilibrium;
   background opacity at every wavelength (threaded); depth scales that need
   τ at λ_ref (1-D); line profiles (threaded). Option
   `RH_KEEP_STATE` keeps the current populations and J, for warm starts and
   response functions.
2. **`init`**: LTE, zero radiation, populations or departure coefficients
   from the client, or the solver's own previous solution.
3. **`solve`**: the outer solver (Anderson by default, Newton–Krylov,
   fixed point, or the legacy NG loop) around the map G, exactly as
   `solver.c` does today, but on the solver's own state.
4. **`synthesize`**: the final formal solution with populations fixed,
   iterating the background scattering as stage H does today, at the rays
   the request names (the model's rays, or any μ as ray mode of `rh` does), with
   or without Stokes. The request's `mu`, `n_mu` and the client's buffers
   `I`, `Q`, `U`, `V` (`[nspect][n_mu]`, row-major) select the client's
   directions (Q-125; `Solver.synthesize(mu=...)` in Python, Q-126); `n_mu = 0`
   is the model's rays. **Open:** synthesis on wavelengths outside the model's
   grid (the observed grid of an inversion) needs active opacity from
   populations at new wavelengths; it is possible but not part of the first
   version.

### 3.4 Geometry as an interface

The 1-D, 2-D and 3-D `Formal()` are one algorithm with a different ray
solver. **Proposed:** one transfer driver in the core does, for each
wavelength, what all four do now (opacity, source function, negative-τ
check, accumulation of J, J20, Jgas, Γ and the rates, background
scattering, emergent intensities), and calls the geometry through a table of
operations:

| Operation | What the geometry provides | Today |
|---|---|---|
| `setup` | rays and weights, stencils, long characteristics, depth scales, from `rh_atmos` and the angle-set options | `MULTIatmos`/`readAtmos` + `fillMesh` + `getAngleQuad(r)` + `getRays` + `convertScales` |
| `rays` | number of rays; direction cosines; integration weights | `geometry.mux/muy/muz/wmu`, sphere `Ray` |
| `vlos` | line-of-sight velocity of each point for each ray (entry `vproject`, Q-73 part 1) | the callback `vproject` |
| `bproject` | cos γ, cos 2χ, sin 2χ of the field for each ray | `Bproject` |
| `solve` | one ray, one direction: I and the diagonal operator Ψ (and the tridiagonal operator where the method has it) from χ and S, with linear or Bézier interpolation | `Piecewise_*`, `ShortChar`, `Feautrier` |
| `solve_stokes` | the same for I, Q, U, V, returning Ψ for I as well | `Piece_Stokes_Bezier3_*` |
| `check_tau` | the negative-optical-depth check with the geometry's columns and quadrature | `negTauColumns` arguments |
| `emergent` | which points are the surface for a ray, and the emergent values there | `I[0]`, top row, top plane |
| `boundary` | incoming intensities at the boundaries for a wavelength | `getBoundary`, `Itop`, `Ibottom` |
| `rii` | the angle-dependent PRD redistribution function for two rays (an entry since Q-73 part 1) | `RII` |
| `hydrostatic` | the hydrostatic equilibrium iteration of a model atmosphere: 1-D iterates, 2-D and 3-D reject the request (Q-73 part 1, #754) | `Hydrostatic` |
| capabilities | angle-dependent opacity, Stokes, tridiagonal operator, positive operator | scattered checks (`bgScatterSupported`, `bgScatterLinearFallback`) |

- Polarized and unpolarized transfer differ only in the `solve` operation
  used, so the plumbing of the background-scattering iteration (N-51) comes
  with the shared driver for every geometry. What remains of N-68 is the
  numerics: a positive operator in 2-D and 3-D (linear stencils, or a
  fallback per wavelength as in 1-D), and memory and cost in 3-D. N-67
  remains the question of an operator for the Stokes solver.
- **Decided (2026-11-24): `rhsphere` is retired** (Q-43). The rule was: it
  joins the shared driver if it fits cleanly, otherwise it is retired. Its rays are impact parameter
  rays with a μ and a weight that vary along the ray, and it accumulates Γ
  and the rates itself, under locks. With per-point weights in the driver it
  fits on paper; a prototype after the driver for 1-D, 2-D and 3-D (Q-42)
  decides. It treats static, unpolarized atmospheres with angle-averaged PRD
  only, which limits its use. The evaluation after Q-42 found six paths the
  driver would need for it alone (per-point weights and lengths in J, Γ and
  the rates, one Feautrier solve per ray, the emergent intensity from the
  solver, a τ check over all rays, its own background-scattering sweep,
  refusing the angle-dependent cases), so it does not fit cleanly. A
  spherical geometry can come back later as a table of operations once the
  state is explicit (phase 2 onward).
- **Decided (2026-11-24): the 2-D Eddington approximation is retired**
  (Q-41, §7). It solves each column alone as a 1-D two-stream problem,
  which a loop over columns does with any angle set. In 1-D `SET_EDDINGTON`
  stays: there it is only an angle set (one ray at μ = 1/√3, weight 1), and
  with rays from the configuration it can become a preset (Q-44).
- *As built (Q-73 part 1, #754):* `hydrostatic` is an entry of `GeometryOps`,
  with `rii` and `vproject`: the table of each geometry has one, and those of
  2-D and 3-D only reject the request. It still changes the atmosphere, and
  stays a 1-D step that only the NG solver allows (§7).
- The indirect call per ray costs nothing measurable: each call does
  O(Nspace) work.

### 3.5 Threads

- **Proposed:** `rh_env` owns a pool of worker threads created once, instead
  of `pthread_create` and `pthread_join` in every `solveSpectrum` call. All
  parallel work goes through it: wavelength blocks (formal-solution sweeps,
  background opacity) and grid-point blocks (profiles, PRD integrals, and
  later the rate equations, P-2).
- Each worker has a workspace allocated once at `set_atmos` (opacity,
  source function, intensity, operator buffers), so the hot loops do not
  allocate (M-8).
- **Dropped: block-ordered reductions** (*revised 2026-12-10, user*). No
  summation order is more correct than another, so Γ and the rates may be
  added in any order (§3.11), and scheduling can be dynamic (P-4).
- **Inversions:** one solver per client thread with a single-threaded env.
  The model is shared read-only, so columns never contend.
- No nested parallelism: a solver's tasks do not start tasks. No
  `pthread_setconcurrency`, no thread attributes in the options. *Done
  2026-12-10 (Q-79 b, #827): the count is `rh->run.Nthreads` (since Q-85
  part 2, #878, copied there from the option `input.Nthreads` by
  `optionsApply`), the threads have the default attributes, and the thread warnings of keyword file runs
  are gone.*

### 3.6 Errors, warnings, stopping

```mermaid
flowchart LR
  W["worker: Fail(rh, code, msg)"] --> P["pool: first error wins,\nremaining work skipped"]
  P --> D["driver returns status"]
  D --> G["G returns status;\nRH_E_TRIAL: outer solver rejects the point"]
  G --> A["API returns status + rh_error"]
  A --> C["client: exit code / exception / log"]
```

- **Proposed:** every function that can fail returns an `rh_status`, and
  `Fail` records the code, the routine and the message in the error
  record of the current solver (the first error wins; callers may add
  context on the way up). Functions that cannot fail stay as they are.
  *Agreed 2026-11-26 (phase 3):* a function that can fail and computes a
  value returns the status, and the value through an out-parameter.
- In worker threads the error goes into the worker's slot; the pool stops
  handing out work; the caller gets the error of the lowest-numbered failed
  task, so the report is deterministic.
- An invalid trial point (negative τ, populations or ρ) is the status
  `RH_E_TRIAL`, which the outer solver catches. This generalizes today's
  `negtau.c` flag, which already does exactly this for those cases.
- Non-convergence is reported in `rh_solve_info` (converged, iterations,
  residual, error estimate); the stand-alone program maps it to exit-status
  bit 1 as now.
- Messages and warnings go through `Message(rh, format, ...)` and
  `Warning(rh, routine, format, ...)`, macros over one function,
  `Log(rh, level, routine, format, ...)`. It formats the message (Q-48)
  and writes it, from phase 6 to the env's callback (serialized by the
  env). `Error(rh, level, routine, format, ...)` is for fatal errors
  only: it prints the message and exits, until the errors return
  (Q-51). *Agreed 2026-11-26 (Q-49):* a call that reports no error is
  not named `Error`. `messageStr` is gone (Q-48).
- *Agreed 2026-11-26:* internal and public functions differ. Only the
  API of §4 has `rh_` names; it checks its arguments, never exits or
  aborts, copies the recorded error into the caller's `rh_error`, and is
  all the library exports (`-fvisibility=hidden`). The internal
  functions (`Error`, `Fail`, and all others) take `rh` first and may
  trust what the boundary has checked; only the status codes are
  shared. A broken invariant inside is a bug, not a status:
  `RH_ASSERT` prints the message and aborts, also in Release builds.
  *Agreed 2026-11-27 (after the Q-51 classification):* options and
  data that clients pass in memory are validated at the API, as the
  readers validate files now, so inside the library an impossible value
  is a bug. A fatal site becomes `RH_ASSERT` only where the
  classification is confident that only a bug reaches it; where it is
  not, the site returns a status. Dead code found on the way is deleted,
  not asserted.
- Allocation failure is `RH_E_NOMEM`, not an exit.
- Floating-point traps move to the stand-alone program, which may set
  them around its calls (CI relies on them). *Done 2026-12-10 (Q-79 b,
  #827): `fpehandler.c` is in `src/program/` (the library `rh_fpetraps`,
  linked by `rh` and the test drivers).*
- Stopping is a callback that the transfer driver polls between blocks of
  wavelengths (C11). On a stop the outer solver drops the G evaluation in
  flight and returns `RH_E_STOPPED`, with the solver at its last completed
  iterate. The program sets the flag from a signal handler (§3.8), Python
  from Ctrl-C.

### 3.7 Memory, storage, response functions

**Storage policies (proposed).** The large per-atmosphere arrays get a
policy each, set in the options:

| Policy | Meaning | Use |
|---|---|---|
| `STORE` (default) | kept in memory (single precision where it is now) | everything that fits |
| `RECOMPUTE` | computed when needed, not stored | profiles on the fly (M-1), background for small line lists |
| `CLIENT` | read and written through a store interface the client supplies | the stand-alone program's file-backed store for runs larger than memory (S3) |

Candidates: background opacity, line profiles, PRD weights, hybrid-PRD
tables, Jgas, the angle-dependent intensities of `PRD_ANGLE_DEP`. This is
where plan steps 5 and 6 (M-1, M-4, M-7) plug in without touching the API.

*As built (phase 5, Q-75 and Q-76):* three store interfaces in
`src/include/store.h`, each with a memory flavour in the core and a file
flavour in `rh_io` that the program hands to the state through factories
(`rhAttachStores`; the core never calls `rh_io`): `RHStore` for the
background, by record number (`backgroundIO` keeps the conversion of
values, so the formal solution reads the same numbers whichever store);
`RHBlockStore` for the PRD weights, by location through a cursor per
worker (the record store did not fit their blocks of varying size);
`RHImuStore` for the rows of the angle-dependent intensities. Of the
policies of the table only `memory` (the default of the TOML front end)
and `file` (legacy and converted runs, byte-identical files) exist;
`RECOMPUTE` and `CLIENT` are not built. The line profiles and J are always
in memory (`LIMIT_MEMORY` is dropped); `Jgas.dat` is read and written by
the program and is not a store. The keys are `storage.background.store`,
`storage.prd_weights.store` and `storage.imu.store` (`docs/CONFIG.md`).

**Response functions (room, not implemented now).** The design keeps the
pieces they need explicit:

1. Synthesis with given populations at a perturbed atmosphere
   (`set_atmos` with `RH_KEEP_STATE`, then `synthesize`): finite-difference
   response functions with fixed populations, at the cost of one formal
   solution.
2. The state vector and G as functions of state and atmosphere: `get_state`,
   `set_state`, `apply_G`.
3. Jacobian-vector products of G (finite differences, as Newton–Krylov
   already does) and a GMRES solve with any right-hand side, which give
   dx/dp = (I − ∂G/∂x)⁻¹ ∂G/∂p at the converged state (implicit function
   theorem), and from it the full NLTE response.

### 3.8 Checkpoint and restart (stand-alone program)

**Why.** Large 2-D and 3-D runs take hours to days, and HPC systems end jobs
early: walltime limits, node failures, preemption. On NCAR's Derecho the
`preempt` queue sends SIGTERM, waits 10 minutes, then sends SIGKILL; a job
can ask to be requeued with `#PBS -r y`
(<https://ncar-hpc-docs.readthedocs.io/en/latest/pbs/preemption/>). One
iteration of a 3-D run can take longer than the grace period (the 3-D perf
case of the log, §2.3: about 44 minutes per iteration), so waiting for the
iteration to end is not enough.

**How (proposed).**

1. The program installs handlers for SIGTERM, SIGINT and SIGUSR1 that only
   set an atomic flag (async-signal-safe). The library installs nothing
   (C1).
2. The solver's stop callback reads the flag. The transfer driver polls it
   between blocks of wavelengths, so the reaction time is one block, not
   one iteration (C11). The outer solver drops the G evaluation in flight
   and returns `RH_E_STOPPED`; its last completed iterate is intact, since
   the Anderson driver already keeps the full state vectors (x, G(x), the
   last accepted point) apart from RH's working arrays.
3. The program writes the checkpoint to a temporary file and renames it
   over the previous one only when it is complete and flushed, so a SIGKILL
   during the write leaves the previous checkpoint usable. It then exits
   with a status that means "stopped, restartable" (proposed: 75,
   `EX_TEMPFAIL`), which a job script can use to requeue.
4. Periodic checkpoints as well, every N iterations or T minutes
   (configuration), so that a kill without warning loses at most that much.
5. A restart (`rh --restart <checkpoint>`) builds model and solver from the
   same configuration, recomputes the derived data (background, profiles),
   checks the checkpoint's identity record, restores the state and continues
   with the remaining iteration budget.

**Contents.**

| Part | Content | Size |
|---|---|---|
| identity | code version and commit, hashes of configuration, model (atoms, grid) and atmosphere | bytes |
| state | the state-vector blocks: populations, ρ, n_e, J (and J20) | J dominates in multi-D: Nspect × Nspace doubles (420 GB in the 256² × 200 estimate of M-5) |
| solver | outer-solver counters and history (Anderson pairs), error-estimate state | (m + 1) pairs of the packed state |

Two levels. **Exact**: everything; the continued run is bit-identical to an
uninterrupted one at the same thread count, which is also the test of the
feature. **Compact**: populations, ρ and n_e; at restart one sweep with the
populations fixed recomputes J and the history starts afresh, which costs a
few iterations and reaches the same solution. Writing 420 GB within 10
minutes needs 0.7 GB/s, so large multi-D runs will want compact checkpoints
on a stop request. The level is a run-time setting, like the rest
(`[checkpoint] level = "exact"` or `"compact"`, for the periodic and the
on-stop checkpoints separately; interval and file name likewise).

The library serializes and restores through client callbacks
(`rh_solver_save`, `rh_solver_restore`), so it still writes no files (C2);
`librh_io` puts the bytes in a file. Today's restarts (`OLD_POPULATIONS`,
`STARTING_J = OLD_J`) become special cases of an initial state read from
files.

### 3.9 Timing and profiling

**Today.** `PRINT_CPU` writes `time.out` from `clock()`, which is CPU time
summed over threads, so it never shows a parallel speedup (P-9); `time.out`
is created in every run, also without `PRINT_CPU`. The work counters of
`work.c` count formal solutions per stage. `STOP_RH` is a file polled once
per iteration.

**Measured** (sundog2, Xeon E5-2697 v2, glibc vDSO):
`clock_gettime(CLOCK_MONOTONIC)` costs 19 ns per call; the CPU-time clocks
(`CLOCK_PROCESS_CPUTIME_ID`, `CLOCK_THREAD_CPUTIME_ID`, `clock()`) cost
about 0.5 µs, a system call each. A wall-clock timer around every
wavelength of a sweep costs 2 × 286 × 19 ns ≈ 11 µs per 49 s sweep of the
profile case, 2 × 10⁻⁷ of it.

**Proposed.**

- Always on, no keyword: wall-clock (monotonic) and CPU time per stage
  (each setup step, each G evaluation, sweeps, PRD, synthesis, output) and
  the work counters, collected in the solver's statistics and returned in
  `rh_solve_info`. The program prints a summary at the end and stores it
  with the results; `time.out` goes.
- Finer probes (per wavelength and per thread, load balance, time spent in
  merges) switched at run time (`[profile] probes = true`). They sit at the
  level of wavelengths and threads, not in inner loops, so the switch costs
  a branch per probe. A compile-time option `RH_PROFILE` (on by default) can
  remove them altogether should a measurement ever show a cost.
- Routine-level profiles come from external tools (perf, VTune, gprof),
  with no code in RH.
- `STOP_RH` goes; signals (Ctrl-C, `kill -TERM`, the batch system) stop a
  run with a checkpoint (§3.8).

*As built (Q-79, 2026-12-10, #826, #827):* the stage timer
(`stageTimer`, `src/runtime/stagetimer.c`) is in memory and aggregates one
entry per (level, label) in first-seen order, cumulative over the run, with
the count of polls and the summed wall and CPU time, so labels carry no
iteration counter and the record does not grow after the first pass. The
program writes it as `stats.toml` (`rhWriteStats`, `rh_io`) with the work
counters, at the end of run mode and ray mode: always for a keyword file
run, for a TOML run when `[output] stats = true`. `time.out`, `PRINT_CPU`
(a no-op that warns when TRUE) and `getCPU` are gone, and `librh.a` opens
no file. The finer probes (`[profile] probes`) are not built. The stop file
is `[run] stop_file`, off by default (a keyword file run polls `STOP_RH`);
in run mode SIGINT, SIGTERM and SIGUSR1 stop the run at the end of the next
iteration, with no checkpoint (phase 6), and a second signal kills it.

### 3.10 Solar-specific assumptions

Asked for by the user on 2026-11-24: whatever is specific to solar
conditions moves out of the library into run-time input, where that is
cheap. A survey of `9885adb` (spot-checked) found no solar constants in the
code: no R☉, no log g = 4.44, no T_eff; gravity and radius come from the
atmosphere file and abundances from the abundance file. What is solar, or
solar-type, is the following.

**Cheap to make run-time input (proposed).**

| # | What | Where | Proposal |
|---|---|---|---|
| A1 | The 1-D reader floors the gas pressure at 1.908 × the electron pressure when it derives n_H from column mass; the number is close to Pg/Pe of fully ionized H and He at solar He/H [inferred] | `rhf1d/multiatmos.c:56,230` | compute it from the abundances |
| A2 | `METALLICITY` scales every element except H, so helium too | `abundance.c:175` | helium as its own parameter, not scaled with the metals (changes results for runs that set `METALLICITY`) |
| A3 | No per-element override: changing one element needs a new abundance file | `abundance.c` | abundances become model data: a base table plus per-element overrides in the configuration (`[abundances] Fe = 7.30`) |
| A4 | The logarithmic scale is recognized from an H entry of exactly 12.00 | `abundance.c:123` | an explicit scale in the configuration |
| A5 | Helium as a collision partner does not follow its own ionization: van der Waals broadening scales the He perturbers with the neutral hydrogen density (A_He · n_HI), and the CO collision rates take all helium as neutral | `broad.c:100-146`, `kurucz.c:791,1139`, `cocollisions.c:96-101` | the neutral He density; logged as N-69, a fix on `modernize` |
| A6 | The default abundance file is solar (Grevesse & Anders 1991, Asplund 2005 C and O) | `Atoms/abundance.input` | data only: offer alternatives |

**Validity limits of built-in data (reported, not configurable).** Kurucz
partition functions cover 1 000–100 000 K and at most stage VI, and are held
at the ends without a warning; molecular equilibrium fits cover
1 000–9 000 K (CO to 12 000 K, H₂O to 6 000 K) and are extrapolated with a
warning (N-53); OH and CH bound-free cover 2 000–9 000 K and 2.1–15 eV;
H₂⁻ free-free θ = 0.5–3.6, H₂⁺ 2 500–12 000 K, H⁻ free-free held below
1 400 K; H₂ Rayleigh scattering stops below 121.6 nm; the linear Stark
broadening of hydrogen is approximate for hot stars; helium bound-free and
free-free opacity need a He model atom, and He⁻ free-free does not exist
(F-8). **Decided:** a run says so only when it uses data outside its range
(C13), with the number of points, as the N-53 warnings already do; the
partition functions, held at the ends without a warning today, get one.

**Structural, not in this track.** The composition is assumed
hydrogen-dominated: abundances are relative to H and n_H is the density
variable; H must be the first atom and H₂ the first molecule; helium is
found by its position in the element table; the van der Waals perturbers
are H and He only; 1-D hydrostatic equilibrium counts electrons only from
metals with model atoms.

**When.** *Decided 2026-11-30:* all of them are work on `modernize`, not
on the library track, which stays a conversion of the code with results
unchanged: A1 is N-70, A2 N-71, A3 F-13, A4 F-14, A5 N-69. Phase 4 only
moves the abundances into the model part. The partition-function warning
goes on `modernize` too.

### 3.11 Output files: self-describing and versioned

**Why** (user, 2026-12-08). The outputs are XDR streams whose layout is
implicit: a reader must know the run's dimensions from other files
(`rhanalyze` sizes the `brs.out` table from `atmos.out` and `geometry.out`),
and a file says nothing about what it was computed from. Each fix of that
so far has been local and has changed a format: the format ints of
`brs.out` (M-1), its layout record (B-111). A reused or restarted file
that was computed on another wavelength grid or atmosphere of the same
size is accepted silently (B-113). Readers break on every such change
(the IDL readers were retired with `idl/` in Q-102; `rhanalyze` needs work anyway).

**How (proposed, decided in phase 6).**
- **One container format** for every file `rh` writes or reads back:
  outputs (spectrum, J, populations, rates, opacities, atmosphere and
  geometry, the background index), the file flavour of the stores (§3.7)
  and checkpoints (§3.8).
  *Decided 2026-12-10 (user):* HDF5 for the self-describing output files and
  the checkpoints (§3.8, §3.11). The build finds HDF5 through the environment
  (the sundogs have no system HDF5; the micromamba environment has it); the
  build details (how it is found, whether it is optional, the minimum
  version, XDR as an export) are to settle in phase 6.
  *Decided 2026-12-11 (user), for the Q-94 proposal:*
  - HDF5 is a **required** dependency of `rh_io` (not of the core library).
    TOML runs write HDF5 only; keyword-file runs keep today's XDR files
    until keyword files are retired, and XDR goes with them. No build
    without HDF5, so no third output mode.
  - The files are **netCDF-4 compatible**: written with the HDF5 C API to
    the netCDF-4 data model (named dimensions as dimension scales, a
    `units` attribute on every array), and a test opens every file through
    a netCDF reader (h5netcdf/xarray). The writer sets
    `track_times = false` and fixed library-version bounds: measured
    2026-12-11 (h5py 3.16, HDF5 2.2), the same data written twice gives
    different bytes with the default timestamps and identical bytes
    without.
  - **Three files** by reader: a *result* file (spectrum, flux, rays, the
    grids needed to use them, provenance), a *state* file (populations,
    J, rates, PRD ρ, n_e, the LTE populations of passive atoms and
    molecules: what a restart or reuse reads, with the provenance hashes
    it compares), and an opt-in *diagnostics* file (opacities, background,
    collision rates, damping, atom echoes). Arrays may take a leading
    `column` dimension, chunked by column, for the many-column driver
    (Q-89).
  - **Scratch files are not HDF5.** The file flavour of the stores (§3.7:
    background, PRD weights, intensities) is a cache that worker threads
    write concurrently and nobody reads after the run: raw records
    addressed by number (`pwrite`/`pread` at computed offsets, no lock),
    with a header (magic, format version, byte order, record size and
    count, the provenance hash of what the records were computed from),
    records aligned (4 KiB or the file system block), offsets fixed by
    the record's key instead of the order the workers finish wherever the
    record counts are known in advance (then the bytes are deterministic
    and the `brs.out` index goes), and a configurable directory (default
    `$TMPDIR` if set, else the output directory; on a supercomputer,
    node-local storage). Measured 2026-12-11 on the NFS scratch: 256
    records of 1 MiB written at fixed offsets by 1 or 8 threads give the
    bytes of an in-order write; throughput 250-400 MiB/s either way
    (bandwidth-bound). MPI-IO, parallel HDF5, ADIOS2 and SIONlib solve
    many processes writing one shared file on a parallel file system,
    not threads of one process: not needed unless RH gets an MPI
    decomposition (then one scratch file per rank).
  *Settled 2026-12-11 (user, after the builder check of the Q-94 proposal,
  `claude/RH/evidence/q94/`):* restarts of TOML runs read one state file
  (`restart.state_file`); J, J20, Jgas and background reuse refuse a
  different wavelength grid or atmosphere, populations and rates need equal
  dimensions and levels and only warn when the atmosphere differs (seeding
  from a similar atmosphere is legitimate). Ray outputs (ray mode and
  `[[output.rays]]`) go to a fourth file, `rays.h5`, so `result.h5` is
  complete before any ray runs. No converter of old XDR outputs for now.
  Scratch files are not deleted after a run (ray mode and restarts read
  them) and `storage.dir` defaults to `output.dir`. Steps: Q-97 (harness
  compares values), Q-98 (scratch files), Q-99 and Q-100 (HDF5 writers and
  restart readers, merged together), Q-101 (`rhanalyze`).
- **Self-describing:** each file names its format and schema version and
  the writer (RH version, commit), and carries the dimensions and layout a
  reader needs, so no file is read through another.
- **Provenance:** each file records what it was computed from: a hash of
  the configuration, the wavelength grid, the atmosphere arrays and the
  atomic and molecular models it depends on. A reuse or restart compares
  them and refuses a mismatch with a message naming what differs (B-113 in
  general, and the checks of B-111 as a special case). *Added 2026-12-10
  (user):* the aim is that the provenance covers everything the result
  depends on, so that equal provenance means an equal result. It therefore
  also records:
  - the **build**: compiler and version, flags and build type, set at
    configure time (the commit does not fix the bits: gcc and icx, or two
    optimisation levels, differ in the last places);
  - the **run settings** outside the configuration: the thread count and
    the scheduling of the parallel loops, and any environment variable the
    code reads;
  - the **platform** where it changes results: the C library and its
    version (libm functions differ between versions and are chosen per CPU
    at load time) and the CPU model.

  The guarantee is stated with its limit: equal provenance means an equal
  result within the regression tolerance. Measured 2026-12-10 (1-D and 2-D
  examples, three runs each at 1 and 8 threads): at a fixed thread count the
  results (`spectrum.out`, `J.dat`, populations) are bit-identical from run
  to run (hybrid PRD, `PRD_ANGLE_APPROX`, with velocities is the exception: at
  4 and 8 threads its populations differ from run to run by up to 8e-14,
  B-125), since the per-thread sums go to slots fixed by the wavelength
  index (`nspect % Nthreads`), not by which worker ran; they differ between
  thread counts (the 1e-9 level the harness allows), and the file store's
  `background.dat` differs from run to run in its bytes (same size; the
  records are written in the order the workers finish). So the thread
  count is part of the provenance, and a store file is compared through its
  index, not by bytes. The harness checks the claim: two runs with equal
  provenance must compare equal, which also catches non-determinism (an
  uninitialised read, a race), within the tolerance: bit-identity at a
  fixed thread count is what today's code happens to give in the cases
  measured (not for hybrid PRD with velocities at more than one thread, B-125;
  hydrostatic and 3-D cases not measured), not a requirement. A future
  dynamic schedule or worker pool may add in any order (user, 2026-12-10);
  bit-identical runs then need one thread.
  The same comparison decides when the regression harness may reuse a base
  run instead of repeating it (Q-82: a rule on changed paths until then):
  the base program reads and hashes its inputs only, and a match with the
  stored provenance allows the reuse.
- **Versioned schema:** readers refuse an unknown major version and accept
  additions; a change of a file is a schema change, documented in one place
  (a `docs/` page listing every file, its fields and units).
- **Readers:** `rhanalyze` is reworked against the schema (Q-101:
  `rhanalyze.rhout` reads the HDF5 files into the objects it builds from the
  XDR files, `format='auto'` choosing by the presence of `result.h5`; the XDR
  readers stay while keyword runs exist, see `docs/OUTPUT.md`); the IDL readers
  are retired, not ported (Q-102 ported the input generators and two utilities to
  `rhanalyze` and deleted `idl/`). The regression harness compares values through
  the reader (exactly, or at a tolerance), not bytes, once the formats
  change.
- **Byte identity:** phase 5 keeps today's XDR files byte for byte; the
  switch is one breaking change in phase 6 (§7), checked by reading the new
  files and comparing the values with the old ones on every regression case.

*As built (Q-99, Q-100):* a TOML run writes `result.h5`, `state.h5`, `diagnostics.h5` and `rays.h5`
(docs/OUTPUT.md) and, since Q-100, no XDR file; a keyword run is unchanged, byte for byte. Where this section's
proposal departs: the restart reads **one file**, `restart.state_file`, the `state.h5` of the earlier run (J, J20, Jgas,
the populations and PRD rates of atoms and molecules, and the NON_ICE concentrations from `/molecules`), not one file
per quantity; the per-quantity keys (`restart.j_file`, `restart.jgas_file`, `populations_file`, `radrate_file`) are
removed. The provenance that a restart compares is the hash of the wavelength grid and of the atmosphere as read
(`/provenance@grid_sha256`, `@atmosphere_sha256`), not a hash of the configuration or the models: J, J20 and Jgas need
both to match (an error), populations, rates and concentrations need matching dimensions and level structure and
only warn about another atmosphere, since they are starting values. The reader opens, reads and closes the file
before the run writes any output, so `state_file` may be the file the run rewrites. Not done (it stays with the keyword
path, which has no provenance to compare): B-70, B-113 and B-115 for keyword runs, the reuse check of a background
(`brs.out` has no hash), and a check of the configuration or of the atomic data hash on a restart.

---

## 4. The API in outline

**Proposed**, to be refined in phase 6. All objects are opaque; every call
that can fail returns `rh_status` and fills a caller-owned `rh_error`.

```c
typedef enum { RH_OK = 0, RH_E_INPUT, RH_E_DATA, RH_E_NUMERIC, RH_E_TRIAL,
               RH_E_NOMEM, RH_E_STOPPED, RH_E_STATE, RH_E_INTERNAL } rh_status;
typedef struct { rh_status code; char where[64]; char message[960]; } rh_error;

/* Options: the keyword schema of readInput, without the file */
rh_status rh_options_create(rh_options **opt, rh_error *err);
rh_status rh_options_set(rh_options *opt, const char *key, const char *value,
                         rh_error *err);

/* The loader (Q-146, built): how the readers get their bytes. The core opens no file */
typedef int  (*rh_load_fn)(void *user, const char *name, const void **data, size_t *size);
typedef void (*rh_release_fn)(void *user, const void *data, size_t size);
rh_status rh_env_set_loader(rh_env *e, rh_load_fn load, rh_release_fn release, void *user);

/* Shared, immutable, reference-counted */
rh_status rh_tables_create(const rh_tables_desc *d, rh_tables **t, rh_error *err);
rh_status rh_model_create(const rh_options *opt, const rh_tables *t,
                          const rh_model_desc *d, rh_model **m, rh_error *err);

/* Input */
rh_status rh_atmos_create(const rh_atmos_desc *d, rh_atmos **a, rh_error *err);

/* Runtime */
rh_status rh_env_create(const rh_env_desc *d, rh_env **e, rh_error *err);

/* Solving */
rh_status rh_solver_create(const rh_model *m, rh_env *e, rh_solver **s,
                           rh_error *err);
rh_status rh_solver_set_atmos(rh_solver *s, const rh_atmos *a, unsigned flags,
                              rh_error *err);
rh_status rh_solver_init(rh_solver *s, const rh_init *init, rh_error *err);
rh_status rh_solver_solve(rh_solver *s, const rh_solve_params *p,
                          rh_solve_info *info, rh_error *err);
rh_status rh_solver_synthesize(rh_solver *s, const rh_synth_request *r,
                               rh_spectrum *out, rh_error *err);

/* Results: read-only views, valid until the next call that changes s */
rh_status rh_solver_view(const rh_solver *s, rh_quantity q, int index,
                         rh_array *view);

/* Room for derivatives */
rh_status rh_solver_get_state(rh_solver *s, rh_array *x);
rh_status rh_solver_apply_G(rh_solver *s, const double *x, double *gx,
                            rh_error *err);

/* Checkpoints: bytes through client callbacks, no files */
rh_status rh_solver_save(const rh_solver *s, rh_checkpoint_level level,
                         rh_write_fn write, void *user, rh_error *err);
rh_status rh_solver_restore(rh_solver *s, rh_read_fn read, void *user,
                            rh_error *err);

void rh_solver_destroy(rh_solver *s);   /* and the matching destroy calls */
```

- **The loader (Q-146, built).** `rh_tables_create_from_files` and `rh_model_create` read
  no file: every name the options give (the six `data.*` tables, abundances, atom and molecule
  files and the line lists a molecule file names, wavelength table, opacity fudge, Kurucz lists)
  is asked for from the loader of the env, by the name as the library resolves it (the string of
  the options, relative to the client's working directory; `data.dir` for the tables), and the
  bytes are parsed from memory, then released (`rh_release_fn`; they need no NUL). A loader returns
  0 or an `errno` value; a name it does not have is a missing file (rule R: recorded as absent,
  the error where it is first needed, the old message). An env without a loader, or no env, is
  `RH_E_STATE` ("no loader"). The loader that reads files is outside `librh.so`: `rh_file_load` and
  `rh_file_release` of `<rh/fileloader.h>` (`src/io/fileloader.c`, the static library
  `librh_fileloader`), which the programs and the C tests use; the Python package installs its own
  (`rh.Env(loader=f)`, `docs/PYTHON.md`). So a client can serve the model data from memory, an
  archive or a database, and the formats stay parsed in the core (C2). The TOML of the
  options is already in memory (`rh_options_load_toml`); the functions of `tomlc17` and of
  `readtoml.c` that open a file are compiled out of `librh.so` (`TOML_NO_FILE`, `RH_NO_FILES`).
  `librh.so` links no libtirpc (Q-147): the three binary inputs (the Kurucz partition functions, the
  wavelength table, NON_ICE) are decoded by an own XDR decoder (`src/io/xdrdecode.c`: big-endian
  4-byte integers and 8-byte doubles, the counted string of the IDL writer), checked against
  libtirpc on the shipped files by `test_xdrdecode`. The programs and `rh-convert` still link it,
  for their writers and the legacy readers.
- The descriptors (`rh_atmos_desc`, `rh_model_desc`, `rh_atom_data`, ...)
  are plain structs of sizes and pointers to arrays; the library copies what
  it keeps. The I/O library fills them from files.
- Python: a thin binding over this API (`ctypes` and numpy, Q-90, `docs/PYTHON.md`),
  with classes `Tables`, `Model`, `Atmosphere`, `Solver`; results are copies
  (a view into the library is valid only until the next call on the solver).
- A convenience call for inversions may come later: solve a batch of
  columns on the env's threads, one solver per thread.
- The client's math library can end up inside `librh.so`. The library
  takes `pow`, `exp`, `sin`, ... from libm through the dynamic linker, and
  an executable comes first in the symbol lookup: a C client built with icx
  links Intel's libimf statically and exports `pow`, `sin` and `cos`, so
  `librh.so`'s calls bind to Intel's versions in that process (measured with
  `LD_DEBUG=bindings`, Q-90). Results then differ from a gcc-built client or
  Python at the 1e-13 level (relative; 4e-13 in the FAL-C Ca II test). Not a
  library error, but bit-for-bit comparisons across clients need the same
  libm; the `py_api` test allows `--rtol 1e-10` under icx for this reason.

---

## 5. From today's code to the design

**Where the globals and statics go**

| Today | Goes to |
|---|---|
| `input` (keywords) | `rh_options` inside the model; the fields changed during a run become solver state or request fields |
| `commandline` | the stand-alone program |
| `atmos`: atoms, molecules, elements, Kurucz lines, abundances | `rh_model` |
| `atmos`: T, n_e, v_turb, n_H, B | `rh_atmos`, copied into the solver (n_e iterated there) |
| `atmos`: background flags and records, cos γ, nH⁻, file descriptors | solver (derived data, in memory) |
| `spectrum`: λ, active sets | `rh_model` |
| `spectrum`: J, J20, Jgas, I, Stokes, file descriptors | solver |
| `geometry` | the solver's geometry object, built by the geometry's `setup` |
| `stats`, work counters, CPU timers | solver statistics, returned in `rh_solve_info` and `rh_solver_stats` (Q-131); the program writes `stats.toml` (Q-79) |
| `messageStr` | error records and stack buffers |
| `topology` | the geometry operations table |
| statics: tables loaded once (Gaunt, H⁻, OH/CH, Wigner, PRD trig tables) | `rh_tables` or constant data, with thread-safe initialization |
| statics: per-run state (solver layout, background scattering, negative-τ record, opacity pool, Kurucz tables, exit flags) | solver |
| statics: I/O (background memory map, XDR streams) | gone (memory) or the I/O library |
| statics: diagnostics | solver statistics |

**What happens to each part of the code**

| Part | Fate |
|---|---|
| Voigt, GTH, Anderson, GMRES, MPE, interpolation, special functions | kept as they are (already pure functions) |
| Formal-solution kernels (piecewise, Bézier, Feautrier, short and long characteristics, stencils) | kept; they take the geometry object and a workspace instead of globals |
| Opacity sources, chemistry, n_e, LTE, collisions, profiles, Zeeman, PRD integrals | physics kept; inputs from model and solver; tables from `rh_tables`; collision data from memory instead of the open atom file |
| `opacity.c`, `fillgamma.c`, `statequil.c` | logic kept; per-worker accumulators instead of `rhth[]` in the atoms |
| `solver.c`, `anderson.c`, `newton.c`, `iterate.c` (NG) | kept; state from the solver object |
| The four `Formal()` | replaced by one driver and four sets of geometry operations |
| `readinput.c`, `readvalue.c` | schema and checks to the core options; file reading to the I/O library |
| Atom, molecule, line-list, B-field and atmosphere readers; all `write*` and restart readers | the I/O library |
| `error.c`, `parallel.c`, `getcpu.c`, `work.c` | rewritten as the runtime (errors, log, pool, statistics) |
| `fpehandler.c`, `stopreq.c` | the stand-alone program |
| `background.c` | split: per-atmosphere stage in the solver; no freeing of model data |

---

## 6. Branch, layout and migration plan

### 6.1 Working on the branch `chrysalis`

**Decided (user, 2026-11-24)**, with the workflow **proposed**:

- All library-track pull requests target `chrysalis`, created on
  2026-11-24 from `modernize` at `d61cf08`. `modernize` carries on with
  fixes and features.
- **Syncing.** `modernize` is merged into `chrysalis` through a pull
  request (branch `sync/modernize-<date>`) whenever it has something the
  library work needs, and at least every few weeks, so that the final merge
  stays manageable. It is reviewed and merged like any code pull request.
- **CI.** Pull requests are already checked against their own base,
  whatever it is (Q-23). Pushes are checked only on `modernize`; the first
  `chrysalis` pull request adds `chrysalis` to the push trigger.
- **Issues and the log.** Each phase gets its log row on `modernize`, as
  usual (a docs PR, then `make_issues.py`). GitHub closes an issue by
  keyword only when the pull request merges into the default branch, so the
  issue of a `chrysalis` pull request is closed by hand with a comment that
  names the pull request; `make_log_page.py` learns to fill in
  "fixed (#n)" from merged `chrysalis` pull requests that say "Closes #N"
  (a docs-tooling change when the first one merges).
  *Decided 2026-11-29:* this holds for the rows of the library work itself.
  A problem that `modernize` still has (a bug, or an older row such as
  Q-4 or Q-7) is not closed when `chrysalis` fixes it: the pull request
  says "Fixed on chrysalis: #N" (no closing keyword), the issue gets the
  label `fixed-on-chrysalis` and stays open, its status cell reads "open
  (fixed on chrysalis: #n)", and it counts as open. The pull request that
  merges `chrysalis` into `modernize` lists every issue with that label as
  "Closes #N"; a fix backported to `modernize` closes its issue as usual.
- **Change notes** (`docs/changes/<ID>.md`) collect on `chrysalis` and
  reach the changelog when `chrysalis` merges back.
- **The end.** `chrysalis` merges into `modernize` once the library runs
  every configuration with the results of `modernize` (S1) and the other
  requirements pass. If `modernize` has stopped moving by then, `chrysalis`
  simply becomes the main line.
  *Revised 2026-12-10 (user):* an intermediate merge at the end of phase 5,
  once Q-80 is in: `modernize` is first merged into `chrysalis` (a sync
  pull request), then `chrysalis` into `modernize` through a pull request
  that lists every `fixed-on-chrysalis` issue as "Closes #N"; its change
  notes then reach the changelog with the next log sync. The library work
  of phase 6 continues on `chrysalis` (it will still change the code
  invasively), with the syncing above in both directions; the end remains
  as described. *Done 2026-12-11:* sync #847, merge-back #869 (22
  `fixed-on-chrysalis` issues closed). *The end, 2026-12-18:* after
  phase 6 and the pre-merge items of the requirements audit (Q-128 to
  Q-132), sync #1088 and merge-back #1093 (13 `fixed-on-chrysalis` issues
  closed); `chrysalis` retired, and the work continues on `modernize`.
- This document stays on `modernize`, where the design is reviewed; changes
  to it are docs pull requests there.

### 6.2 Phase 0: source layout

*Done 2026-11-24 (#577–#579).*

**Proposed.** The first thing on `chrysalis`, before any code changes: a
pure move (`git mv`, CMake paths, the paths in the unit tests), checked by
`--exact`. Every later phase then works in the final layout. Merges from
`modernize` follow the renames (git's rename detection); conflicts are
expected mainly in `CMakeLists.txt`. Before the move, a separate pull
request retires `solve1d`, `solve2d`, `formal2d` and `formal3d`.

```
src/
  include/     shared internal headers: rh.h, atom.h, atmos.h, spectrum.h,
               inputs.h, constant.h, error.h, statistics.h, background.h, xdr.h
  runtime/     errors, threads, timers and work counters, matrix allocation,
               FP traps and the stop request (until they move to the program)
  numerics/    Anderson, Newton–GMRES, MPE, Ng, GTH, LU, interpolation,
               special functions, quadrature, sorting
  physics/     background opacity sources, chemistry, n_e, LTE, collisions,
               fixed rates, profiles, Voigt, Zeeman, broadening, PRD integrals
  transfer/    opacity per wavelength, Bézier and Stokes kernels, the
               negative-τ detector, background scattering; the driver of phase 1
  nlte/        iteration, the map G and the outer solvers, rate equations and
               Γ accumulation, initial solution, the G checks
  model/       wavelength grid and active sets (the model builder of phase 4)
  io/          configuration and atom/molecule readers, B field, scratch-file
               I/O (the XDR writers are in `convert/`, Q-123)
  geometry/
    plane1d/   today's rhf1d/ (the main programs went to `src/program/` in Q-73)
    cart2d/    rhsc2d/
    cart3d/    rhsc3d/
    sphere/    rhsphere/ (retired in phase 1, Q-43)
tools/, tests/, docs/, python/             unchanged (idl/ deleted, Q-102)
Atoms/, Molecules/, Atmos/             unchanged until runs are self-contained
```

As built (#579, 2026-11-24): the example runs moved from `<program>/run/` to
`examples/<program>/`, and the programs still build into `build/<program>/`.

| Directory | Files today (92 `.c` in the root) |
|---|---|
| `runtime/` (7) | error, parallel, getcpu, work, matrix, fpehandler, stopreq; parallel.h |
| `numerics/` (16) | anderson, newton, mpe, accelerate, maxchange, gth, ludcmp, linear, pchip, hunt, cubeconvol, expint, gammafunc, gaussleg, order, w3; anderson.h, newton.h, mpe.h, accelerate.h, simd.h |
| `physics/` (29) | background, hydrogen, metal, kurucz, rayleigh, thomson, ohchbf, chemequil, solvene, nemetals, ltepops, collision, cocollisions, fixedrate, profile, voigt, zeeman, molzeeman, paschen, broad, barklem, planck, wigner, giigen, scatter, prdfold, prdh, prdrho, vacuumtoair; prdfold.h, prdh.h, atomweights.h |
| `transfer/` (6) | opacity, bezier_aux, stokesgrid, stokesopac, negtau, bgscatter; bezier.h, stokesgrid.h, negtau.h, bgscatter.h |
| `nlte/` (8) | iterate, solver, statequil, fillgamma, initial_xdr, initscatter, redistribute, gchecks; solver.h |
| `model/` (3) | sortlambda, getlambda, duplicate |
| `io/` (23) | readinput, readvalue, parse, options, getline, abundance, readatom, readmolecule, readb_xdr, readj, pops_xdr, radrate_xdr, brs_xdr, backgropac_xdr, writeatmos_xdr, writeatom_xdr, writecoll_xdr, writedamp_xdr, writeinput_xdr, writemetal_xdr, writemolec_xdr, writeopac_xdr, writespect_xdr |

Files that mix concerns go where most of their code belongs and are split in
later phases: `readatom.c` reads atom files and builds model data (split in
phase 4), `initial_xdr.c` sets up the initial solution and reads old
populations and J (split in phase 5), `background.c` is the per-atmosphere
background stage and frees model data (phase 4). `librh.a` stays one
library until phase 5 separates `librh_io`.

### 6.3 Phases

**Proposed.** Seven phases. Each pull request keeps results unchanged
(`run_tests.py --exact` against its base, full `ctest`, icx) unless it says
otherwise and carries `changes-results`.

```mermaid
flowchart TB
  P0["0 Source layout\n(retire solve1d & co. first)"] --> P1["1 One transfer driver\n(Q-5; unblocks N-68)"]
  P1 --> P2["2 Gather state\nglobals + statics into one struct"]
  P2 --> P3["3 Pass it explicitly, return status, stop path\n(Q-4, Q-7, T-1, B-14, B-41)"]
  P3 --> P4["4 Split lifetimes, free everything\n(Q-8, B-71)"]
  P4 --> P5["5 The stand-alone program and its files\nlibrh_io, TOML, one rh, self-contained runs, timing"]
  P5 --> P6["6 API and clients\nthread pool, Python, inversion driver, checkpoints"]
```

0. **Source layout** (§6.2), after retiring `solve1d`, `solve2d`,
   `formal2d` and `formal3d`.
1. **One transfer driver.** Move the per-wavelength driver into the
   library; each program installs its geometry operations. Globals stay for
   now. Settles the riskiest interface first, removes two of the three
   copies of the driver (about 600 lines), and opens the way for N-68.
   In three steps: retire the 2-D Eddington branch (Q-41); one driver for
   1-D, 2-D and 3-D, with `rhsphere` behind an override (Q-42); then
   `rhsphere` is retired (Q-43, §3.4: it does not join cleanly).
   *Done 2026-11-25 (#584, #585, #588).*
2. **Gather state.** Put the eight globals and the per-run statics into one
   struct with one global instance; references are rewritten mechanically
   (`atmos.T` becomes `rh->atmos.T` with `rh` the global instance). Nothing
   else changes, so `--exact` checks the rewrite.
   *Agreed 2026-11-25 (survey: `claude/RH/evidence/lib-phase2-survey`):*
   the struct is `RHState` (`src/include/state.h`), reached through
   `RHState *const rh`; each program defines the instance with a static
   initializer, and `geometry` is a pointer, since its type differs per
   geometry. Two pull requests: the seven globals, rewritten by a script
   (Q-45), then the 36 per-run statics by hand, one part of the struct per
   module (Q-46). `messageStr` waits for phase 3, the 27 tables loaded once
   for phase 4, the 13 scratch buffers for phase 3 and the 5 file handles
   for phase 5.
   *Done 2026-11-25 (#594, #595). As built: the module parts' types were
   declared by hand and the uses of the statics rewritten by a script, as
   for the globals; the opacity buffer pool moved with them (37 variables).*
3. **Pass it explicitly, return status, stop path.** Module by module,
   leaves first: the struct pointer becomes the first parameter, and
   functions that can fail return `rh_status` instead of calling
   `Error(ERROR_LEVEL_*)`. Both touch the same signatures, so they go
   together. At the end the global instance is gone and no code path exits;
   the stop callback is polled between wavelength blocks (C11). Most of the
   ~600 fatal call sites are input checks in `readinput.c`, `readatom.c` and
   `readmolecule.c`, where returning is natural.
   *Agreed 2026-11-26 (survey and proposal: `claude/RH/evidence/lib-phase3-survey`):*
   446 functions need `rh` and 275 can fail, at 390 fatal sites. Five
   steps, each with results unchanged: messages with format arguments,
   `messageStr` removed (Q-48); `rh` the first parameter of the 446
   functions in one generated sweep, and the global removed (Q-49); the
   statics left (Q-50); errors that return, by hand, module by module
   from the leaves, with a macro that exits as today in callers not yet
   converted (Q-51, and a row per later module group); the stop path
   (Q-52). So the parameter and the status returns are no longer done
   together (below). A function that can fail and computes a value
   returns it through an out-parameter. The fatal sites are classified
   first, and broken invariants become `RH_ASSERT` instead of statuses
   (§3.6). Internal functions keep internal names; `rh_` is for the API
   of phase 6. `ERROR_LEVEL_1` stays fatal; Q-16 follows phase 3.
   *Q-48 and Q-49 done 2026-11-26 (#605, #609). As built: 451 functions
   take `rh` (364 of the library, 87 of the geometry code); the programs,
   tools and unit tests are clients and keep their own instance. The
   level of `Error` stays until Q-51, as a marker of the sites written
   to continue (Q-16).*
   *Q-50 done 2026-11-27 (#622). Q-51 done 2026-11-27 (#623, #624): the
   389 fatal sites classified (59 input, 217 data, 14 numeric, 5 trial,
   13 out of memory, 77 invariants for `RH_ASSERT`, 4 that belong to the
   programs), the mechanism, and the runtime and numerics converted. As
   built: the bridge for callers not yet converted is a function,
   `ExitOnError`, not a macro; every function that returns a status is
   `RH_NODISCARD`. The call graph of the functions that can fail has a
   cycle (geometry, io, nlte, physics, transfer), so the order of the
   later modules is free. Allocation failures (decided 2026-11-27, Q-53):
   `RH_E_NOMEM` everywhere comes with phase 4; until then the large setup
   arrays return it as their modules convert, and the other allocations
   abort with a message.*
   *Q-53 done 2026-11-27 (#637): 492 allocation calls through checked
   helpers that abort with the routine, the size and the expression.*
   *Q-54 done 2026-11-27 (#642): the 85 fatal sites of the physics, 4
   gone with dead code (`Paschen` and `tqli`, `MolLande_eff`, a check in
   `Stark` that could not fail), 26 `RH_ASSERT` and 61 returning a
   status. As built: four checks moved to where the data enters (the
   factorial range to `w3js`/`w6js`, dJ to the Zeeman setup, the H and He
   ground levels to `RayleighCheck`), with an assertion left in the leaf;
   `RH_TRY_GOTO` and a cleanup label where a function holds several
   resources; the large PRD arrays through `allocMatrixDouble` and
   `allocMatrixInt`, which return `RH_E_NOMEM`.*
   *Q-55 to Q-60 done 2026-11-28/29 (#648, #655, #660, #663, #669, #680):
   the other 293 fatal sites (transfer, nlte and model; the io
   configuration, readers and XDR files; the geometry code; the programs):
   11 gone with dead code, 44 `RH_ASSERT`, 233 returning a status, and the
   program behaviour (`-help`, `-showkeywords`, the gcheck options, the
   fatal message itself) moved to the programs. `librh.a` calls no `exit`;
   a ctest test checks it with `nm`, with `abort` as a positive control.
   As built: the code that exits lives in `src/program/` and is compiled
   into each program, not a library of its own (one `rh` program is
   coming in phase 5); the threaded formal solution and the geometry
   operations return a status (a worker records it, `solveSpectrum`
   returns it); a failure of G in a trial still ends the solve, and
   `RH_E_TRIAL` outside a trial is fatal, so a solver that later rejects
   points on a status must do so only inside a trial. The bugs found on
   the way are B-87 to B-96. Q-61 (#683), not in the plan: GNU-style
   options through `getopt_long`, usage errors exit with 64.*
   *Q-52 done 2026-11-29 (#686): the stop hook. As built: the poll is told
   where it is called (an iteration boundary, between G evaluations, in a
   sweep) and answers run, stop at the boundary, or stop now; only a stop
   now ends a sweep, and only in the solver's own iterations (not the PRD
   sub-iterations of NG, the final formal solutions, `initScatter` or
   gcheck, nor NG with `HYDROSTATIC`). A stop is recorded like an error
   (`RH_E_STOPPED`; an error replaces it, it never replaces an error); the
   solver steps back to its last completed iterate; what a stop leaves
   mid-sweep (the background with `SOLVE_NE = ITERATION`, rates, Jgas, the
   background-scattering state) is documented in `rh.h`. The programs'
   `STOP_RH` check lives in `src/program/` and answers only at
   boundaries, so the programs behave as before.*
   *Phase 3 done 2026-11-29.*
4. **Split lifetimes and free everything.** Model, atmosphere and solver
   become separate objects (§3.2): atom data without `Nspace` arrays,
   collision data parsed into memory, `Background()` no longer frees model
   data, grid flags from the options, a complete free path (fixing B-71 on
   the way). The solar-specific values of §3.10 become model input here. New
   test: two solves in one process give the same results as two processes,
   and valgrind/ASan are clean.
   Known to break that test (survey of phase 2): counters never reset
   between runs (G evaluations; `ne_iter` in `computeBackground`, so a
   second run would not solve n_e from scratch; the PRD damping note; the
   exit flags), the opacity pool sized once from the thread count, the
   background-scattering arrays sized once from the number of wavelengths,
   and the solver's arrays, which are never freed. Found in phase 3: a
   second `Iterate` on the same instance writes freed memory, because each
   solver frees `atom->Gamma` (and the Ng structures) without setting the
   pointers to NULL (review of Q-52); and a failed reader leaves
   half-built atoms, molecules and tables on `rh` (Q-55 to Q-59 list them
   in their notes).
   *Agreed 2026-11-30 (survey and proposal:
   `claude/RH/evidence/lib-phase4-survey`):* seven steps, each with results
   unchanged, in this order: the two-solves test first, so that every later
   step is checked by it (Q-62); collision data parsed into memory once
   (Q-63); `Background` no longer frees or re-reads model data, the Kurucz
   lines read once and kept (Q-64); the model independent of the
   atmosphere, with the grid flags as options (Q-65); the per-atmosphere
   arrays out of the atom structs into per-atom solver records (Q-66); a
   solve starts from scratch, warm start only on request (Q-67); the
   internal parts `RHModel`, `RHAtmos` and `RHSolver` with their free paths
   (Q-68). The `rh_` names stay for the API of phase 6. A model outlives its
   solvers by a documented rule (§8, item 5). The survey also found three
   things this list did not have: `rho_prd` carried from one solve to the
   next, `Jgas.dat` read from the working directory, and the Kurucz lines
   read on every `Background`.
   *Phase 4 done 2026-12-03: Q-62 (#703), Q-63 (#704), Q-64 (#707), Q-65
   (#708), Q-66 (#709–#711), Q-67 (#715), Q-68 (#716–#719). As built:
   `RHState` is `{ RHModel model; RHAtmos atmos; RHSolver solver; }` plus
   the error record, the stop hook, the statistics and the command line,
   which belong to none of the three (phases 5 and 6 place them). The
   rays are the model's, built once from the options (`initRays`); each
   geometry splits into the atmosphere's `Grid` and the solver's
   `Geometry`; the opacity buffers of the active sets are the solver's.
   No `RHTables`: the static tables stay process-wide, made once (their
   reference counting is phase 6). The split is of the layout, not of the
   program flow (decided 2026-12-02): the stand-alone programs still read
   the atmosphere before they build the model, so the model builders make
   the solver's records for that first atmosphere, and the atmosphere is
   still written in place (n_e, n_Htot, the 1-D depth scales); copying
   the atmosphere into the solver and rebuilding a solver for another
   atmosphere is the `set_atmos` of phase 6. Until then `freeSolver` must
   be followed by `freeModel`. The solar-specific values of §3.10 went to
   `modernize` instead (decided 2026-11-30). Checked: a second solve
   holds exactly the first one's heap under ASan, LeakSanitizer is clean
   in every program, and the split costs 0.04-0.05 % in instructions
   (`claude/RH/evidence/lib-q68-objects-free`).*
5. **The stand-alone program and its files.** `librh_io` separates from the
   core; background opacity, PRD weights, Jgas and the angle-dependent
   intensities live in memory with the storage policies of §3.7. One `rh`
   program with the geometry from the configuration; the TOML configuration
   with its converter (F-5); every path from the configuration (S4); the
   statistics of §3.9 replace `time.out` and `PRINT_CPU`. Results unchanged;
   the output files stay byte-identical.
   *Agreed 2026-12-02 (survey, proposal and builder check:
   `claude/RH/evidence/lib-phase5-survey`):* ten steps, about twenty pull
   requests, each with results unchanged: a test that compares every file
   a run writes (1 thread) and an `nm` test that the core uses no file
   I/O, with an allow-list that only shrinks (Q-70); the keyword schema as
   an options object in the core, `librh_io` begun with the `keyword.input`
   reader (Q-71); TOML (`tomlc17`), the key mapping first as a docs PR, and
   `rh --convert` (Q-72; the program `rh-convert` since Q-120); one `rh` program, the geometry operations a
   table chosen at run time, modes run, ray and gcheck (Q-73); the data
   readers out of the core, every path from the configuration (Q-74); the
   store interface and the background (Q-75); PRD weights, Imu and Jgas,
   `LIMIT_MEMORY` dropped (Q-76); restarts read by the program (Q-77); the
   writers in `librh_io`, analysis files on request (Q-78); statistics,
   signals and the thread count (Q-79). In phase 5 `librh_io` fills the
   internal structs; the descriptor structs come with the API of phase 6.
   A file moves to `librh_io` only when the core no longer uses it. The
   legacy `keyword.input` front end (until Q-123) converts in memory and keeps today's
   behaviour and files exactly, quirks included; the new defaults apply to
   TOML runs. The background file keeps today's record order
   (byte-identical at 1 thread); the in-memory stores are indexed directly.
   Bugs found by the survey: B-101 to B-106, Q-69 (the keyword reader's
   overflow was already B-89 and B-95).
   *Q-73 done 2026-12-07 (#754, #765, #768, #769).* As built: four pull
   requests (a: the geometry tables chosen at run time; b: one `rh`,
   `rhRunProgram`, modes run and gcheck; c1: ray mode in `rh`, the
   `[ray]` table, `solveray` as a wrapper; c2: the harness and the tests
   run `rh`, the old programs go). `chartflow` and `backgrcontr` were
   removed, not ported (as decided). In `[ray]` the cosines come first
   (`mux`, `muy`, `muz`), the order of `ray.input`. Ray mode has three
   regression cases in `run_tests.py` (`1d/ray_field`, `1d/ray_ascii`,
   `2d/ray_negmux`; 3-D stays out for its cost); the 3-D ray run reads the
   boundary condition as 1-D and 2-D do (B-102, fixed). Malformed `ray.input` files that the
   old programs accepted or looped on are errors now.
   *Q-74 done 2026-12-08 (#773, #774, #775, #780).* As built: the files
   are parsed by `rh_io` and the core builds from what was parsed. (a) the
   six physics tables into `rh->tables`, then the abundance file, the wave
   table, the fudge file and the Kurucz lists into `rh->model.files`; (b)
   the atom and molecule files and the NON_ICE file into plain structures
   (`species.h`); (c) the atmosphere, the magnetic field and the boundary
   radiation, read by the program (`atmosread.c`) with the stream of a 2-D
   or 3-D file kept open in a reader context, and the geometries build
   `rh->atmos` and the grid through two new entries of `GeometryProgram`
   (`build_atmos`, `assign_boundary`). A file that cannot be opened is
   recorded as absent and the core fails where it first needs it (rule R);
   a file that opens and does not parse is an error at read time. Every
   path comes from the configuration (`[data] dir`), and the geometry
   archives have their own file-I/O guards. B-95 (#784) and B-106 (#785)
   are separate pull requests.
   *Q-75 done 2026-12-08 (#787, #788, #789).* As built: the store
   interface and the file store behind it (B-110 fixed on `chrysalis`),
   the memory store with `storage.background.store` (the default for TOML),
   and the file store with `readBRS` and `writeBRS` moved to `rh_io`.
   B-111 (#790) is its own pull request.
   *Q-76 done 2026-12-09 (#794, #795, #796, #797).* As built: (a)
   `LIMIT_MEMORY` is dropped, J and the line profiles are always in memory
   (B-100, B-103 fixed on `chrysalis`); (b) the PRD weights go through a
   block store by location, memory or one file per line (the record store
   of Q-75 did not fit); (c) the Imu through its own store; (d) `Jgas.dat`
   read and written by the program (`rh_io`).
   *Q-77 done 2026-12-09 (#798, #799, #800).* As built: (a) the populations
   of an earlier run are read by the program and hang on the species list
   entry, and the rule "`STARTING_J = OLD_J` starts every active atom from
   `OLD_POPULATIONS`" moved to the legacy front end; (b) J, J20, Imu and
   the radiative rates are read by the program (`rhReadRestart`,
   `rhReadRadrateRestart`), J and J20 adopted without a copy, the Imu also
   into a memory store; (c) the `[restart]` table and `radrate_file` name
   the files, so the restart files need not be the ones the run writes.
   *Q-78 done 2026-12-10 (#816, #817, #818).* As built: (a) the XDR
   writers move to `rh_io`, and `Background(analyze)` reaches `metals.out`
   and `molecules.out` through a callback the program attaches
   (`rhAttachAnalysisWriter`); (b) the geometry writers leave the geometry
   libraries for `rh_io_geom1d/2d/3d`, chosen by `rh_io_geometry`; (c)
   outputs on request and in a directory (`[output] dir`, `metals`,
   `molecules`, `brs`, `jgas_file`, an optional `j_file`; Q-99 turned them into the booleans `j`, `jgas`, `opacity`, `background` and dropped `molecules`, see CONFIG.md `[output]`).
   *Q-79 done 2026-12-10 (#826, #827).* As built, in two parts instead of
   three: (a) the stage timer in memory, aggregated per label, and
   `stats.toml` written by the program on request for TOML runs (always for
   keyword files), `time.out` and `PRINT_CPU` gone (B-119 fixed on
   `chrysalis`); (b) signals, the stop file, the thread count and the
   floating-point traps leave the core, the program owning them. After
   Q-78 and Q-79 the core opens no file: the allow-list of
   `librh_no_files` is empty.
6. **API and clients.** The public `rh.h`; the env thread pool; Python
   bindings; an inversion-style test driver (many columns, one solver per
   thread, shared model) that exercises C3, C4 and I1 to I5; checkpoint and
   restart in `rh` (§3.8, tested by bit-identical continuation);
   self-describing,
   versioned output files with provenance, and `rhanalyze` on them (§3.11).
   *Q-90 done 2026-12-15 (#860).* As built: the Python binding is `ctypes` (`CDLL`, so
   the GIL is released) and numpy on `rh.h`, pure Python in `python/rh/`, no
   compiler; results are copies, Ctrl-C goes through `rh_env_request_stop` with
   the solve on a worker thread, and the tests include a bit-for-bit comparison
   with `api_test dump`. See `docs/PYTHON.md`.

Why this order:

- The layout costs least before anything else is in flight on the branch.
- The geometry interface is the part most likely to need a second try, and
  it is self-contained; doing it early shrinks the code every later phase
  touches.
- Gathering before threading separates a mechanical rename from the
  signature changes, and each is checked by `--exact` on its own.
- Error returns and the explicit context change the same function
  signatures; doing them together touches each function once. (The order
  agreed on 2026-11-11 put Q-7 first; on its own it would need a place for
  error state and would touch every signature twice.) *Revised
  2026-11-26:* the parameter comes first, in one generated sweep, and the
  returns by hand after it. A generated first touch costs little, and a
  parameter added module by module would sit beside the global of the
  same name, which a missed function would silently use.
- Lifetimes can only be split once the state is explicit; files can only
  leave the core once each array has an owner; the API comes last because
  it exposes all of it.

After phase 5 (decided 2026-12-07): rays as the last step of a run,
with ray mode a restart followed by the same step (Q-80); it removes the
coupling of a ray run to the `background.dat` record index and to a re-run
of `SortLambda`. It needs the stores and restarts of Q-75 to Q-77.
*Done 2026-12-10 (#837, #840).* As built: `[[output.rays]]` (also in ray mode); a fresh ray state per direction, fed from the main state in memory (design C), with the converged n_e; full angle-dependent PRD works since Q-152 (the ray lends the main state's quadrature and Imu store); each ray recomputes the background.
Then (decided 2026-12-10): the intermediate merge of `chrysalis` into
`modernize` (§6.1; *done 2026-12-11, #869*), phase 6, and plan step 8
(N-78) after phase 6. Since
Q-80 an in-run ray has the main run's Imu and quadrature in memory, so N-78
can start from in-run rays.

*Agreed 2026-12-10 (user):* phase 6 = Q-85 (a) separate objects and a
read-only model, Q-86 (b) `set_atmos`, Q-87 (c) the public API, Q-88 (d) the
env thread pool, Q-89 (g) the inversion-style driver and Q-90 (f) Python, in the order
Q-85, Q-86, Q-87, Q-91, Q-88, Q-89, Q-90 (user, 2026-12-11), with
Q-91 (re-entrant string functions) after Q-87, before Q-88 (user, 2026-12-11); then Q-93 (h) and
Q-94 (i) as their own rows, Q-94 free to start in parallel. *Progress (2026-12-15):* Q-85 done (#874, #878, #882, #885); Q-94 done
(Q-97 to Q-102, #894 to #936); Q-86 done (#939: `rhSetAtmos`, `rhInit`
cold and warm, `rhSolve`, `rhSynthesize`); Q-87 done (#942,
#945: the entry points in the core, `<rh/rh.h>` with SI descriptors and
in-memory options; #951: `librh.so`); Q-91 done (#946); Q-103 done (#956). Q-88 shrunk to atomic reference counts, an atomic stop flag and owned Jgas buffers; the persistent pool is wishlist item F-20 (user, 2026-12-14). *Q-88 done (#961).* *Q-89 done (#962, #963, #964, #965).* As built: the column mode is a geometry (`run.geometry = "columns"`, user 2026-12-14), not a run mode: part 1 the cube reader, the loop and `columns.h5` (f4 by default, `columns.precision = "double"` for f8); part 2 T solvers of one thread each on one model, static snake/blocks assignment, an optional warm chain (`columns.warm_start`, off by default; configurable chains are wishlist F-21), a shared stop; part 3 the inversion-style API test; part 4 `columns.rerun` with a whitelist of solver keys and resume from `.tmp`. *Q-90 done (#978, #979).* As built: ctypes on `librh.so` (CDLL), results always copies, Ctrl-C only around `solve` (first press stops at the next boundary, second at once, `KeyboardInterrupt` with the info; `init` needed afterwards), `Env(nthreads=0)` by default; a client built with icx brings Intel's libm into the library (§4). *Q-107 done (#980, #981):* `rh --convert --to-state` writes `converted_state.h5` and `converted_result.h5` from a keyword run (checks refuse on a mismatch, `--force` recorded as not vouched for); it moves into `rh-convert` with the legacy front end. *Reader blockers fixed on chrysalis (B-78 to B-81, B-93, B-143: #1000, #1005, #1006, #1010 to #1012).* Q-93 in five layers (design `claude/RH/evidence/q93/`, user 2026-12-15/16): *Done (Q-111 #999, Q-112 #1013, Q-113 #1015, Q-114 #1016, Q-115 #1021, Q-117 #1022; B-145 #1025).* *Q-110 done (#1043).* Q-109: *Q-118 done (#1044), Q-125 done (#1049)*, Q-126 next. Q-116: *Q-119 done (#1047)*, Q-120 next. Q-92 (block-ordered
reductions) dropped (user, 2026-12-10, §3.11). Python via
ctypes; `synthesize` at any mu as the slow ray-state version; out-of-memory
returns `RH_E_NOMEM` for the large allocations and still aborts for the small ones (Q-103, user 2026-12-13/14, scope: the large sites). *Extended by Q-134 (Q-140 to Q-145, 2026-12-20) to every allocation sized by the model; see C5.*

*Phase 6 done; merged into `modernize` on 2026-12-18 (#1093).*

After phase 6, separately: N-67 and N-68 on the shared driver, response
functions, synthesis on other wavelength grids, then plan steps 5 and 6.

New log items: each phase gets a log row (and issue) before its first pull
request, as usual; Q-4, Q-5, Q-7, Q-8, Q-9, Q-16, T-1, T-2, T-3, B-14, B-41,
B-71 and F-5 close along the way.

---

## 7. Breaking changes

Full backward compatibility is not a goal; the proposals below were agreed
on review (user, 2026-11-24).

| Item | Decision | Reason |
|---|---|---|
| Program names | **Decided:** one `rh` program; the geometry is a configuration parameter | one library, one program |
| `keyword.input`, `atoms.input`, `molecules.input`, `ray.input` | **Decided:** one structured configuration file in TOML (F-5), with a converter | structure the flat files cannot show; most keyword conflicts become impossible to write |
| Hard-coded paths (`../../Atoms/...`) | **Decided:** none; every input named in the configuration, relative to the run directory or absolute | self-contained runs |
| `solve1d`, `solve2d`, `formal2d`, `formal3d` | **Decided:** retire (before phase 0) | own `Iterate`, binary stdin protocols |
| `LIMIT_MEMORY` | **Decided:** drop | replaced by storage policies; NG only today |
| `OLD_BACKGROUND`, `BACKGROUND_FILE` | **Decided:** drop from the core; the program may offer saving and loading the background | the background lives in memory |
| `STARTING_J = OLD_J`, `J_FILE`, `OLD_POPULATIONS` | **Decided:** restarts in the program, which reads the files and passes the state to `init`; checkpoints generalize them | restart is a client feature |
| `STOP_RH` | **Decided:** replaced by signals, which stop with a checkpoint (§3.8) | process-level behaviour |
| `PRINT_CPU`, `time.out` | **Decided:** always-on stage statistics, finer probes switched at run time (§3.9) | the current timer is CPU time summed over threads |
| `METALLICITY` | **Decided:** no longer scales helium; helium is its own parameter (§3.10, A2) | a solar mixture assumed |
| `brs.out`, `metals.out`, `molecules.out` | **Decided:** `brs.out` and `metals.out` written only when asked (`output.background`, `output.metals`); `molecules.out` always (Q-99) | analysis output, written in every run today |
| 2-D `ANGLE_SET = SET_EDDINGTON` | **Decided:** retire (before phase 1, Q-41); 1-D keeps it | each column solved alone as 1-D two-stream, which a loop over columns gives |
| `rhsphere` | **Decided:** retire (phase 1, Q-43); it does not fit the shared driver cleanly | static, unpolarized, angle-averaged PRD only; six special paths in the driver |
| `HYDROSTATIC` | **Decided:** a 1-D step of the NG solver | changes the atmosphere; a block in G is a later question |
| `N_THREADS` | **Decided:** an env setting; the configuration sets it for `rh` | threads are a runtime property |
| `J.dat` | **Decided 2026-12-02:** written only when asked (TOML runs) | 420 GB at 256² × 200; restarts name it explicitly |
| `chartflow`, `backgrcontr` | **Decided 2026-12-02:** retire (phase 5) | no tests; `chartflow` 2-D only |
| XDR output files and their readers | **Agreed in direction 2026-12-08 (format decided in phase 6):** one self-describing, versioned container format with provenance for every file (§3.11); `rhanalyze` reworked, IDL readers retired. *As built:* `rh` writes HDF5 only (Q-100) and holds no XDR writer (Q-123: they are in `rh_convert`, linked by `rh-convert --to-state` and the unit tests); the XDR readers of `rhanalyze` stay for old runs (`keyword-final` or earlier, upstream), decided 2026-12-16 | layouts implicit, readers coupled to other files, no check of what a reused or restarted file was computed from (B-111, B-113) |
| `keyword.input` and its companion files | **Decided 2026-12-02:** read by `rh` through phase 5 (converted in memory); retired in phase 6. *Decided 2026-12-07:* phase 6 keeps a small, self-contained conversion program next to `rh`, in the tree and built by CI (see below the table). *As built (Q-116; Q-120 to Q-123, 2026-12-17):* `rh` reads TOML only and refuses a keyword file with the hint to convert it; `rh-convert` is the conversion program; the git tag `keyword-final` is the last commit whose `rh` runs keyword files | one configuration format |

**The conversion program (phase 6, decided 2026-12-07; built as Q-120 to Q-123).** When `rh` drops the legacy front end, the code that reads it moves into a separate program (working name `rh-convert`) instead of being deleted: the keyword reader and the legacy setters (`readkeywords.c`, `readvalue.c`), the list readers (`readlists.c`), the converter (`convert.c`, Q-72 c) and the legacy half of `optionsFinish` (the keyword table, its cross-checks and derived defaults, which decide the `set` flags and how quirks such as `NOT_TRUE` are read). So the core keeps no legacy code. The program links `rh_io` for the TOML writer and reader, and reads its output back before printing it (the self-check of Q-72 c), so a converter that has fallen behind the schema fails instead of writing a wrong file; each schema change after phase 6 updates it. It stays in the tree and in CI because the regression cases can then keep their `keyword.input` files: the harness converts them on the fly (`run_tests.py`, Q-72 c, with `--via-toml` before Q-123), so the test inputs need not be rewritten, and every case also tests the converter. Since Q-123 `run_tests.py` converts the candidate by default (`--exact-all` is what `--exact-all --via-toml` was; `--via-toml` stays and does nothing), and `rh` itself no longer runs keyword files.

---

## 8. Open questions

1. *Settled 2026-11-24:* `rhsphere` does not join the shared transfer
   driver cleanly and is retired (Q-43, §3.4).
2. *Settled 2026-12-10:* block-ordered reductions (§3.5) dropped (§3.11).
3. Synthesis on wavelengths outside the model's grid (§3.3): when, and with
   which opacities.
4. Cython or cffi for the Python binding (decided: `ctypes`, Q-90).
5. *Settled 2026-11-30:* the documented rule that a model outlives its
   solvers, from phase 4; reference counting of tables and models, if
   wanted, with the API of phase 6.
6. *Settled 2026-12-02:* XDR through phase 5 (byte-identical files, read
   by `rhanalyze`; the IDL procedures were deleted in Q-102); an HDF5 writer and the
   checkpoint format are decided in phase 6. *Widened 2026-12-08:* the phase-6
   decision covers every file (outputs, store files, checkpoints) and
   makes them self-describing, versioned and recorded with their
   provenance (§3.11).
7. *Settled 2026-12-02:* `tomlc17` (C. K. Tan, MIT) vendored into
   `librh_io`; the converter is in C (`rh --convert`, now `rh-convert`), sharing the
   `keyword.input` reader. Built as Q-72 c (#762); in phase 6 it becomes
   the conversion program of §7.
8. *Settled 2026-12-02:* `Atoms/`, `Molecules/` and `Atmos/` stay where they
   are in the repository; the configuration names a data directory
   (`[data] dir`) for the physics tables, each table also by its own key,
   installed to `share/rh/`; atom, molecule and atmosphere files are named
   in the configuration.
9. *Settled 2026-12-02:* an optional stop file (`[run] stop_file`), off
   by default, checked at the same boundaries as the signals; legacy runs
   keep `STOP_RH`.
10. A failed re-read of an atmosphere leaves the previous atmosphere in
    place (Q-74 c, #780), but in 2-D and 3-D not its boundary radiation: the
    new parse has replaced the open file, so a later boundary read is an
    error. A client that goes on after a failed read reads the atmosphere
    again. Revisit in phase 6 if clients need to recover; a failed re-read
    is close to fatal anyway (user, 2026-12-08).
