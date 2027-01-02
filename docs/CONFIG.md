# The RH configuration file (TOML): key mapping

**Status: agreed 2026-12-05 (Q-72 part a, #753); built in part b (the reader and `--show-config`, #760, #761) and part c (the converter, #762; the program `rh-convert` since Q-120); the keys of Q-74 to Q-79 as built on `chrysalis` (#773 to #827).** It defines the TOML schema that replaces
`keyword.input` (92 flat `KEY = value` keywords), `atoms.input`, `molecules.input` and `ray.input`, and maps every legacy keyword onto it.
Sources: `LIBRARY.md` §3.1, §3.7 to §3.9, §6.3 item 5, §7, §8; the phase 5 survey and proposal
(`claude/RH/evidence/lib-phase5-survey`); `optionsInit` and `optionsFinish` (`src/model/options.c`) and the setters of `src/io/readvalue.c` at
`origin/chrysalis`; log rows F-5, Q-44, Q-69, F-13, F-14, Q-72. `mapping.tsv` (`claude/RH/evidence/lib-q72-config`) is generated from the `optionsInit` table by
`make_config.py`, which also checks that every legacy keyword appears exactly once.

**As built (Q-72 b, c; Q-73 to Q-79).** The reader checks every rule of section 5. The keys of the steps of the library track exist: `run.*` and `[ray]` (Q-73), `data.dir` and the Barklem tables, `chemistry.non_ice_file` (Q-74), `storage.background.store` (Q-75), `storage.dir` (Q-98), `storage.prd_weights.store` and `storage.imu.store` (Q-76), `restart.*` (Q-77, Q-100), `output.dir`, `.metals`, `.background`, `.jgas`, `.j`, `.opacity` (Q-78, Q-99), `run.stop_file` and `output.stats` (Q-79), `[[output.rays]]` (Q-80); `rh-convert` writes them (not `[[output.rays]]`: a keyword file has no such table). What remains of the interim rules:

- `abundances.scale`, `abundances.override` (F-14, F-13) and the table `[profile]` are unknown, and the error names the step (`step F-14`, `step F-13`, `a later step`).
- `storage.background.file`, `reuse` and `ray.background_file` need `storage.background.store = "file"` (Q-75); `output.j` is optional (Q-78, Q-99); `restart.state_file` need not be the `state.h5` the run writes (Q-100: it is read and closed before the run writes); `chemistry.non_ice = true` needs `chemistry.non_ice_file` (Q-74 b).
- A string of 160 characters or more is an error (B-89, the fixed buffers of the input structures).
- An empty string `""` is an error for every string key, and `"none"` is an error where it was the legacy sentinel (`atmosphere.itop_file`, `wavelengths.table_file`, `background.opacity_fudge_file`, `polarization.field_file`): omit the key.

## 1. What the file is

One TOML (v1.0) file describes a run: geometry and mode, input files, physics options, solver, storage, restart and outputs. `rh config.toml`
reads it (Q-73); `rh-convert --geometry=NAME [--store=memory|file] -i keyword.input` (Q-72 c; Q-160; the program `rh-convert`, Q-120) writes one from the legacy files. `rh` reads TOML only since Q-123: a keyword file is refused, with the hint to convert it (exit status 70). The git tag `keyword-final` is the last commit whose `rh` runs keyword files; use it to run an old keyword setup unchanged. "The legacy front end" below is the keyword reader: it is now in `rh-convert` (and in `keyword-final`), no longer in `rh`. Atom, molecule, atmosphere, abundance and line-list files keep their formats and are named in the configuration.
The command line of `rh` has `-i`, `-l`, `-q`, `-V`, `--geometry`, `--mode`, `--show-config` (effective values, Q-72 b), the options of gcheck mode, and `--restart[=FILE]` (continue a run from its checkpoint, see `[checkpoint]`; Q-113). `rh-convert` has `--geometry`, `--mode`, `-o FILE`, `--to-state[=FILE]` and `--force` (the restart files of an old run to a state file, see `[restart]`; Q-107; the ray files of its ray mode to `converted_rays.h5`, Q-110), `-s/--show-keywords` (the keyword table), `-i`, `-l`, `-q` (`rh-convert --help`). The default input is `run.toml` for `rh` and `keyword.input` for `rh-convert`.

`rh --list-keys` prints every key of this schema as JSON on standard output (no input file needed; exit status 0): its name, type, allowed values of an enumeration, default (one value, or one per geometry where it differs; `null` for a required key, an optional file that is absent, or a value computed at run time, with a `default_note` where the default depends on another key), the geometries and solver methods it belongs to, and the legacy keyword. The keys are in the order of the tables of section 3. The output is committed as `docs/user/keys.json`, from which the generated configuration reference of the user manual is built (Read the Docs does not build RH), and `ctest` (`e2e_list_keys`) fails when the committed file differs from what the build prints; after a change of a key or a default, regenerate it with `<build>/rh --list-keys > docs/user/keys.json`. The table of keys is `src/io/tomlkeys.c`; the defaults come from the keyword table (`optionsInit`, for each geometry) and, for the keys without a keyword, from `src/io/listkeys.c`, which refuses to run when a key has neither.

**Paths** are relative to the working directory of the process, or absolute (LIBRARY §7). `[data] dir` is a directory for the physics tables;
`[output] dir` applies to outputs only (Q-78 c).

## 2. Conventions

- **Tables by subsystem**, `snake_case` keys. An unknown table or key is an error (legacy: a warning "Did not recognize keyword"). A duplicate key is a
  TOML error, found by the parser (legacy: the last one wins).
- **Types.** Booleans are `true`/`false` (legacy: the substring `TRUE`, B-101). Integers and floats are TOML numbers; an integer is accepted
  where a float is expected (`vmicro_kms = 3`). Enumerations are lowercase strings, the legacy value in lowercase without its group prefix
  (`SET_VERTICAL` -> `"vertical"`, `FULL_STOKES` -> `"full_stokes"`); an unknown string is an error naming the allowed ones. Values have no length limit
  (legacy: 159 characters, B-89).
- **Absent is "off".** The legacy sentinel `none` (for `ATMOS_ITOP`, `WAVETABLE`, `KURUCZ_DATA`, `OPACITY_FUDGE`, `STOKES_INPUT`, `OPACITY_OUTPUT`) is a
  key that is not there; TOML has no null.
- **Units** stay as today (no unit changes in phase 5). A key with a dimension says the unit in its name: `vmicro_kms`, `vmacro_threshold_kms`,
  `reference_nm`, `b_char_tesla`, `metallicity_dex` (open point 3). Dimensionless limits carry none.
- **Defaults** are those of `optionsInit`. Where a default depends on the geometry or on other keys, the table says so and the rule is the one in
  `optionsInit`/`optionsFinish`. The "Overriding default value" warning for `KEYWORD_DEFAULT` keywords is gone.
- **Required** keys: `atmosphere.file`, `abundances.file`, `lines.vmicro_kms`, `solver.n_max_iter`, at least one limit (`solver.iter_limit` or
  `solver.error_limit`, as today), at least one entry in `species.atoms` and one in `species.molecules`, and `run.geometry` from Q-73. Legacy also required
  `J_FILE`, `BACKGROUND_FILE`, `STARTING_J`, `KURUCZ_PF_DATA`, `ATOMS_FILE`, `MOLECULES_FILE`, `I_SUM`; they are optional, replaced or defaulted here.
- **Two front ends, one table.** The legacy front end (since Q-123 in `rh-convert` and the tag `keyword-final`, not in `rh`) keeps today's names, messages, defaults and quirks (phase 5 rule); the TOML reader uses the TOML
  names in its messages and the checks of section 5. Where TOML is stricter than legacy the check is marked "new".
- **Steps.** A key without a legacy keyword is added by the step in its notes (Q-73 to Q-79). It is part of the schema now so that the structure is reviewed once;
  the reader rejected it as an unknown key until the step landed (Q-73 to Q-79 have; F-13, F-14 and `[profile]` still do). Keys that map a legacy keyword exist from Q-72 (b); where their meaning changes later, the notes say when.

## 3. Tables

Rows are `TOML key | type | default | allowed | legacy keyword | notes`. A key's full name is `table.key` (`solver.anderson.depth`).
Sub-tables that are valid for one solver only are the structural form of the legacy solver-conflict checks (section 5).

| table | keys | legacy keywords | new keys (step) |
|---|---|---|---|
| `[run]` | 4 | 1 | Q-73, Q-79 |
| `[columns]` | 13 | 0 | Q-89 |
| `[atmosphere]` | 8 | 3 | Q-171, Q-172 |
| `[abundances]` | 4 | 2 |  |
| `[angles]` | 4 | 2 |  |
| `[wavelengths]` | 3 | 3 |  |
| `[lines]` | 2 | 2 |  |
| `[chemistry]` | 3 | 2 | Q-74 |
| `[background]` | 3 | 3 |  |
| `[background.kurucz]` | 3 | 3 |  |
| `[background.scattering]` | 7 | 7 |  |
| `[data]` | 7 | 3 | Q-74 |
| `[formal_solution]` | 5 | 5 |  |
| `[polarization]` | 6 | 6 |  |
| `[prd]` | 5 | 5 |  |
| `[solver]` | 5 | 5 |  |
| `[solver.anderson]` | 8 | 8 |  |
| `[solver.newton]` | 4 | 4 |  |
| `[solver.ng]` | 4 | 4 |  |
| `[solver.ng.prd]` | 4 | 4 |  |
| `[solver.ng.collisional_relaxation]` | 2 | 2 |  |
| `[storage]` | 1 | 1 | Q-98 |
| `[storage.background]` | 4 | 3 | Q-75 |
| `[storage.prd_weights]` | 1 | 0 | Q-76 |
| `[storage.imu]` | 1 | 0 | Q-76 |
| `[restart]` | 3 | 1 | Q-77 |
| `[output]` | 14 | 8 | Q-78, Q-79 |
| `[ray]` | 6 | 1 | Q-73 |
| `[profile]` | 1 | 0 | a later step |
| `species.atoms` | 5 | 0 (file columns) | Q-77 |
| `species.molecules` | 4 | 0 (file columns) |  |

Total: 117 keys in 28 tables, plus 9 in the two arrays of inline tables of `[species]`. The array of tables `[[output.rays]]` (Q-80, 6 keys, the keys of `[ray]` but `background_file`, plus `name`; no legacy keyword) is not counted in this table.

### `[run]`

What is run and how. The geometry and the mode are settings of the one program `rh` (Q-73, as built): the command line (`--geometry=`, `--mode=`) or this table, never the program's name. Both may be given when they agree; a command line and a file that disagree are an error naming both. The old programs (`rhf1d`, `rhsc2d`, `rhsc3d`, `solveray_*`, `gcheck_*`) no longer exist.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `geometry` | string | required (command line or file) | `"plane_1d"`, `"plane_2d"`, `"plane_3d"`, `"columns"` | (new) | Selects the geometry operations at run time (Q-73). `rh` takes it from `--geometry=` or from this key; given in both and different: an error naming both. A TOML file needs one of them ("run.geometry" missing otherwise); `rh-convert` needs `--geometry` for a keyword file ("legacy keyword files need --geometry"). It is read first, from the file alone, so a wrong type or value is reported as the reader reports any other. `"columns"` (Q-89 part 1) runs the 1-D solver on every column of a cube of atmospheres (`[columns]` below, `docs/OUTPUT.md` "columns.h5"): TOML only (a keyword file with `--geometry=columns` is an error), run mode only. |
| `mode` | string | `"run"` | `"run"`, `"ray"`, `"gcheck"` | (new) | Q-73, as built. `rh` takes it from `--mode=` or from this key (default `run`); given in both and different: an error naming both. `"ray"` needs `[ray]` (one direction) or `[[output.rays]]` (several), `restart.state_file` and `restart.j = true` (the legacy `solveray` set `STARTING_J = OLD_J` itself; `rh-convert` writes these two for a keyword file in ray mode); `[ray]` is an error in the other modes, and `[ray]` and `[[output.rays]]` cannot be given together. `"gcheck"` needs `solver.method = "fixed_point"` (checked by the reader in TOML terms, so `--show-config` and `rh-convert` report it too). The gcheck options (`--steps`, `--lag`, `--ecnoise`, `--necn`, `--fd`, `--fdmax`, `--perturb`) stay on the command line; `rh` accepts them only in gcheck mode (the first one given otherwise is a usage error, status 64). `rh-convert` writes `mode` only when it is not `run`. |
| `threads` | integer | `1` | >= 1 | `N_THREADS` | Legacy: `< 1` becomes 1, default 0 (serial); a value below 1 in TOML is an error. The option is `input.Nthreads` of the options object; `optionsApply` copies it to `rh->run.Nthreads`, the count the solver uses (Q-79 b, Q-85 part 2; `rhStateCreate` makes it 1 for a state no reader set up). There is no `pthread_setconcurrency` call and no thread attributes (the defaults of `pthread_attr_init`, which are what `setThreadValue` set on Linux), so the thread warnings of keyword file runs are gone. LIBRARY §7: threads are a runtime property (an env setting for the library); the configuration sets it for `rh`. In the geometry `columns` (Q-89 part 2) `threads` = T is the number of column solvers: T states on one model, each with one thread, each on a thread of its own, running a contiguous block of the columns in snake order (T is cut to the number of selected columns, with a message; the memory is that of T solvers, which the log does not give yet). With cold starts the result does not depend on T. **The thread count and the results (Q-132):** at a fixed thread count a run is bit for bit repeatable; another thread count sums in another order and changes the results in the last digits (in the tests up to about 4e-13 relative in the spectra, 1 thread against 4 or 8). Neither is closer to the truth; this is intended (LIBRARY C7). For bit-for-bit comparisons, use the same thread count. |
| `stop_file` | string | absent (no polling) | a path | (new) (`STOP_RH`) | Q-79 (b), as built. Optional file polled at the iteration boundaries (between the iterations of the NG, fixed-point, Anderson and Newton-Krylov solvers). Relative to the working directory, not to `[output] dir`; an empty string is an error. The legacy front end sets it to `STOP_RH` (a keyword file run always polls it; LIBRARY §8 item 9), `rh-convert` writes `stop_file = "STOP_RH"` so that the twin behaves the same, and `--show-config` prints it. A TOML run that relied on `STOP_RH` before Q-79 must name it. The stop message names the reason, `Stopped on request (STOP_RH) after N iterations`. |

In run mode `rh` also stops at the end of the next iteration on SIGINT, SIGTERM or SIGUSR1 (Q-79 b): the same stop as the file (the final solution is computed, every output written, status 1, `stats.toml` written), with a line on stderr at once; a second signal of any of the three kills the run. A signal that is ignored when the program starts stays ignored. Ray and gcheck mode have no iteration boundary and keep the default action. The core installs no handler. **With a `[checkpoint]` table the stop is different** (Q-114, below): it is a stop now, with a checkpoint, no outputs and exit status 75.

### `[columns]`

The geometry `columns` (Q-89 part 1, `run.geometry = "columns"` or `--geometry=columns`): `rh` solves the columns of a cube of atmospheres one after the other, each as a plane-parallel 1-D atmosphere (the 1-D solver, the stores in memory; every column from a cold start unless `columns.warm_start`), and writes the emergent intensity of all of them to `columns.h5` (`[output] columns_file`). `[atmosphere] file` is the cube, an HDF5 file in the layout of RH 1.5D (helita): `temperature`, `velocity_z`, `velocity_turbulent` (optional, else 0; a negative value is an error), `electron_density` (required) of shape `(nt, nx, ny, nz)`, `hydrogen_populations` of shape `(nt, nhydr, nx, ny, nz)` with `nhydr` 6, or 1 (the total density; needs `background.hydrogen_lte = true`), `z` of shape `(nt, nz)` or `(nt, nx, ny, nz)` decreasing (top first), and `B_x`, `B_y`, `B_z` when the root attribute `has_B` is 1; all in SI (a `units` attribute that is not SI is an error naming the dataset), the velocity positive as in the 1-D file (the sign is not changed: `e2e_columns` checks a column against the 1-D run of the same column bit for bit). The root attributes `boundary_top` and `boundary_bottom` must be 0 and 1 (zero radiation at the top, thermalized at the bottom, which is what the 1-D solver has) when present. A `has_B` cube with `polarization.mode` other than `"none"` uses the field of each column; `polarization.mode` other than `"none"` on a cube without a field is an error, and a cube with a field and `mode = "none"` ignores the field with a warning. The keys here are an error in the other geometries. Not available with the geometry `columns`: `run.mode` other than `"run"`, file stores, `[[output.rays]]`, the analysis outputs of `[output]`, `restart.*`, `atmosphere.itop_file`, `atmosphere.hydrostatic`, `chemistry.non_ice`. `atmosphere.depth_cut.t_max` (Q-171, below) cuts the top of every column before it is solved, and then `columns.h5` records the cut index, the number of points, the height and tau500 of each column; `atmosphere.depth_refine` (Q-172, below) resamples every column onto a refined depth grid, and `columns.h5` records it the same way.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `snapshot` | integer | `0` | `0` ... `nt - 1` | (new) | Index of the snapshot of the cube. |
| `x_start`, `x_end`, `x_step` | integer | `0`, all, `1` | `>= 0`, `>= 1`, `>= 1` | (new) | The columns in x, as Python's `range(x_start, x_end, x_step)` (the end is exclusive; leave it out for all). The same for `y_start`, `y_end`, `y_step`. A range outside the cube is an error. |
| `gravity` | float | `4.44` | `0 < g < 12` | (new) | log10 of the surface gravity in cm s^-2 (the cube has none). |
| `vturb_multiplier` | float | `1.0` | `>= 0` | (new) | Factor on `velocity_turbulent` (the microturbulence of the cube is often meant to be scaled). |
| `warm_start` | boolean | `false` | | (new) | Start a column from the departure coefficients and J of the previous column of the same solver's block (`rhSetAtmos` with `keepForWarm`, then the warm start of Q-86), when that column converged or reached its iteration limit. A warm start saves iterations, not accuracy: the stop on `solver.iter_limit` leaves an error of 1–5× the limit from a warm start, and it grows along a chain of warm starts (up to 14× in the emergent I after 10 columns, evidence/warm-accuracy); with `solver.error_limit` the error stayed below the limit along the chain. The first column of a block, and a column after a failed or stopped one, start cold. The chain is recorded in `columns/previous` of `columns.h5`. The result depends on `run.threads` (it fixes the blocks) and agrees with the cold start to the convergence limit; it is the same for every run with the same `threads`. `true` with `prd.angle_dependence = "full"` is an error at the start (the angle-dependent PRD state is not carried over). Worth it when neighbouring columns are alike. **Other depth grids (Q-173):** with a cut or a refinement the columns have depth grids of their own, and the chain moves the kept solution onto the grid of the next column by column mass: b (every active atom and molecule) and J in log10, J20 and the PRD rho as they are, by PCHIP in log10 of the column mass (no new extrema), with the end values outside the old range; Jgas and the populations are rebuilt from them as for any warm start. When the column has the same number of points and the same column mass (bit for bit) the kept values are used as they are, as before. A column mass that is not finite, above 0 and strictly increasing (either column) fails the column, with a message. Measured (`e2e_depth_warm`, 6 columns of a cube with a cut and 5 rays: warm against cold iterations 66 against 98 with the cut, 71 against 112 with a cut and a refinement to 60 points), the intensity agreed with the cold start to 1e-3 at `solver.error_limit` = 1e-3. |
| `precision` | string | `"single"` | `"single"`, `"double"` | (new) | Type of `I` (and `Q`, `U`, `V`) in `columns.h5`: `f4` or `f8`. The solution is in double either way. |
| `write_populations` | boolean | `false` | `false` | (new) | The populations of every column are not written yet; `true` is an error. |
| `max_failures` | integer | `0` | `>= 0` | (new) | Stop after this many failed columns, counted over all solver threads (0: no limit): the shared stop request ends the columns in flight (recorded `stopped`) and the columns that have not started are `not run` in the file; with several threads which columns were done by then depends on the timing. A failed column is NaN with its status, error code and message in the file, and the run goes on. |
| `rerun` | boolean | `false` | | (new) | Solve again the columns of an existing `columns.h5` that did not converge (status not run, iteration limit, failed or stopped), cold, writing in place (Q-89 part 4); the converged columns are not touched. See below. |

**`columns.rerun`.** The file to re-run is `output.columns_file` (default `columns.h5`), as published by an earlier run; if `<file>.tmp` exists and is newer than it, or the file is missing, the `.tmp` is resumed instead (a run that was killed: it holds the columns done so far, see OUTPUT.md). Neither: an error. The work is done on a `.tmp` (a copy of the published file, or the newer `.tmp` itself), so a crash during a re-run never damages the published file; it is renamed at the end or after a stop, as in a first run. Before any column runs, the provenance recorded in the file is compared with this run's, and any difference refuses the re-run (status 70, nothing written, a `.tmp` that was there is kept) naming the first one: the cube (path, size and hash), the selection (`x_index`, `y_index`), the snapshot, `columns.precision`, polarization, the wavelengths and rays, the other input files (their hashes), and the configuration. The configuration is compared as `--show-config` prints it, without the keys that may differ: `run.threads`, `run.stop_file`, `columns.warm_start`, `columns.max_failures`, `columns.rerun`, `solver.method`, `solver.n_max_iter`, `solver.iter_limit`, `solver.error_limit`, `solver.i_sum`, everything in `[solver.anderson]`, `[solver.newton]` and `[solver.ng]` (with its `prd` and `collisional_relaxation` tables), `prd.n_max_iter` and `prd.damping` (the table is `rerunSolverKeys` in `src/io/h5columns.c`). The background scattering keys are not in it: they make the background of the model, and `background.scattering.iter_limit`, when not set, is derived from `solver.iter_limit`, so a changed `solver.iter_limit` is refused with a message that says to set it to the value of the first run. `columns.warm_start` is ignored in a re-run, with a message: every column starts cold (the chain of a re-run is not meaningful), and the columns to solve are cut into blocks over the `run.threads` solvers in snake order as in a first run, so a result does not depend on the number of threads. A file written before re-runs existed (no `columns/pass`) is refused with a message saying so. `max_failures` and the stop file act as in a first run; a later re-run picks up whatever is still not converged. With nothing to re-run the run says so and changes nothing. The exit status is that of the file at the end: 1 when a column of it is still not converged.

The exit status is as for the other geometries: 0 when every column converged, 1 (not converged) when a column failed, ended at its iteration limit, or the run was stopped (`run.stop_file` or a signal: the file is published with the columns done, the others `not run`), 70 for a failure of the run itself (an unreadable or invalid cube, an unwritable file).

### `[atmosphere]`

The atmosphere and what happens to it. The atmosphere file format stays as it is (XDR for 2-D/3-D, the MULTI format for 1-D); the file is read in the program, Q-74.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `file` | string | required | path | `ATMOS_FILE` | Required in legacy as well. |
| `itop_file` | string | absent (no incident radiation) | path | `ATMOS_ITOP` | 1-D only: TOML makes the use in 2-D/3-D an error [new check]; legacy ignores it there. Legacy `none` becomes "absent". In 2-D/3-D the top boundary comes from the atmosphere file. |
| `hydrostatic` | boolean | `false` | `true`, `false` | `HYDROSTATIC` | 1-D plane only (check kept). With `solver.method` other than `"ng"` it is an error (LIBRARY §7: "a 1-D step of the NG solver"; check kept as a conflict). Alternative placement: `[solver.ng] hydrostatic` (open point 4). |
| `depth_cut.t_max` | float (K) | absent (no cut) | finite, above 0 | none (TOML only) | **Q-171.** 1-D only (`plane_1d` and `columns`); an error in `plane_2d` and `plane_3d`. The top of the atmosphere is cut: the atmosphere keeps the points from the first one, counted from the top (index 0), with T <= `t_max`, down to the bottom, and the points above it are dropped (no interpolation; a cool point inside a hot corona is the new top). This is done on the atmosphere as it is read, before it is set, so the solver, `atmosphere.hydrostatic` and every output see the shorter atmosphere; `itop_file` does not depend on depth and is untouched. The grid flags of the model (moving, polarized), and with them the wavelength grid, come from the atmosphere as read (deliberately: in `columns` they come from the whole cube). No point at or below `t_max`, or fewer than 3 points left, is an error that names `t_max` and the T range of the atmosphere (`plane_1d`: the run stops, `RH_E_DATA`; `columns`: that column is failed with the message, and it counts against `columns.max_failures`); a `t_max` above every T drops nothing. **Starts (Q-173).** In `plane_1d` the cut is made before the atmosphere is set, so `restart.state_file` (populations, J, Jgas, as `restart.j` and `restart.jgas` take them), `restart.imu_file`, `initial = "old_populations"`, `chemistry.non_ice_file` and `rh --restart` read their data for the atmosphere as it is after the cut (and the refinement), and their checks apply as for any run: the dimensions of the file against the number of depth points (a state.h5 of another number of points is refused, naming the dataset and both shapes), the atmosphere hash (strict for J and Jgas; a warning for the populations and the concentrations, which only seed the run), the provenance of a checkpoint (the depth keys are part of it). A file of the same number of points on another grid is told by the hash where the file has one (state.h5) and not otherwise (`restart.imu_file` has none). In the columns geometry each column has a depth grid of its own, so `restart.state_file`, `restart.j`, `restart.jgas`, `restart.imu_file`, `initial = "old_populations"`, `chemistry.non_ice_file` and `rh --restart` remain refused at the reading of the configuration with a cut or a refinement, naming both keys and Q-106 (files across grids); `columns.warm_start` is allowed (see `columns.warm_start`). **Output:** `plane_1d` writes the attributes `depth_cut_index` (the index of the new top in the atmosphere as read) and `depth_cut_ndep_original` on `/atmosphere` of `result.h5`; `columns` writes `columns/depth_cut`, `columns/ndep`, `atmos/height` and `atmos/tau500` to `columns.h5` (docs/OUTPUT.md), both only when the key is given. Without the key nothing changes. |
| `depth_refine.enabled` | boolean | `false` | `true`, `false` | none (TOML only) | **Q-172.** 1-D only (`plane_1d` and `columns`; an error in `plane_2d` and `plane_3d`). The depth grid of the atmosphere is refined (see below). `points` or `tau_max` without `enabled = true` is an error. |
| `depth_refine.points` | integer | 0 | 3 to 100000, or 0 | none (TOML only) | **Q-172.** The number of depth points M of the refined grid. 0 or absent: as many as the atmosphere has after the cut. M may exceed the number of points of the atmosphere. |
| `depth_refine.tau_max` | float | 100 | finite, above 0 | none (TOML only) | **Q-172.** The refined grid ends at the first point of the atmosphere with tau500 >= `tau_max` (the optical depth at the reference wavelength, 500 nm), or at the bottom when there is none. |
| `depth_refine.t_weight` | float | 1 | finite, above 0 | none (TOML only) | **Q-172.** The factor of the temperature term of the measure below; 1 is the measure of RH 1.5D. Larger values put more points where T changes, such as the transition region: better for the wavelengths formed there (EUV, the Lyman continuum), at some cost elsewhere; 5 gives 2 to 3 times more points above 1e4 K. |

**`atmosphere.depth_refine` (Q-172).** The atmosphere is set up once as it is (after the cut, if there is one; the preliminary set-up: one `rhSetAtmos`, one `Background`), which gives tau500 and the total hydrogen density at its N depth points, and is then resampled onto M points evenly spaced in a measure of how much it changes: from the top, k = 1 .. k1 (k1 the last point kept, see `tau_max`), `d_k = max(w |Δlog10 T| / log10 1.1, |Δlog10 nH_tot| / log10 1.1, |Δlog10 tau500| / 0.1)` over the interval (the tau500 term is skipped when tau500 <= 0 at either end; `w` is `depth_refine.t_weight`, default 1), floored at 1e-6 of the largest d (all d = 1 if they are all 0), `a_k` the running sum scaled to run from 0 to M - 1. The new depth scale is the file's own depth variable (the height in km, log10 column mass or log10 tau500 of its atmosphere file; the height in km of a cube column) as a monotone cubic (PCHIP) function of `a`, taken at a = 0 .. M - 1; its ends are the first point and point k1 of the atmosphere. T, ne and the hydrogen populations are then interpolated onto it by PCHIP in that variable (in the logarithm), v, vturb and the magnetic field (as its Cartesian components, then back to B, gamma and chi) in the value: PCHIP adds no extrema, so every new value lies between the two original values around it. A number of points at or above the number of input points is recommended; fewer trades accuracy in the bulk of the atmosphere for the transition region. The grid flags of the model (moving, polarized, and with them the wavelength grid) come from the atmosphere as read, before the cut and the refinement. A refinement that cannot be made, the top point already at `tau_max` or a result that is not monotone, finite and positive, is an error naming the key (`plane_1d`: the run stops, `RH_E_DATA`; `columns`: that column is failed with the message, and it counts against `columns.max_failures`). The starts that read depth-indexed data are as for the cut (see `depth_cut.t_max`): in `plane_1d` they read the refined grid and keep their checks, in `columns` the file starts stay refused (naming Q-106). The preliminary set-up runs the chemical equilibrium whatever `chemistry.non_ice` says (the concentrations of the file are on the refined grid, and the grid is made from the atmosphere, not from them). **Output:** `plane_1d` writes the attributes `depth_refine_points`, `depth_refine_tau_max` and `depth_refine_t_weight` on `/atmosphere` of `result.h5` (the refined grid is the atmosphere of the result); `columns` writes `columns/ndep` = M and the refined `atmos/height` and `atmos/tau500` to `columns.h5`, whose depth dimension is then max(nz, M) (docs/OUTPUT.md). The log of the run gives the time of the preliminary set-ups (`plane_1d`: one line; `columns`: their sum over the columns).

### `[abundances]`

Abundances as model data (LIBRARY §3.10, A2 to A4). `file` and `metallicity_dex` map today's keywords; `scale` and `override` are the planned F-14 and F-13 (work on `modernize`, not phase 5): they are listed so the structure is reviewed once, and the reader rejects them until those items land.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `file` | string | required | path | `ABUND_FILE` | Same format as today. Read in the program from Q-74. |
| `metallicity_dex` | float | `0.0` | any (dex) | `METALLICITY` | Multiplies every element except H by 10^value (today also He; helium becomes its own parameter with N-71, which changes results of runs that set it). The unit is dex, so the name says so. |
| `scale` | string | `"auto"` until F-14, then required | `"log"`, `"linear"`, `"auto"` | F-14 (planned) | F-14: the abundance file is taken as logarithmic only if its H entry is exactly 12.00 (`abundance.c:123`); `"auto"` is that rule (kept for legacy and the converter), the explicit values are the fix. Not in phase 5. |
| `override.<El>` | float | absent | A = log eps + 12, per element symbol | F-13 (planned) | F-13: `[abundances.override]` with `Fe = 7.30`. A sub-table, so that element symbols never share a namespace with the schema keys (open point 5). Not in phase 5. |

### `[angles]`

The angle quadrature (today's `ANGLE_SET` and `NRAYS`). Not to be confused with `[ray]`, the single direction of `mode = "ray"`.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `set` | string | 1-D: `"gauss_legendre"`; 2-D/3-D: required | 1-D: `"gauss_legendre"`, `"vertical"`, `"gauss_lobatto"`, `"eddington"`; 2-D/3-D: `"a2"`, `"a4"`, `"a6"`, `"a8"`, `"b4"`, `"b6"`, `"b8"`, `"vertical"`, `"gl"` | `ANGLE_SET` | Legacy values `SET_X` become lowercase `x` (`SET_GAUSS_LOBATTO` -> `gauss_lobatto`). Legacy `NO_SET` in 1-D is the Gauss-Legendre quadrature with `NRAYS` rays: written as `"gauss_legendre"` (the default); `NO_SET` in 2-D/3-D is an error in the code ("No angleset was specified", at `anglequad`, in 3-D at `readInput`), here a missing key. `SET_GL_<n>X<m>` becomes `set = "gl"` with `n_inclination` and `n_azimuth`. A multi-D set in 1-D, or a 1-D set in 2-D/3-D, is an error (legacy: warning and ignore in 1-D, as Q-44 notes). `"vertical"` in 2-D/3-D is accepted by the code (one ray) and kept. |
| `n_rays` | integer | required for `gauss_legendre` and `gauss_lobatto` (1-D) | > 0; `gauss_lobatto`: 2 or 3 (the directions per hemisphere of the 4- and 6-point Lobatto rules: `NRO_GLOB_4 = 2`, `NRO_GLOB_6 = 3`) | `NRAYS` | 1-D only; an error with `vertical` and `eddington` (one ray, fixed) and in 2-D/3-D (derived from the set). Legacy: `NRAYS` must be set in 1-D even with `SET_VERTICAL`, a value other than 1 is replaced with a warning (Q-44). The converter drops `NRAYS` (with a comment) where the legacy front end overrides or ignores it. |
| `n_inclination` | integer | required with `set = "gl"` | 1 .. NMAXINCLINATION | ANGLE_SET (`SET_GL_<n>X<m>`, n) | Only with `"gl"`. The limit is the compile-time `NMAXINCLINATION`. |
| `n_azimuth` | integer | required with `set = "gl"` | 1 .. NMAXAZIMUTH | ANGLE_SET (`SET_GL_<n>X<m>`, m) | Only with `"gl"`. The limit is the compile-time `NMAXAZIMUTH`. |

### `[wavelengths]`

The wavelength grid beyond the lines.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `table_file` | string | absent | path | `WAVETABLE` | Extra wavelengths (nm) of the wave table; legacy `none` is "absent". Read in the program, Q-74. |
| `reference_nm` | float | `500.0` | 1-D: > 0; 2-D/3-D: >= 0 (0 = no extra point) | `LAMBDA_REF` | Reference wavelength in nm, an extra wavelength and the one used by `convertScales`. Checks kept (1-D positive, multi-D non-negative). Shipped 2-D/3-D examples set 0.0. |
| `vacuum_to_air` | boolean | `false` | `true`, `false` | `VACUUM_TO_AIR` | Output wavelengths at and above `VACUUM_TO_AIR_LIMIT` (spectrum.h) in air. |

### `[lines]`

Characteristic velocities of the line profiles.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `vmicro_kms` | float | required | km/s | `VMICRO_CHAR` | Characteristic microturbulence, sets the wavelength grid of the lines (`getlambda.c`). Required in legacy as well. The file stays in km/s; the m/s conversion (x1000 after the checks) is internal. |
| `vmacro_threshold_kms` | float | `0.0` | km/s | `VMACRO_TRESH` | Macroscopic velocity above which line opacity is computed per direction. The legacy name has a typo (`TRESH`); the TOML key spells it. |

### `[chemistry]`

Electron density and molecular equilibrium.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `solve_ne` | string | `"none"` | `"none"`, `"once"`, `"iteration"` | `SOLVE_NE` | `"iteration"` puts n_e in the solver state; combined with `solver.method` other than `"ng"` it forces `storage.background.double_precision = true` and conflicts with `storage.background.reuse` and `non_ice` (checks kept). |
| `non_ice` | boolean | `false` | `true`, `false` | `NON_ICE` | Molecular concentrations taken from a previous run instead of the instantaneous chemical equilibrium [unverified: wording; the code reads `molecules.out` from the working directory with it]. Bug B-105: the legacy front end keeps reading `./molecules.out`. |
| `non_ice_file` | string | required with `non_ice = true` | path | (new) (cwd `molecules.out`) | Q-74 (b), B-105; Q-100: names a **state file** (the `state.h5` of an earlier run): the program reads the molecular concentrations from its `/molecules` (`n` of every molecule and `nHmin`; the XDR `molecules.out` cannot be read in a TOML run). The file's `/molecules` must have every molecule of the run (else an error naming the file and the molecule), the number of depth points must be the run's (an error), and a file of another atmosphere (`/provenance@atmosphere_sha256`) is a WARNING naming both. Required with `non_ice = true`, an error with `non_ice = false`; `"none"` is an error. The keyword front end keeps reading `molecules.out`; `rh-convert` writes `"state.h5"` with a note. The program reads the file at start and parses it for each atmosphere; it is parsed once, not at every `Background()` call. |

### `[background]`

Background opacity: which sources, and what is read for it. The storage of the result is `[storage.background]`.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `hydrogen_lte` | boolean | `false` | `true`, `false` | `HYDROGEN_LTE` | Hydrogen in the background in LTE. |
| `allow_passive_bb` | boolean | `true` | `true`, `false` | `ALLOW_PASSIVE_BB` | Bound-bound opacity of passive atoms' lines (including hydrogen) in the background. |
| `opacity_fudge_file` | string | absent | path | `OPACITY_FUDGE` | Opacity fudge table (N, then N rows `lambda f1 f2 f3`). Legacy `none` is "absent". Read in the program, Q-74. |

### `[background.kurucz]`

Kurucz line lists in the background. Today `KURUCZ_DATA` names a list file (`kurucz.input`: one line-list file name per line, `#` comments); the TOML names the line-list files themselves.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `line_lists` | array of strings | `[]` | paths | `KURUCZ_DATA` | The converter reads the list file and writes its names (comments and blank lines dropped); later edits of the list file no longer reach the run. Legacy `none` and a list file with no names both give `[]`. The legacy front end reads the list file. |
| `scatter` | boolean | `false` | `true`, `false` | `RLK_SCATTER` | Kurucz lines as scatterers in the background. |
| `explicit_labels` | boolean | `false` | `true`, `false` | `RLK_EXPLICIT` | Level labels with explicit quantum numbers in the line lists (`kurucz.c`); explicit and non-explicit labels cannot be mixed. |

### `[background.scattering]`

Scattering in the background (the lambda iteration of `N_MAX_SCATTER`; the per-wavelength iteration of N-51, 1-D only according to the keyword documentation; `options.c` has no topology check for it).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `n_max_scatter` | integer | `5` | >= 0 | `N_MAX_SCATTER` | Iterations to initialize the scattering radiation field in the background. |
| `n_max_iter` | integer | `50` | >= 0 (0 = lambda iteration) | `BACKGROUND_N_MAX_ITER` | Range check kept. |
| `iter_limit` | float | derived | > 0 when `n_max_iter > 0` | `BACKGROUND_ITER_LIMIT` | Default: 0.1 x the smaller of `solver.iter_limit` and `solver.error_limit` (the error limit only if positive), at most `solver.newton.noise` with Newton-Krylov (N-65). Conversion rule: the converter writes it only if the keyword was set. |
| `anderson_depth` | integer | `3` | 0 .. 50 | `BACKGROUND_ANDERSON_DEPTH` | Range check kept. |
| `operator` | string | `"tridiagonal"` | `"tridiagonal"`, `"diagonal"` | `BACKGROUND_OPERATOR` |  |
| `linear_albedo` | float | `0.9` | >= 0 (>= 1: never) | `BACKGROUND_LINEAR_ALBEDO` | Range check kept. |
| `linear_tau` | float | `1.0` | >= 0 | `BACKGROUND_LINEAR_TAU` | Range check kept. |

### `[data]`

Physics tables that ship with the code. Paths: `dir` plus a name per table, each table overridable. Today three defaults point into `../../Atoms/` and three Barklem tables are hard-coded there. The installed default of `dir` is `share/rh/` (Q8 of the survey). Atoms, molecules and atmospheres are named where they are used, not here.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `dir` | string | installed data directory (`share/rh`) | path | (new) (`../../Atoms`) | Q-74 (a). The default is the compile-time `RH_DATA_DIR`, `share/rh` of the install prefix, where the six Atoms files are installed. The converter always writes `dir`: a table path of the form `<d>/<standard name>` sets `dir` to `d` (`../../Atoms` when none is given); a path with another `d`, or a non-standard name, is written as its own key; the Barklem keys are written when `dir` is not `../../Atoms`, as the legacy reader always reads them there. |
| `kurucz_pf` | string | `<dir>/pf_Kurucz.input` | path | `KURUCZ_PF_DATA` | Kurucz partition functions. Legacy: REQUIRED with a default that is never used (Q-69); here the default is real. |
| `hminus_bf` | string | `<dir>/Hminus_bf.ecsv` | path | `HMINUS_BF_DATA` | H- bound-free table (McLaughlin et al. 2017). |
| `gaunt_ff` | string | `<dir>/gauntff.dat` | path | `GAUNT_FF_DATA` | Free-free Gaunt factors (van Hoof et al. 2014). |
| `barklem_sp` | string | `<dir>/Barklem_spdata.dat` | path | (new) (hard-coded) | Q-74 (a). Barklem broadening, s-p. |
| `barklem_pd` | string | `<dir>/Barklem_pddata.dat` | path | (new) (hard-coded) | Q-74 (a). Barklem broadening, p-d. |
| `barklem_df` | string | `<dir>/Barklem_dfdata.dat` | path | (new) (hard-coded) | Q-74 (a). Barklem broadening, d-f. |

As built (Q-74 a): the program parses the six tables at start (`rhReadData`, into `rh->tables`) and the core reads them from there. A table file that cannot be opened is recorded as absent, and the run fails, with the old message, only where it first needs the table; a file that opens and does not parse is an error at read time. An absent path made from `dir` adds a hint to set `dir`. A TOML run without `data.dir` reads the installed tables. The legacy front end applies `../../Atoms/<standard name>`.

### `[formal_solution]`

Interpolation in the formal solution. Keys that belong to one geometry are errors in the others [new check; legacy ignores them].

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `source` | string | `"bezier3"`; derived `"bezier2_path"` in 2-D and 3-D | `"linear"`, `"bezier3"`, `"bezier2_path"` | `S_INTERPOLATION` | Default by geometry (N-94): when the key is not set, `optionsDerive` makes it `"bezier2_path"` in `plane_2d` and `plane_3d` (`--show-config` marks it derived); 1-D (`plane_1d`, `columns`) keeps `"bezier3"`. A value given, `"bezier3"` included, wins. Legacy `S_PARABOLIC` was removed with an error message and stays an error (an unknown value). `"bezier2_path"` (N-92, N-93) is the G2 step of the 2-D and 3-D short characteristics and of the 1-D solver (path length dz/mu): S a quadratic Bezier curve in the path length (control point from the Steffen derivative in s), chi log-linear in s, the integral in tau exact for that model (`bezier_g2.c`); where a chi is not positive, a point takes the `"bezier3"` step, and so does the last point of a ray. The negative-opacity detector integrates chi as for `"bezier3"`. Long characteristics (`source_longchar`) and polarized wavelengths (`source_stokes`) are not changed by it. In 1-D (`plane_1d`, `columns`) the wavelengths whose background scattering is iterated take the `"linear"` solver as with `"bezier3"` (`background.scattering.linear_albedo`; the operator of G2 is not positive either), and `linear_albedo >= 1` with the iteration on is refused as for `"bezier3"`. TOML only (no legacy value). |
| `source_stokes` | string | `"delo_bezier3"` | `"delo_bezier3"` | `S_INTERPOLATION_STOKES` | One value only, as in the code; `DELO_PARABOLIC` was removed. Kept as a key so a second method can come back. |
| `source_longchar` | string | `"linear"` | `"linear"`, `"bezier3"` | `S_INTERPOLATION_LONGCHAR` | 2-D and 3-D only (long characteristics, N-39). Not `"bezier2_path"`: with `source = "bezier2_path"` the long characteristics keep this key's step. |
| `interp_2d` | string | `"bezier"` | `"linear"`, `"bezier"` | `INTERPOLATE_2D` | 2-D only. Legacy `LINEAR_2D`, `BEZIER_2D`. |
| `interp_3d` | string | `"bicubic"` | `"linear"`, `"bicubic"` | `INTERPOLATE_3D` | 3-D only. Legacy `LINEAR_3D`, `BICUBIC_3D`. |

### `[polarization]`

Magnetic field and polarized transfer.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `mode` | string | `"none"` | `"none"`, `"field_free"`, `"full_stokes"` | `STOKES_MODE` | Legacy `NO_STOKES`, `FIELD_FREE`, `FULL_STOKES`. Checks kept: with `field_file` the mode may not be `"none"`; without `field_file` `field_free` and `full_stokes` need `background_polarization = true`. |
| `field_file` | string | absent | path | `STOKES_INPUT` | Legacy `none` is "absent". Read in the program, Q-74 (c). |
| `field_format` | string | `"xdr"` | `"xdr"`, `"native"` | `XDR_ENDIAN` | Legacy `XDR_ENDIAN = FALSE` reads the field file as native doubles. The same keyword also makes the 1-D ray mode write an ASCII table (`spectrum_*.asc`): that is `[ray] ascii_table` in TOML; the legacy front end sets both from `XDR_ENDIAN`. |
| `b_char_tesla` | float | `0.0` | Tesla | `B_STRENGTH_CHAR` | Characteristic field strength for the wavelength grids of the lines (1 T = 10^4 G). With `field_file` and 0: warning kept. Without `field_file`: error in TOML (legacy: warning "Ignoring value", and the converter drops the key). |
| `magneto_optical` | boolean | `true` | `true`, `false` | `MAGNETO_OPTICAL` | Magneto-optical effects. |
| `background_polarization` | boolean | `false` | `true`, `false` | `BACKGROUND_POLARIZATION` | Scattering polarization in the background. |

`mode = "field_free"` iterates the populations and the PRD scattering field-free and switches the line profiles to their Zeeman components only for the final spectrum; the PRD ratio rho of the field-free solution is kept with the Zeeman profiles. Ray mode (`[ray]`) solves with the Zeeman profiles from the start and rebuilds the PRD scattering with them. So with PRD lines and a field, the main run's spectrum and a ray-mode spectrum in the same direction differ in the line cores by the size of the Zeeman effect on I (on `examples/rhf1d`, 500 G: 1e-3 at the Ca II H core, ray mode against main run; with CRD lines, without a field or with `"full_stokes"`: below 1e-6). Neither is the self-consistent answer, which is `"full_stokes"`. A property of the mode, not a defect (2026-12-08; evidence `claude/RH/evidence/ray-ne/README.md`).

### `[prd]`

Partial redistribution, for all solvers. The settings that only the NG solver honours are in `[solver.ng.prd]`.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `n_max_iter` | integer | `3` | >= 0 (0: all lines CRD) | `PRD_N_MAX_ITER` | Sub-iterations per main iteration (with `"ng"` the maximum). |
| `damping` | float | `0.7`; `1.0` with `solver.method = "ng"` when not set | (0, 1] | `PRD_DAMPING` | Fraction of the change of rho applied per sub-iteration (N-38). Default depends on the solver; check kept. |
| `rebuild_factor` | float | `1.0` | >= 0 (finite) | `PRD_REBUILD_FACTOR` | Only with `angle_dependence = "full"` (F-31). The redistribution weights of a PRD line are dropped, to be built again, when its damping or Doppler width has changed since they were built (B-155: the profiles follow the populations and n_e); a build costs seconds to minutes. They are kept instead while the largest relative change D over depth of the damping (and of the Doppler width) since the build is at most `rebuild_factor` times the convergence measure of the latest completed iteration (the value compared with `solver.iter_limit`). `0` drops them at every change (the behaviour before F-31). Before the first completed iteration and at the end of the solve they are always rebuilt, so that the output follows the final state. A negative or non-finite value is an error at the start. Not in the keys a `columns.rerun` may change. The log and `stats.toml` count the builds and the kept refreshes. |
| `angle_switch` | float | `10` | >= 0 (finite) | `PRD_ANGLE_SWITCH` | Only with `angle_dependence = "full"` (F-33). The solve starts angle-averaged (PRDScatter, rho per wavelength, the angle-averaged weights, about 0.02 s a build) and switches to the angle-dependent treatment (PRDAngleScatter, about 20 s a build per line) after the first completed iteration whose convergence measure (the value compared with `solver.iter_limit`) is below `angle_switch` times `solver.iter_limit`; the log says `PRD: angle-dependent from iteration k`, and `stats.toml` has `prd_full_from` and `prd_angle_weight_builds`. Forced after 30 angle-averaged iterations, or when fewer than 10 iterations of `solver.n_max_iter` remain (G evaluations with `newton_krylov`). At the switch the weights and the Ng history of rho are dropped, rho of every direction is set to the averaged rho of its wavelength, and the solver restarts its history (Anderson: next point is the plain G; Ng and fixed_point: the Ng histories of the populations; Newton-Krylov: a plain step and the forcing starts again); the run cannot be declared converged while angle-averaged, nor before three iterations of the angle-dependent stage. Outside the iteration (the initial scattering, ray mode, the final formal solution, the output) the treatment is angle-dependent. `0` is angle-dependent from the first iteration (the behaviour before F-33); a start from `OLD_J` and `xrd = true` also start angle-dependent. A negative or non-finite value is an error at the start; with another `angle_dependence` the key has no effect. Not in the keys a `columns.rerun` may change. |
| `angle_dependence` | string | `"averaged"` | `"averaged"`, `"approximate"`, `"full"` | `PRD_ANGLE_DEP` | Legacy `PRD_ANGLE_AVER` and `FALSE` -> `averaged`, `PRD_ANGLE_APPROX` -> `approximate`, `PRD_ANGLE_DEP` -> `full`. `full` with `angles.set = "vertical"` (one ray) in `plane_2d` and `plane_3d` is an error at the start (B-121): the redistribution is summed over the other rays, and there are none. In 2-D and 3-D, `"full"` gives a WARNING once per run when two directions of the quadrature (an outgoing and an incoming one, not the same) are nearly parallel, 1 - \|cos\| < `PRD_DQ`^2/4 (about 10 degrees; `SET_GL` 4x4 and denser in 3-D): the frequency grid of the integral does not resolve the angle-dependent redistribution of such a pair (N-86). |
| `xrd` | boolean | `false` | `true`, `false` | `XRD` | Cross redistribution for lines sharing an upper level. |
| `hybrid_limit_memory` | boolean | `false` | `true`, `false` | `PRDH_LIMIT_MEM` | Hybrid PRD (`angle_dependence = "approximate"`) without interpolation tables (P-17). Legacy does not check the combination; neither does TOML. |

### `[solver]`

The outer iteration. Solver-specific settings are in the sub-tables `[solver.anderson]`, `[solver.newton]`, `[solver.ng]`; a sub-table of a solver other than `method` is an error (this is the legacy check "ANDERSON_* without SOLVER = ANDERSON" made structural).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `method` | string | `"anderson"` | `"anderson"`, `"ng"`, `"fixed_point"`, `"newton_krylov"` | `SOLVER` | Tables allowed: `anderson` -> `[solver.anderson]`; `newton_krylov` -> `[solver.newton]`; `ng` -> `[solver.ng]` and its sub-tables; `fixed_point` -> `[solver.ng]` only (Ng acceleration of G, keys `delay`, `order`, `period`, `molecules`, not the sub-tables). |
| `n_max_iter` | integer | required | >= 0 | `N_MAX_ITER` | Required in legacy as well. |
| `iter_limit` | float | see notes | > 0 | `ITER_LIMIT` | Residual limit of the populations. Required, except that `anderson` and `newton_krylov` accept `error_limit` instead, and then `iter_limit` takes its value (checks kept). A stop on change, not an error bound: the run stops when max \|new−old\|/\|new\| of the active populations falls below it, and the error left is about that change divided by (1 − q), q the contraction factor per iteration. Measured across 1-D to 3-D cases: population errors of 1–30× `iter_limit`, and emergent-intensity errors up to a few hundred times it in the far Lyman continuum. For a bound on the error use `error_limit`. Legacy distinguishes set from not set (the converter writes only set keys). |
| `error_limit` | float | absent | > 0 | `ERROR_LIMIT` | Estimated error of the state; `anderson` and `newton_krylov` only (check kept: error with `ng` or `fixed_point`). The run stops when the residual and an extrapolated estimate of the distance to the fixed point (populations, ne, rho, J; 6 extra G steps per estimate) are both below it. Use it when the result needs an error bound, for example on warm starts. Measured (128 cold, warm and chained 1-D CRD runs of FAL-C, Ca II and H 6-level): the actual error stayed below `error_limit` (J at most 0.97×, populations and emergent I at most 0.86×, typically 0.2–0.4×); the estimate was 0.9–2× the largest actual error (populations, J, PRD rho, ne; 208 runs including PRD Ca II and H with `solve_ne`), below it by at most 12 %, and is dominated by J. Cost: about 1.1–1.5× the iterations of `iter_limit` at the same value cold, 2–4× warm, and 2–3 G evaluations per iteration. In the measured 1-D to 3-D cases the emergent intensity stayed within `error_limit` at every wavelength, ray and column (at most 0.84×). The intensity error can exceed the population error several times over (far Lyman continuum), so this rests on the estimate being conservative, not on a guarantee. |
| `i_sum` | integer | `-1` | -1, or a level index of every active atom | `I_SUM` | Row of the statistical-equilibrium equation to eliminate (-1: the one with the largest population). Required in legacy; every shipped example sets -1, which TOML takes as the default (my call, open point 9). Checked against the number of levels of every active atom, as today (`readatom.c:160`). |

### `[solver.anderson]`

Only with `solver.method = "anderson"`. Every key is a range check as in `optionsFinish`.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `depth` | integer | `10` | 0 .. 50 | `ANDERSON_DEPTH` |  |
| `delay` | integer | `2` | >= 0 | `ANDERSON_DELAY` |  |
| `cond_max` | float | `1.0e8` | > 1 | `ANDERSON_COND_MAX` |  |
| `safeguard` | float | `1.0` | >= 0 (0 = off) | `ANDERSON_SAFEGUARD` |  |
| `safeguard_window` | integer | `10` | 1 .. `ANDERSON_WINDOW_MAX` | `ANDERSON_SAFEGUARD_WINDOW` |  |
| `variables` | string | `"log"` | `"log"`, `"relative"` | `ANDERSON_VARIABLES` |  |
| `coefficients` | string | `"global"` | `"global"`, `"per_block"` | `ANDERSON_COEFFICIENTS` |  |
| `extrapolate` | string | `"populations_rho"` | `"all"`, `"populations"`, `"populations_rho"` | `ANDERSON_EXTRAPOLATE` | The default is the same in every geometry (S-16; `"all"` in 1-D before, S-11 set `"populations_rho"` in 2-D/3-D). Without PRD lines `populations_rho` runs as `populations`; the default says nothing about it, a keyword file or TOML that sets `populations_rho` gets a warning. The start banner marks the default `(the default)`. |

### `[solver.newton]`

Only with `solver.method = "newton_krylov"`.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `noise` | float | `1.0e-10` | (0, 1) | `NEWTON_NOISE` |  |
| `krylov_max` | integer | `20` | 1 .. 200 | `NEWTON_KRYLOV_MAX` |  |
| `eta_max` | float | `0.9` | (0, 1) | `NEWTON_ETA_MAX` |  |
| `variables` | string | `"log"` | `"log"`, `"relative"` | `NEWTON_VARIABLES` |  |

### `[solver.ng]`

Only with `solver.method = "ng"` or `"fixed_point"` (legacy: `NG_*` are accepted with `FIXED_POINT`, the Ng-on-G control). `NG_ORDER`, `NG_DELAY`, `NG_PERIOD` set with `anderson` or `newton_krylov` are errors in legacy; here the table is.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `delay` | integer | `0` | >= 0 | `NG_DELAY` |  |
| `order` | integer | `0` | >= 0 (0 = no acceleration) | `NG_ORDER` |  |
| `period` | integer | `1` | >= 1 when `order > 0` | `NG_PERIOD` |  |
| `molecules` | boolean | `false` | `true`, `false` | `NG_MOLECULES` | Ng acceleration of the molecular populations too. |

### `[solver.ng.prd]`

Only with `solver.method = "ng"`. Legacy: errors with the G solvers, except the "off" values `PRD_NG_ORDER = 0` and `PRD_ITER_LIMIT = 0`.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `iter_limit` | float | `1.0e-2` | any; < 0 uses the dpopsmax of the current main iteration | `PRD_ITER_LIMIT` | With the G solvers the effective value is 0 (the map does `prd.n_max_iter` sub-iterations); legacy sets that in `optionsFinish`. |
| `ng_delay` | integer | `0` | >= 0 | `PRD_NG_DELAY` |  |
| `ng_order` | integer | `0` | >= 0 | `PRD_NG_ORDER` |  |
| `ng_period` | integer | `1` | >= 1 when `ng_order > 0` | `PRD_NG_PERIOD` |  |

### `[solver.ng.collisional_relaxation]`

Only with `solver.method = "ng"` (legacy: `COLL_RELAX_*` with a G solver conflict unless at the "off" values 0 and 1).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `n_step` | integer | `0` | >= 0 | `COLL_RELAX_NSTEP` |  |
| `factor` | float | `1.0` | any | `COLL_RELAX_FACTOR` |  |

### `[storage]`

Where the scratch files of the file stores go, and what they are (Q-98).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `dir` | string | `output.dir` | path | (new) | Q-98. The directory in front of the names of the scratch files of the file stores: `storage.background.file` (and `background.ray` in ray mode), `PRD_<ID>_<j>-<i>.dat` and `Imu.dat`. An absolute name is left alone. Not in front of the files a run reads (`restart.*`). A `dir` is not made; with a file store it is checked before anything is read or computed (every mode but gcheck) like `output.dir`: `storage.dir "x" does not exist` / `is not a directory` / `is not writable` (status 70). A keyword file run has no such key: its scratch files are in the working directory, headerless and byte for byte as before. **The scratch files of a TOML run have a header** (`src/io/scratchfile.h`, read by `tests/rhtest/scratch.py`): a 4 KiB page or more with a magic, the layout and the flags of the wavelengths with lines, for the background file four hashes and their combination (the atmosphere as read, with the field and the directions of the rays when polarized and the velocities along them when moving; the wavelength grid; the bytes of the atom, molecule, abundance, fudge, Kurucz and table files with whether each atom and molecule is active or passive; the options that change the background; each input file is hashed once per run, a file over 256 MiB by its path and size). **Not in the key:** the hydrogen populations when `H_LTE` is off (they change with the solution; a reuse takes the file as it is), the grid coordinates, the weights of the rays. A file that has gone since the first run is reported as such (`cannot read X, which went into the key of the background file`). The Imu file's count is written when the store lets go of the file, once every row has been written at least once, so a file of a run that stopped in its first pass is refused by a restart; the record count is written last, so a file of a run that did not finish is refused. The records of a block start on a page when the block is 64 KiB or more, and the offsets follow from the flags, so the file is the same at any number of threads. The index `brs.out` is not written beside it (the flags are in the header). A TOML run refuses a scratch file without a header, as a keyword run's, and the reuse of a background file made from other data (the message says which of the four differs). |

### `[storage.background]`

Storage of the background opacity (LIBRARY §3.7). `file` and `reuse` map keywords that exist; `store` and `double_precision` carry the policy. `file` is optional (default `background.dat` with the file store).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `store` | string | `"memory"` | `"memory"`, `"file"` | (new) (policy) | Q-75. TOML runs keep the background in memory, with its size printed (survey Q-A); `"file"` selects the file store of today. The legacy front end always uses the file store, and `rh-convert` writes `store = "file"` for a 1-D conversion, before `file`; for a 2-D or 3-D conversion whose `BACKGROUND_FILE` is `background.dat` (or `./background.dat`) and that has no `OLD_BACKGROUND = TRUE` or ray-mode `BACKGROUND_RAY_FILE` it writes `store = "memory"` (and no `file` or `reuse`, Q-160) and says so in a note; any other 2-D or 3-D conversion keeps `"file"` and a note says that the memory store is the default and that `rh-convert --store=memory` selects it. `--store=memory|file` chooses for all three stores in any geometry; `--store=memory` with `OLD_BACKGROUND = TRUE` or `BACKGROUND_RAY_FILE` is an error (they need the file). The memory store prints its size once after the first fill (`-Background opacities kept in memory: 0.3 MB`); with it no `background.dat` and no `brs.out` are written. `file`, `reuse` (also `reuse = false`) and `ray.background_file` without `store = "file"` are errors ("needs storage.background.store = \"file\"": the memory store has no file). |
| `file` | string | `"background.dat"` with `store = "file"` | path | `BACKGROUND_FILE` | Name of the file store (a keyword file run writes the index `brs.out` beside it, at `save_index`; a TOML run's file has a header instead (Q-98, see `[storage]`) and `brs.out` is written only with `output.background`). Required in legacy. Only with `store = "file"`. |
| `reuse` | boolean | `false` | `true`, `false` | `OLD_BACKGROUND` | Open the file read-only and skip the background opacities (needs the file store; in memory there is nothing to reuse). Conflicts with `solve_ne = "iteration"` and a G solver (check kept). |
| `double_precision` | boolean | `false`; `true` with `chemistry.solve_ne = "iteration"` and a G solver | `true`, `false` | `BACKGROUND_DOUBLE` | Store the background in double. `false` set with `solve_ne = "iteration"` and a G solver is an error (check kept). |

### `[storage.prd_weights]`

Folded redistribution weights of the PRD lines (`PRD_*.dat` today). No keyword.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `store` | string | `"memory"` | `"memory"`, `"file"` | (new) (policy) | Q-76 (b), as built. The legacy front end uses the file store (today's `PRD_<ID>_<j>-<i>.dat`, one file per line, byte for byte) and `rh-convert` writes `store = "file"` for a 1-D conversion (`"memory"` for a 2-D or 3-D conversion with the default `background.dat`, and `--store=memory|file`, Q-160). The memory store prints one line per PRD line at its first fill (`PRD weights of CA 3-0 kept in memory: 0.5 MB`). The memory is the files' size (3-D estimate 45 GB per line at 256 x 256 x 200: choose `"file"` there). |

### `[storage.imu]`

Angle-dependent intensities of `prd.angle_dependence = "full"` (`Imu.dat` today). No keyword.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `store` | string | `"memory"` | `"memory"`, `"file"` | (new) (policy) | Q-76 (c), as built. Only meaningful with `angle_dependence = "full"`; the legacy front end uses the file store and `rh-convert` writes `store = "file"` for a 1-D conversion (`"memory"` for a 2-D or 3-D conversion with the default `background.dat`, and `--store=memory|file`, Q-160). The memory store prints ` Imu kept in memory: 1.2 MB`. A restart with the memory store (`restart.j = true`, Q-77 b) fills it from `restart.imu_file`, which must have exactly `Nrows x Nspace x 8` bytes; in ray mode the rows are those of the main run's rays (`/radiation/prd_rays` of `restart.state_file`, N-78), so an Imu file of another number of rays fails that size check, naming both files. |

### `[restart]`

Starting from the results of an earlier run (today `STARTING_J = OLD_J` and `OLD_POPULATIONS` in the atom lists). Present only for restarts. **As built (Q-100):** a TOML run restarts from one file, `restart.state_file`, the `state.h5` of the earlier run (docs/OUTPUT.md); the keys that named a file per quantity (`restart.j_file`, `restart.jgas_file`, the species keys `populations_file` and `radrate_file`) are removed and refused with a message that names `restart.state_file`. What is taken from the file is chosen as before: `initial = "old_populations"` per atom or molecule, `restart.j` (J, and J20 with `background_polarization`), `restart.jgas`, and the PRD rates of every active atom that restarts and has PRD lines. The file is opened, read and closed before the run writes anything, so `restart.state_file` may be the file the run writes (the default `state.h5`). What a restart checks is in docs/OUTPUT.md ("Restarting from state.h5"): J, J20 and Jgas need the same wavelength grid and the same atmosphere (an error otherwise); populations and rates need the same dimensions and level structure, and a different atmosphere is a WARNING (they only seed the run). The keyword front end is unchanged: `STARTING_J = OLD_J` reads the XDR files. **Restarting an old run (Q-107):** the XDR files of a keyword run cannot be read by a TOML run, but `rh-convert --geometry=plane_1d -i keyword.input --to-state[=FILE]` converts them: it prints the TOML as `rh-convert` does (with `restart.state_file = "FILE"`, `restart.j = true`, `restart.jgas = true` when `Jgas.dat` is there, `old_populations` on the active species) and writes the state file `FILE` (default `converted_state.h5`; `--to-state=FILE` only, with the `=`) from `J.dat`, `J20.out`, `Jgas.dat`, `pops.<ID>.out`, `pops_mol.<ID>.out`, `radrate.<ID>.out` and, with `NON_ICE`, `molecules.out`, which the keyword run restarts from, named by the keyword and list files. Run it in the directory of the old run with the keyword file, the list files and the input files the run used (relative paths are kept as written). `STARTING_J = OLD_J` is implied (the keyword file need not say it), a line of `atoms.input` without a populations file gets `pops.<ID>.out`, and an ACTIVE molecule restarts only if its line says `OLD_POPULATIONS`, as in the legacy restart; a passive atom's `OLD_POPULATIONS` is dropped with a warning (a state file holds active species only). The program builds the model and the atmosphere from the inputs, reads the files as a legacy restart does, stops where the restart would start to iterate (after `initSolution` and the radiative rates, before `initScatter`, which would rewrite J) and writes the file, so a TOML restart from it is the legacy restart bit for bit (`tests/run_tests.py --via-xdr`). Nothing is written into the directory of the old run but the state file (no `brs.out`, `metals.out`, `molecules.out`, `background.dat`, `stats.toml`; `J.dat` is opened read-only), so an archived directory can be converted into another one (`--to-state=/path/state.h5`). `PRD_ANGLE_DEP = PRD_ANGLE_DEP` with active PRD lines cannot be restarted from: the `Imu.dat` of a keyword run has no header and is not in a state file (F-17); only the results are converted then (below). The hashes in the file are those of the inputs at conversion time, which may not be those of the old run, so the program checks what the old run wrote against them and refuses on a difference: the wavelengths of `spectrum.out` against the grid (bitwise; the air or vacuum form the run wrote), T and microturbulence of `atmos.out` against the atmosphere (and the electron density where `SOLVE_NE = NONE` and not `HYDROSTATIC`), the byte order of `J.dat` from `input.out` (it is swapped when it is the other one), and the exact size of `J.dat`, `J20.out` and `Jgas.dat` (`Nspect x Nspace` doubles; never overridden). A missing `spectrum.out`, `atmos.out` or `input.out` is a refusal too. `--force` goes on after the first three kinds of failure, says so and records it; the file is marked as not vouched for either way (docs/OUTPUT.md, "A converted file"), and a TOML restart from it prints a warning. **The results too (Q-107 b):** next to the state file the mode writes `converted_result.h5` (in the directory of the state file) from `spectrum.out`, `atmos.out`, `geometry.out`, `flux.out` and `input.out`, so that the analysis of an old run needs no XDR reader: the arrays are those of the old run, copied (T, ne, vturb, the hydrogen populations, the field, the elements, the intensities and, in 1-D, the depth scales and velocities, which a hydrostatic run changes), written by the writer of a TOML run's `result.h5`; the flux is recomputed by the sum of the writer of `flux.out` and must equal `flux.out`, the 2-D and 3-D geometries must equal `geometry.out` and the 1-D rays must equal its rays, all by value to a relative 1e-12 (B-150: the files are XDR, and another processor or compiler rounds the last bits differently; the integers of a header must be equal, the largest difference is recorded in `/provenance/converted`), and the flags of `input.out` (magneto-optical, PRD angle dependence, XRD, metallicity, background polarization) must equal the inputs; a difference is a refusal and `--force` goes on and records it (`check_flux`, `check_geometry`, `check_run`, `check_spectrum`), except for `BACKGROUND_POLARIZATION`, which decides the layout of the files. The run attributes (`start_j`, `stokes_mode`, ...) are those of `input.out`. `rhtest.quantities.read_run` of the old directory and of `converted_result.h5` (as `result.h5`) give the same quantities bit for bit in 1-D, 2-D and 3-D. When `J.dat` is not there (it is large, often deleted) or the run had `PRD_ANGLE_DEP` with PRD lines, only `converted_result.h5` is written (no state file; the message says why), and the TOML printed has no `[restart]`. A missing `flux.out` or `geometry.out` is a refusal; with `--force` the state file is written and no result file. **The ray files too (Q-110):** the ray files of ray mode that the working directory holds (`spectrum_<mu...>`, one per ray of a keyword ray run, written after the main run; the ASCII tables `.asc` are not read) are written to `converted_rays.h5` (in the directory of the state file), a group per file in the layout of the `rays.h5` of a TOML run (docs/OUTPUT.md, "rays.h5"), the numbers the files' own. Each file is checked against the model built from the inputs before anything is written: its size must be exactly what the model needs (the wavelengths, the columns, the depth points, the wavelengths of `chi` and `S` it lists, and `Q`, `U`, `V` with a field or `BACKGROUND_POLARIZATION`), the head must be a direction of the geometry, the indices of its wavelengths must lie in the grid (all three are refusals that `--force` does not go on after: the file is of another run), and its name must be that of its direction (a refusal that `--force` goes on after and records, `check_ray_<name>`). A TOML run of the same ray (`rh-convert --mode=ray` of the keyword file, `restart.state_file` from the converted state file) writes the same group bit for bit. The first TOML run writes its own, vouched `state.h5` (a different default name from `converted_state.h5`). Checkpoints (LIBRARY §3.8) are phase 6 and get a `[checkpoint]` table then.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `state_file` | string | absent | path | (new) (`J_FILE`, `pops.XX.out`, `radrate.XX.out`, `pops_mol.XX.out`, `Jgas.dat`, `J20.out`) | Q-100. The `state.h5` of the earlier run. Required (and only then allowed) when anything restarts: `restart.j` or `restart.jgas` true, an atom or molecule with `initial = "old_populations"`, or `run.mode = "ray"`; an empty string and `"none"` are errors. The path is relative to the working directory, while the run writes its own state to `output.dir/state.h5`; the two are the same file only if `output.dir` is the working directory (or `state_file` is given with that path). |
| `j` | boolean | `false` (new J) | `true`, `false` | `STARTING_J` | `STARTING_J = OLD_J` is `restart.j = true`; `NEW_J` is its absence. J (and J20 with `background_polarization`) are read from `/radiation` of `restart.state_file`, which the earlier run wrote with `output.j = true`. With it every active atom must have `initial = "old_populations"` (legacy forces it silently; the converter writes it). Required with `run.mode = "ray"`. |
| `jgas` | boolean | `false` | `true`, `false` | (new) (`Jgas.dat` in the cwd) | Q-77, B-104, Q-100: the Jgas of hybrid PRD is read from `/radiation/Jgas` of `restart.state_file` (written with `output.jgas = true`); the legacy front end restarts silently from a `Jgas.dat` that happens to be in the working directory, a TOML run only when this is true (a state file without `/radiation/Jgas` is an error). |
| `imu_file` | string | absent | path | (new) (`Imu.dat`) | Q-77 (c). Angle-dependent intensities of a restart with `prd.angle_dependence = "full"` and active PRD lines: required then; an error without `restart.j = true`. Equal to `Imu.dat`, the file store opens it for update as before; under another name the file store opens a new `Imu.dat` and the program fills it from this file, which stays untouched (ray mode, which writes no Imu, reads it in place). |

### `[checkpoint]`

Checkpoints and restart of a run (Q-93; **as built, layer 3, Q-113**): the program writes the state of the solve to a file now and then and `rh --restart` continues from it. The table is for a normal run (`plane_1d`, `plane_2d` or `plane_3d`, run mode) with `solver.method` `anderson`, `newton_krylov` or `fixed_point`; it is refused (at the reading of the configuration, naming both keys) in `ray` and `gcheck` mode and for the geometry `columns` (which resumes per column, `columns.rerun`), with `solver.method = "ng"` and so with `atmosphere.hydrostatic = true` (wishlist F-22), with `prd.angle_dependence = "full"` (the angle-dependent intensities are not in a checkpoint), (a run that starts from the `state.h5` of another run with `restart.*` can be checkpointed; on `rh --restart` the checkpoint supersedes the restart files, which are not read: it holds the whole state of the solve, and the comparison with its configuration includes the same `restart.*` keys). A keyword-file run has no checkpoints. `--show-config` prints the table only when the file has it. The keys `level` and `level_on_stop` choose the level of the checkpoint (**as built, layer 5, Q-115**, below).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `file` | string | `"checkpoint.h5"` | a file name | (new) | The checkpoint, in `output.dir` like the other HDF5 files: a name without a `/`, not one of the names of `[output]`. Written as `<file>.tmp`, flushed to disk and renamed, so that a kill during a write (SIGKILL, a node that fails) leaves the checkpoint before it; each checkpoint replaces the one before. |
| `level` | string | `"exact"` | `"exact"`, `"compact"` | (new) | Q-115. What a **periodic** checkpoint holds. `"exact"`: the whole iteration state, J included; the restart is bit for bit the run that was not stopped (same thread count, same platform). `"compact"`: the populations of the active atoms and molecules, rho of the PRD lines and ne, and nothing else (no J, no solver history). The size is then independent of the number of wavelengths: 129 kB against 0.6 to 8 MB (depending on the solver and the history it has built up) for the 1-D Ca II case; the point is the multi-D J, `Nspect x Nspace` doubles (LIBRARY.md 3.8: 420 GB at 256 x 256 x 200 points). The restart of a compact checkpoint sets those, makes the background that depends on ne again when ne is in the state, makes ONE formal solution with the populations fixed for J (not iterated), and starts a **fresh solve**: the history of the solver (Anderson pairs, Newton-Krylov base point, Ng histories) is empty, the iterations are counted from 1 (`solver.n_max_iter` is the budget of this solve, not a total), and the periodic checkpoint count starts again. It reaches the same solution to within the iteration limit in a few more iterations, not the same bits; measured in the tests: populations and J of the restarted run differ from the straight run by 1 to 5 times `iter_limit` (the straight run's own distance to the fully converged solution is 1.6 times), and the restart needs about as many iterations as the straight run had left plus 1 to 3 (Anderson, Newton-Krylov), fewer for fixed point. The outputs say so: the segment starts `compact` and `/provenance/run@exact` is 0 (OUTPUT.md). `rh --restart` reads the level from the file; it is no key to give there. |
| `level_on_stop` | string | the value of `level` | `"exact"`, `"compact"` | (new) | Q-115. The level of the checkpoint a stop request writes (Q-114: SIGTERM, SIGINT, SIGUSR1, the stop file). Separate because the two have different needs: a periodic checkpoint is written often, so a cheap compact one costs the run least; the stop checkpoint is written once, when the scheduler may allow only a short time (SIGTERM, then SIGKILL after a grace period), so on a large multi-D run `level_on_stop = "compact"` is what fits the time, and on a 1-D run the exact one is cheap and keeps the restart bit for bit. Not given: the same as `level`. |
| `every_iterations` | integer | `0` | >= 0 | (new) | A checkpoint after every this many iterations (0: none). It is taken at the iteration boundary: the solve stops there, the state is saved and written, and the solve goes on in the same process (the log says `Checkpoint after N iterations` and gives the size). The run is bit for bit the run without checkpoints (the stop-and-continue of Q-111, tested); the cost is the writing of the file, about 0.1 s for the 8 MB of a 1-D Ca II solve. The count is of the iterations of the log (Anderson counts a rejected trial point, Newton-Krylov the base points); by iterations only (a timer is wishlist F-19). A checkpoint that cannot be written is a warning and the run goes on with the one before it. |

**Stop on a signal or the stop file (Q-114, layer 4).** In a run with a `[checkpoint]` table a stop request (SIGINT, SIGTERM, SIGUSR1, or the `run.stop_file`) stops the run **now**, not at the end of the iteration: the solver checks for it in the sweeps too (the stop file at most every 0.2 s there), the library rolls the solve back to the last iteration boundary (layer 2), and the program writes `checkpoint.h5` with `@reason = "stop"` (the state of that boundary; `@iteration` is its count), skips the final solution and **every output file** (`result.h5`, `state.h5`, `diagnostics.h5`, rays, `stats.toml`), prints a line naming the checkpoint, and exits with status **75** (`EX_TEMPFAIL`: stopped, restartable). `rh --restart` then gives the run that was not stopped, bit for bit (tested for the three solvers, at the start, mid-sweep and near a boundary). Files written before the solve (the scratch stores of `[storage]`, `brs.out`, the analysis files of `output.metals`) stay. A stop that arrives after the last boundary (during the synthesis or the output) is not acted on, as before. Status 75 is returned by the program itself (the flags of 1 to 63 cannot make it); a stop in a run without `[checkpoint]` is what it was (final solution, outputs, status 1), and so is `--restart` without the table. **A second signal:** the first one restores the default action, so a second one before the write begins kills the run (the handler says so); once the write has begun the three signals are blocked until it is done (they stay pending and die with the process), so a second signal never leaves a half-written file (the write is `.tmp`, fsync, rename in any case) and the checkpoint is finished. **If the checkpoint cannot be written** the run warns that nothing is restartable and ends as a stop without a checkpoint does: final solution of the last boundary, outputs, status 1 (not 75: a script that sees 75 may rely on the file).

**`rh --restart[=FILE]`.** The bare form reads `[checkpoint] file` of `output.dir`, `--restart=FILE` the file named. The run is built as a normal run of the same configuration, and then the checkpoint's `/provenance` is compared with this run's: the input files (their hashes and paths), the wavelength grid, the atmosphere and the configuration as `--show-config` prints it, without `[checkpoint]`, `solver.n_max_iter` (the total number of iterations: a restart that has `n_max_iter = 30` after a checkpoint at iteration 8 does the other 22, and a run that stopped at its limit can be continued with a larger one), `run.stop_file` and `run.threads`. Another input, configuration or build refuses (status 70, nothing written, naming the first difference). Another thread count and another platform (CPU model, C library) warn and the run goes on: it then agrees with the run that was not stopped to rounding, not bit for bit (measured: 1e-13 in populations after a few iterations), and the outputs say so (`/provenance/run@exact = 0`, OUTPUT.md). A checkpoint that is truncated or damaged, one that is not a checkpoint, and a file that is not there are refused with a message. `--restart` is refused in the other modes and with the unsupported solver and PRD settings above. The iteration count continues (the log numbers the iterations from the checkpoint's), the run prints a restart line, and a converged restarted run exits 0 (a checkpoint that was taken at a boundary leaves no not-converged flag, and a solve that converges clears it).

### `[output]`

What is written. Names are relative to `dir`. A TOML run writes HDF5 files (Q-99; the schema is `docs/OUTPUT.md`) and **no XDR file** (Q-100): not `atmos.out`, `geometry.out`, `spectrum.out`, `input.out`, `flux.out`, `molecules.out`, `J.dat`, `J20.out`, `Jgas.dat`, `opacity.out`, `pops.*`, `atom.*`, `radrate.*`, `collrate.*`, `damping.*`, `pops_mol.*`, `asrs.out`, `metals.out` and no ray files `spectrum_<mu>`; everything they held is in the HDF5 files, and a restart reads `state.h5`. What a TOML run still writes besides the HDF5 files: `stats.toml`, the headed scratch files of the stores (`background.dat`, `PRD_*.dat`, `Imu.dat`), `brs.out` when `output.background` asks for it, and the ASCII table of `ray.ascii_table`. A keyword-file run is unchanged. Which switch selects what in the HDF5 files:

- `result_file` is written always (unless `"none"`);
- `state_file` is written always: the `J` and `J20` datasets are in it with `j` (`J20` with `background_polarization`), `Jgas` with `jgas`; `Rij`/`Rji` with `radrate`, or whenever an atom has PRD lines;
- `diagnostics_file` is written only when at least one of `opacity`, `collrate`, `damping`, `metals`, `background` is on;
- `rays_file` holds the rays of `[[output.rays]]` and of ray mode. A ray's `name` may not be a name at the root of the file (`lambda`, `lambda_air`, `depth`, `x`, `y`, `z`, `ray`, `element`, `to_obs`, `provenance`, `wave_*`, `strlen_*`) while `rays_file` is written.

The analysis data are written only on request in TOML runs. The keys of Q-78 that named XDR files (`atmos_file`, `geometry_file`, `spectrum_file`, `opacity_file`, `j_file`, `jgas_file`) and the booleans `brs` and `molecules` were replaced in Q-99 by the keys below; the old names are refused with a message that names the replacement.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `dir` | string | `"."` | path | (new) | Q-78 (c). The directory in front of every output name the run writes: the HDF5 files and the text outputs (`stats.toml`, the `.asc` table of a ray, the copy of `brs.out`; a TOML run writes no XDR file, Q-100). Not in front of inputs, nor of the restart files (`restart.*`); the scratch files of the stores (`storage.*.file`, `PRD_*.dat`, `Imu.dat`) are in front of `storage.dir`, which is `output.dir` unless it is set (Q-98). An absolute name is left alone. A `dir` is not made; it is checked before anything is read or computed (every mode but gcheck): it must exist, be a directory and be writable, else status 70 (`output.dir "nodir" does not exist` / `is not a directory` / `is not writable`). `.` and `./` are the working directory. `time.out` is gone (Q-79). |
| `result_file` | string | `"result.h5"` | name or `"none"` | (new) | Q-99. HDF5 file of the results (docs/OUTPUT.md). A name without a directory part (the directory is `dir`); `"none"` writes no such file; an empty string, a name with a `/` and two of the four HDF5 files with the same name are errors, as is a name that is also another file of the run (`stats.toml`, a file of a species, a scratch file of the stores; the paths are compared in `dir` and `storage.dir`): checked before the run does any work. The three files `state_file`, `result_file` and `diagnostics_file` are written to `<name>.tmp` and each is renamed when it is complete, in that order, so a failure of a later one does not take an earlier one down; a failure of `diagnostics_file` is a warning (the run goes on and an older file of that name is removed), a failure of the other two stops the run (`state.h5` stays when `result.h5` fails, and an older `result.h5` is removed); a file of an earlier run whose key is now `"none"` is not touched. A keyword-file run has none. |
| `state_file` | string | `"state.h5"` | name or `"none"` | (new) | Q-99. HDF5 file of the state of the run (J, J20, Jgas, Rij, Rji, populations, as in docs/OUTPUT.md). As `result_file`. |
| `diagnostics_file` | string | `"diagnostics.h5"` | name or `"none"` | (new) | Q-99. HDF5 file of the diagnostics (opacities, rates, damping, the analysis output); written only when one of `opacity`, `collrate`, `damping`, `metals`, `background` is on. As `result_file`. |
| `rays_file` | string | `"rays.h5"` | name or `"none"` | (new) | Q-99. HDF5 file of the rays. As `result_file`. |
| `columns_file` | string | `"columns.h5"` | name | (new) | Q-89. HDF5 file of the geometry `columns` (an error in the other geometries); the geometry writes no other HDF5 file. A name without a directory part, not `"none"`, different from the names of the four files above. Written as `.tmp` and renamed at the end of the run. |
| `j` | boolean | `false` | `true`, `false` | `J_FILE` | Q-99 (was `j_file`). Write `/radiation/J` (and, with `background_polarization`, `J20`) in `state.h5`: what `restart.j` reads (Q-100). Written only on request in TOML runs (420 GB at 256^2 x 200). Legacy: `J_FILE` is required and always written as `J.dat`, with the fixed `J20.out` of the working directory, and neither is written with `SPECTRUM_OUTPUT = none`; with `STARTING_J = OLD_J` the same value is `restart.j = true`. |
| `jgas` | boolean | `false` | `true`, `false` | (new) (`Jgas.dat`) | Q-99 (was `jgas_file`). Gas-frame J of hybrid PRD, `/radiation/Jgas` in `state.h5`, written when set and the writer's other conditions hold (J updated, active PRD lines, `prd.angle_dependence = "approximate"`); what `restart.jgas` reads (Q-100). |
| `opacity` | boolean | `false` | `true`, `false` | `OPACITY_OUTPUT` | Q-99 (was `opacity_file`). Write `opacity.out`, together with `asrs.out`. Legacy `none` is `false`; any other legacy name means `true` and the converter drops the given name. |
| `radrate` | boolean | `false` | `true`, `false` | `RADRATE_OUTPUT` | Per active atom `radrate.XX.out`. The legacy value is only compared with `none`; the name is built from the atom ID, so any other value means `true` and the converter drops the given name (a comment says so if it was not `radrate.out`). |
| `collrate` | boolean | `false` | `true`, `false` | `COLLRATE_OUTPUT` | As `radrate`: `collrate.XX.out`. |
| `damping` | boolean | `false` | `true`, `false` | `DAMPING_OUTPUT` | As `radrate`: `damping.XX.out`. |
| `metals` | boolean | `false` | `true`, `false` | (new) (`metals.out`) | Q-78 (c). Written in every legacy run; written at every `Background(analyze)` call (also the repeated ones of `solve_ne = "iteration"`) when set. |
| `background` | boolean | `false` | `true`, `false` | (new) (`brs.out`) | Q-78 (c), Q-99 (was `brs`). Analysis copy of the background index, from the core's index tables: with the memory store it is the file the file store would write, byte for byte. The file store writes its own `brs.out` at its `save_index` (in the working directory); when the copy would be that file (no `dir`) it is written once. |
| `stats` | boolean | `false` | `true`, `false` | (new) (`PRINT_CPU`, `time.out`) | Q-79 (a). Write `stats.toml`, the run statistics, in `dir` at the end of run mode and ray mode (also after a stop at a boundary; not after a fatal error, not in gcheck mode). A keyword file run always writes it, in the working directory, in place of `time.out`. A file that cannot be written is a warning and does not change the status. The program also prints one line after the work counters, `Time: wall 0.840 s, CPU 1.410 s (user 93.6%, system 6.4%)`. |

A TOML run writes no `molecules.out` (Q-100); the molecular data are in `/molecules` of `state.h5` (a later run reads the concentrations from it with `chemistry.non_ice_file`).

### `[ray]`

The single direction of `run.mode = "ray"` (the legacy `ray.input`), which solves one ray after a run and writes the spectrum for it (as built, Q-73 c). It is the table of ray mode with one direction and cannot be combined with `[[output.rays]]` (several directions, and the rays of a run). `rh-convert` keeps writing `[ray]` for a `ray.input`. An error in the other modes ("[ray] is for run.mode = \"ray\"", at the line of its first key); in ray mode the table is required. The format of `ray.input` differs per geometry; so do the keys: the required ones are `muz` in 1-D, `mux` and `muz` in 2-D, `mux` and `muy` in 3-D, and a key of another geometry is the reader's usual "is for ... only" error. `--show-config` and `rh-convert` write `[ray]` after `[run]` (the order of the keys in the reader), whatever its place in this document; `restart.state_file` and `restart.j = true` are required in ray mode. **Full angle-dependent PRD (N-78):** with `prd.angle_dependence = "full"` and active PRD lines the ray's direction is the outgoing direction of the redistribution integral; the incoming directions and weights are those of the main run's angle quadrature (`/radiation/prd_rays` of `restart.state_file`, written by a main run with `"full"`), whose intensities are the `Imu` of `restart.imu_file`, so the ray at one of the main run's directions reproduces the main run's emergent intensity for it to the convergence of the main run. A state file without `/radiation/prd_rays` (another version) is an error. In 2-D and 3-D a pair of directions that are the same (1 - |cos| < 1e-12) is left out of the integral as in the main run; a ray whose direction is the main run's only direction (a one-direction quadrature, 2-D/3-D) is an error.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `mux` | float | required in 2-D and 3-D | (-1, 1) | ray.input line 1 (2-D: first value; 3-D: first value) | 2-D and 3-D only. 2-D: `mux^2 + muz^2 <= 1 + MU_SUMSQ_TOL`. 3-D: `mux^2 + muy^2 < 1` (B-34). |
| `muy` | float | required in 3-D | (-1, 1) | ray.input line 1 (3-D: second value) | 3-D only; `muz` follows (the converter never writes the derived cosine). |
| `muz` | float | required in 1-D and 2-D | (0, 1] | ray.input line 1 (1-D: `muz`; 2-D: second value) | 1-D and 2-D only. |
| `wavelengths` | array of integers | `[]` | indices of the wavelength grid | ray.input (count and indices) | Wavelengths for which chi and S are also written. Legacy: `Nspect` then `Nspect` indices, to the end of the file (`fscanf`). An index beyond the grid is an error before the solve (legacy: after it, in the loop that writes them). |
| `background_file` | string | `"background.ray"` | name | `BACKGROUND_RAY_FILE` | File store of the angle-dependent background that ray mode recomputes for a moving or polarized atmosphere. Needs `storage.background.store = "file"` (Q-75 a2). With the memory store a static ray run recomputes the background itself (TOML only), and a moving or polarized atmosphere has a fresh memory store instead of this file. Either store uses the n_e of the main run, which ray mode reads from `restart.state_file` when `chemistry.solve_ne` is `"once"` or `"iteration"` or the atmosphere is hydrostatic (B-112). |
| `ascii_table` | boolean | `false` | `true`, `false` | XDR_ENDIAN (side effect) | 1-D only: also write `spectrum_*.asc`. Its own flag in `rh`: the legacy front end sets it from `XDR_ENDIAN = FALSE` (see `polarization.field_format`). New key, no row of its own in the legacy table. |

### `[[output.rays]]`

The rays of a run (TOML only; Q-80, as built; the output went to `rays.h5` in Q-99 and Q-100). One table per direction, in the order of the file; after the run's own outputs are written, the program solves a ray for each and adds it to `rays.h5` (`output.rays_file`; see `docs/OUTPUT.md`) as a group named by the entry's `name` (default `spectrum_<mu>`, the name of the direction, e.g. `spectrum_0.50`); in 1-D with `ascii_table` the table `<name>.asc` is also written, to `output.dir`. No XDR ray file is written (Q-100). In run mode the rays need no separate ray run and no stored state: not `output.j`, `output.jgas`, an Imu file, a background file, nor the populations and radrate outputs. In ray mode (`run.mode = "ray"`, which reads `restart.state_file` and needs `restart.j = true`, as for `[ray]`) the same table gives several directions in one program run, each solved in a state of its own. `rays.h5` is built as `rays.h5.tmp` and renamed after the last ray; a ray that fails or a stop request removes it. With `output.rays_file = "none"` no `rays.h5` is written: the rays are still solved, and only the `.asc` tables come out (`wavelengths` then has no effect on any file). Not allowed in gcheck mode, not together with `[ray]`, not with the geometry `columns`, and not an empty array (omit it for no rays). `--show-config` prints the entries (and no `[ray]` for them); a keyword file has no such table, so `rh-convert` never writes one (and `rh` refuses keyword files).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `mux` | float | required in 2-D and 3-D | (-1, 1) | (new) (`ray.input`) | As `ray.mux`: 2-D and 3-D only. 2-D: `mux^2 + muz^2 <= 1 + MU_SUMSQ_TOL`. 3-D: `mux^2 + muy^2 < 1`. |
| `muy` | float | required in 3-D | (-1, 1) | (new) | As `ray.muy`: 3-D only. |
| `muz` | float | required in 1-D and 2-D | (0, 1] | (new) | As `ray.muz`: 1-D and 2-D only. |
| `wavelengths` | array of integers | `[]` | indices of the wavelength grid | (new) | As `ray.wavelengths`: the indices at which `chi` and `S` are also written, in the group of the ray in `rays.h5` (`wave_index`, `chi`, `S`). An index outside the grid makes that ray fail (below). |
| `ascii_table` | boolean | `false` | `true`, `false` | (new) | As `ray.ascii_table`: 1-D only, also write `<name>.asc`. |
| `name` | string | `spectrum_<mu>` (the name of the direction) | a name | (new) | The name of the ray's group in `rays.h5`, and of the table `<name>.asc` (1-D, `ascii_table`) in `output.dir`. At most 63 characters, not empty, no `/`. While `rays_file` is written it may not be a name at the root of `rays.h5` (`lambda`, `lambda_air`, `depth`, `x`, `y`, `z`, `ray`, `element`, `to_obs`, `provenance`, `wave_*`, `strlen_*`). It must not be the name of an output of the run: the fixed ones (`atmos.out`, `geometry.out`, `spectrum.out`, `input.out`, `flux.out`, `J20.out`, `stats.toml`, `brs.out`, `metals.out`, `molecules.out`, `background.dat`, `Imu.dat`, `asrs.out`, `Jgas.dat`), the names of `output.result_file`, `state_file`, `diagnostics_file` and `rays_file` (`"none"` excepted), `J.dat`, `Jgas.dat` and `opacity.out` when `output.j`, `jgas`, `opacity` are on, or the species files of the run (`atom.<ID>.out`, `pops.<ID>.out`, `radrate.<ID>.out`, `collrate.<ID>.out`, `damping.<ID>.out`, `pops_mol.<ID>.out`); and no two entries may use the same name or the same `.asc` file (the default names count, `spectrum_%4.2f`, so two directions that round to the same mu need names). The files the ray writes (`<name>` and `<name>.asc`) must not be a file the configuration names (an input, a store file, the log, `run.stop_file`, the restart files, `ray.background_file`, an output): that is checked before any work is done, and a bad name costs seconds, not a run. |

What a ray is, and how it differs from a separate ray run:

- **State.** Each ray is solved in a fresh state of its own, built from the converged state of the run in memory (populations of the active species, J, the radiative rates, n_e); the state is freed before the next ray, so the peak memory is that of the run and one ray. The run's own outputs are complete before the first ray (`rays.h5` is the one file written after them), and are those of a run without `[[output.rays]]` (`stats.toml` aside, which has a stage `Ray`; `tests/e2e/output_rays.py` compares the files).
- **Equality with a separate ray run.** `tests/e2e/output_rays.py` compares each group of `rays.h5` with the group of the separate ray run of the same direction (`run.mode = "ray"`, `[ray]`, `restart.state_file` = the `state.h5` of the run, its own `output.dir`, the memory store), value for value, for a run with `chemistry.solve_ne` `"once"`, a static atmosphere and one thread. With `solve_ne = "iteration"` or a hydrostatic atmosphere the in-run ray uses the converged n_e, n_Htot (and depth scale) of the run, and the separate ray run takes the same from the `state.h5` of the run (`/atmosphere/ne`, `nHtot`, and `cmass` for a hydrostatic run; B-112): with the memory store it is the in-run ray, value for value (`tests/e2e/ray_ne_state.py`, FALC_82, H and Ca II active, 0 difference in 791 wavelengths); with the file store it reads the background of the main run instead of recomputing it, and is the main run's own intensity (7e-7 between 125 and 200 nm). Before B-112 it solved n_e again from the atmosphere file (Q-80, FALC_82, Ca II active, `solve_ne = "iteration"`, mu = 0.5: 3.3e-4 against the in-run ray; with H active up to 31 %, B-112). A ray at a quadrature direction of the run reproduces its emergent intensity there (FALC_82, 5 rays: 9.5e-9; the test's tolerance is 1e-6). Both numbers were measured in Q-80 (2026-12-11), before the rays went to `rays.h5`.
- **Background.** Each ray recomputes the background (static: in the memory store), so K directions cost K backgrounds; the file store of the run is not used by the rays.
- **PRD.** `prd.angle_dependence = "full"` works with `[[output.rays]]` (Q-152): each in-run ray takes the main run's angle quadrature and its Imu store (read only, lent in memory or as the file), so it integrates the same incoming directions as a standalone ray run (N-78). In ray mode the files are read as before.
- **Stop.** A stop request (stop file or signal, `run.stop_file`) between rays skips this ray and the remaining ones with one warning (`Stopped on request (<reason>): not running the N remaining rays of output.rays`); an incomplete `rays.h5` is removed, and the outputs of the run and `stats.toml` are written.
- **Failure.** A ray that fails (for example a wavelength index outside the grid) ends the run: the error is reported as `output.rays[n]: <message>`, the remaining rays are skipped, `rays.h5` is removed, `stats.toml` is written and the status is 70. The run's own outputs are complete.
- **Errors at read time** (status 70, nothing computed): the cases above, an entry that is not a table, an unknown key, a key of another geometry, a missing direction, a direction out of range, and the name rules. The checks against the species files, the named input and store files and the resolved paths follow before the run's work (`rhCheckRayNames`).

### `[profile]`

Profiling (LIBRARY §3.9). The always-on statistics need no key (`output.stats` writes them, Q-79 a). The table is still rejected by the reader (`a later step`).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `probes` | boolean | `false` | `true`, `false` | (new) | A later step (not built in Q-79). Finer probes (per wavelength and thread, load balance, merges). |

### `[species]`

`[species]` holds the two lists that replace `atoms.input` and `molecules.input`: `atoms` and `molecules`, each an array of inline tables, one table per
atom or molecule, several per line allowed:

```toml
[species]
atoms = [
  { file = "H_6.atom" }, { file = "C.atom" }, { file = "O.atom" }, { file = "Si.atom" }, { file = "Al.atom" },
  { file = "CaII.atom", active = true, initial = "zero_radiation" },
  { file = "Fe.atom" }, { file = "He.atom" },
]
molecules = [
  { file = "H2.molecule" }, { file = "H2+.molecule" }, { file = "C2.molecule" },
  { file = "CO.molecule", active = true },
]
```

- **Order.** Each array keeps the order of the legacy file. The order matters: hydrogen first, H2 first, and the summation order behind byte-identity.
- **One type per array.** An entry is always an inline table, never a bare string (one type per array, and the keys of an entry can be added later without changing the form).
- **One line per entry.** TOML 1.0 inline tables must fit on one line (1.1 allows newlines); every entry does, since an atom has at most five keys.
- **Placement.** `[species]` is an ordinary table, so the two arrays can sit anywhere in the file (a bare top-level key, in contrast, would have to precede the first table header).
- **Converter output.** Entries with only `file` are packed several per line (up to about 100 characters); an entry with other keys is on a line of its own; the order of the file is kept. A comment the converter writes for an entry (for example "atoms.input also names `pops.CA.out`") goes on the line above it.

#### `species.atoms`

The array `species.atoms` replaces `atoms.input` (the count line goes: the count is the length of the array). The order is the order of the file.
**Hydrogen must be the first atom** (check kept; known open question, B-62, not changed here); atom IDs must be unique; there must be at least one atom (B-90).

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `file` | string | required | path | atoms.input col 1 (`model file`) | Opened twice today (`getAtomID`, `readAtom`); relative to the working directory. |
| `active` | boolean | `false` | `true`, `false` | atoms.input col 2 (`ACTIVE`, `PASSIVE`) | Legacy: ACTIVE iff the field contains the substring `ACTIVE` (B-101: `INACTIVE` is ACTIVE); the converter reads exact `ACTIVE`/`PASSIVE`. |
| `initial` | string | `"lte"` | `"lte"`, `"zero_radiation"`, `"old_populations"` | atoms.input col 3 (`LTE_POPULATIONS`, `ZERO_RADIATION`, `OLD_POPULATIONS`) | `zero_radiation` for active atoms only; passive hydrogen cannot be `old_populations` (checks kept). |
| `populations_file` | removed (Q-100) | | | atoms.input col 4 | A TOML run reads the populations of `initial = "old_populations"` from `/atoms/<ID>/n` of `restart.state_file`; the key is refused ("has been removed"). The converter drops the fourth column with a comment. Legacy: the field is ignored for `LTE_POPULATIONS` and `ZERO_RADIATION` (a warning for a passive LTE atom). |
| `radrate_file` | removed (Q-100) | | | (new) (`radrate.XX.out` of the same atom) | Q-77 (c). The PRD restart rates (`initScatter`) are read from `/atoms/<ID>/Rij` and `Rji` of `restart.state_file` for every active atom with PRD lines that restarts (the earlier run wrote them: they are in state.h5 whenever an atom has PRD lines); the key is refused. The program reads them between `initSolution` and `initScatter`. |

#### `species.molecules`

The array `species.molecules` replaces `molecules.input`. **H2 must be the first molecule and the only one with that ID** (checks kept, B-62); at least one molecule.

| TOML key | type | default | allowed | legacy keyword | notes |
|---|---|---|---|---|---|
| `file` | string | required | path | molecules.input col 1 (`model file`) | Relative to the working directory. |
| `active` | boolean | `false` | `true`, `false` | molecules.input col 2 (`ACTIVE`, `PASSIVE`) | Only CO can be active (B-69). Substring match in legacy (B-101). |
| `initial` | string | `"lte"` | `"lte"`, `"old_populations"` | molecules.input col 3 (`LTE_POPULATIONS`, `OLD_POPULATIONS`) | No `zero_radiation` for molecules. |
| `populations_file` | removed (Q-100) | | | molecules.input col 4 | As for atoms: the populations come from `/molecules/<ID>/nv` of `restart.state_file`. |


## 4. Conversion rules where a key is not a rename

`rh-convert` (Q-72 c) reads the legacy files with the legacy setters, so a value is converted as the legacy run would have used it (`NOT_TRUE` is
`true`, B-101: the quirk becomes the proper value). It writes only the keywords that were set, because the cross-checks depend on which were set, plus
the derived pieces below. Relative paths are copied as written.

| Legacy | TOML | Rule |
|---|---|---|
| `--geometry` | `run.geometry` | always written, from `--geometry` (a keyword file needs it) |
| `--mode` | `run.mode` | written only when the mode is not `run` (`gcheck`, `ray`) |
| `ATOMS_FILE`, `MOLECULES_FILE` | `species.atoms`, `species.molecules` | the named list file is read; per line `active = true` iff the field is `ACTIVE`; `initial` is written when not `"lte"`, `active` when true (defaults are not written); the fourth column is `populations_file` only for `OLD_POPULATIONS`, otherwise dropped with a comment |
| `STARTING_J = OLD_J`, `J_FILE` | `restart.state_file`, `restart.j`, `output.j` | `J_FILE` is `output.j = true` always (a name other than `J.dat` is not kept); with `OLD_J` the same value is `restart.j = true` with `restart.state_file = "state.h5"` (a note says that it stands for the XDR files: the converted run reads the `state.h5` of a TOML run of the earlier configuration, not the XDR files; with `--to-state[=FILE]` it is `FILE` and the XDR files are converted into it, Q-107), `restart.imu_file = "Imu.dat"` is written with `PRD_ANGLE_DEP`, and every active atom gets `initial = "old_populations"` (legacy forces it; the line must name a populations file or the conversion fails as the run would; the file name is not kept) |
| `STARTING_J = NEW_J` | (no `[restart]`) | |
| `BACKGROUND_FILE` | `storage.background.store = "file"` and `.file` | `store = "file"` is written for a 1-D conversion, before `file` (Q-75); `"memory"` and no `file` for a 2-D or 3-D conversion with the default name (Q-160); `BACKGROUND_RAY_FILE` -> `ray.background_file` only if set |
| `KURUCZ_DATA = file` | `background.kurucz.line_lists` | the list file's names (`#` comments and blank lines dropped) as an array |
| `KURUCZ_PF_DATA`, `HMINUS_BF_DATA`, `GAUNT_FF_DATA` | `data.dir`, `data.*` | `data.dir` is always written: a path of the form `<d>/<standard name>` sets it to `d` and needs no per-table key (`../../Atoms` when no path is given: the legacy default of the tables and the Barklem tables); a path with another `d`, or a non-standard name, is its own key; the Barklem keys are written when `dir` is not `../../Atoms`, as the legacy reader always reads them there |
| `NRAYS`, `ANGLE_SET` (1-D) | `angles.set`, `angles.n_rays` | `NO_SET`: `set` omitted, `n_rays = NRAYS`; `SET_VERTICAL`, `SET_EDDINGTON`: `set` written, `NRAYS` dropped (legacy replaces it by 1); `SET_GAUSS_LOBATTO`: both; a multi-D set (legacy: warning, ignored): dropped, a comment says so |
| `NRAYS`, `ANGLE_SET` (2-D, 3-D) | `angles.set` (+ `n_inclination`, `n_azimuth`) | `NRAYS` is dropped (derived from the set; legacy warns in 3-D); `SET_GL_<n>X<m>` -> `set = "gl"`, `n_inclination = n`, `n_azimuth = m` |
| `NG_*` with `SOLVER = FIXED_POINT` | `solver.ng.*` | the same table as with `NG` |
| `PRD_ITER_LIMIT`, `PRD_NG_*`, `COLL_RELAX_*` (with `NG`) | `solver.ng.prd.*`, `solver.ng.collisional_relaxation.*` | as renames; with any other solver only the "off" values are accepted by legacy (`PRD_NG_ORDER = 0`, `PRD_ITER_LIMIT = 0`, `COLL_RELAX_NSTEP = 0`, `COLL_RELAX_FACTOR = 1`) and the converter drops them |
| `ITER_LIMIT` unset, `ERROR_LIMIT` set | `solver.error_limit` only | `iter_limit` is not written (it takes `error_limit` at run time, as legacy) |
| `ANDERSON_EXTRAPOLATE` unset | not written | the default is `"populations_rho"` in every geometry (S-16; `"all"` in 1-D before) |
| `PRD_DAMPING` unset | not written | default 0.7, 1.0 with `ng` |
| `S_INTERPOLATION` unset | not written | derived: `"bezier2_path"` in 2-D and 3-D, `"bezier3"` in 1-D (N-94); `S_INTERPOLATION = S_BEZIER3` written out stays `source = "bezier3"` |
| `BACKGROUND_ITER_LIMIT` unset | not written | derived (see `background.scattering.iter_limit`) |
| `BACKGROUND_DOUBLE` unset | not written | derived (`true` with `solve_ne = "iteration"` and a G solver) |
| `B_STRENGTH_CHAR` without `STOKES_INPUT` | dropped | legacy only warns "Ignoring value"; TOML makes it an error |
| `INTERPOLATE_2D`, `INTERPOLATE_3D`, `S_INTERPOLATION_LONGCHAR`, `ATMOS_ITOP` in the wrong geometry | dropped | legacy ignores silently; TOML makes them errors |
| `XDR_ENDIAN = FALSE` | `polarization.field_format = "native"` and, in 1-D, `ray.ascii_table = true` | the second is written in ray mode only |
| `RADRATE_OUTPUT`, `COLLRATE_OUTPUT`, `DAMPING_OUTPUT` | `output.radrate`, `.collrate`, `.damping` | `none` -> `false` (or not written), anything else -> `true`; the file name is not kept (legacy builds it from the atom ID) |
| `N_THREADS` | `run.threads` | `< 1` -> 1 (not written); legacy default 0 |
| `COOLING_OUTPUT`, `LIMIT_MEMORY`, `PRINT_CPU` | dropped | see section 6 |
| `ray.input` | `[ray]` | read only with `--mode=ray` (`rh-convert --mode=ray`), which also writes `mode = "ray"`, `restart.state_file`, `restart.j = true` and the atoms' `old_populations` (the mode makes `STARTING_J = OLD_J`). The given cosines only, never the derived one: 1-D `muz`; 2-D `mux muz`; 3-D `mux muy`; then the wavelength-index list as `wavelengths` (`[]` for a count of 0); `ascii_table = true` from `XDR_ENDIAN = FALSE` in 1-D; `background_file` only if `BACKGROUND_RAY_FILE` is set (outside ray mode it is named in a comment, "for ray mode only") |
| no keyword | `output.metals`, `.background`, `.jgas`, `.stats`, `run.stop_file`, `storage.prd_weights.store`, `storage.imu.store`, `non_ice_file` | written so that the converted run writes exactly the legacy run's files (a 2-D or 3-D conversion with the default `background.dat` and no `OLD_BACKGROUND = TRUE` keeps the three stores in memory instead, Q-160, with a note; `rh-convert --store=memory|file` chooses): `storage.prd_weights.store = "file"`, `storage.imu.store = "file"`, `output.metals`, `.background`, `.stats = true`, `output.j = true` (the keyword front end always writes its J file; a `J_FILE` other than `J.dat` is not kept, a comment says so), `output.opacity = true` for an `OPACITY_OUTPUT` other than `none` (the name is not kept), `output.jgas = true` with `PRD_ANGLE_DEP = PRD_ANGLE_APPROX`, and a comment for an `ATMOS_OUTPUT`, `GEOMETRY_OUTPUT` or `SPECTRUM_OUTPUT` other than the defaults (a TOML run has fixed names for them; the HDF5 files are not written by the converter, their defaults apply), and `run.stop_file = "STOP_RH"` (a keyword file run polls it) (open point 8, settled). For `non_ice = true` the converter writes `non_ice_file = "state.h5"` with a note (legacy reads `molecules.out` from the working directory, B-105; a TOML run reads the concentrations from a state file, Q-100). A Jgas.dat restart found in the working directory is not converted (legacy-only quirk, B-104); the converter says so (a note and a warning) when the file exists and `PRD_ANGLE_APPROX` is set: it cannot see whether the atoms with PRD lines are active, so it may say so for a run that would not have read it |

## 5. Checks

Every cross-check of `optionsFinish` (rows 1 to 34 cover the 42 rows of `keyword_checks.tsv`, 26 distinct conditions; rows 35 to 38 are the required-key, default and
enumeration rules) and of the atom, molecule and ray readers, and how it is expressed. **Structural**: unwritable in TOML, no code. **Kept**: a remaining check, same condition, message naming the TOML key.
**New**: stricter than legacy. Line numbers are those of the survey (`readinput.c` at 767ea75); the code is `optionsFinish` today. Where the legacy check collects
conflicts (warning per item, then one error), the TOML reader reports every conflict and fails once, as today.

### 5.1 optionsFinish

| # | Legacy (condition -> result) | In TOML | Kind |
|---|---|---|---|
| 1 | 274 keyword file cannot be opened | file cannot be opened or is not valid TOML (the parser reports line and column) | kept |
| 2 | 287 1-D, `NRAYS` unset: error | `angles.n_rays` required with `set = "gauss_legendre"` or `"gauss_lobatto"` | kept, narrowed: `vertical` and `eddington` need no count (Q-44 item 1) |
| 3 | 297 1-D `SET_VERTICAL` with `NRAYS != 1`: warning, `NRAYS := 1` | `n_rays` with `vertical` or `eddington`: error "n_rays is not used with angles.set = ..." | new (Q-44 plan); the converter drops `NRAYS` |
| 4 | 309 1-D `SET_GAUSS_LOBATTO`, `NRAYS` not 2 or 3: error (the code says "NRAYS must be 2 or 3"; the number of directions per hemisphere) | same, naming `angles.n_rays` | kept |
| 5 | 318 1-D `SET_EDDINGTON`, `NRAYS` not 0 or 1: warning, `NRAYS := 1`, muz = 1/sqrt(3) | as 3 | new |
| 6 | 330 1-D `ANGLE_SET` other than vertical, Gauss-Lobatto, Eddington: warning, ignored (Gauss-Legendre with `NRAYS`) | a multi-D set (`a2` ... `b8`, `gl`) in 1-D: error | new (Q-44 item 3) |
| 7 | 337, 345 2-D/3-D `SET_EDDINGTON`: error (Q-41) | `angles.set = "eddington"` in 2-D/3-D: error, same text | kept |
| 8 | 342 3-D `NO_SET`: error (2-D: fails later, in `anglequad`) | `angles.set` required in 2-D and 3-D | kept (2-D now at input) |
| 9 | 347 3-D `NRAYS > 0`: warning, ignored | `angles.n_rays` in 2-D/3-D: error | new |
| 10 | 362, 365, 368, 371 Ng order and delay >= 0; period >= 1 when order > 0 (also PRD) | range checks of `solver.ng.*` and `solver.ng.prd.*` | kept |
| 11 | 378 `PRD_DAMPING` not in (0, 1] | `prd.damping` | kept |
| 12 | 388, 393 `LAMBDA_REF` <= 0 (1-D), < 0 (multi-D) | `wavelengths.reference_nm` | kept |
| 13 | 407 field given and `B_STRENGTH_CHAR = 0`: warning | `polarization.field_file` without `b_char_tesla` (or 0): same warning | kept |
| 14 | 413 field given and `STOKES_MODE = NO_STOKES`: error | `polarization.mode = "none"` with `field_file`: error | kept |
| 15 | 427 no field, `B_STRENGTH_CHAR != 0`: warning | `b_char_tesla` without `field_file`: error | new |
| 16 | 434 no field, `FIELD_FREE`/`FULL_STOKES`, `BACKGROUND_POLARIZATION = FALSE`: error | `mode` other than `"none"` without `field_file` and `background_polarization = false`: error | kept |
| 17 | 447 `HYDROSTATIC` outside 1-D plane: error | `atmosphere.hydrostatic = true` with `run.geometry` other than `plane_1d`: error | kept |
| 18 | 474, 481 `ANDERSON_*` set with another solver, `NEWTON_*` likewise | `[solver.anderson]` only with `method = "anderson"`, `[solver.newton]` only with `"newton_krylov"` | **structural** |
| 19 | 499 `ERROR_LIMIT` set with `NG` or `FIXED_POINT`: error | `solver.error_limit` with `method = "ng"` or `"fixed_point"`: error | kept |
| 20 | 505 `ERROR_LIMIT <= 0` | same | kept |
| 21 | 519 Anderson or Newton-Krylov with neither limit: error | same | kept |
| 22 | 524 other solvers without `ITER_LIMIT`: error | `solver.iter_limit` required with `ng` and `fixed_point` | kept |
| 23 | 558 background-scattering ranges | `background.scattering.*` range checks | kept |
| 24 | 604 `NG_DELAY`/`NG_PERIOD` with a solver other than `NG` and `FIXED_POINT`; `PRD_NG_DELAY`/`PRD_NG_PERIOD` with any solver but `NG` | `[solver.ng]` only with `ng` and `fixed_point`; `[solver.ng.prd]` only with `ng` | **structural** |
| 25 | 613 Anderson or Newton-Krylov with `NG_ORDER != 0` | `[solver.ng]` not allowed there | **structural** |
| 26 | 625, 639 Anderson and Newton ranges (warning, counted, then error) | range checks of `solver.anderson.*`, `solver.newton.*`; each out-of-range key is an error message | kept |
| 27 | 652 G solver with `PRD_ITER_LIMIT != 0`; 660 `PRD_NG_ORDER != 0` | `[solver.ng.prd]` only with `ng` | **structural** |
| 28 | 668 `COLL_RELAX_FACTOR != 1`; 675 `COLL_RELAX_NSTEP != 0` with a G solver | `[solver.ng.collisional_relaxation]` only with `ng` | **structural** |
| 29 | 682 G solver with `HYDROSTATIC = TRUE` | `atmosphere.hydrostatic = true` with `method` other than `"ng"`: error | kept (open point 4: structural if it moved into `[solver.ng]`) |
| 30 | 689 G solver with `LIMIT_MEMORY = TRUE` | the keyword is gone (J stays in memory) | dropped |
| 31 | 696 G solver, `SOLVE_NE = ITERATION`, `OLD_BACKGROUND` | `chemistry.solve_ne = "iteration"`, `method` other than `"ng"`, `storage.background.reuse = true`: error | kept |
| 32 | 703 same with `NON_ICE` | same with `chemistry.non_ice = true` | kept |
| 33 | 716 same with `BACKGROUND_DOUBLE = FALSE` set (else forced `TRUE`) | `storage.background.double_precision = false` set in that case: error; unset: `true` | kept |
| 34 | 726 total of the counted conflicts | one error "solver.method = ...: N settings conflict with it" after the individual messages | kept |
| 35 | required keywords missing ("Missing input value for required keyword") | the required keys of section 2 | kept |
| 36 | default rules: `PRD_DAMPING` 1.0 with `NG`; `PRD_ITER_LIMIT` 0 unless `NG`; `ANDERSON_EXTRAPOLATE` `POPULATIONS_RHO` (S-16); `BACKGROUND_ITER_LIMIT`; `ITER_LIMIT` from `ERROR_LIMIT` | as defaults (tables) | kept |
| 37 | `setAngleSet`, `setStokesMode`, ... unknown enumeration value: error | unknown string: error naming the allowed values | kept |
| 38 | `S_PARABOLIC`, `DELO_PARABOLIC`: removed, error with advice | unknown value; the message keeps the advice | kept |

Rows 3, 5, 6 and 9 follow the plan of Q-44 (a wishlist item): TOML is new, so the stricter rule costs no compatibility, and the legacy front end (`rh-convert`, `keyword-final`) keeps its warnings.

### 5.2 New checks of the TOML reader (no legacy counterpart)

| Condition | Message (sketch) |
|---|---|
| unknown table or key; wrong type; value not in the allowed set | names the key, its type or the allowed values |
| `atmosphere.itop_file` outside 1-D | only for plane_1d |
| `formal_solution.interp_2d` outside 2-D, `interp_3d` outside 3-D, `source_longchar` in 1-D | only for that geometry |
| `[ray]` outside `mode = "ray"`; `mode = "ray"` without `[ray]`; missing keys of `[ray]` for the geometry; a key of another geometry | `[ray]` is for run.mode = "ray" (at the line of its first key); a missing key is named; "is for plane_2d and plane_3d only" |
| `[ray]` together with `[[output.rays]]`; `[[output.rays]]` in gcheck mode or an empty array | one error each, at the line of the array (Q-80 b); the geometry `columns` refuses `[[output.rays]]` too |
| `[[output.rays]]` entry: direction missing, out of range or of another geometry; unknown key; `name` empty, over 63 characters, with a `/`, a name at the root of `rays.h5`, an output of the run or a configured file, or the `name` of an earlier entry | the reader's texts with the line and `output.rays[n]`; the checks against the species files, the named input, store and restart files and the resolved paths are made in the program before the run's work (`rhCheckRayNames`, Q-80 b) |
| `run.mode = "ray"` without `restart.state_file` or `restart.j = true` | `run.mode = "ray" needs restart.state_file and restart.j = true` (ray mode starts from the state of a main run; the legacy `solveray` set `OLD_J`) |
| command line and file disagree on `run.geometry` or `run.mode`; no geometry for a TOML file without `run.geometry`; a gcheck option outside gcheck mode | an error naming both values; (`rh-convert` of a keyword file: "legacy keyword files need --geometry"); usage error 64 "option '--steps' is for gcheck mode only" |
| `run.mode = "gcheck"` (file or `--mode=gcheck`) with `solver.method` other than `"fixed_point"` | "gcheck mode checks the map G of solver.method = \"fixed_point\" (now ...)" |
| `restart.j_file`, `restart.jgas_file`, species `populations_file` or `radrate_file` | "has been removed", naming `restart.state_file` (Q-100) |
| `restart.j` or `restart.jgas` without `restart.state_file`; `restart.state_file` that nothing uses; `initial = "old_populations"` without it | each says what is missing or unused |
| `restart.j = true` with an active atom whose `initial` is not `"old_populations"` | legacy forces it (`readAtomicModels`); here the converter writes it and a hand-written file must say it |
| `storage.background.file` or `reuse` with `store = "memory"` | needs the file store |
| `chemistry.non_ice = true` without `non_ice_file` | B-105 |
| `angles.n_inclination`/`n_azimuth` without `set = "gl"`; `set = "gl"` without them | |
| `polarization.field_format`, `b_char_tesla` without `field_file` (the second is row 15) | |
| `abundances.override` / `scale` before F-13/F-14 | unknown key |
| `restart.*` and `output.*` paths: not opened here (the writer/reader reports) | not a check |

### 5.3 Atom, molecule and ray lists

| Legacy (`readAtomicModels`, `readMolecularModels`, `solveray`) | In TOML | Kind |
|---|---|---|
| atom list file cannot be opened | the atom file cannot be opened (reported when read) | kept |
| 0 atoms accepted (B-90) | at least one entry in `species.atoms` | new |
| first atom is not hydrogen (`strstr(ID, "H ")`) | same check on the atom ID of `atoms[0]`, exact | kept (B-62 question open) |
| duplicate atom ID (substring match) | same, exact | kept |
| unknown initial solution; `ACTIVE`, `OLD_POPULATIONS` by substring (B-101) | `initial` and `active` have their types: **structural** | structural |
| `PASSIVE` with `ZERO_RADIATION` | `active = false` with `initial = "zero_radiation"`: error, same text | kept |
| passive hydrogen with `OLD_POPULATIONS` | same text | kept |
| `OLD_POPULATIONS` without a file | `restart.state_file` required with `initial = "old_populations"` (Q-100; `populations_file` is removed) | kept |
| populations file with `LTE_POPULATIONS` (passive: warning; active: ignored) | no per-atom file in TOML (Q-100); `populations_file` is refused | new |
| active atoms forced to `OLD_POPULATIONS` with `OLD_J` | `restart.j` check (5.2) | kept, moved |
| molecules: count < 1; first is not exactly H2; duplicate; H2 not `molecules[0]` | same, on the molecule IDs | kept |
| molecules: unknown initial solution (only `OLD_POPULATIONS`, `LTE_POPULATIONS`) | `initial` allows `"lte"` and `"old_populations"`: **structural** | structural |
| `ray.input`: `muz` in (0, 1]; 2-D `mux` in (-1, 1), `muz` in (0, 1], `mux^2 + muz^2 <= 1 + MU_SUMSQ_TOL`; 3-D `mux`, `muy` in (-1, 1), `mux^2 + muy^2 < 1` (B-34) | range checks of `ray.muz`, `ray.mux`, `ray.muy` | kept |
| `ray.input`: wavelength count and indices (`fscanf` to the end of the file) | `ray.wavelengths` is an array; indices checked against the grid right after `SortLambda` (legacy: in the loop that writes them, after the solve) | kept, earlier |
| `ray.input`: a negative count (legacy: accepted, `Nspect = -1`); a non-integer index or a comment after the indices (legacy: looped forever); more indices than the count (legacy: written past the end of the array) | the keyword reader of `ray.input` stops with an error for each (the messages name the program, `argv[0]`, as before); in TOML the type of `wavelengths` does it | new |

## 6. Dropped and replaced keywords

Five of the 92 keywords have no key. Every other keyword maps to exactly one key (`mapping.tsv`).

| legacy keyword | legacy default | fate | reason |
|---|---|---|---|
| `ATOMS_FILE` | `(none)` | replaced | the file `atoms.input` becomes the array `species.atoms`; the converter reads the file named by the keyword |
| `MOLECULES_FILE` | `(none)` | replaced | the file `molecules.input` becomes the array `species.molecules`; the converter reads the file named by the keyword |
| `COOLING_OUTPUT` | `none` | dropped | parsed into `input.coolingFile` and used nowhere (Q-69); the legacy front end warns "ignored" |
| `LIMIT_MEMORY` | `FALSE` | dropped | J and the profiles stay in memory; storage policies replace it (LIBRARY §7, Q-76 (c)); the legacy front end ignores it and warns once for `LIMIT_MEMORY = TRUE` ("LIMIT_MEMORY is ignored: J and the line profiles are kept in memory"; Q-76 a); `rh-convert` drops it with a warning |
| `PRINT_CPU` | `0` | dropped | always-on statistics replace `time.out` and the CPU timer (LIBRARY §3.9, Q-79 a): `stats.toml` is `output.stats`; the keyword is a no-op that warns once when TRUE ("PRINT_CPU is no longer used: run statistics go to stats.toml"); `rh-convert` drops it |

## 7. Examples

Both are real regression cases; the legacy files are shown without comment lines and blank lines (the shipped files are mostly comments). The TOML files
are what `rh-convert` writes from them (Q-72 c; the species arrays are the generated ones of the list files), the 2-D one with the shipped `atoms.input` and `molecules.input`; the
run with each of them is byte-identical to the run from the keyword file (`run_tests.py --exact-all`). Comments are only on what the conversion dropped.

### 7.1 One-dimensional Ca II (`examples/rhf1d`, regression case `1d/fieldfree`)

H (passive, LTE) and 10 other passive metals, Ca II active from zero radiation with PRD, 12 molecules, a magnetic field read in field-free mode,
5 Gauss-Legendre rays, Anderson (the default). The shipped example is the case itself: `fieldfree` sets only `STOKES_MODE = FIELD_FREE`, which it already has.

`keyword.input`:

```
ATMOS_FILE = ../../Atmos/FALC_82.atmos
ABUND_FILE = ../../Atoms/abundance.input
NRAYS = 5
ATOMS_FILE = atoms.input
MOLECULES_FILE = molecules.input
N_MAX_SCATTER = 2
I_SUM = -1
N_MAX_ITER = 25
ITER_LIMIT = 1.0E-2
PRD_N_MAX_ITER = 3
PRD_ANGLE_DEP = PRD_ANGLE_AVER
J_FILE          = J.dat
STARTING_J      = NEW_J
BACKGROUND_FILE = background.dat
OLD_BACKGROUND  = FALSE
KURUCZ_PF_DATA = ../../Atoms/pf_Kurucz.input
KURUCZ_DATA = kurucz.input
SPECTRUM_OUTPUT = spectrum.out
OPACITY_OUTPUT  = opacity.out
RADRATE_OUTPUT  = radrate.out
COLLRATE_OUTPUT = collrate.out
DAMPING_OUTPUT  = damping.out
VMICRO_CHAR = 3.0
VMACRO_TRESH = 0.0
S_INTERPOLATION = S_BEZIER3
S_INTERPOLATION_STOKES = DELO_BEZIER3
VACUUM_TO_AIR = TRUE
STOKES_INPUT = ./FALC_82_500G_45.B
STOKES_MODE = FIELD_FREE
B_STRENGTH_CHAR = 0.05
N_THREADS = 4
```

`atoms.input` (12 atoms; the shipped file also has `#` header lines):

```
12
../../Atoms/H_6.atom        PASSIVE     LTE_POPULATIONS
../../Atoms/C.atom	      PASSIVE     LTE_POPULATIONS
../../Atoms/O.atom          PASSIVE     LTE_POPULATIONS
../../Atoms/Si.atom	      PASSIVE     LTE_POPULATIONS
../../Atoms/Al.atom	      PASSIVE     LTE_POPULATIONS
../../Atoms/CaII.atom       ACTIVE      ZERO_RADIATION    pops.CA.out
../../Atoms/Fe.atom	      PASSIVE     LTE_POPULATIONS
../../Atoms/He.atom         PASSIVE     LTE_POPULATIONS
../../Atoms/Mg.atom         PASSIVE     LTE_POPULATIONS
../../Atoms/N.atom	      PASSIVE     LTE_POPULATIONS
../../Atoms/Na.atom         PASSIVE     LTE_POPULATIONS
../../Atoms/S.atom	      PASSIVE     LTE_POPULATIONS
```

`molecules.input`: 12 lines, all `PASSIVE LTE_POPULATIONS`:

```
12
../../Molecules/H2.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/H2+.molecule     PASSIVE    LTE_POPULATIONS
../../Molecules/C2.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/N2.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/O2.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/CH.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/CO.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/CN.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/NH.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/NO.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/OH.molecule      PASSIVE    LTE_POPULATIONS
../../Molecules/H2O.molecule     PASSIVE    LTE_POPULATIONS
```

`kurucz.input`: one line, `## ../../Atoms/Kurucz/gf0620.10`, commented out, so no line list is read.

The TOML (`CONFIG` of the same run):

```toml
# RH configuration for plane_1d, converted by rh-convert from keyword.input,
# atoms.input, molecules.input, kurucz.input.
# kurucz.input names no line lists.

[run]
geometry = "plane_1d"
threads = 4
stop_file = "STOP_RH"

[atmosphere]
file = "../../Atmos/FALC_82.atmos"

[abundances]
file = "../../Atoms/abundance.input"

[angles]
n_rays = 5

[wavelengths]
vacuum_to_air = true

[lines]
vmicro_kms = 3.0
vmacro_threshold_kms = 0.0

[background.scattering]
n_max_scatter = 2

[data]
dir = "../../Atoms"

[formal_solution]
source = "bezier3"
source_stokes = "delo_bezier3"

[polarization]
mode = "field_free"
field_file = "./FALC_82_500G_45.B"
b_char_tesla = 0.05

[prd]
n_max_iter = 3
angle_dependence = "averaged"

[solver]
n_max_iter = 25
iter_limit = 0.01
i_sum = -1

[storage.background]
store = "file"
file = "background.dat"
reuse = false

[storage.prd_weights]
store = "file"

[storage.imu]
store = "file"

[output]
opacity = true
radrate = true
collrate = true
damping = true
metals = true
background = true
j = true
stats = true

[species]
atoms = [
  { file = "../../Atoms/H_6.atom" }, { file = "../../Atoms/C.atom" },
  { file = "../../Atoms/O.atom" }, { file = "../../Atoms/Si.atom" },
  { file = "../../Atoms/Al.atom" },
  # atoms.input also names pops.CA.out (an output name; ignored)
  { file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" },
  { file = "../../Atoms/Fe.atom" }, { file = "../../Atoms/He.atom" },
  { file = "../../Atoms/Mg.atom" }, { file = "../../Atoms/N.atom" },
  { file = "../../Atoms/Na.atom" }, { file = "../../Atoms/S.atom" },
]
molecules = [
  { file = "../../Molecules/H2.molecule" }, { file = "../../Molecules/H2+.molecule" },
  { file = "../../Molecules/C2.molecule" }, { file = "../../Molecules/N2.molecule" },
  { file = "../../Molecules/O2.molecule" }, { file = "../../Molecules/CH.molecule" },
  { file = "../../Molecules/CO.molecule" }, { file = "../../Molecules/CN.molecule" },
  { file = "../../Molecules/NH.molecule" }, { file = "../../Molecules/NO.molecule" },
  { file = "../../Molecules/OH.molecule" }, { file = "../../Molecules/H2O.molecule" },
]
```

What the conversion did that is not a rename: `NRAYS` with no `ANGLE_SET` gives only `n_rays`; `data.dir` is written always (`../../Atoms`, from the table paths); `KURUCZ_DATA`'s list file names no lines, so `line_lists` is not written; `STARTING_J = NEW_J` is the absence of `[restart]`; `BACKGROUND_FILE` is `storage.background.file` with `store = "file"`, and the two other stores are written as files too (`storage.prd_weights`, `storage.imu`), so that the converted run writes the legacy file set (1-D, and 2-D or 3-D with another name or `OLD_BACKGROUND = TRUE`; with `background.dat` a 2-D or 3-D conversion writes `store = "memory"` for the three and no `file`, with a note, Q-160); `RADRATE_OUTPUT` and the other two switches become booleans; `metals`, `background`, `j` and `stats` are `true` (a keyword file run writes `metals.out`, `brs.out`, `J.dat` and `stats.toml` in every run; `molecules.out` is always written by a TOML run, so it has no key); `run.stop_file = "STOP_RH"` (a keyword file run polls it); `ATOMS_FILE`/`MOLECULES_FILE` are gone; the fourth column of the Ca II line is dropped (an output name). `PRINT_CPU` is not set in the shipped example; where it is, the conversion drops it with a comment (the 2-D example below). Floats are in the shortest form that reads back (`1.0E-2` is `0.01`). `solver.method`, `prd.damping` and `solver.anderson.*` are not written: not set. `output.jgas` is not written: the run has no hybrid PRD.

### 7.2 Two-dimensional, Anderson, full Stokes (`examples/rhsc2d`, regression case `2d/fullstokes`)

The shipped 2-D example plus the settings of the regression case `fullstokes` (`STOKES_INPUT`, `STOKES_MODE = FULL_STOKES`), and, added here to make Anderson and its limits
explicit, `B_STRENGTH_CHAR`, `SOLVER`, `ANDERSON_DEPTH`, `ANDERSON_EXTRAPOLATE`, `ERROR_LIMIT` and `PRINT_CPU = TRUE` (the last block of lines; the shipped examples no longer set `PRINT_CPU`, which would warn). `atoms.input` is the 1-D one with `H.atom` in
place of `H_6.atom` (12 atoms); `molecules.input` is the 1-D one plus `MgH` (13 molecules). Their TOML form is at the end of the file below.

`keyword.input`:

```
ATMOS_FILE = ../../Atmos/FALC_03x82.atmos
ABUND_FILE = ../../Atoms/abundance.input
ANGLE_SET = SET_GL_3X2
ATOMS_FILE = atoms.input
MOLECULES_FILE = molecules.input
N_MAX_SCATTER = 3
I_SUM = -1
N_MAX_ITER = 25
ITER_LIMIT = 1.0E-2
PRD_N_MAX_ITER = 3
PRD_ANGLE_DEP = FALSE
XRD = FALSE
J_FILE          = J.dat
STARTING_J      = NEW_J
BACKGROUND_FILE = background.dat
KURUCZ_PF_DATA = ../../Atoms/pf_Kurucz.input
OPACITY_OUTPUT  = opacity.out
RADRATE_OUTPUT  = radrate.out
COLLRATE_OUTPUT = collrate.out
DAMPING_OUTPUT  = damping.out
VMICRO_CHAR = 3.0
VMACRO_TRESH = 1.0E-1
LAMBDA_REF = 0.0
VACUUM_TO_AIR = TRUE
S_INTERPOLATION = S_BEZIER3
INTERPOLATE_2D = BEZIER_2D
S_INTERPOLATION_LONGCHAR = S_LINEAR
N_THREADS = 0

STOKES_INPUT = field_2d.B
STOKES_MODE = FULL_STOKES
B_STRENGTH_CHAR = 0.1
SOLVER = ANDERSON
ANDERSON_DEPTH = 8
ANDERSON_EXTRAPOLATE = POPULATIONS_RHO
ERROR_LIMIT = 1.0E-3
PRINT_CPU = TRUE
```

The TOML:

```toml
# RH configuration for plane_2d, converted by rh-convert from keyword.input,
# atoms.input, molecules.input.

[run]
geometry = "plane_2d"
stop_file = "STOP_RH"

[atmosphere]
file = "../../Atmos/FALC_03x82.atmos"

[abundances]
file = "../../Atoms/abundance.input"

[angles]
set = "gl"
n_inclination = 3
n_azimuth = 2

[wavelengths]
reference_nm = 0.0
vacuum_to_air = true

[lines]
vmicro_kms = 3.0
vmacro_threshold_kms = 0.1

[background.scattering]
n_max_scatter = 3

[data]
dir = "../../Atoms"

[formal_solution]
source = "bezier3"
source_longchar = "linear"
interp_2d = "bezier"

[polarization]
mode = "full_stokes"
field_file = "field_2d.B"
b_char_tesla = 0.1

[prd]
n_max_iter = 3
angle_dependence = "averaged"
xrd = false

[solver]
method = "anderson"
n_max_iter = 25
iter_limit = 0.01
error_limit = 0.001
i_sum = -1

[solver.anderson]
depth = 8
extrapolate = "populations_rho"

[storage.background]
store = "file"
file = "background.dat"

[storage.prd_weights]
store = "file"

[storage.imu]
store = "file"

[output]
opacity = true
radrate = true
collrate = true
damping = true
metals = true
background = true
j = true
stats = true

# N_THREADS = 0: not written (one thread is the default)
# PRINT_CPU = TRUE: dropped (run statistics go to stats.toml)

[species]
atoms = [
  { file = "../../Atoms/H.atom" }, { file = "../../Atoms/C.atom" }, { file = "../../Atoms/O.atom" },
  { file = "../../Atoms/Si.atom" }, { file = "../../Atoms/Al.atom" },
  # atoms.input also names pops.CA.out (an output name; ignored)
  { file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" },
  { file = "../../Atoms/Fe.atom" }, { file = "../../Atoms/He.atom" },
  { file = "../../Atoms/Mg.atom" }, { file = "../../Atoms/N.atom" },
  { file = "../../Atoms/Na.atom" }, { file = "../../Atoms/S.atom" },
]
molecules = [
  { file = "../../Molecules/H2.molecule" }, { file = "../../Molecules/H2+.molecule" },
  { file = "../../Molecules/C2.molecule" }, { file = "../../Molecules/N2.molecule" },
  { file = "../../Molecules/O2.molecule" }, { file = "../../Molecules/CH.molecule" },
  { file = "../../Molecules/CO.molecule" }, { file = "../../Molecules/CN.molecule" },
  { file = "../../Molecules/NH.molecule" }, { file = "../../Molecules/NO.molecule" },
  { file = "../../Molecules/OH.molecule" }, { file = "../../Molecules/H2O.molecule" },
  { file = "../../Molecules/MgH.molecule" },
]
```

Here `NRAYS` is absent (derived from the set), `SET_GL_3X2` became `set = "gl"` with its two integers, `N_THREADS = 0` is the default of one thread and is not written (a comment says so), `PRINT_CPU = TRUE` is dropped (a comment says where the statistics go), `SOLVER = ANDERSON` is written because it was set, and `J_FILE` and `BACKGROUND_FILE` give today's scratch behaviour (`output.j`, `storage.background.store = "file"` and `file`, with the same for the PRD weights and the Imu). The keys that have no keyword (`data.dir`, the three stores, `metals`, `background`, `stats`, `run.stop_file`) are written by the converter so that the twin runs as the keyword file does; a new TOML run would leave `j` and the stores out, keep everything in memory and ask for the analysis files and `stats` only if it wants them.

## 8. Open points

Each is a naming or structure choice I was unsure about: my pick, the alternative.

1. **Geometry values.** Pick `"plane_1d"`, `"plane_2d"`, `"plane_3d"` (snake_case, enumerations as for the rest). Alternative: `"1d-plane"` as in the example of LIBRARY §3.1; that text is an example, not a decision, so I did not take it as one.
2. **Angle sets.** Pick `angles.set = "gl"` with `n_inclination` and `n_azimuth` as integers (typed, nothing to parse), and `"gauss_legendre"` for the 1-D default (legacy `NO_SET`). Alternatives: keep the string `"gl_3x2"` (closer to the legacy value, a parser inside the reader); or a list of mu and weights (Q-44's remark about F-5, a physics-option change, not in this step). TOML also follows the stricter Q-44 rules (no `n_rays` with the one-ray sets, no multi-D set in 1-D).
3. **Units in key names.** Pick the suffix for dimensional quantities (`vmicro_kms`, `reference_nm`, `b_char_tesla`, `metallicity_dex`), and `vmacro_threshold_kms` (fixes the `TRESH` typo). Alternative: the legacy names with the unit in a comment (`vmicro_char`): shorter, the unit is then only in the documentation.
4. **`hydrostatic` and the Ng table.** Pick `atmosphere.hydrostatic` with a remaining check against the G solvers (LIBRARY §7 calls it "a 1-D step of the NG solver"). Alternative: `[solver.ng] hydrostatic`, structural for `anderson` and `newton_krylov` but then wrong for `fixed_point`, which shares `[solver.ng]` for its Ng control. Related: `fixed_point` using `[solver.ng]` keeps one key per legacy `NG_*` keyword; the alternative `[solver.fixed_point]` would give `NG_ORDER` two TOML homes.
5. **F-13 and F-14 in the schema.** Pick `[abundances.override]` (a sub-table: `Fe = 7.30`) and `abundances.scale`. Alternative: element symbols directly in `[abundances]` as written in F-13 and LIBRARY A3: terser, but element symbols and schema keys then share one namespace and a typo in a key name would read as an element.
6. **Exports and fixed names.** *(Superseded by Q-99: booleans `metals`, `background`, `j`, `jgas`, `opacity`, `radrate`, `collrate`, `damping`; the XDR files have fixed names; the HDF5 files have names.)* Pick booleans for `metals`, `molecules`, `brs` and file names for `j_file`, `jgas_file`; the other outputs keep fixed names (survey P5-9, my call there). `J20.out` has no name of its own and sits next to `J.dat`. Alternative: a name for every file (`input.out`, `flux.out`, `pops.XX.out`, ...): flexible, 25 more keys.
7. **List defaults.** Pick `active = false` and `initial = "lte"` as defaults in `species.atoms` and `species.molecules`, so that the passive entries of an example are a few words each. Alternative: both required, as the legacy columns are (more to type; no "why is this passive" question for a missing key).
8. *Settled (main session, 2026-12-04): the converter reproduces the legacy file set, and the Q-72 (c) test compares every file (`--exact-all`).* **Converted runs and scratch files.** The converter writes what the keywords say, so a converted run keeps the background in the file store (`BACKGROUND_FILE` was set), but PRD weights and Imu in memory, and no `metals.out`, `molecules.out`, `brs.out` analysis copy. The numbers are the same, the file set differs from the legacy run. Alternative: write `store = "file"` for all three and the exports `true` when converting, to reproduce the file set exactly (the byte-identical test of Q-72 c compares spectra and results, not scratch files [needs your decision on what it compares]).
9. **`solver.i_sum` default.** Pick `-1` (every shipped example sets it; the code documents it as the usual choice) instead of required. Alternative: required, as legacy.
10. *Settled (main session): strict, as picked; the user's rule for conflicting keywords is to stop with a clear error, never to override silently.* **Strictness.** TOML is stricter than legacy: unknown keys, keys that legacy only warns about and ignores (rows 3, 5, 6, 9, 15 of section 5), and keys of the wrong geometry are errors, and the converter drops them with a comment. Integers are accepted for floats. Alternative: warnings as in legacy, which is the "silent override" the keyword-validation rule excludes.

## 9. Not mapped, not checked

- **Everything mapped.** All 92 keywords have a key or a stated fate (section 6); the three input files and `ray.input` have their fields in `species.atoms`, `species.molecules` and `[ray]`.
- **Not in TOML on purpose**: the command line (`-i`, `-l`, `-q`, `-s`, `--geometry`, `--mode`, the gcheck options); `contribute.input` and `flow.input` (`backgrcontr` and `chartflow` are retired, Q-C, and removed in Q-73 c); the `[checkpoint]` table of LIBRARY §3.8 (phase 6).
- **[unverified]**: that `BACKGROUND_*` (N-51) is 1-D only (the keyword documentation says so, `options.c` does not check it, I did not trace the code); the wording of `NON_ICE` (the code reads `molecules.out` with it; I did not trace what ICE stands for in `readMolecules`); that `tomlc17` implements TOML v1.0 with arrays of inline tables and integer/float distinction as assumed (not checked; version and licence are checked in the first commit of Q-72 b); the exact spelling of the thread environment variable of LIBRARY §7.
- **Order of keys in a file** is free; `rh-convert` writes the table order of section 3.
- **`--show-config`** (Q-72 b) is not designed here beyond "effective values, derived values as comments".
