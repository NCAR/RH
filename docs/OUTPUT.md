# Output files: the schema of the HDF5 files and the XDR files they replace

**Status: written by Q-99** (`src/io/h5*.c`, `src/geometry/*/h5result.c`; the writers and this file agree, and
`tests/rhtest/` compares the files with the XDR files of an old keyword run by value). This is the one place where the
datasets of the HDF5 files are documented. The design is `claude/RH/evidence/q94/proposal.md` (sections 1, 2, 9, 10).
`rh` reads TOML only (Q-123) and writes the HDF5 files (names from `[output]`, in `output.dir`) and, since Q-100, no
XDR file: its restarts read `state.h5` (section "Restarting from state.h5" below). The XDR files are those of an old
keyword run, made by the git tag `keyword-final` (the last commit whose `rh` runs keyword files), an earlier build of
this fork or upstream RH; `rh-convert` writes them for a conversion (`--to-state`) and `rhanalyze` reads them. The words
"keyword run" and "(keyword run)" below mean such a run.

The tables below are generated from `tests/rhtest/schema.py` (`python3 -m rhtest.schema`, run in `tests/`), the single
source of the names, dimensions and units that the reader uses; `tests/unit/test_quantities.py` fails if this file is
not current. Edit the schema, regenerate, paste.

## Conventions

- **Keys.** A key is the HDF5 path, prefixed by the file without extension (`result/spectrum/I` is `/spectrum/I` of
  `result.h5`); an attribute is `group@name` (`result/run@xrd`). `<ID>` is an atom or molecule ID, trimmed (the atom
  IDs of the XDR file names: `CA`, `H`).
- **Four files**, names from `[output]` (`result_file`, `state_file`, `diagnostics_file`, `rays_file`; `"none"` skips):
  `result.h5` (what the run computed that an analysis wants), `state.h5` (what a restart reads, and the populations and
  rates), `diagnostics.h5` (opt-in), `rays.h5` (ray mode and `[[output.rays]]`). The tables list the first three (and the XDR-only fields); the
  ray files are in their own section.
- **Files and reproducibility.** A file is written as `<name>.tmp`. `state.h5`, `result.h5` and `diagnostics.h5`
  are renamed in that order, each when it is complete, so that a later failure leaves the earlier files in place. A
  failure of `diagnostics.h5` (opt-in) is a warning: the run goes on, no `.tmp` is left, and a `diagnostics.h5` of an
  earlier run is removed. A failure of `state.h5` or `result.h5` stops the run; when `result.h5` fails, `state.h5`
  stays (the message says so, and a run can restart from it) and an earlier `result.h5` is removed. A file of an earlier run whose key is now `"none"` is not
  touched: it stays as it was (and may no longer match the run), so a directory that is reused should be cleared.
  `rays.h5` is built in steps (`rays.h5.tmp`) and renamed when the last ray has added its group. The files have no
  time stamps: the file creation list and the object lists turn the times off (`H5Pset_obj_track_times`, the root
  group's included), and the format bounds are fixed (V110). Two runs of the same configuration on the same machine
  and HDF5 write the same bytes. `/provenance` records the thread count and the platform, so the bytes differ between
  thread counts and between machines; the data (every dataset outside `/provenance`) are those of the numbers the
  run gives, which agree between thread counts to about 1e-12 (relative), as the XDR files do (`e2e_hdf5_writers`
  compares 1 and 4 threads at 1e-9).
- **What `/provenance` reveals.** It records the configuration text, and the paths of the input files and the
  compiler flags of the build, as given in the configuration (they are the user's own): a file that is shared
  publicly may reveal directory names. An input that the configuration sets to `"none"` is recorded as `not used`.
- **The files a run started from (Q-117).** A TOML run that starts from files of an earlier run (`restart.state_file`,
  `restart.jgas` which reads the Jgas of that file, `restart.imu_file`) hashes them as inputs, under the roles
  `restart_state`, `restart_jgas` and `restart_imu` (with `_path` as for the others), and copies the identity of the
  earlier run into the group `/provenance/restart_source`, so that the outputs carry the chain of runs even when the
  restart file is overwritten (the default `state.h5` is). The attributes without a prefix describe the state file; the
  Jgas file and the Imu file get the same with the prefix `jgas_` and `imu_` when they are other files than the state file.
  `path`, `sha256`, `identity` (`rh`: the file has a `/provenance`; `none`: it has not, as the older binary `Jgas.dat`
  and `Imu.dat`, which have the path and the hash only), and for `rh` the `config_sha256` and `git_describe` of that file
  (`/provenance` and `/provenance/build`), `segments_count` and `segments_table` (its `/provenance/segments`) and `exact`
  (its `/provenance/run@exact`). A run without restart files has no such inputs and no group (so a straight run is
  unchanged). A `--restart` from a checkpoint (Q-113) does not read the restart files, the checkpoint supersedes them:
  one that is **gone** is no reason to refuse (`restart_*` is then not an input of this process, and the group is taken from
  the checkpoint, so the chain stays), one that is **there and has changed** since the checkpoint's run is refused like
  any changed input (`the input restart_state differs`, status 70). The Imu file of a file store that restarts from
  `Imu.dat` itself is not hashed: that store updates the file in place.
- **The segments of the run (Q-113).** Every HDF5 file that has a `/provenance` group carries the segments of the run
  in it: the group `/provenance/segments` with the attributes `count` (int) and `table` (text: a header line, then one
  tab-separated line per segment), and `/provenance/run@exact` (int8, 0 or 1). A segment is one process that worked on the
  solution; its line has `first_iteration` and `last_iteration` (the iterations of the log it did), `threads`, `build` (the
  version, compiler and build type), `cpu_model`, `c_library` and `start`: `fresh` (the first segment), `exact` (from a
  checkpoint of the exact level), `compact` (from one of the compact level, Q-115: its iterations are counted from 1, the first line
  of the segment is 1), `rerun` or `converted` (below).
  `exact = 1` says the numbers are those of the run that was never stopped: no segment has other threads, another CPU
  model or another C library than the one before it (and none started from a compact checkpoint or was converted). Another
  build is refused at the restart, so the builds of the segments differ only in a way that does not matter. A run that never
  checkpointed or restarted has one row: `fresh`, its first iteration (1) and the last it did, and `exact = 1`.
  Every checkpoint carries the table of its segments so far, with the last line's `last_iteration` the checkpoint's own,
  so that a run that is killed and restarted has the table of the checkpoint it restarted from (a segment that was lost to
  the kill is not in it). The choices for the files of the other writers:
  - `result.h5`, `state.h5`, `diagnostics.h5`, the ray file of `[[output.rays]]`: the row of the run, its iterations as
    above (the ray file of a run that did iterate has the main run's; a ray-mode run, which does none, has 0 and 0).
  - `columns.h5` (the column mode): one row for each process that worked on the file. The first run has one `fresh` row with
    iterations 0 and 0 (the iterations are per column: `/columns/niter`); a `columns.rerun` that solves something adds a
    row `rerun` (0 and 0) and rewrites the table; a re-run that solves nothing leaves the file as it was. Another thread
    count in the re-run gives `exact = 0`.
  - the files of `rh-convert --to-state` (`state.h5`, `converted_result.h5`, `converted_rays.h5`): one row, `converted`, 0 and 0, with
    `exact = 0` (the numbers come from another program, and the file says that its inputs are not vouched for).
  - gcheck mode writes no HDF5 file.
- **A converted file (Q-107).** `state.h5` (and `result.h5`) made by `rh-convert --to-state` from the files of a keyword run
  carries the hashes of the inputs as they are at conversion time, which may differ from those of the old run, and says so:
  `/provenance@converted_from = "keyword run"`, `/provenance@inputs_vouched = 0` (int), and the group `/provenance/converted`
  with, for each legacy file read, `<role>` (SHA-256 of its bytes, or `unhashed:` and a hash of path and size above 256 MiB),
  `<role>_path` (as given) and `<role>_size` (bytes; roles `J`, `J20`, `Jgas`, `pops_<ID>`, `pops_mol_<n>`, `radrate_<ID>`,
  `molecules`, `spectrum`, `atmos`, `input`, `geometry`, `flux`, and for the ray files `ray_<file name>`); `check_grid`, `check_atmosphere`, `check_byte_order`, and for `result.h5` `check_run`, `check_spectrum`, `check_geometry`, `check_flux`, `check_result_files`, and for `rays.h5` `check_ray_<file name>`: `passed: ...` or
  `failed, forced: ...`; and `forced` (int, 1 when `--force` went on after a failed check). A restart that reads such a file
  prints a WARNING that its inputs are not vouched for.
- **Dimensions, as netCDF has them.** Each dimension is a dimension scale at the root, attached to the datasets that
  use it. A dimension with natural values is the coordinate variable of that name, a scale that holds the values
  (netCDF-4 and xarray show it as a coordinate): `/lambda` (wavelength in vacuum, nm), and the space coordinates
  `/depth` (1-D, the height, m), `/x`, `/z` (2-D) and `/x`, `/y`, `/z` (3-D; `x` and `y` synthesized as
  `i * dx` and `j * dy`). Every file with a quantity in space or in wavelength has the coordinates of its
  dimensions. A dimension without natural values (`/ray`, `/element`, `/level_<ID>`, `/line_<ID>`, `/strlen_<n>`,
  ...) is a scale without values, with the netCDF `NAME` text. `mu_x`, `mu_y` and `mu_z` are written in 2-D and 3-D
  (the XDR files hold `mux`, `muy` there; `mu_z` follows from them), and `mu_z` in 1-D.
- **Dimensions** are in the order of the arrays in memory, outermost first, and are named; every dimension is a scale at
  the file root (netCDF-4 compatible). `<space>` is `depth` (1-D), `z, x` (2-D), `z, y, x` (3-D); `<columns>` is
  nothing (1-D), `x` (2-D), `y, x` (3-D). `Nspace` and `Nplane` index as `k * Nplane + j * Nx + i`, so `x` varies
  fastest (`radiation.I` is `[Nspect][Nrays][columns]` in C order, the same as `spectrum.out`). The per-atom
  dimensions are `level_<ID>` (and `level_<ID>_j` for the second index of `C`), `line_<ID>`, `continuum_<ID>`,
  `fixed_<ID>`, `transition_<ID>` (the lines, then the continua), the molecule's `v_<ID>`, `J_<ID>`, and `element`,
  `active_record`.
- **Types.** `f8` is a double, `i4` an int, `b` a bool stored as int8 (0 or 1), `str` a string (fixed-length ASCII,
  a char array with a `strlen_<n>` dimension in the file; the reader gives an ndarray of strings). Datasets of
  length 0 are omitted. Units are SI, except wavelengths in nm.
- **Side.** `both`: a keyword run (XDR) and a TOML run (HDF5) have the quantity and the harness compares them.
  `XDR only` / `HDF5 only`: only one side has it, so a comparison across the formats lists it as *not compared*
  and does not fail; a quantity that is not in this list and only on one side fails.
- **Written** is the condition under which a TOML run writes it (the TOML key; "active atom" etc. as today).

## What the XDR files hold that the HDF5 files do not

Nothing the XDR reader parses is dropped: every field is a quantity. The fields with a conceptual HDF5 counterpart
have rows in the tables above (`result/atmosphere@moving`, `@id`, `state/atoms/<ID>@active`, `@atmosphere_id`,
`line_type`, `line_nlambda`, `line_nblue`, `continuum_type`, `continuum_nlambda`, `continuum_nblue`,
`state/molecules/<ID>@id`, `@atmosphere_id`, the air wavelengths as `*_air`). The fields that exist only because of
the XDR format are quantities under the prefix `xdr/`, compared when both sides are XDR and listed as *not
compared* (expected) when the other side is HDF5:

<!-- schema:xdr:begin -->
| key | dimensions | type | units | long name | written | XDR file and field | side |
|---|---|---|---|---|---|---|---|
| `xdr/geometry@topology` | (scalar) | i4 | 1 | enum Topology of the geometry | (keyword run) | `geometry.out`: topology | XDR only |
| `xdr/geometry@angle_set` | (scalar) | i4 | 1 | enum of the angle set | (keyword run, 2-D, 3-D) | `geometry.out`: angleSet | XDR only |
| `xdr/input@big_endian` | (scalar) | b | - | byte order of the host, for J.dat | (keyword run) | `input.out`: big_endian | XDR only |
| `xdr/spectrum@vacuum_to_air` | (scalar) | b | - | the file holds air wavelengths | (keyword run) | `spectrum.out`: vacuum_to_air | XDR only |
| `xdr/spectrum@vacuum_to_air_limit` | (scalar) | f8 | nm | VACUUM_TO_AIR_LIMIT | (keyword run) | `spectrum.out`: the double after vacuum_to_air | XDR only |
| `xdr/atmos@stokes` | (scalar) | b | - | the Stokes record follows (written only for a magnetic atmosphere) | (keyword run) | `atmos.out`: Stokes | XDR only |
| `xdr/metals@nmetal` | (scalar) | i4 | 1 | Nmetal as written (Natom - 1 - Nactiveatom: one too few for the atoms that follow when hydrogen is active) | (keyword run) | `metals.out`: Nmetal | XDR only |
<!-- schema:xdr:end -->

| XDR field | note |
|---|---|
| `input.out`: `big_endian` | the host byte order, "so J can be read"; HDF5 files have a defined byte order. It changes how `J.dat` is read, so a change of it also shows as a difference of `J` |
| `geometry.out`: `topology`, 2-D and 3-D `angleSet` | the HDF5 root attribute `geometry` says the geometry; the angle set is an input choice (the angles are written) |
| `spectrum.out`: `vacuum_to_air` and `VACUUM_TO_AIR_LIMIT` (200.0) | HDF5 has `lambda` (vacuum) and, when the option is on, `lambda_air`; the record only told the XDR reader which one the file holds |
| `spectrum.out`, `atom.<ID>.out`: wavelengths in air when `vacuum_to_air` | HDF5 `line_lambda0` is always vacuum; the air values are the keys `*_air`, `XDR only`, and `lambda_air` is compared |
| `atmos.out`: the `Stokes` bool before B | written only for a magnetic atmosphere (nothing follows otherwise) |
| `metals.out`: `Nmetal` | written as `Natom - 1 - Nactiveatom`, **one too few for the atoms that follow when hydrogen is active** (hydrogen is written first and then every non-active atom from index 1); the reader ignores it for the layout, reads to the end of the file, and keeps the written value as `xdr/metals@nmetal` |
| `brs.out`, `background.dat`, `PRD_*.dat`, `Imu.dat` | scratch files of the stores: byte-compared in Q-97; Q-98 (step 2) gives them a reader. `background.dat` is the source of the `diagnostics/background` rows |
| `stats.toml`, the ASCII ray table | text files; not outputs of the schema |
| string fields (labels, element and molecule IDs, atmosphere IDs) | compared as written, with their padding (`"H "`), not trimmed; the keys use the trimmed ID. Whether the HDF5 files trim them is Q-99's to decide |

## What the HDF5 files hold that the XDR files do not

- Provenance: the root attributes `rh_file`, `rh_schema`, `rh_version`, `geometry` of every file, and the group
  `/provenance` (configuration text, SHA-256 of the inputs and of the arrays the run started from, build, platform
  and run). The harness ignores `/provenance` and the root attributes of the writer.
- `lambda` (vacuum) when `vacuum_to_air` is on (the XDR file has the air values only); `lambda_air` is in both.
- `mu_z` in 2-D and 3-D (the XDR files write `mux`, `muy`; `muz` is not in the file, it follows from them);
  the synthesized 3-D `x`, `y` (`i * dx`, `j * dy`; the attribute `synthesized = "from dx"`).

## result.h5

<!-- schema:result:begin -->
| key | dimensions | type | units | long name | written | XDR file and field | side |
|---|---|---|---|---|---|---|---|
| `result@rh_file` | (scalar) | str | - | kind of file: result | always | - | HDF5 only |
| `result@rh_schema` | (scalar) | str | - | schema version, major.minor | always | - | HDF5 only |
| `result@rh_version` | (scalar) | str | - | RH_GIT_DESCRIBE of the build that wrote the file | always | - | HDF5 only |
| `result@geometry` | (scalar) | str | - | geometry: plane_1d, plane_2d, plane_3d | always | (`geometry.out` topology, as a number) | HDF5 only |
| `result/lambda` | lambda | f8 | nm | wavelength in vacuum | always | `spectrum.out`: lambda, if vacuum_to_air = 0 (the file holds air wavelengths otherwise) | both |
| `result/lambda_air` | lambda | f8 | nm | wavelength in air | `vacuum_to_air` | `spectrum.out`: lambda, if vacuum_to_air = 1 | both |
| `result/rays/mu_x` | ray | f8 | 1 | direction cosine along x | 2-D, 3-D | `geometry.out`: mux | both |
| `result/rays/mu_y` | ray | f8 | 1 | direction cosine along y | 2-D, 3-D | `geometry.out`: muy | both |
| `result/rays/mu_z` | ray | f8 | 1 | direction cosine along z (towards the observer) | always | 1-D: `geometry.out`: muz; 2-D, 3-D: not in the file (follows from mux, muy) | both |
| `result/rays/wmu` | ray | f8 | 1 | angle quadrature weight | always | `geometry.out`: wmu | both |
| `result/depth` | depth | f8 | m | height | 1-D | `geometry.out`: height | both |
| `result/atmosphere/cmass` | depth | f8 | kg m^-2 | column mass | 1-D | `geometry.out`: cmass | both |
| `result/atmosphere/tau_ref` | depth | f8 | 1 | optical depth at the reference wavelength | 1-D | `geometry.out`: tau_ref | both |
| `result/x` | x | f8 | m | x coordinate | 2-D (as read), 3-D (synthesized, i * dx) | 2-D: `geometry.out`: x; 3-D: not in the file | both |
| `result/y` | y | f8 | m | y coordinate | 3-D (synthesized, j * dy) | not in the file | HDF5 only |
| `result/z` | z | f8 | m | z coordinate (height) | 2-D, 3-D | `geometry.out`: z | both |
| `result/atmosphere@dx` | (scalar) | f8 | m | grid spacing in x | 3-D | `geometry.out`: dx | both |
| `result/atmosphere@dy` | (scalar) | f8 | m | grid spacing in y | 3-D | `geometry.out`: dy | both |
| `result/atmosphere/v_x` | <space> | f8 | m s^-1 | velocity along x | 2-D, 3-D | `geometry.out`: vx | both |
| `result/atmosphere/v_y` | <space> | f8 | m s^-1 | velocity along y | 3-D | `geometry.out`: vy | both |
| `result/atmosphere/v_z` | <space> | f8 | m s^-1 | velocity along z | always | `geometry.out`: 1-D vel, 2-D, 3-D vz | both |
| `result/atmosphere@moving` | (scalar) | b | - | the atmosphere has velocities that matter (moving) | always | `atmos.out`: moving | both |
| `result/atmosphere@id` | (scalar) | str | - | identification string of the atmosphere (as written, not trimmed) | always | `atmos.out`: atmosphere ID | both |
| `result/atmosphere@depth_cut_index` | (scalar) | i4 | 1 | index, in the depth points of the atmosphere as read, of the first point kept by the depth cut (0: nothing dropped) | `atmosphere.depth_cut.t_max` (1-D) | - | HDF5 only |
| `result/atmosphere@depth_cut_ndep_original` | (scalar) | i4 | 1 | number of depth points of the atmosphere as read, before the depth cut | `atmosphere.depth_cut.t_max` (1-D) | - | HDF5 only |
| `result/atmosphere@depth_refine_points` | (scalar) | i4 | 1 | number of depth points of the refined grid | `atmosphere.depth_refine.enabled` (1-D) | - | HDF5 only |
| `result/atmosphere@depth_refine_tau_max` | (scalar) | f8 | 1 | tau500 at which the refined grid ends (`atmosphere.depth_refine.tau_max`) | `atmosphere.depth_refine.enabled` (1-D) | - | HDF5 only |
| `result/atmosphere@depth_refine_t_weight` | (scalar) | f8 | 1 | factor of the temperature term of the measure of the refined grid (`atmosphere.depth_refine.t_weight`) | `atmosphere.depth_refine.enabled` (1-D) | - | HDF5 only |
| `result/atmosphere/T` | <space> | f8 | K | temperature | always | `atmos.out`: T | both |
| `result/atmosphere/ne` | <space> | f8 | m^-3 | electron density (final) | always | `atmos.out`: ne | both |
| `result/atmosphere/vturb` | <space> | f8 | m s^-1 | microturbulent velocity | always | `atmos.out`: vturb | both |
| `result/atmosphere/hydrogen_populations` | level_H, <space> | f8 | m^-3 | populations of the hydrogen atom model | always | `atmos.out`: H populations | both |
| `result/atmosphere/B` | <space> | f8 | T | magnetic field strength | magnetic | `atmos.out`: B | both |
| `result/atmosphere/gamma_B` | <space> | f8 | rad | inclination of the field | magnetic | `atmos.out`: gamma_B | both |
| `result/atmosphere/chi_B` | <space> | f8 | rad | azimuth of the field | magnetic | `atmos.out`: chi_B | both |
| `result/atmosphere/element_id` | element | str | - | element ID, as written (padded, not trimmed) | always | `atmos.out`: element ID | both |
| `result/atmosphere/weight` | element | f8 | u | atomic weight | always | `atmos.out`: element weight | both |
| `result/atmosphere/abundance` | element | f8 | 1 | abundance relative to hydrogen, linear | always | `atmos.out`: element abundance | both |
| `result/spectrum/I` | lambda, ray, <columns> | f8 | W m^-2 Hz^-1 sr^-1 | emergent intensity | always | `spectrum.out`: I | both |
| `result/spectrum/Q` | lambda, ray, <columns> | f8 | W m^-2 Hz^-1 sr^-1 | Stokes Q | magnetic or `backgr_pol` | `spectrum.out`: Q | both |
| `result/spectrum/U` | lambda, ray, <columns> | f8 | W m^-2 Hz^-1 sr^-1 | Stokes U | magnetic or `backgr_pol` | `spectrum.out`: U | both |
| `result/spectrum/V` | lambda, ray, <columns> | f8 | W m^-2 Hz^-1 sr^-1 | Stokes V | magnetic or `backgr_pol` | `spectrum.out`: V | both |
| `result/spectrum/flux` | lambda, <columns> | f8 | W m^-2 Hz^-1 | flux, 2 pi sum_mu I mu wmu | always | `flux.out` | both |
| `result/run@stokes_mode` | (scalar) | str | - | Stokes mode of the final formal solution: no_stokes, field_free, full_stokes | always | `input.out`: StokesMode (enum) | both |
| `result/run@prd_angle_dependence` | (scalar) | b | - | angle-dependent PRD in use | always | `input.out`: PRD_angle_dep | both |
| `result/run@xrd` | (scalar) | b | - | cross redistribution in use | always | `input.out`: XRD | both |
| `result/run@start_j` | (scalar) | str | - | starting solution: lte_populations, zero_radiation, old_populations, new_j, old_j | always | `input.out`: startJ (enum) | both |
| `result/run@metallicity` | (scalar) | f8 | 1 | metallicity | always | `input.out`: metallicity | both |
| `result/run@magneto_optical` | (scalar) | b | - | magneto-optical effects | always | `input.out`: magneto_optical | both |
| `result/run@background_polarization` | (scalar) | b | - | polarized background | always | `input.out`: backgr_pol | both |
<!-- schema:result:end -->

## state.h5

<!-- schema:state:begin -->
| key | dimensions | type | units | long name | written | XDR file and field | side |
|---|---|---|---|---|---|---|---|
| `state/atoms/<ID>@abundance` | (scalar) | f8 | 1 | abundance of the element | active atom | `atom.<ID>.out`: abundance | both |
| `state/atoms/<ID>@weight` | (scalar) | f8 | u | atomic weight | active atom | `atom.<ID>.out`: weight | both |
| `state/atoms/<ID>@active` | (scalar) | b | - | the atom is active | active atom | `atom.<ID>.out`: active | both |
| `state/atoms/<ID>@atmosphere_id` | (scalar) | str | - | identification string of the atmosphere the populations are for (as written) | active atom | `pops.<ID>.out`: atmosphere ID | both |
| `state/atoms/<ID>/label` | level_<ID> | str | - | level label (as written, not trimmed) | active atom | `atom.<ID>.out`: labels | both |
| `state/atoms/<ID>/g` | level_<ID> | f8 | 1 | statistical weight | active atom | `atom.<ID>.out`: g | both |
| `state/atoms/<ID>/E` | level_<ID> | f8 | J | level energy | active atom | `atom.<ID>.out`: E | both |
| `state/atoms/<ID>/stage` | level_<ID> | i4 | 1 | ionization stage | active atom | `atom.<ID>.out`: stage | both |
| `state/atoms/<ID>/line_type` | line_<ID> | i4 | 1 | type of the transition (enum type: 0 line) | active atom | `atom.<ID>.out`: line type | both |
| `state/atoms/<ID>/line_nlambda` | line_<ID> | i4 | 1 | number of wavelengths of the line profile | active atom | `atom.<ID>.out`: line Nlambda | both |
| `state/atoms/<ID>/line_nblue` | line_<ID> | i4 | 1 | number of the blue-side wavelengths | active atom | `atom.<ID>.out`: line Nblue | both |
| `state/atoms/<ID>/line_i` | line_<ID> | i4 | 1 | lower level of the line (0-based) | active atom | `atom.<ID>.out`: line i | both |
| `state/atoms/<ID>/line_j` | line_<ID> | i4 | 1 | upper level of the line (0-based) | active atom | `atom.<ID>.out`: line j | both |
| `state/atoms/<ID>/line_lambda0` | line_<ID> | f8 | nm | line wavelength in vacuum | active atom | `atom.<ID>.out`: line lambda0, if vacuum_to_air = 0 | both |
| `state/atoms/<ID>/line_lambda0_air` | line_<ID> | f8 | nm | line wavelength in air (the XDR file's) | never (keyword run only) | `atom.<ID>.out`: line lambda0, if vacuum_to_air = 1 | XDR only |
| `state/atoms/<ID>/line_shape` | line_<ID> | i4 | 1 | 0 Gaussian, 1 Voigt, 2 PRD | active atom | `atom.<ID>.out`: line shape | both |
| `state/atoms/<ID>/line_Aji` | line_<ID> | f8 | s^-1 | Einstein A coefficient | active atom | `atom.<ID>.out`: line Aji | both |
| `state/atoms/<ID>/continuum_type` | continuum_<ID> | i4 | 1 | type of the transition (enum type: 1 continuum) | active atom | `atom.<ID>.out`: continuum type | both |
| `state/atoms/<ID>/continuum_nlambda` | continuum_<ID> | i4 | 1 | number of wavelengths of the continuum; splits `continuum_lambda` and `continuum_alpha` (a hydrogenic continuum has one wavelength in `continuum_lambda` and none in `continuum_alpha`) | active atom | `atom.<ID>.out`: continuum Nlambda | both |
| `state/atoms/<ID>/continuum_nblue` | continuum_<ID> | i4 | 1 | number of the blue-side wavelengths | active atom | `atom.<ID>.out`: continuum Nblue | both |
| `state/atoms/<ID>/continuum_i` | continuum_<ID> | i4 | 1 | lower level of the continuum (0-based) | active atom | `atom.<ID>.out`: continuum i | both |
| `state/atoms/<ID>/continuum_j` | continuum_<ID> | i4 | 1 | upper level of the continuum (0-based) | active atom | `atom.<ID>.out`: continuum j | both |
| `state/atoms/<ID>/continuum_lambda0` | continuum_<ID> | f8 | nm | edge wavelength in vacuum | active atom | `atom.<ID>.out`: continuum lambda0, if vacuum_to_air = 0 | both |
| `state/atoms/<ID>/continuum_lambda0_air` | continuum_<ID> | f8 | nm | edge wavelength in air (the XDR file's) | never (keyword run only) | `atom.<ID>.out`: continuum lambda0, if vacuum_to_air = 1 | XDR only |
| `state/atoms/<ID>/continuum_shape` | continuum_<ID> | i4 | 1 | 3 hydrogenic, 4 tabulated | active atom | `atom.<ID>.out`: continuum shape | both |
| `state/atoms/<ID>/continuum_alpha0` | continuum_<ID> | f8 | m^2 | cross section at the edge | active atom | `atom.<ID>.out`: continuum alpha0 | both |
| `state/atoms/<ID>/continuum_lambda` | continuum_point_<ID> | f8 | nm | wavelength table of the continua, concatenated (a hydrogenic continuum contributes one value) | active atom | `atom.<ID>.out`: continuum wavelength tables | both |
| `state/atoms/<ID>/continuum_alpha` | continuum_table_<ID> | f8 | m^2 | cross section table of the tabulated continua, concatenated | active atom, if any continuum is tabulated | `atom.<ID>.out`: continuum cross section tables | both |
| `state/atoms/<ID>/fixed_type` | fixed_<ID> | i4 | 1 | type of the fixed transition (enum ftype) | active atom with fixed transitions | `atom.<ID>.out`: fixed type | both |
| `state/atoms/<ID>/fixed_option` | fixed_<ID> | i4 | 1 | radiation temperature option (enum) | active atom with fixed transitions | `atom.<ID>.out`: fixed option | both |
| `state/atoms/<ID>/fixed_i` | fixed_<ID> | i4 | 1 | lower level (0-based) | active atom with fixed transitions | `atom.<ID>.out`: fixed i | both |
| `state/atoms/<ID>/fixed_j` | fixed_<ID> | i4 | 1 | upper level (0-based) | active atom with fixed transitions | `atom.<ID>.out`: fixed j | both |
| `state/atoms/<ID>/fixed_lambda0` | fixed_<ID> | f8 | nm | wavelength in vacuum | active atom with fixed transitions | `atom.<ID>.out`: fixed lambda0, if vacuum_to_air = 0 | both |
| `state/atoms/<ID>/fixed_lambda0_air` | fixed_<ID> | f8 | nm | wavelength in air (the XDR file's) | never (keyword run only) | `atom.<ID>.out`: fixed lambda0, if vacuum_to_air = 1 | XDR only |
| `state/atoms/<ID>/fixed_strength` | fixed_<ID> | f8 | 1 | strength | active atom with fixed transitions | `atom.<ID>.out`: fixed strength | both |
| `state/atoms/<ID>/fixed_Trad` | fixed_<ID> | f8 | K | radiation temperature | active atom with fixed transitions | `atom.<ID>.out`: fixed Trad | both |
| `state/atoms/<ID>/n` | level_<ID>, <space> | f8 | m^-3 | NLTE population | active atom | `pops.<ID>.out`: n | both |
| `state/atoms/<ID>/nstar` | level_<ID>, <space> | f8 | m^-3 | LTE population | active atom | `pops.<ID>.out`: nstar | both |
| `state/atoms/<ID>/Rij` | transition_<ID>, <space> | f8 | s^-1 | radiative rate i to j; lines, then continua | `output.radrate`, or the atom has PRD lines | `radrate.<ID>.out`: Rij | both |
| `state/atoms/<ID>/Rji` | transition_<ID>, <space> | f8 | s^-1 | radiative rate j to i; lines, then continua | `output.radrate`, or the atom has PRD lines | `radrate.<ID>.out`: Rji | both |
| `state/molecules/<ID>@id` | (scalar) | str | - | molecule ID (as written, not trimmed) | always | `molecules.out`: ID | both |
| `state/molecules/<ID>@atmosphere_id` | (scalar) | str | - | identification string of the atmosphere the vibrational populations are for | active molecule | `pops_mol.<ID>.out`: atmosphere ID | both |
| `state/molecules/<ID>@Nv` | (scalar) | i4 | 1 | number of vibrational levels | always | `molecules.out`: Nv | both |
| `state/molecules/<ID>@NJ` | (scalar) | i4 | 1 | number of rotational levels | always | `molecules.out`: NJ | both |
| `state/molecules/<ID>@Ediss` | (scalar) | f8 | J | dissociation energy | always | `molecules.out`: Ediss | both |
| `state/molecules/<ID>@Tmin` | (scalar) | f8 | K | lower limit of the temperature range | always | `molecules.out`: Tmin | both |
| `state/molecules/<ID>@Tmax` | (scalar) | f8 | K | upper limit of the temperature range | always | `molecules.out`: Tmax | both |
| `state/molecules/<ID>/n` | <space> | f8 | m^-3 | number density | always | `molecules.out`: n | both |
| `state/molecules/<ID>/E` | v_<ID>, J_<ID> | f8 | J | energy of the (v, J) level | Nv, NJ > 0 | `molecules.out`: E | both |
| `state/molecules/<ID>/nv` | v_<ID>, <space> | f8 | m^-3 | NLTE population of vibrational level | active molecule | `pops_mol.<ID>.out`: n | both |
| `state/molecules/<ID>/nvstar` | v_<ID>, <space> | f8 | m^-3 | LTE population of vibrational level | active molecule | `pops_mol.<ID>.out`: nstar | both |
| `state/molecules/nHmin` | <space> | f8 | m^-3 | H- number density | always | `molecules.out`: nHmin | both |
| `state/radiation/J` | lambda, <space> | f8 | W m^-2 Hz^-1 sr^-1 | mean intensity | `output.j` | `J.dat` | both |
| `state/radiation/J20` | lambda, <space> | f8 | W m^-2 Hz^-1 sr^-1 | radiation anisotropy tensor component J20 | `output.j` and `backgr_pol` | `J20.out` | both |
| `state/radiation/Jgas` | lambda, <space> | f8 | W m^-2 Hz^-1 sr^-1 | mean intensity of the gas (hybrid PRD) | when the Jgas file would be written | `Jgas.dat` | both |
| `state/radiation/prd_rays/mux` | prd_ray | f8 | 1 | direction cosine along x of the angle quadrature of the Imu | main run with full angle-dependent PRD and PRD lines | - | HDF5 only |
| `state/radiation/prd_rays/muy` | prd_ray | f8 | 1 | direction cosine along y of the angle quadrature of the Imu | main run with full angle-dependent PRD and PRD lines | - | HDF5 only |
| `state/radiation/prd_rays/muz` | prd_ray | f8 | 1 | direction cosine along z of the angle quadrature of the Imu | main run with full angle-dependent PRD and PRD lines | - | HDF5 only |
| `state/radiation/prd_rays/wmu` | prd_ray | f8 | 1 | weight of the angle quadrature of the Imu | main run with full angle-dependent PRD and PRD lines | - | HDF5 only |
| `state/atmosphere/ne` | <space> | f8 | m^-3 | electron density of the run (a ray run from this state takes it) | always | `atmos.out`: ne | both |
| `state/atmosphere/nHtot` | <space> | f8 | m^-3 | total hydrogen density of the run (a ray run from this state takes it) | always | - | HDF5 only |
| `state/atmosphere/cmass` | depth | f8 | kg m^-2 | column mass of the hydrostatic atmosphere (a ray run from this state takes it as its depth scale) | `atmosphere.hydrostatic` (1-D) | - | HDF5 only |
| `state@rh_file` | (scalar) | str | - | kind of file: state | always | - | HDF5 only |
| `state@rh_schema` | (scalar) | str | - | schema version, major.minor | always | - | HDF5 only |
| `state@rh_version` | (scalar) | str | - | RH_GIT_DESCRIBE of the build that wrote the file | always | - | HDF5 only |
| `state@geometry` | (scalar) | str | - | geometry: plane_1d, plane_2d, plane_3d | always | - | HDF5 only |
<!-- schema:state:end -->

### Restarting from state.h5 (Q-100)

A TOML run restarts from the `state.h5` of an earlier run, named by `restart.state_file` (docs/CONFIG.md, `[restart]`);
the XDR files cannot be read by a TOML run. The reader (`src/io/staterestart.c`, on the read helpers of
`src/io/h5in.c`) opens the file, reads what the run asks for and closes it before any output is written, so the
file may be the one the run rewrites. It checks the root first: `rh_file` must be `"state"` and the major version of
`rh_schema` the one this program reads (1), else "is not a state file" / "has the schema version ...".

| what is read | from | taken when | checked (an error, status 70, naming the file, the quantity and what differs) |
|---|---|---|---|
| J | `/radiation/J` | `restart.j` | the wavelength grid (`/provenance@grid_sha256` against the run's: Nspect and lambda), the atmosphere (`/provenance@atmosphere_sha256` against the atmosphere as the run read it), the dimensions |
| J20 | `/radiation/J20` | `restart.j` with `background_polarization` | as J |
| Jgas | `/radiation/Jgas` | `restart.jgas` | as J |
| populations of an atom | `/atoms/<ID>/n` | `initial = "old_populations"` | the dimensions (levels, depth points) and the level structure (number of levels, `E`, `g`, `stage`, `label`); the atom must have been active in the earlier run |
| PRD rates of an atom | `/atoms/<ID>/Rij`, `Rji` | an active atom with PRD lines that restarts | the dimensions and the transitions (the numbers and the levels they join); the earlier run wrote them (`output.radrate`, or whenever the atom has PRD lines) |
| angle quadrature of the main run | `/radiation/prd_rays/{mux,muy,muz,wmu}` | ray mode with `prd.angle_dependence = "full"`, active PRD lines and `restart.j` (N-78) | the datasets are there (written by a main run with `"full"` and PRD lines, the final state; else an error naming the file and the dataset: run the main run again, or use `"averaged"` or `"approximate"`) and have the same length; the Imu file must have the rows of that many directions (`2 N` per PRD wavelength), else an error naming the Imu file and the state file |
| populations of an active molecule | `/molecules/<ID>/nv` | `initial = "old_populations"` | the dimensions and `Nv` |
| concentrations of NON_ICE | `/molecules/<ID>/n`, `/molecules/nHmin` | `chemistry.non_ice_file` | every molecule of the run is there, the number of depth points |
| n_e and n_Htot of the main run | `/atmosphere/ne`, `/atmosphere/nHtot` | `run.mode = "ray"` with `chemistry.solve_ne` `"once"` or `"iteration"`, or `atmosphere.hydrostatic` (B-112): the ray run uses them and does not solve n_e again, as the rays of `[[output.rays]]` use those of their run | the atmosphere (`atmosphere_sha256`: a difference is an error here, not a warning), the dimensions; a file without `nHtot` (written before B-112) is an error that says to run the main run again |
| column mass of the main run | `/atmosphere/cmass` | as the line above, with `atmosphere.hydrostatic` | as the line above; it becomes the depth scale of the ray run |

The grid and the atmosphere are identified by the hashes of `/provenance` (SHA-256 of Nspect and the wavelengths, and of the
atmosphere as read). Populations, rates and concentrations are only starting values, so for them a different atmosphere is
not an error but a WARNING that names the file and both atmosphere IDs and hashes ("... are for another atmosphere ...: they only
seed this run"); J, J20 and Jgas are values of the radiation field of that wavelength grid and that atmosphere and are
refused when either differs. These checks answer, for TOML runs, B-70 (a restart does not check that the files belong to the wavelength grid)
and B-115 (the restart files are not checked), and apply the principle of B-113 (refuse what was computed on another
grid or atmosphere) to the restart quantities; the rows stay open for keyword runs, whose XDR files carry no hash. The
reuse of a background (`storage.background.reuse`, the subject of B-113 itself) is not changed by Q-100.

## diagnostics.h5

`diagnostics/passive_atoms/<ID>` has the structure rows of an atom (the rows of `state/atoms/<ID>` from the
abundance to the fixed transitions, not the populations and rates), for hydrogen and every passive atom, under
`output.metals`; the XDR source is `metals.out` (the IDs of the passive atoms are not in the file: the reader takes
them, in order, from `atoms.input` and the first line of each atom file).

<!-- schema:diagnostics:begin -->
| key | dimensions | type | units | long name | written | XDR file and field | side |
|---|---|---|---|---|---|---|---|
| `diagnostics/opacity/record` | lambda, ray | i4 | 1 | record of chi and eta of the wavelength (and ray) in the arrays; -1 = none. A static run has no ray dimension | `output.opacity` | `asrs.out` | both |
| `diagnostics/opacity/chi` | active_record, <space> | f8 | m^-1 | opacity of the active transitions | `output.opacity` | `opacity.out`: chi | both |
| `diagnostics/opacity/eta` | active_record, <space> | f8 | W m^-3 Hz^-1 sr^-1 | emissivity of the active transitions | `output.opacity` | `opacity.out`: eta | both |
| `diagnostics/atoms/<ID>/C` | level_<ID>, level_<ID>_j, <space> | f8 | s^-1 | collision rate i to j | `output.collrate` | `collrate.<ID>.out` | both |
| `diagnostics/atoms/<ID>/vbroad` | <space> | f8 | m s^-1 | Doppler width velocity | `output.damping` | `damping.<ID>.out`: vbroad | both |
| `diagnostics/atoms/<ID>/adamp` | line_<ID>, <space> | f8 | 1 | damping parameter | `output.damping` | `damping.<ID>.out`: adamp | both |
| `diagnostics/background/chi_c` | lambda, <space> | f8 | m^-1 | background opacity (Stokes I part), of the record of the wavelength; a moving or polarized atmosphere has `lambda, ray, to_obs, <space>` | `output.background` | `background.dat` (scratch, Q-98) | HDF5 only |
| `diagnostics/background/eta_c` | lambda, <space> | f8 | W m^-3 Hz^-1 sr^-1 | background emissivity (Stokes I part); dimensions as `chi_c` | `output.background` | `background.dat` (scratch, Q-98) | HDF5 only |
| `diagnostics/background/sca_c` | lambda, <space> | f8 | m^-1 | background scattering; dimensions as `chi_c` | `output.background` | `background.dat` (scratch, Q-98) | HDF5 only |
| `diagnostics/background/hasline` | lambda | i4 | 1 | the wavelength has a background line (0, 1) | `output.background` | `brs.out`: hasline | HDF5 only |
| `diagnostics/background/ispolarized` | lambda | i4 | 1 | the background of the wavelength is polarized (0, 1) | `output.background` | `brs.out`: ispolarized | HDF5 only |
| `diagnostics/passive_atoms/<ID>@abundance` | (scalar) | f8 | 1 | abundance of the element | `output.metals` | `metals.out`: abundance | both |
| `diagnostics/passive_atoms/<ID>@weight` | (scalar) | f8 | u | atomic weight | `output.metals` | `metals.out`: weight | both |
| `diagnostics/passive_atoms/<ID>@active` | (scalar) | b | - | the atom is active | `output.metals` | `metals.out`: active | both |
| `diagnostics/passive_atoms/<ID>/label` | level_<ID> | str | - | level label (as written, not trimmed) | `output.metals` | `metals.out`: labels | both |
| `diagnostics/passive_atoms/<ID>/g` | level_<ID> | f8 | 1 | statistical weight | `output.metals` | `metals.out`: g | both |
| `diagnostics/passive_atoms/<ID>/E` | level_<ID> | f8 | J | level energy | `output.metals` | `metals.out`: E | both |
| `diagnostics/passive_atoms/<ID>/stage` | level_<ID> | i4 | 1 | ionization stage | `output.metals` | `metals.out`: stage | both |
| `diagnostics/passive_atoms/<ID>/line_type` | line_<ID> | i4 | 1 | type of the transition (enum type: 0 line) | `output.metals` | `metals.out`: line type | both |
| `diagnostics/passive_atoms/<ID>/line_nlambda` | line_<ID> | i4 | 1 | number of wavelengths of the line profile | `output.metals` | `metals.out`: line Nlambda | both |
| `diagnostics/passive_atoms/<ID>/line_nblue` | line_<ID> | i4 | 1 | number of the blue-side wavelengths | `output.metals` | `metals.out`: line Nblue | both |
| `diagnostics/passive_atoms/<ID>/line_i` | line_<ID> | i4 | 1 | lower level of the line (0-based) | `output.metals` | `metals.out`: line i | both |
| `diagnostics/passive_atoms/<ID>/line_j` | line_<ID> | i4 | 1 | upper level of the line (0-based) | `output.metals` | `metals.out`: line j | both |
| `diagnostics/passive_atoms/<ID>/line_lambda0` | line_<ID> | f8 | nm | line wavelength in vacuum | `output.metals` | `metals.out`: line lambda0, if vacuum_to_air = 0 | both |
| `diagnostics/passive_atoms/<ID>/line_lambda0_air` | line_<ID> | f8 | nm | line wavelength in air (the XDR file's) | `output.metals` | `metals.out`: line lambda0, if vacuum_to_air = 1 | XDR only |
| `diagnostics/passive_atoms/<ID>/line_shape` | line_<ID> | i4 | 1 | 0 Gaussian, 1 Voigt, 2 PRD | `output.metals` | `metals.out`: line shape | both |
| `diagnostics/passive_atoms/<ID>/line_Aji` | line_<ID> | f8 | s^-1 | Einstein A coefficient | `output.metals` | `metals.out`: line Aji | both |
| `diagnostics/passive_atoms/<ID>/continuum_type` | continuum_<ID> | i4 | 1 | type of the transition (enum type: 1 continuum) | `output.metals` | `metals.out`: continuum type | both |
| `diagnostics/passive_atoms/<ID>/continuum_nlambda` | continuum_<ID> | i4 | 1 | number of wavelengths of the continuum; splits `continuum_lambda` and `continuum_alpha` (a hydrogenic continuum has one wavelength in `continuum_lambda` and none in `continuum_alpha`) | `output.metals` | `metals.out`: continuum Nlambda | both |
| `diagnostics/passive_atoms/<ID>/continuum_nblue` | continuum_<ID> | i4 | 1 | number of the blue-side wavelengths | `output.metals` | `metals.out`: continuum Nblue | both |
| `diagnostics/passive_atoms/<ID>/continuum_i` | continuum_<ID> | i4 | 1 | lower level of the continuum (0-based) | `output.metals` | `metals.out`: continuum i | both |
| `diagnostics/passive_atoms/<ID>/continuum_j` | continuum_<ID> | i4 | 1 | upper level of the continuum (0-based) | `output.metals` | `metals.out`: continuum j | both |
| `diagnostics/passive_atoms/<ID>/continuum_lambda0` | continuum_<ID> | f8 | nm | edge wavelength in vacuum | `output.metals` | `metals.out`: continuum lambda0, if vacuum_to_air = 0 | both |
| `diagnostics/passive_atoms/<ID>/continuum_lambda0_air` | continuum_<ID> | f8 | nm | edge wavelength in air (the XDR file's) | `output.metals` | `metals.out`: continuum lambda0, if vacuum_to_air = 1 | XDR only |
| `diagnostics/passive_atoms/<ID>/continuum_shape` | continuum_<ID> | i4 | 1 | 3 hydrogenic, 4 tabulated | `output.metals` | `metals.out`: continuum shape | both |
| `diagnostics/passive_atoms/<ID>/continuum_alpha0` | continuum_<ID> | f8 | m^2 | cross section at the edge | `output.metals` | `metals.out`: continuum alpha0 | both |
| `diagnostics/passive_atoms/<ID>/continuum_lambda` | continuum_point_<ID> | f8 | nm | wavelength table of the continua, concatenated (a hydrogenic continuum contributes one value) | `output.metals` | `metals.out`: continuum wavelength tables | both |
| `diagnostics/passive_atoms/<ID>/continuum_alpha` | continuum_table_<ID> | f8 | m^2 | cross section table of the tabulated continua, concatenated | `output.metals` | `metals.out`: continuum cross section tables | both |
| `diagnostics/passive_atoms/<ID>/fixed_type` | fixed_<ID> | i4 | 1 | type of the fixed transition (enum ftype) | `output.metals` | `metals.out`: fixed type | both |
| `diagnostics/passive_atoms/<ID>/fixed_option` | fixed_<ID> | i4 | 1 | radiation temperature option (enum) | `output.metals` | `metals.out`: fixed option | both |
| `diagnostics/passive_atoms/<ID>/fixed_i` | fixed_<ID> | i4 | 1 | lower level (0-based) | `output.metals` | `metals.out`: fixed i | both |
| `diagnostics/passive_atoms/<ID>/fixed_j` | fixed_<ID> | i4 | 1 | upper level (0-based) | `output.metals` | `metals.out`: fixed j | both |
| `diagnostics/passive_atoms/<ID>/fixed_lambda0` | fixed_<ID> | f8 | nm | wavelength in vacuum | `output.metals` | `metals.out`: fixed lambda0, if vacuum_to_air = 0 | both |
| `diagnostics/passive_atoms/<ID>/fixed_lambda0_air` | fixed_<ID> | f8 | nm | wavelength in air (the XDR file's) | `output.metals` | `metals.out`: fixed lambda0, if vacuum_to_air = 1 | XDR only |
| `diagnostics/passive_atoms/<ID>/fixed_strength` | fixed_<ID> | f8 | 1 | strength | `output.metals` | `metals.out`: fixed strength | both |
| `diagnostics/passive_atoms/<ID>/fixed_Trad` | fixed_<ID> | f8 | K | radiation temperature | `output.metals` | `metals.out`: fixed Trad | both |
| `diagnostics@rh_file` | (scalar) | str | - | kind of file: diagnostics | always | - | HDF5 only |
| `diagnostics@rh_schema` | (scalar) | str | - | schema version, major.minor | always | - | HDF5 only |
| `diagnostics@rh_version` | (scalar) | str | - | RH_GIT_DESCRIBE of the build that wrote the file | always | - | HDF5 only |
| `diagnostics@geometry` | (scalar) | str | - | geometry: plane_1d, plane_2d, plane_3d | always | - | HDF5 only |
<!-- schema:diagnostics:end -->

## rays.h5

`rays.h5` (`[output] rays_file`) holds one group `/<ID>` per direction (ray mode) or `[[output.rays]]` entry, named
like the XDR ray file (the entry's `name`, or `spectrum_<mu...>`); `<ID>` below is that name (a `/` in it becomes
`_`). result.h5 is complete before any ray runs; the file is built in steps (`rays.h5.tmp`) and renamed when the last ray
has added its group. It has the coordinates of its dimensions and `/provenance` of the run that made it. The
dimension `wave_<ID>` has the length of the ray's list of wavelengths (none: no `wave_index`, `chi`, `S`). `S` is the
scalar source function, `Nspace` values, also with polarization (what `writeRay` computes: nothing new is
calculated for the file). The ASCII table of 1-D ray mode (`ray.ascii_table`) stays a text file. The XDR ray file
has no schema reader in the harness: `tests/e2e/output_rays.py` compares `I`, `chi` and `S` of a group with the
ray file by value. **A keyword run's ray files (Q-110):** `rh-convert --to-state` of the directory of a keyword run of ray
mode writes `converted_rays.h5` (next to the state file) with one group per `spectrum_<mu...>` file of the working directory
(the ASCII tables `.asc` are not read), in this layout and with the provenance of a converted file (the files' names, sizes
and SHA-256, `check_ray_<name>`); the groups are the ray files bit for bit, and the group of a ray is that of the
`rays.h5` a TOML run of the same ray writes.

<!-- schema:rays:begin -->
| key | dimensions | type | units | long name | written | XDR file and field | side |
|---|---|---|---|---|---|---|---|
| `rays/<ID>@mux` | (scalar) | f8 | 1 | direction cosine along x | always | ray file name: mux | HDF5 only |
| `rays/<ID>@muy` | (scalar) | f8 | 1 | direction cosine along y | always | ray file name: muy | HDF5 only |
| `rays/<ID>@muz` | (scalar) | f8 | 1 | direction cosine along z | always | ray file name: muz | HDF5 only |
| `rays/<ID>/I` | lambda, <columns> | f8 | W m^-2 Hz^-1 sr^-1 | emergent intensity along the ray | always | ray file: I | HDF5 only |
| `rays/<ID>/Q` | lambda, <columns> | f8 | W m^-2 Hz^-1 sr^-1 | Stokes Q | magnetic or `backgr_pol` | ray file: Q | HDF5 only |
| `rays/<ID>/U` | lambda, <columns> | f8 | W m^-2 Hz^-1 sr^-1 | Stokes U | magnetic or `backgr_pol` | ray file: U | HDF5 only |
| `rays/<ID>/V` | lambda, <columns> | f8 | W m^-2 Hz^-1 sr^-1 | Stokes V | magnetic or `backgr_pol` | ray file: V | HDF5 only |
| `rays/<ID>/wave_index` | wave_<ID> | i4 | 1 | index of the wavelength (0-based) that `chi` and `S` are written for | a list of wavelengths | ray file: wave_index | HDF5 only |
| `rays/<ID>/chi` | wave_<ID>, <space> | f8 | m^-1 | opacity: active and background | a list of wavelengths | ray file: chi | HDF5 only |
| `rays/<ID>/S` | wave_<ID>, <space> | f8 | W m^-2 Hz^-1 sr^-1 | source function (scalar: Nspace values, also with polarization) | a list of wavelengths | ray file: S | HDF5 only |
| `rays@rh_file` | (scalar) | str | - | kind of file: rays | always | - | HDF5 only |
| `rays@rh_schema` | (scalar) | str | - | schema version, major.minor | always | - | HDF5 only |
| `rays@rh_version` | (scalar) | str | - | RH_GIT_DESCRIBE of the build that wrote the file | always | - | HDF5 only |
| `rays@geometry` | (scalar) | str | - | geometry: plane_1d, plane_2d, plane_3d | always | - | HDF5 only |
<!-- schema:rays:end -->

## columns.h5

`columns.h5` (`[output] columns_file`) is the one output file of the geometry `columns` (Q-89 part 1; `run.geometry = "columns"`,
`docs/CONFIG.md` `[columns]`): the emergent intensity of every selected column of a cube of atmospheres, and what became of
each. It replaces `result.h5`, `state.h5`, `diagnostics.h5` and `rays.h5`, which a columns run does not write. The
dimensions are `x` and `y` (the selected columns, in the order of the cube; `x_index` and `y_index` are their indices in the
cube), `lambda` (the wavelength grid of the model, the same for every column) and `ray` (the quadrature directions, the
same for every column). `I` (and `Q`, `U`, `V` with polarization) has the shape `(x, y, lambda, ray)`, `f4` by default
and `f8` with `columns.precision = "double"` (the root attribute `precision`); it is chunked by one column (one write per
column). The columns are solved one after the other in snake order (`x` outer; `y` forward for an even row of the selection and
backward for an odd one); the file is written as `columns.h5.tmp`, flushed after every column, and renamed when the run ends or
stops, so that a run that is killed leaves a `.tmp` file that holds the columns done so far (their `status` is not 0) and a
run that stops on request or at `columns.max_failures` leaves a published file with `complete = 0`. With `run.threads` = T the
selected columns in this snake order are cut into T contiguous blocks of nearly equal size (the first `n mod T` blocks one column
longer), one solver on one thread runs each block in order, and the file is written by all of them under one lock (the order of
the writes is not the snake order; the contents are the same for any T with cold starts). `columns/previous` is the chain of a
warm start (`columns.warm_start = true`): for the column at `(x, y)` of the selection, the position `x * ny + y` (`ny`: the
number of selected columns in y) of the column of its block that it was started from, -1 for a cold start: the first column of a
block, a column after one that failed or stopped, every column without `warm_start`, and a column that was not run. A column that has not been
run, has failed or was stopped is NaN in `I`; `columns/status` says which (0 not run, 1 converged, 2 iteration limit, 3 failed,
4 stopped), `error_code` is the `rh_status` of a failed column and `message` its one-line text. The units are those of
`result.h5`; `/provenance` is as in the other files. There is no XDR counterpart (columns need a TOML file).

**Re-runs** (`columns.rerun = true`, Q-89 part 4). A re-run solves again, cold, the columns whose `status` is not 1 (not run, iteration
limit, failed, stopped) and writes them in place: `I` (and `Q`, `U`, `V`) and every record of `/columns`, with `previous` = -1; a column that has
no spectrum after the re-run (it failed again or was stopped) is NaN, not the spectrum of the pass before. Columns that had converged are
not touched. The file records the passes in two places: the root attribute `reruns` (0 in a file of a first run; the number of
re-runs that solved at least one column, written when the re-run ends or stops) and the dataset `columns/pass` (`x`, `y`; `i4`), the pass in which the column was
last solved: 0 the first run, n the n-th re-run, -1 a column that no pass has run. A re-run that was killed leaves
its `.tmp`, and the next re-run resumes it as part of the same pass (`reruns` counts only completed ones). `complete` is 1 when no column
is `not run` or `stopped`. `/provenance` is that of the first run, unchanged: a re-run compares it with its own (see `docs/CONFIG.md`, `columns.rerun`) and does not rewrite it.

With `atmosphere.depth_cut.t_max` (Q-171; `docs/CONFIG.md`) each column is cut at the first point, from the top, with T <= `t_max` before it is solved, and the file has four more datasets (without the key, and without the refinement below, it has none of them, and is the file of a run before Q-171): `columns/depth_cut` (the index, in the depth points of the cube, of the first point kept; `-1` for a column that failed in the cut or before it, or was not run) and `columns/ndep` (the points kept; `-1`), both `(x, y)` int32, and `atmos/height` (m) and `atmos/tau500` (the optical depth at the reference wavelength, 500 nm), `(x, y, depth)` float64 with `depth` the depth points of the cube, NaN after the last point of the column and for a column that was not set. The grid is that of the atmosphere the solver used (the height as converted through km, so it equals the cube's `z` to rounding). A column that fails after its cut keeps its cut index and its grid. A `columns.rerun` needs the same `t_max` (it is in the configuration that is compared), so the datasets are in the file it re-opens.

With `atmosphere.depth_refine.enabled` (Q-172; `docs/CONFIG.md`) the file has the same four datasets (with a cut, a refinement or both; without either it has none of them): `columns/depth_cut` is the cut index (0 without a cut), `columns/ndep` the number of points of the refined grid (`atmosphere.depth_refine.points`, or the points left after the cut), and `atmos/height` and `atmos/tau500` are those of the refined grid, whose tau500 is the one the solver computed on it. The depth dimension of the two is then `max(nz, atmosphere.depth_refine.points)`, so that a grid with more points than the cube fits; a file of a run that refines to at most nz points has the depth dimension nz, as with the cut alone. A 1-D run with the key has the attributes `depth_cut_index` and `depth_cut_ndep_original` on `/atmosphere` of `result.h5`, and a 1-D run with the refinement the attributes `depth_refine_points`, `depth_refine_tau_max` and `depth_refine_t_weight`.

<!-- schema:columns:begin -->
| key | dimensions | type | units | long name | written | XDR file and field | side |
|---|---|---|---|---|---|---|---|
| `columns@rh_file` | (scalar) | str | - | kind of file: columns | always | - | HDF5 only |
| `columns@rh_schema` | (scalar) | str | - | schema version, major.minor | always | - | HDF5 only |
| `columns@rh_version` | (scalar) | str | - | RH_GIT_DESCRIBE of the build that wrote the file | always | - | HDF5 only |
| `columns@geometry` | (scalar) | str | - | geometry: columns | always | - | HDF5 only |
| `columns@cube` | (scalar) | str | - | name of the atmosphere cube (as configured) | always | - | HDF5 only |
| `columns@snapshot` | (scalar) | i4 | 1 | index of the snapshot of the cube (columns.snapshot) | always | - | HDF5 only |
| `columns@snapshot_number` | (scalar) | i4 | 1 | number of the snapshot (the cube's snapshot_number; the index if it has none) | always | - | HDF5 only |
| `columns@nx_cube` | (scalar) | i4 | 1 | size of the cube in x | always | - | HDF5 only |
| `columns@ny_cube` | (scalar) | i4 | 1 | size of the cube in y | always | - | HDF5 only |
| `columns@precision` | (scalar) | str | - | precision of the arrays I, Q, U, V: single or double | always | - | HDF5 only |
| `columns@gravity_log10_cgs` | (scalar) | f8 | 1 | log10 of the surface gravity in cm s^-2 (columns.gravity) | always | - | HDF5 only |
| `columns@complete` | (scalar) | b | - | 1 when every selected column was visited (a stop leaves 0) | always | - | HDF5 only |
| `columns@reruns` | (scalar) | i4 | 1 | number of re-runs (columns.rerun) that solved columns of the file again; 0 for a file of a first run | always | - | HDF5 only |
| `columns/lambda` | lambda | f8 | nm | wavelength in vacuum | always | - | HDF5 only |
| `columns/lambda_air` | lambda | f8 | nm | wavelength in air | `vacuum_to_air` | - | HDF5 only |
| `columns/x` | x | f8 | m | x coordinate of the selected columns (from the cube) | always | - | HDF5 only |
| `columns/y` | y | f8 | m | y coordinate of the selected columns (from the cube) | always | - | HDF5 only |
| `columns/x_index` | x | i4 | 1 | index of the column in the x dimension of the cube | always | - | HDF5 only |
| `columns/y_index` | y | i4 | 1 | index of the column in the y dimension of the cube | always | - | HDF5 only |
| `columns/rays/mu_z` | ray | f8 | 1 | direction cosine along z (towards the observer) | always | - | HDF5 only |
| `columns/rays/wmu` | ray | f8 | 1 | angle quadrature weight | always | - | HDF5 only |
| `columns/I` | x, y, lambda, ray | f4/f8 | W m^-2 Hz^-1 sr^-1 | emergent intensity (NaN: column failed, stopped or not run) | always | - | HDF5 only |
| `columns/Q` | x, y, lambda, ray | f4/f8 | W m^-2 Hz^-1 sr^-1 | Stokes Q | `polarization.mode` other than none | - | HDF5 only |
| `columns/U` | x, y, lambda, ray | f4/f8 | W m^-2 Hz^-1 sr^-1 | Stokes U | `polarization.mode` other than none | - | HDF5 only |
| `columns/V` | x, y, lambda, ray | f4/f8 | W m^-2 Hz^-1 sr^-1 | Stokes V | `polarization.mode` other than none | - | HDF5 only |
| `columns/columns/status` | x, y | i4 | 1 | 0 not run, 1 converged, 2 iteration limit, 3 failed, 4 stopped | always | - | HDF5 only |
| `columns/columns/error_code` | x, y | i4 | 1 | rh_status of a failed column (0: none) | always | - | HDF5 only |
| `columns/columns/niter` | x, y | i4 | 1 | iterations of the solve (-1: none) | always | - | HDF5 only |
| `columns/columns/previous` | x, y | i4 | 1 | position (x * ny + y, in the selection) of the column that this one was warm started from (-1: cold start) | always | - | HDF5 only |
| `columns/columns/pass` | x, y | i4 | 1 | pass in which the column was last solved: 0 the first run, n the n-th re-run (-1: never run) | always | - | HDF5 only |
| `columns/columns/last_change` | x, y | f8 | 1 | largest relative change of the populations in the last iteration | always | - | HDF5 only |
| `columns/columns/seconds` | x, y | f8 | s | wall time of the column | always | - | HDF5 only |
| `columns/columns/message` | x, y, strlen_256 | str | - | message of a failed or stopped column (one line, 255 characters at most, characters along strlen_256) | always | - | HDF5 only |
| `columns/columns/depth_cut` | x, y | i4 | 1 | index, in the depth points of the cube, of the first point kept by the depth cut (0: no cut, or nothing dropped; -1: the column failed before its cut, or is not run) | `atmosphere.depth_cut.t_max` or `atmosphere.depth_refine.enabled` | - | HDF5 only |
| `columns/columns/ndep` | x, y | i4 | 1 | number of depth points of the column that was solved (after the cut and the refinement; -1: none) | `atmosphere.depth_cut.t_max` or `atmosphere.depth_refine.enabled` | - | HDF5 only |
| `columns/atmos/height` | x, y, depth | f8 | m | height of the depth points of the column that was set (NaN after the last point, and for a column that was not set); depth has the depth points of the cube, or `atmosphere.depth_refine.points` if that is more | `atmosphere.depth_cut.t_max` or `atmosphere.depth_refine.enabled` | - | HDF5 only |
| `columns/atmos/tau500` | x, y, depth | f8 | 1 | optical depth at the reference wavelength (500 nm) of the column that was set (NaN as height) | `atmosphere.depth_cut.t_max` or `atmosphere.depth_refine.enabled` | - | HDF5 only |
<!-- schema:columns:end -->

## checkpoint.h5

`checkpoint.h5` (`[checkpoint] file`, in `output.dir`; Q-113) is what `rh --restart` continues from: the state of the solve at an
iteration boundary. It is written as `checkpoint.h5.tmp`, flushed to disk and renamed, so that a kill during the write leaves the
checkpoint before it, and each checkpoint replaces the one before. It is for `rh`, not for analysis: the state is one opaque
dataset that the library writes and reads (native byte order and double size, checked; a checksum, so that a damaged file is refused).
The root has `rh_file = "checkpoint"` and the other root attributes of the files above.

| Object | Type | Contents |
|---|---|---|
| `/checkpoint/blob` | u1, dimension `blob` | the blob of the library (`rh_solver_save`, `docs/LIBRARY.md`): the iteration state of the solver, the populations, the background scattering memory and what identifies the model (grid, atmosphere, velocities and field, solver and its options, rays) |
| `/checkpoint@iteration` | int | the iterations completed (the iteration numbering of the log continues from the next one) |
| `/checkpoint@level` | str | `exact` or `compact` (Q-115): the blob of the exact level holds the whole iteration state; the compact one the populations of the active atoms and molecules, rho of the PRD lines and ne only (no J, no solver history) |
| `/checkpoint@reason` | str | why it was written: `periodic` (`every_iterations`) or `stop` (a stop request, Q-114: the run exits 75 with no other output) |
| `/provenance` | | as in the other files (Q-99), with the segments of the run so far (above) |

## Reading the files from Python

`rhanalyze.rhout(rhdir='.', format='auto')` (`python/rhanalyze`, Python 3.10 or later, numpy; h5py for the HDF5 files)
reads a run into the objects `inputs`, `geometry`, `atmos`, `spectrum`, `rays`, `atoms` and `opacity`. `format` is
`'hdf5'` (the files above), `'xdr'` (the XDR files of an old run: `keyword-final` or earlier, or upstream; the readers stay for them) or `'auto'`: HDF5 when `<rhdir>/result.h5`
exists, XDR otherwise; `out.format` says which was read. With `result.h5` present `auto` reads HDF5 and needs h5py: it does not fall back to XDR, so a directory that has both (a Q-99-era run) is read as HDF5, and `format='xdr'` reads its XDR files. The HDF5 objects have the attributes, shapes and axis order of
the XDR objects: an array has the axes of its dataset in reverse order (`I` is `[Nrays, Nspect]` in 1-D, `[Nx, Nrays,
Nspect]` in 2-D; `nH` is `[Ndep, NHydr]`), `spectrum.waves` and the `lambda0` of the atoms are air wavelengths when the run
had `vacuum_to_air` (as the XDR files), and `rhout(...).opacity.read(waveno, rayno)` takes one record from
`diagnostics.h5` (`output.background`; `output.opacity` for the active transitions) and `state.h5` (`J`). Names of the
files other than the defaults: `result_file=`, `state_file=`, `diagnostics_file=`, `rays_file=` (relative to `rhdir`;
`"none"`: no file). A file the run did not write leaves what it holds absent. Only the HDF5 objects have
`provenance`, `passive_atoms`, `spectrum.waves_vacuum`, `spectrum.J20` and `Jgas`, and the 3-D `geometry.x` and `y`; only
the XDR objects have `big_endian`, `AngleSet` and the record tables of `opacity` (`bg_recno`, `as_recno`, ...). The
docstring of the package lists them all. `tests/e2e/rhanalyze_hdf5.py` reads a keyword run and its TOML twin and compares
every attribute exactly (but `lambda0` of the atoms' transitions, air wavelengths that the reader converts: `rtol` 1e-13, observed bit-identical). The molecules and the rays are in the order of the run (from the configuration in `/provenance`, Python 3.11 or later), else sorted by name.

## Decisions made in Q-99

1. **Enum-valued fields**: `result/run@stokes_mode`, `@start_j` are strings; `fixed_type`, `fixed_option` and the
   line and continuum `type` and `shape` fields are the raw numbers of the enums (as the XDR file).
2. **2-D and 3-D direction cosines**: `mu_x`, `mu_y` and `mu_z` are written in 2-D and 3-D (the XDR files hold `mux`
   and `muy`; `muz` follows from them), `mu_z` in 1-D.
3. **Ragged continuum tables** are concatenated 1-D arrays (`continuum_lambda` with the dimension
   `continuum_point_<ID>`, `continuum_alpha` with `continuum_table_<ID>`); `continuum_nlambda` splits them. A
   hydrogenic continuum contributes one wavelength and no cross section.
4. **`record` of the opacity** has no `to_obs` dimension (only the `to_obs = TRUE` record is written): `[lambda]` for a
   static run, `[lambda, ray]` for a moving, polarized or angle-dependent PRD one; the writer says which by the
   dimensions, not by the size.
5. **Units** are SI except wavelengths (nm); `fixed_strength` and `adamp` are dimensionless, `vbroad` is the Doppler
   width as a velocity in m s^-1, the continuum cross sections are in m^2.
6. **`state/atmosphere/ne` and `result/atmosphere/ne`** are the same array, as in `atmos.out`. `state/atmosphere/nHtot` and, for a hydrostatic run, `state/atmosphere/cmass` are what a ray run needs of an atmosphere that the main run changed (B-112).
7. **`diagnostics/background`** is copied from the store at the end of the run (`output.background`): `chi_c`,
   `eta_c`, `sca_c` of the Stokes I part, `[lambda, <space>]` for a static atmosphere and `[lambda, ray, to_obs,
   <space>]` for a moving or polarized one (the record of every ray and direction as the solver reads it), and the
   flags `hasline`, `ispolarized`. `chip_c` and the Q, U, V parts are not written. The XDR counterpart is the scratch
   file (`background.dat`, `brs.out`), which has no value reader in the harness: the rows are `HDF5 only`.
8. **Molecules**: `state/molecules/<ID>/n` and `nHmin` are those of `molecules.out`, which the background analysis hook
   writes while the background is computed; the background frees the densities of the passive molecules when it is
   done, so the hook keeps a copy for state.h5 (`h5snapshot.c`). The other state files are written from the final
   state.
9. **Passive atom IDs**: `diagnostics/passive_atoms/<ID>` has hydrogen first, then every atom that is not active
   (what `metals.out` has); the IDs of the passive atoms are not in the XDR file, so the reader takes them from
   `atoms.input`; a directory without it has `metals.out` compared as bytes.
10. **Root scales of the other files**: `state.h5`, `diagnostics.h5` and `rays.h5` repeat the coordinates of their
    dimensions (`/lambda`, `/depth` or `/x`, `/z`, `/y`); the harness reads them from result.h5 only.
11. **Which files**: `result_file` and `state_file` are always written (unless `"none"`); `diagnostics_file` only when
    at least one of `opacity`, `collrate`, `damping`, `metals`, `background` is on; `rays_file` when there are rays.
12. **`geometry` root attribute** (`plane_1d`, ...) has the XDR `topology` as its counterpart; it is not compared
    (`xdr/geometry@topology` is `XDR only`).
13. **Memory**: `diagnostics.h5` is written as the records are computed (the datasets have their full size from the
    start, a record is written with a hyperslab, as `writeOpacity` writes `opacity.out`), so it holds no more than one
    record in memory. The count of records comes first, from the same pass with nothing computed.
