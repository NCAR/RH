# Output files: the schema of the HDF5 files and the XDR files they replace

**Status: result.h5 is written (Q-99 stage 1: `src/io/h5result.c`, `src/geometry/*/h5result.c`); state.h5, diagnostics.h5 and rays.h5 are drafts until their writers (Q-99 stage 2) land. The writers are the reference.** This file is written before the writers
(Q-94 step 1) so that the test harness can compare a run directory with another by value whatever the format
(`tests/rhtest/quantities.py`). Step 3 (Q-99) completes it: it is the one place where the datasets are documented.
The design is `claude/RH/evidence/q94/proposal.md` (sections 1, 2, 9, 10); the facts about the XDR files are the survey
of the same folder. A keyword-file run keeps writing the XDR files exactly as before. A TOML run writes result.h5 (name fixed, in `output.dir`) in addition to the XDR files until Q-100 switches its restarts to state.h5.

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
- **Files and reproducibility.** A file is written as `<name>.tmp` and renamed when complete. It has no time stamps:
  the file creation list and the object lists turn the times off (`H5Pset_obj_track_times`, the root group's
  included), and the format bounds are fixed (V110). Two runs of the same case on the same machine and HDF5 write
  the same bytes, at any thread count that gives the same numbers; `/provenance` records the thread count and the
  platform, so it differs between machines.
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
| `state/atmosphere/ne` | <space> | f8 | m^-3 | electron density (data only, no restart) | always | `atmos.out`: ne | both |
| `state@rh_file` | (scalar) | str | - | kind of file: state | always | - | HDF5 only |
| `state@rh_schema` | (scalar) | str | - | schema version, major.minor | always | - | HDF5 only |
| `state@rh_version` | (scalar) | str | - | RH_GIT_DESCRIBE of the build that wrote the file | always | - | HDF5 only |
| `state@geometry` | (scalar) | str | - | geometry: plane_1d, plane_2d, plane_3d | always | - | HDF5 only |
<!-- schema:state:end -->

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

## rays.h5 (not read by the harness in Q-97)

`rays.h5` (`[output] rays_file`) holds one group `/<name>` per direction (ray mode) or `[[output.rays]]` entry; result.h5
is complete before any ray runs. The XDR counterpart is a ray file `spectrum_<mu...>` (`<name>` of an entry), whose
layout is not in the file (the reader needs the main run's `Nspect` and the number of columns from the size). The
rows below are by hand and are not in `schema.py`: Q-97 compares ray files as bytes (as before) and step 3 adds the
reader.

| key | dimensions | type | units | written | XDR file and field |
|---|---|---|---|---|---|
| `rays/<name>@mu_x`, `@mu_y`, `@mu_z` | (scalar) | f8 | 1 | 2-D, 3-D (`mu_x`, `mu_y`), always (`mu_z`) | ray file: header doubles (1-D: `muz`; 2-D, 3-D: `mux`, `muy`) |
| `rays/<name>/I`, `Q`, `U`, `V` | lambda, `<columns>` | f8 | W m^-2 Hz^-1 sr^-1 | `Q`, `U`, `V`: magnetic or `backgr_pol` | `I[Nspect][columns]`, then after the chi/S records `Q`, `U`, `V` |
| `rays/<name>/wavelength_index` | wavelength_selected | i4 | 1 | `Nspect` of the ray > 0 | per selected wavelength: int `la` |
| `rays/<name>/chi` | wavelength_selected, `<space>` | f8 | m^-1 | same | per selected wavelength: chi[Nspace] |
| `rays/<name>/S` | wavelength_selected, `<space>` (polarized: a leading Stokes dimension of 4) | f8 | W m^-2 Hz^-1 sr^-1 | same | per selected wavelength: S[Nspace] (S[4 Nspace] when `Stokes`) |

The int `Nspect` (selected wavelengths) of the ray file is a dimension size.

## Open points (what the design does not settle)

1. **Enum-valued fields** (`result/run@stokes_mode`, `@start_j`, and the `fixed_type`, `fixed_option` ints): the draft
   writes strings for the two run attributes (the reader maps the enum numbers of `rh.h`) and the raw enum number for
   the fixed-transition ones. Q-99 may choose otherwise; change the schema and the reader together.
2. **2-D and 3-D direction cosines.** The design says "2-D `mu_x`, `mu_z`", but the XDR files write `mux`, `muy` (and
   `muz` is derived). The draft writes all three in 2-D and 3-D; `mu_y` is in both formats, `mu_z` only in HDF5.
3. **Ragged continuum tables** (`continuum_lambda`, `continuum_alpha`): concatenated 1-D arrays; `continuum_nlambda`
   (a row now) splits them: a hydrogenic continuum contributes one wavelength and no cross section. Q-99 may choose
   offsets or a padded layout instead.
4. **`fixed_*` transitions and `line_i`, `line_j` base** (0-based as in the XDR file) are in the draft; the proposal does
   not list them. `Nlambda`, `Nblue` are rows (`line_nlambda`, `line_nblue`, `continuum_*`).
5. **`record` of the opacity** has `to_obs` in the proposal (`[lambda(, ray, to_obs)]`), the XDR `asrs.out` has none
   (only the `to_obs = TRUE` record is written). The draft has `[lambda]` (static) or `[lambda, ray]`; the reader tells
   them apart by the size, which is ambiguous for `Nrays = 1`.
6. **Units not checked against the code**: the weights in `u`, `fixed_strength` (dimensionless?), the continuum cross
   sections in m^2, `adamp` (dimensionless), `vbroad` in m s^-1 (the Doppler width as velocity, not the thermal
   speed alone). The proposal fixes SI for the rest.
7. **`geometry` root attribute vs `topology`**: the brief lists `topology` as having no HDF5 counterpart; it could be
   compared through `geometry` (`plane_1d`, `plane_2d`, `plane_3d`) if wanted.
8. **`state/atmosphere/ne` and `result/atmosphere/ne`** are the same array of `atmos.out`; the reader yields it under
   both keys.
9. **`diagnostics/background`**: the XDR side is `background.dat` (floats, scaled emissivity) with `brs.out`; not read
   until Q-98, so the rows are `both` on paper and compared only then.
10. **Passive atom IDs in `metals.out`** need `atoms.input` (keyword runs); a run directory without it (a TOML run that
    wrote XDR files) has `metals.out` compared as bytes.
