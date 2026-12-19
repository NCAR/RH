# Configuration reference

Every key that the `rh` configuration file accepts, grouped by TOML table in the order in
which `rh --list-keys` prints them. The facts next to each key (type, default, allowed
values, geometries, solver methods, legacy keyword) are generated from
[keys.json](https://github.com/NCAR/RH/blob/modernize/docs/user/keys.json), which is the output of
`rh --list-keys`; the text is written by hand. For how the file is organized, see
[Configuration](config.md).

How to read an entry:

- **Default** is what `rh` uses when the key is absent. It is one value when the default is
  the same in every geometry, else one value per geometry. `none` means there is no
  default: the key is required, or optional and absent, or computed at run time (the note in
  brackets says which).
- **Geometries** are the ones the key exists in: 1-D is `plane_1d` and `columns`, 2-D
  is `plane_2d` and 3-D is `plane_3d`. A key in another geometry is an error.
- **Solver methods** are given for the keys of the solver sub-tables. A table of a solver
  other than the chosen [`solver.method`](#solver-method) is an error.
- **Applies when** says when the key belongs to a geometry or mode that the geometry list
  does not tell.
- **Legacy keyword** is the keyword of RH 2's `keyword.input` that the key replaces.

{{rh-keys}}

## Tables with no keys in the list above

The configuration also has two arrays of tables that `rh --list-keys` does not list,
because their entries are not named keys of a fixed table.

(table-species)=
### `[species]`

The atoms and molecules of the run, in two arrays of inline tables, `atoms` and
`molecules`, in the order of the model files. At least one atom and one molecule are
required. Hydrogen must be the first atom and H2 the first molecule. Each entry has these
keys:

- `file`: the path of the model atom or molecule file (required; relative to the working
  directory unless absolute);
- `active`: `true` to solve the statistical equilibrium of the species, default `false`
  (passive). The only molecule that can be active is CO;
- `initial`: the starting populations. For atoms `"lte"` (default), `"zero_radiation"`
  (active atoms only) or `"old_populations"`; for molecules `"lte"` or `"old_populations"`.
  `"old_populations"` reads the populations from the state file named by
  [`restart.state_file`](#restart-state_file). Passive hydrogen cannot use it.

```toml
[species]
atoms = [
  { file = "../../Atoms/H_6.atom" }, { file = "../../Atoms/C.atom" },
  { file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" },
]
molecules = [
  { file = "../../Molecules/H2.molecule" }, { file = "../../Molecules/CO.molecule" },
]
```

(table-output-rays)=
### `[[output.rays]]`

Extra rays to solve after a run and write to `rays.h5` ([`output.rays_file`](#output-rays_file)),
one `[[output.rays]]` table per direction. An entry has the keys of the [`[ray]`](#table-ray)
table (`mux`, `muy`, `muz`, `wavelengths`, `ascii_table`; the same rules apply) and a `name`
for the group of the ray in `rays.h5`, by default `spectrum_<mu>`, with at most 63
characters and no `/`. The run needs no state file for these rays: each is solved from the
converged state of the run in memory. Each ray recomputes the background, so K rays cost K
backgrounds. A ray that fails ends the run with status 70 and removes `rays.h5`.
`prd.angle_dependence = "full"` is refused together with `[[output.rays]]` in `run` mode.
