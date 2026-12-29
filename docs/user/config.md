# Configuration

`rh` is configured by one TOML file, `run.toml` by default. It names the input files and
sets the physics options, the solver, the storage of large intermediate data, restarts
and outputs. The file is TOML 1.0; an unknown table, an unknown key or a duplicate key is
an error, and `rh` reads the whole file and checks every rule before it computes anything.
Every key is described in the [configuration reference](config-reference.md).

## Tables and keys

The keys are in tables, one per subsystem. The full name of a key is its table and its
name: `solver.method` is the key `method` in the table `[solver]`, and
`solver.anderson.depth` is `depth` in `[solver.anderson]`.

- A key that is absent takes its default. The reference gives the default of every key.
  Some defaults depend on the geometry.
- Booleans are `true` or `false`. An integer is accepted where a float is expected
  (`vmicro_kms = 3`). Enumerations are lowercase strings; a string that is not allowed is an
  error that lists the allowed ones.
- A key that carries a unit says it in its name: `lines.vmicro_kms` (km/s),
  `wavelengths.reference_nm` (nm), `polarization.b_char_tesla` (tesla).
- A file that is optional is switched off by leaving its key out, not by a value such as
  `"none"` (the exception is the names of the output files in `[output]`, where `"none"`
  skips a file).
- Four keys are required in every run: [`atmosphere.file`](config-reference.md#atmosphere-file),
  [`abundances.file`](config-reference.md#abundances-file),
  [`lines.vmicro_kms`](config-reference.md#lines-vmicro_kms) and
  [`solver.n_max_iter`](config-reference.md#solver-n_max_iter). The geometry,
  [`run.geometry`](config-reference.md#run-geometry), is required in the file or as
  `--geometry=` on the command line. At least one of
  [`solver.iter_limit`](config-reference.md#solver-iter_limit) and
  [`solver.error_limit`](config-reference.md#solver-error_limit) is required, and the lists of
  atoms and molecules in `[species]` need at least one entry each.
- Keys that exclude each other, or need each other, are checked when the file is read; the
  error names the keys.

## A minimal example

The examples in the repository have a `run.toml` that you can start from:
`examples/rhf1d/run.toml` (1-D, Ca II active, field-free polarization), `examples/rhsc2d` and
`examples/rhsc3d`. The first one, shortened:

```toml
[run]
geometry = "plane_1d"
threads = 4

[atmosphere]
file = "../../Atmos/FALC_82.atmos"

[abundances]
file = "../../Atoms/abundance.input"

[angles]
n_rays = 5

[lines]
vmicro_kms = 3.0

[data]
dir = "../../Atoms"

[solver]
n_max_iter = 25
iter_limit = 0.01

[output]
j = true
stats = true

[species]
atoms = [
  { file = "../../Atoms/H_6.atom" }, { file = "../../Atoms/C.atom" },
  { file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" },
]
molecules = [
  { file = "../../Molecules/H2.molecule" }, { file = "../../Molecules/CO.molecule" },
]
```

Run it from the directory that holds the file, with `rh` (it reads `run.toml`). The shortened
form above is not the shipped file: the shipped one lists twelve atoms and twelve molecules and
more options.

## How paths are resolved

Paths are relative to the working directory of the process, which is the directory
you start `rh` from, or absolute. They are not relative to the location of the TOML file.
Three keys change the base of other paths:

- [`output.dir`](config-reference.md#output-dir) is put in front of the names of
  the files the run writes. It is not put in front of inputs, nor in front of the `restart.*`
  files. The directory must exist.
- [`storage.dir`](config-reference.md#storage-dir) is put in front of the scratch files of
  the file stores. It defaults to `output.dir`.
- [`data.dir`](config-reference.md#data-dir) is the directory of the physics tables
  (partition functions, bound-free and free-free tables, Barklem tables). It defaults to the
  data directory of the installation, `share/rh` under the install prefix; the tables are
  looked for there unless a key such as `data.kurucz_pf` names one.

[`run.stop_file`](config-reference.md#run-stop_file) is also relative to the working
directory, not to `output.dir`.

## Looking at what rh will do

`rh --show-config` reads the configuration as `rh` would, with all checks, and prints it as
TOML, then exits. The values that were set are printed as keys; the defaults and the derived
values are printed as comments. It is the quickest way to see which defaults apply to your
geometry. Removing the `#` of a comment does not always give a valid file, because the keys
may not be valid together.

`rh --list-keys` prints every key as JSON (type, default, geometries, solver methods) and
needs no input file. The reference is made from this output.

## Keyword files from RH 2

`rh` does not read the `keyword.input`, `atoms.input`, `molecules.input` and `ray.input`
files of RH 2. The program `rh-convert` converts such a setup into a TOML file:

```
rh-convert --geometry=plane_1d -i keyword.input -o run.toml
```

It writes the keys that the keyword files set, and each legacy keyword is listed with its key
in the reference. For a 2-D or 3-D run that names the default `background.dat`, the conversion
keeps the background, the PRD weights and the angle-dependent intensities in memory (the TOML default) and says so in a
comment; `--store=memory` or `--store=file` chooses the store of all three for any run. See [What changed from RH 2](intro.md#what-changed-from-rh-2) for the
differences; for running an old keyword setup unchanged, use the git tag `keyword-final`.
`rh-convert --help` lists its options.

The design of the file and the rules that the reader checks are in
[CONFIG.md](https://github.com/NCAR/RH/blob/modernize/docs/CONFIG.md), a developer document.
