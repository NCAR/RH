# Examples

Three runnable setups of `rh`, one per geometry, on the FAL-C atmosphere with Ca II active (all
other atoms and the molecules in LTE). Each directory has a `run.toml`, the configuration `rh`
reads, and the keyword files it was converted from (see below). Run an example in a source
checkout from its directory (the paths in `run.toml` are relative to it: `../../Atmos`,
`../../Atoms`, `../../Molecules`), after building `rh` (`cmake -S . -B build && cmake --build build`):

    cd examples/rhf1d && ../../build/rh

`rh` reads `run.toml` by default; the output files (`result.h5`, `state.h5`, `stats.toml`,
`background.dat`, ...) are written into the directory you run in. To keep the source tree clean,
copy the example into another directory two levels below the top of the checkout, so that the
relative paths still hold, and run there:

    mkdir -p runs && cp -r examples/rhf1d runs/ && cd runs/rhf1d && ../../build/rh `rh --show-config` prints the configuration as `rh` read it.

| Directory | Geometry | Atmosphere | Active | `run.toml` threads | Run time (iterations) |
|---|---|---|---|---|---|
| `rhf1d` | `plane_1d`, 5 rays, PRD Ca II H and K (angle-averaged), field-free Stokes with the field of `FALC_82_500G_45.B` (500 G) | `Atmos/FALC_82.atmos`, 82 depth points | Ca II | 4 | about 1.4 s (10 iterations) |
| `rhsc2d` | `plane_2d`, Gauss-Legendre angle set 3x2 | `Atmos/FALC_03x82.atmos`, 3 x 82 points | Ca II | 1 (`N_THREADS = 0` of the keyword file) | about 14 s (11 iterations) |
| `rhsc3d` | `plane_3d`, Gauss-Legendre angle set 3x2, bicubic interpolation | `Atmos/FALC_04x04x82.atmos`, 4 x 4 x 82 points | Ca II | 4 | about 38 s at 8 threads (11 iterations) |

Times: one run each of the build at the commit of the change that added these files, on a shared
24-core machine under load (load average about 40 to 50); iterations to `iter_limit = 0.01`.
Treat them as orders of magnitude. Change the number of threads with `threads` in `[run]`.

## How the run.toml files were made

`rh` reads TOML only. Each `run.toml` was made from the `keyword.input` of its directory (and the
`atoms.input`, `molecules.input` and `kurucz.input` list files next to it, which `rh-convert` reads
and `rh` does not) with `rh-convert`, run from the example directory:

    rh-convert --geometry=plane_1d -o run.toml     # rhsc2d: plane_2d, rhsc3d: plane_3d

with a comment header added. The keyword files stay as an example of the conversion;
`atoms.input`, `molecules.input`, `ray.input`, `contribute.input` and `flow.input` are not read by
`rh run.toml` (`ray.input` only by `rh-convert --mode=ray`). The configuration keys are described in
`docs/CONFIG.md`.

The test `e2e_examples_read` checks that `rh` reads and validates each `run.toml` and that the
files it names exist.
