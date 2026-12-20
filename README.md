# RH radiative transfer code

RH is a code for radiative transfer in stellar and solar atmospheres. It solves the
statistical equilibrium of multi-level atoms and molecules together with the transfer
equation (NLTE), with partial redistribution (PRD) in lines and with polarization, in
plane-parallel 1-D atmospheres, in 2-D and 3-D atmospheres, and column by column in a
3-D cube. This version of RH builds on the original RH written by Han Uitenbroek and
with contributions from several co-authors, notably Jaime de la Cruz and Tiago Pereira,
and is maintained at [NCAR/RH](https://github.com/NCAR/RH) by Alfred de Wijn.

The canonical reference for RH is Uitenbroek, H. 2001, ApJ,
557, 389 (ADS: [2001ApJ...557..389U](https://ui.adsabs.harvard.edu/abs/2001ApJ...557..389U/abstract),
DOI: [10.1086/321659](http://dx.doi.org/10.1086/321659)).

## Building

RH needs a C11 compiler, CMake 3.20 or newer, POSIX threads and an XDR
library. On Linux, XDR comes from libtirpc: install `libtirpc-devel`
(RHEL, Fedora, SUSE) or `libtirpc-dev` (Debian, Ubuntu). On macOS it is part
of the system. The HDF5 output files of TOML runs (docs/OUTPUT.md) need
the HDF5 C library 1.14 or newer with its high-level part (`libhdf5-dev`
on Debian and Ubuntu, `hdf5` with Homebrew, `hdf5-devel` on RHEL and Fedora). An HDF5 in a
conda or micromamba environment is found by naming the environment's prefix:
`cmake -B build -DCMAKE_PREFIX_PATH=<prefix of the environment>`.

```
cmake -B build
cmake --build build -j
ctest --test-dir build                    # unit tests; the programs start cleanly
cmake --install build --prefix ~/rh       # optional: ~/rh/bin/rh
```

The install also puts the shared library `librh.so` and its header `include/rh/rh.h`
(the public C API, 1-D, no files written; `docs/changes/Q-87-3.md`) in `~/rh/lib` (`lib64` on some systems) and
`~/rh/include`. A client compiles with `-I ~/rh/include` and links `-L ~/rh/lib -lrh -lm`
(`-Wl,-rpath,~/rh/lib` or `LD_LIBRARY_PATH` to find it at run time).

There is one program, `build/rh`. It runs one of the three geometries
(`plane_1d`, `plane_2d`, `plane_3d`) in one of three modes (`run`, the default;
`gcheck`, the checks of the map G; `ray`, one ray of a converged model), chosen
by `--geometry=` and `--mode=` or by `run.geometry` and `run.mode` of a TOML
configuration. `rh` reads TOML only: a legacy `keyword.input` is converted first, with
`rh-convert --geometry=plane_1d -o run.toml`. The atomic-data tools
are in `build/tools/`. Run it from a run directory; the examples
(`examples/README.md`) have their `run.toml`: `cd examples/rhf1d && ../../build/rh`
(`rh` reads `run.toml` by default).
The earlier programs `rhf1d`, `rhsc2d`, `rhsc3d`, `gcheck_*d` and `solveray_*d`
are gone (the example directories keep their names); `chartflow` and
`backgrcontr` were retired with them.

The default build type is `RelWithDebInfo` (`-O3 -g`). Options, given as
`-D<option>=<value>` when configuring:

| Option | Effect |
|---|---|
| `CMAKE_BUILD_TYPE=Release` | `-O3`, no debug information |
| `RH_O3=OFF` | `RelWithDebInfo` with CMake's `-O2` instead of `-O3` |
| `CMAKE_C_COMPILER=icx` | another compiler (on a Cray system: `cc`) |
| `RH_NATIVE=ON` | tune for the build machine's CPU (`-march=native`); the programs may not run on other machines |
| `RH_SANITIZE=address,undefined` | AddressSanitizer and UndefinedBehaviorSanitizer, for debugging |
| `RH_WARNINGS=ON` | compile with `-Wall -Wextra` |
| `RH_WERROR=ON` | treat warnings as errors (CI builds with both) |
| `RH_BUILD_TOOLS=OFF` | skip the tools in `tools/` |

Intel compilers are run with `-fp-model=precise`: RH needs IEEE
floating-point semantics.

## Command line

`rh [OPTION]... [INPUT]` takes GNU-style options:

| Option | Meaning |
|---|---|
| `-i FILE`, `--input=FILE` | read the TOML configuration from FILE (default `run.toml`); the file may also be given as the argument INPUT; a keyword file is refused, with the hint to convert it with `rh-convert` |
| `--geometry=NAME` | `plane_1d`, `plane_2d`, `plane_3d` or `columns` (`run.geometry` of the file) |
| `--mode=NAME` | `run` (default), `gcheck` or `ray` (`run.mode` of a TOML file) |
| `-l FILE`, `--logfile=FILE` | write the log to FILE instead of standard error |
| `-q`, `--quiet` | leave out the messages (warnings and errors stay) |
| `--show-config` | print the configuration read, as TOML, then exit |
| `-h`, `--help` | print the options and exit |
| `-V`, `--version` | print the version and exit |

In gcheck mode `rh` also takes the options of the checks of the map G
(`--steps`, `--lag`, `--ecnoise`, `--necn`, `--fd`, `--fdmax`,
`--perturb`); `--help` lists them. In ray mode the direction and the
wavelengths come from the `[ray]` table (`rh-convert --mode=ray` makes it from `ray.input`). Long options can be abbreviated as long
as they are unambiguous. The single-hyphen forms of earlier versions
(`-input`, `-logfile`, `-showkeywords`, ...) are no longer accepted;
`docs/rhmanual.pdf` (section 4) still describes them until the manual is
rewritten (Q-19).

## Exit status

`rh` reports the outcome of a run in its exit status (ray mode exits with 0,
64 or 70 only):

| Status | Meaning |
|---|---|
| 0 | completed and converged |
| 1–63 | completed, with problems (a bitmask, as several can occur together); the output is written. 1: populations not converged within `N_MAX_ITER` |
| 64 | usage error: an unknown option, an option without its argument, or an argument the program does not take; nothing was run |
| 70 | fatal error; the log says what went wrong (`TERMINATING_ERROR`) |
| 128 + n | killed by signal n, e.g. 136 for a trapped floating-point exception |

A batch script can test for 0, or for `status < 64` if unconverged runs
are expected (for example with a deliberately small `N_MAX_ITER`).

So far only the convergence of the populations is checked, including runs
stopped early at the end of an iteration: in run mode by a stop file
(the name in `run.stop_file`, none by default; `rh-convert` writes `STOP_RH`
for a keyword file) or by SIGINT, SIGTERM or SIGUSR1 (the first signal asks for
the stop and is acknowledged on stderr; a second one kills the run). The PRD, chemical-equilibrium and
hydrostatic sub-iterations still stop at their own limits without setting
a bit. A run with `N_MAX_ITER = 0` (formal solution only) exits with 0.

## Code style

C code follows `.clang-format`: K&R braces, one tab per indentation level
(shown as 4 columns; `.editorconfig` tells editors and GitHub), spaces for
alignment. Format before committing with clang-format 19 (`pip install
clang-format==19.1.7`, or your package manager):

```
git ls-files '*.c' '*.h' | grep -v '_reference\.h$' | xargs clang-format -i
```

CI rejects unformatted code. `git config blame.ignoreRevsFile
.git-blame-ignore-revs` makes `git blame` skip the commit that reformatted
the whole tree.

