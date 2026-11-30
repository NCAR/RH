# RH radiative transfer code

See the installation and other documentation in the
[PDF manual](docs/rhmanual.pdf). A [changelog](docs/changelog) is also
available.

The canonical reference for RH is Uitenbroek, H. 2001, ApJ,
557, 389 (ADS: [2001ApJ...557..389U](https://ui.adsabs.harvard.edu/abs/2001ApJ...557..389U/abstract),
DOI: [10.1086/321659](http://dx.doi.org/10.1086/321659)).

## Building

RH needs a C11 compiler, CMake 3.20 or newer, POSIX threads and an XDR
library. On Linux, XDR comes from libtirpc: install `libtirpc-devel`
(RHEL, Fedora, SUSE) or `libtirpc-dev` (Debian, Ubuntu). On macOS it is part
of the system.

```
cmake -B build
cmake --build build -j
ctest --test-dir build                    # unit tests; the programs start cleanly
cmake --install build --prefix ~/rh       # optional: ~/rh/bin/rhf1d, ...
```

The programs are built in `build/rhf1d/rhf1d`, `build/rhsc2d/rhsc2d` and
`build/rhsc3d/rhsc3d`, next to the auxiliary
programs of each geometry (`solveray`, `backgrcontr`, ...); the atomic-data
tools are in `build/tools/`. Run a program from a run directory, e.g.
`cd examples/rhf1d && ../../build/rhf1d/rhf1d`. Installed, the auxiliary
programs that exist for several geometries get a suffix (`solveray_1d`,
`solveray_2d`, ...).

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

## Command line

Every program (`rhf1d`, `rhsc2d`, `rhsc3d`, `solveray`, `backgrcontr`,
`chartflow`, the `gcheck` programs) takes the same GNU-style options:

| Option | Meaning |
|---|---|
| `-i FILE`, `--input=FILE` | read the keywords from FILE (default `keyword.input`) |
| `-l FILE`, `--logfile=FILE` | write the log to FILE instead of standard error |
| `-q`, `--quiet` | leave out the messages (warnings and errors stay) |
| `-s`, `--show-keywords` | print the keywords and their values, then exit |
| `-h`, `--help` | print the options and exit |
| `-V`, `--version` | print the version and exit |

The `gcheck` programs also take the options of their checks of the map G
(`--steps`, `--lag`, `--ecnoise`, `--necn`, `--fd`, `--fdmax`,
`--perturb`); `--help` lists them. Long options can be abbreviated as long
as they are unambiguous. The single-hyphen forms of earlier versions
(`-input`, `-logfile`, `-showkeywords`, ...) are no longer accepted;
`docs/rhmanual.pdf` (section 4) still describes them until the manual is
rewritten (Q-19).

## Exit status

`rhf1d`, `rhsc2d` and `rhsc3d` report the outcome of a run in
their exit status:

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
stopped early with a `STOP_RH` file. The PRD, chemical-equilibrium and
hydrostatic sub-iterations still stop at their own limits without setting
a bit. A run with `N_MAX_ITER = 0` (formal solution only) exits with 0.
