# tools/g2tables: the tables of `bezier3_g2_moments` (N-91)

`src/transfer/bezier_g2.c` evaluates the moments of the G2 step (quadratic
Bezier source function in the path length, log-linear opacity) from two tables
of piecewise polynomials, `src/transfer/bezier_g2_tables.c`. That file is
generated and checked in; the build does not run the generator. The layout of
the arrays and what they fit are documented at the top of `bezier_g2.c`, the
parameters in `bezier_g2_tables.h` (the array sizes there must match the
configuration: a mismatch does not compile).

| file | what |
|---|---|
| `gen_g2tables.c` | the generator: fits each cell by Chebyshev interpolation of `g2_exact` values (long double), converts to monomials, writes the C source one number per line (the form `clang-format` leaves alone) |
| `g2_exact.h` | the long-double reference for the moments (adaptive Gauss-Legendre in `t`, no singularity); also used by `tests/unit/test_g2moments.c` |
| `g2tables.cfg` | the configuration: `near` (`\|L\| <= 2`, `h < 260`) and `far` (`\|L\| <= 15`, `h < 60`) |

Each cell is a pure function of its inputs (no random numbers, no reduction
over threads that changes values), so the output does not depend on the number
of OpenMP threads. The numbers are written with `%.17g`.

## Regenerate

```sh
cmake -S . -B build-g2gen -DRH_BUILD_G2GEN=ON      # off by default
cmake --build build-g2gen --target gen_g2tables
build-g2gen/tools/g2tables/gen_g2tables tools/g2tables/g2tables.cfg /path/to/new.c
cmp /path/to/new.c src/transfer/bezier_g2_tables.c  # must print nothing
clang-format --dry-run --Werror /path/to/new.c      # must print nothing
```

It takes about 40 s of CPU (5 s on 8 threads). The output depends on the
long-double `cosl`, `expl`, `expm1l` of the C library: on the machine and
library that made the checked-in file (x86-64 Linux, glibc 2.28) the result is
byte-identical; elsewhere a last-digit difference in a few coefficients is
expected and harmless (the unit test measures the accuracy, not the bytes).
There is no regeneration check in CI.

To change a table: edit `g2tables.cfg` and the `G2_*` numbers in
`bezier_g2_tables.h` together, regenerate, run `ctest -R test_g2moments -V` and
read the measured errors it prints.
