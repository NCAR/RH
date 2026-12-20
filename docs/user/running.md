# Running rh

```
rh [OPTION]... [INPUT]
```

`rh` reads its configuration from a TOML file, runs one geometry in one mode, and writes
HDF5 files. The file is `run.toml` in the current directory unless you name another one,
either with `-i` or as the argument. See [Configuration](config.md) for the file and the
[configuration reference](config-reference.md) for its keys.

```
cd examples/rhf1d
rh                      # reads run.toml
rh -i other.toml        # or: rh other.toml
rh --restart            # continue a run from its checkpoint
```

## Options

| Option | What it does |
|---|---|
| `-i FILE`, `--input=FILE` | Read the configuration from `FILE` (default `run.toml`). The file may instead be given as an argument. |
| `--geometry=NAME` | `plane_1d`, `plane_2d`, `plane_3d` or `columns` (a cube of columns). It sets [`run.geometry`](config-reference.md#run-geometry); if both are given they must agree. |
| `--mode=NAME` | `run` (default), `ray` or `gcheck`. It sets [`run.mode`](config-reference.md#run-mode); if both are given they must agree. |
| `--restart[=FILE]` | Continue the run from a checkpoint written with a `[checkpoint]` table, with the same configuration. The bare form reads the file [`checkpoint.file`](config-reference.md#checkpoint-file) in [`output.dir`](config-reference.md#output-dir); `--restart=FILE` reads `FILE`. See [Checkpoints and restarts](#checkpoints-and-restarts). |
| `-l FILE`, `--logfile=FILE` | Write the log to `FILE` instead of standard error. |
| `-q`, `--quiet` | Leave out the messages. Warnings and errors stay. |
| `--show-config` | Print the configuration as TOML, with the defaults and derived values as comments, then exit. See [Configuration](config.md#looking-at-what-rh-will-do). |
| `--list-keys` | Print every key of the configuration as JSON, then exit. |
| `-h`, `--help` | Display the help and exit. |
| `-V`, `--version` | Print the version and exit. |

The options below are for `--mode=gcheck` only, the developer checks of the iteration map
(see [Modes](#modes)):

| Option | What it does |
|---|---|
| `--steps=N` | Plain steps of the map G from the starting state (default 30). |
| `--lag=N` | The earlier state, N steps before the end (default 3). |
| `--ecnoise=H` | Estimate the noise of G with ECnoise, with relative step `H`. |
| `--necn=N` | ECnoise points: even, 4 to 64 (default 8). |
| `--fd` | Finite-difference Jacobian products. |
| `--fdmax=F` | The largest finite-difference step (default 0.1). |
| `--perturb=NAME` | ECnoise and finite-difference directions only in the blocks of the state vector whose name starts with `NAME`. |

## Modes

**run** (default) solves the atmosphere: it iterates the populations and the radiation
field to convergence with the solver chosen by [`solver.method`](config-reference.md#solver-method),
computes the emergent spectrum and writes the output files. It is the mode of all four
geometries.

**ray** computes the spectrum of one more direction of a converged model, without solving
the model again. It reads the state of an earlier run from
[`restart.state_file`](config-reference.md#restart-state_file) (with
[`restart.j`](config-reference.md#restart-j) set), and the direction comes from the
[`[ray]`](config-reference.md#table-ray) table. To get rays in the same run as the solution, use
[`[[output.rays]]`](config-reference.md#table-output-rays) entries instead. Ray mode is not
available for the `columns` geometry.

**gcheck** is for developers. It checks the map G of the fixed-point iteration (the
convergence behaviour and the noise of the map; see
[SOLVER.md](https://github.com/NCAR/RH/blob/modernize/docs/SOLVER.md)) and needs
[`solver.method`](config-reference.md#solver-method) `= "fixed_point"`.

## Exit statuses

| Status | Meaning |
|---|---|
| 0 | The run converged. |
| 1 to 63 | The run completed with problems. The status is a set of bit flags; the flag 1 is "not converged" (the iteration limit was reached, or, in `columns`, a column did not converge, or the run was stopped). A run that stops on request without a `[checkpoint]` table also exits 1. |
| 64 | Usage error: a bad option or argument. |
| 70 | Fatal error: the run stopped; the message `TERMINATING_ERROR` says why. This includes an unreadable or invalid configuration, a keyword file given instead of a TOML file, and an input file that does not match the checkpoint. |
| 75 | Stopped on request with a checkpoint written. The run has a `[checkpoint]` table, was stopped by a signal or the stop file, and wrote `checkpoint.h5` and no outputs. Continue it with `rh --restart`. |
| 128 + n | The process was killed by signal n, for example 136 for a floating-point exception (SIGFPE). |

Ray mode exits with 0, 64 or 70. Status 75 is returned by the program itself: the flags
1 to 63 cannot make it.

## Stopping a run

A run can be asked to stop in two ways.

- **The stop file.** If [`run.stop_file`](config-reference.md#run-stop_file) names a file and
  that file exists, the run stops. The key is absent by default, so nothing is polled unless you
  set it. The path is relative to the working directory. A configuration converted by `rh-convert`
  sets it to `STOP_RH`, so `touch STOP_RH` stops such a run.
- **Signals.** SIGINT (Ctrl-C), SIGTERM and SIGUSR1 are the same request. In `run` mode
  the signal is handled; in `ray` and `gcheck` mode the default action of the signal stays.

Without a `[checkpoint]` table, the run stops at the end of the next iteration, computes the
final solution, writes every output and `stats.toml`, and exits with status 1. A line on
standard error says so at once. A second signal kills the run.

With a `[checkpoint]` table, the stop is immediate: the solver stops within the
iteration (it looks for the request also inside the sweeps), the state of the last completed
iteration is written to the checkpoint file, no output file is written, and `rh` exits with status 75.
A second signal before the write begins kills the run; once the write has begun the three signals are held
until it is finished, so a checkpoint is never left half written. If the checkpoint cannot be
written, the run says so and ends as a stop without a checkpoint does (status 1). The stop in
`run` mode with `[[output.rays]]` between rays skips the remaining rays.

## Threads and the results

[`run.threads`](config-reference.md#run-threads) sets the number of threads of the solver
(default 1). More threads give a faster run. In the `columns` geometry it is the number of
columns solved in parallel, each on one thread.

The results depend on the thread count. At a fixed thread count a run is bit for bit
repeatable. Another thread count adds the per-thread partial sums in another order, which
changes the results in the last digits (in the tests, up to about 4e-13 relative in the
spectra, from 1 thread to 4 or 8). Neither result is closer to the truth. Use the same thread
count when you compare runs bit for bit. One exception is known: hybrid PRD with velocities
(`prd.angle_dependence = "approximate"`) at more than one thread differs from run to run by
about 1e-13 in the populations. The thread count is recorded in the provenance of the output
files, together with the platform, which also affects the last digits.

## Checkpoints and restarts

A `[checkpoint]` table makes `rh` write `checkpoint.h5` (the name is
[`checkpoint.file`](config-reference.md#checkpoint-file), in
[`output.dir`](config-reference.md#output-dir)): periodically, every
[`checkpoint.every_iterations`](config-reference.md#checkpoint-every_iterations)
iterations (0: none), and when a stop request arrives. Each checkpoint replaces the one
before; it is written to a temporary file and renamed, so a kill during the write leaves
the previous one. The file is for `rh`, not for analysis.

`rh --restart` continues from it. The run is built from the same configuration, and then
`rh` compares the checkpoint's record of the inputs with the current ones. A different input
file, wavelength grid, atmosphere or configuration, or another build, is refused with status 70
and the first difference is named. The keys
[`solver.n_max_iter`](config-reference.md#solver-n_max_iter),
[`run.stop_file`](config-reference.md#run-stop_file),
[`run.threads`](config-reference.md#run-threads) and the `[checkpoint]` table may differ.
`solver.n_max_iter` is the total number of iterations: a restart with `n_max_iter = 30`
after a checkpoint at iteration 8 does the other 22.

With the same thread count and the same platform, a restart from a checkpoint of level
`exact` gives the run that was never stopped, bit for bit. A different thread count, CPU
model or C library gives a warning, and the result agrees to rounding (about 1e-13 in
populations in a measurement) but not bit for bit; the output files record this
(`/provenance/run@exact = 0`). The level `compact`
([`checkpoint.level`](config-reference.md#checkpoint-level)) holds only the populations, the PRD
rho and the electron density; the restart from it reaches the same solution within the
convergence limit but not the same bits. A `[checkpoint]` table is refused in ray and gcheck mode, in the
`columns` geometry, with `solver.method = "ng"` and with `prd.angle_dependence = "full"`;
`--restart` is refused in the other modes.

A restart is not the same as starting from the state of an earlier run with the
[`[restart]`](config-reference.md#table-restart) table, which reads `state.h5` and begins a new solve.

## Files a run writes

All names are set in `[output]` and are written in [`output.dir`](config-reference.md#output-dir).
`rh` writes the HDF5 files and no XDR files. Each file is written as `<name>.tmp` and renamed when complete.

| File | Content |
|---|---|
| `result.h5` | The results an analysis wants: the emergent spectrum and the data of the run. |
| `state.h5` | What a restart reads, and the populations and rates. |
| `diagnostics.h5` | Opt-in diagnostics, written when one of the keys `output.opacity`, `.collrate`, `.damping`, `.metals` or `.background` is on. |
| `rays.h5` | The rays of ray mode and of `[[output.rays]]`. |
| `columns.h5` | The emergent intensity of every column, in the `columns` geometry only. |
| `checkpoint.h5` | The checkpoint (see above). |
| `stats.toml` | The statistics of the run (times, counters), written when [`output.stats`](config-reference.md#output-stats) is true. |
| `<name>.asc` | The text table of a ray in 1-D, when `ascii_table` is true. |

The scratch files of the file stores (the background file, `PRD_<ID>_<j>-<i>.dat`, `Imu.dat`)
go to [`storage.dir`](config-reference.md#storage-dir). The datasets of the HDF5 files are
described in [OUTPUT.md](https://github.com/NCAR/RH/blob/modernize/docs/OUTPUT.md) until the
output reference of this manual exists.
