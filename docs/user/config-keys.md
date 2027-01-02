# Text of the configuration keys

The user text of every key of the configuration reference (`config-reference.md`). The
reference is generated: the extension `_ext/rhkeys.py` joins this text with the type,
default, values and applicability of each key from `keys.json` (the output of
`rh --list-keys`). A key without text, or text for a key that does not exist, fails the
build. Format: a heading `## the.key.name`, then plain paragraphs up to the next heading.

## run.geometry

Selects which atmosphere geometry `rh` solves. You can give it here or with `--geometry=` on the command line; if both are given they must agree, otherwise `rh` stops with an error naming both. A TOML file needs one of the two. The value `columns` runs the 1-D solver on every column of a cube of atmospheres, see [`columns.snapshot`](#columns-snapshot) and the other `columns.*` keys; it works only in `run` mode.

## run.mode

Selects what `rh` does. `run` is the normal solution. `ray` solves one more direction after a main run and writes the spectrum for it; it needs a `[ray]` table (or `[[output.rays]]` entries), `restart.state_file` and `restart.j = true`. `gcheck` is a check of the fixed-point map for testing and needs [`solver.method`](#solver-method) `= "fixed_point"`. A `--mode=` option on the command line must agree with this key.

## run.threads

Number of threads the solver uses; must be at least 1. At a fixed thread count a run is bit for bit repeatable. Another thread count sums in another order and changes the results in the last digits (up to about 4e-13 relative in the spectra in the tests); neither is closer to the truth, so use the same count when you compare runs bit for bit. In the `columns` geometry it is the number of column solvers working in parallel, each with one thread, and it is cut to the number of selected columns.

## run.stop_file

Optional path of a file that `rh` looks for at the end of each iteration. If the file exists, the run stops after that iteration with the final solution computed and all outputs written. The path is relative to the working directory, not to the output directory, and an empty string is an error. A configuration file does not poll any file unless you set this key (the converted legacy files use `STOP_RH`). `rh` also stops in the same way on SIGINT, SIGTERM or SIGUSR1; a second signal kills the run.

## columns.snapshot

Index of the snapshot of the atmosphere cube that is solved, counting from 0. The cube is the file named by [`atmosphere.file`](#atmosphere-file). It must be smaller than the number of snapshots in the cube.

## columns.x_start

First column in x to solve, counting from 0. The columns in x are chosen like Python's `range(x_start, x_end, x_step)`. A range outside the cube is an error.

## columns.x_end

End of the x range, exclusive, counting from 0. Leave it out to run to the last column in x. See [`columns.x_start`](#columns-x_start).

## columns.x_step

Step between the selected columns in x, at least 1. Use a value above 1 to sample the cube coarsely, for example for a quick test.

## columns.y_start

First column in y to solve, counting from 0. Works like [`columns.x_start`](#columns-x_start).

## columns.y_end

End of the y range, exclusive, counting from 0. Leave it out to run to the last column in y. See [`columns.y_start`](#columns-y_start).

## columns.y_step

Step between the selected columns in y, at least 1. Works like [`columns.x_step`](#columns-x_step).

## columns.gravity

Logarithm (base 10) of the surface gravity in cm s^-2, used for every column. The cube does not contain a gravity. The value must lie between 0 and 12, exclusive.

## columns.vturb_multiplier

Factor applied to the `velocity_turbulent` dataset of the cube, at least 0. Use it when the microturbulence stored in the cube is meant to be scaled. The default of 1 uses the values as they are.

## columns.warm_start

If `true`, a column starts from the departure coefficients and the mean intensity of the previous column solved by the same solver, when that column converged or reached its iteration limit. This saves iterations, not accuracy: with a stop on [`solver.iter_limit`](#solver-iter_limit) the remaining error is 1 to 5 times the limit and can grow along a chain of warm starts, while with [`solver.error_limit`](#solver-error_limit) it stayed below the limit in the tests. The result depends on [`run.threads`](#run-threads), because that sets the blocks of columns. It is worth trying when neighbouring columns are alike. It is an error together with `prd.angle_dependence = "full"`. With a depth cut or refinement the columns have depth grids of their own, and the chain moves the departure coefficients and the mean intensity of the previous column onto the next one by column mass.

## columns.precision

Floating-point type of the emergent `I` (and `Q`, `U`, `V`) in `columns.h5`: `single` writes `f4`, `double` writes `f8`. The solution itself is computed in double precision either way.

## columns.write_populations

Reserved for writing the level populations of every column. Writing them is not implemented yet, so `true` is an error.

## columns.max_failures

Stop the run after this many columns have failed, counted over all solver threads. The default 0 means no limit. A failed column is stored as NaN with its status and message in `columns.h5` and the run goes on until the limit is reached. After the stop, columns in flight are recorded as `stopped` and those not yet started as `not run`; with several threads, which columns were done by then depends on timing.

## columns.rerun

If `true`, `rh` solves again, cold, the columns of an existing `columns.h5` that did not converge (not run, iteration limit, failed or stopped), writing in place. Converged columns are not touched. The file is the one named by `output.columns_file`; a left-over `.tmp` file from a killed run is resumed instead when it is newer. Before any column runs, the cube, the column selection, the snapshot, [`columns.precision`](#columns-precision), the input files and the configuration are compared with the ones recorded in the file, and a difference refuses the re-run. Only the thread count, stop file, warm start, failure limit and the solver iteration settings may differ; [`columns.warm_start`](#columns-warm_start) is ignored.

## ray.mux

Direction cosine along x of the ray to solve, dimensionless, between -1 and 1 (exclusive). Required in ray mode in 2-D and 3-D. In 2-D it must satisfy `mux^2 + muz^2 <= 1` within a small tolerance; in 3-D `mux^2 + muy^2 < 1`.

## ray.muy

Direction cosine along y of the ray to solve, dimensionless, between -1 and 1 (exclusive). Required in ray mode in 3-D. Give only `mux` and `muy`; the third cosine is derived.

## ray.muz

Direction cosine along z of the ray to solve, dimensionless, in (0, 1]. Required in ray mode in 1-D and 2-D; in 3-D it is derived from [`ray.mux`](#ray-mux) and [`ray.muy`](#ray-muy).

## ray.wavelengths

List of indices (counting from 0) into the wavelength grid for which the opacity chi and the source function S are also written in ray mode. The default empty list means every wavelength. An index beyond the grid is an error that is reported before the solution starts.

## ray.background_file

Name of the file in which the angle-dependent background is stored for ray mode. It is used for a moving or polarized atmosphere and needs `storage.background.store = "file"`. With the memory store the file is not used: a static ray run recomputes the background itself, and a moving or polarized atmosphere gets a fresh store in memory.

## ray.ascii_table

If `true`, ray mode also writes the spectrum as text files `spectrum_*.asc`, in 1-D only.

## atmosphere.file

Path to the atmosphere file. It is required. In 1-D it is in the MULTI format and in 2-D and 3-D an XDR file. With `run.geometry = "columns"` it is the HDF5 cube of atmospheres in SI units (the layout of RH 1.5D); see [`columns.snapshot`](#columns-snapshot).

## atmosphere.itop_file

Optional path to a file giving the radiation incident on the top of the atmosphere. Leave it out for no incident radiation. It exists in 1-D only; in 2-D and 3-D the top boundary comes from the atmosphere file and the key is an error. It is not available in the `columns` geometry.

## atmosphere.depth_cut.t_max

Optional temperature in K above which the top of the atmosphere is dropped. Starting from the top (depth index 0), the first point with a temperature at or below this value becomes the new top, and the points above it are removed; nothing is interpolated, and a cool point inside a hot corona counts as the top. It exists in the 1-D geometry and the `columns` geometry (each column is cut) and is an error in 2-D and 3-D. The value must be finite and above 0. If no point is at or below it, or fewer than 3 points would remain, the run stops (a column of the `columns` geometry fails, with a message that names the value and the temperature range). Leave the key out for no cut. The wavelength grid is that of the atmosphere before the cut. A 1-D run records the index of the new top and the original number of depth points on `/atmosphere` in `result.h5`; a `columns` run records them, with the height and tau500 of every column, in `columns.h5`. A start that reads data by depth point (`restart.state_file`, `old_populations`, `chemistry.non_ice_file`, `rh --restart`) is read on the cut grid in the 1-D geometry and keeps its checks: a state file with another number of depth points, or a checkpoint made with other keys, is refused. In the `columns` geometry, where each column has its own grid, those starts are refused; `columns.warm_start` is allowed.

## atmosphere.depth_refine.enabled

If `true`, the depth grid of the atmosphere is refined: the atmosphere is resampled onto a new set of depth points (see [`atmosphere.depth_refine.points`](#atmosphere-depth_refine-points)) that are spread evenly over how much the atmosphere changes, so that the points gather where the temperature, the hydrogen density or the optical depth change quickly. The default is `false`. It exists in the 1-D geometry and the `columns` geometry (each column is refined) and is an error in 2-D and 3-D. The atmosphere is first set up once as it is, to find its optical depth at 500 nm, which costs one extra background calculation per atmosphere (about 20 ms for the FALC atmosphere); `points` and `tau_max` without `enabled = true` are an error. The grid ends at the first point with tau500 at or above [`atmosphere.depth_refine.tau_max`](#atmosphere-depth_refine-tau_max). It can be combined with a depth cut (the cut is made first). A start that reads data by depth point (`restart.state_file`, `old_populations`, `chemistry.non_ice_file`, `rh --restart`) is read on the cut grid in the 1-D geometry and keeps its checks: a state file with another number of depth points, or a checkpoint made with other keys, is refused. In the `columns` geometry, where each column has its own grid, those starts are refused; `columns.warm_start` is allowed. A number of points at or above the number of input points is recommended; fewer trades accuracy in the bulk of the atmosphere for the transition region.

## atmosphere.depth_refine.points

The number of depth points of the refined grid, 3 to 100000. Leave it out, or use 0, for as many points as the atmosphere has (after the cut, if there is one). It may be more than the atmosphere has. A `columns` run records it as `columns/ndep` and makes the depth dimension of `columns.h5` the larger of this and the depth points of the cube.

## atmosphere.depth_refine.t_weight

The factor of the temperature term of the measure that spreads the points of the refined grid, finite and above 0. The default is 1, which is the measure of RH 1.5D. Larger values put more points where the temperature changes, such as the transition region, which is better for the wavelengths formed there (the extreme ultraviolet, the Lyman continuum) at some cost elsewhere; 5 gives 2 to 3 times more points above 10 000 K. It needs [`atmosphere.depth_refine.enabled`](#atmosphere-depth_refine-enabled) `= true`.

## atmosphere.depth_refine.tau_max

The optical depth at 500 nm, finite and above 0, where the refined grid ends: at the first point of the atmosphere with tau500 at or above this value, or at the bottom of the atmosphere when there is none. The default is 100. The tau500 of the refined grid is recomputed on it, so at the last point it can differ a little from this value.

## atmosphere.hydrostatic

If `true`, the 1-D atmosphere is brought into hydrostatic equilibrium during the solution, as a step of the NG solver. This applies to the 1-D plane-parallel geometry only and needs [`solver.method`](#solver-method) `= "ng"`; any other method is an error. It is not available in the `columns` geometry.

## abundances.file

The element abundance file, in the same format as the abundance file of the keyword front end. The file is read by the program, so the path is resolved from the directory where you start `rh`. The file is taken as logarithmic only when its hydrogen entry is exactly 12.00. See also [`abundances.metallicity_dex`](#abundances-metallicity_dex).

## abundances.metallicity_dex

Metallicity offset in dex. Every element except hydrogen is multiplied by 10 to the power of this value; at present helium is scaled too. Leave it at 0 to use the abundances of [`abundances.file`](#abundances-file) as they are.

## angles.set

The set of directions (rays) used for the angle quadrature. In 1-D, `gauss_legendre` uses [`angles.n_rays`](#angles-n_rays) Gauss-Legendre rays; `gauss_lobatto` uses the Gauss-Lobatto rule, with `n_rays` of 2 or 3 directions per hemisphere (the 4- and 6-point rules); `vertical` uses the single vertical ray; `eddington` uses the single Eddington ray with mu = 1/sqrt(3). In 2-D and 3-D the key is required and names a set (`a2` to `a8`, `b4` to `b8`), `vertical` (one ray), or `gl`, a Gauss-Legendre grid whose size is given by [`angles.n_inclination`](#angles-n_inclination) and [`angles.n_azimuth`](#angles-n_azimuth). A multi-dimensional set in 1-D, a 1-D-only set in 2-D or 3-D (including `eddington`), and a count key that does not belong to the chosen set are errors.

## angles.n_rays

The number of rays per hemisphere in 1-D. It is required with `gauss_legendre` (any positive number) and `gauss_lobatto` (2 or 3). It is an error with `vertical` and `eddington` (one fixed ray) and in 2-D and 3-D, where the number of rays follows from [`angles.set`](#angles-set).

## angles.n_inclination

The number of inclination angles of the Gauss-Legendre grid in 2-D and 3-D. Required with `angles.set = "gl"` and an error otherwise. At least 1; the upper limit is the compile-time `NMAXINCLINATION` of the build. Used together with [`angles.n_azimuth`](#angles-n_azimuth).

## angles.n_azimuth

The number of azimuth angles of the Gauss-Legendre grid in 2-D and 3-D. Required with `angles.set = "gl"` and an error otherwise. At least 1; the upper limit is the compile-time `NMAXAZIMUTH` of the build. Used together with [`angles.n_inclination`](#angles-n_inclination).

## wavelengths.table_file

Optional file with extra wavelengths, in nm, to add to the wavelength grid (the wave table). The grid always contains the wavelengths of the lines and the continua; this file adds points. Omit the key for no extra wavelengths. An empty string or `"none"` is an error.

## wavelengths.reference_nm

The reference wavelength in nm. It is added to the wavelength grid and is the wavelength used for the optical depth scale (`convertScales`). In 1-D it must be positive; in 2-D and 3-D it may be 0, which adds no extra point (the shipped 2-D and 3-D examples use 0).

## wavelengths.vacuum_to_air

Write the output wavelengths in air instead of vacuum. It affects wavelengths at and above 200 nm (the `VACUUM_TO_AIR_LIMIT` of the code); shorter wavelengths stay in vacuum. The wavelengths of the calculation itself are not changed, only those of the output.

## lines.vmicro_kms

The characteristic microturbulent velocity in km/s. It sets the wavelength grid around the lines (how far and how finely each line is sampled), so choose a value typical of the atmosphere. It is required. It does not replace the microturbulence of the atmosphere file.

## lines.vmacro_threshold_kms

The macroscopic velocity, in km/s, that decides whether the atmosphere counts as moving. If the velocity exceeds it at any depth point, the line opacity is computed separately for each direction; if it exceeds it nowhere, the atmosphere is treated as static and one opacity serves all directions. At the default 0 any non-zero velocity makes the atmosphere moving; raise it to save time when the flows are negligibly small.

## chemistry.solve_ne

How the electron density is obtained. With `none`, the electron density of the atmosphere file is used as given. With `once`, it is solved from the chemical equilibrium once, before the iteration. With `iteration`, it is also updated during the iteration and becomes part of the solver state; this is more expensive and conflicts with [`storage.background.reuse`](#storage-background-reuse) and with [`chemistry.non_ice`](#chemistry-non_ice) when the solver is not `ng`, and then forces [`storage.background.double_precision`](#storage-background-double_precision) to `true`.

## chemistry.non_ice

Take the molecular concentrations from an earlier run instead of the instantaneous chemical equilibrium. Needs [`chemistry.non_ice_file`](#chemistry-non_ice_file) with the earlier run's state file. It conflicts with `chemistry.solve_ne = "iteration"` when the solver is not `ng`.

## chemistry.non_ice_file

The state file (the `state.h5` of an earlier run) from which the molecular concentrations are read when [`chemistry.non_ice`](#chemistry-non_ice) is true. It is required then and an error otherwise. The file must contain every molecule of the run and the same number of depth points; a file made for another atmosphere gives a warning that names both atmospheres.

## background.hydrogen_lte

Use LTE populations, computed from the total hydrogen density, for hydrogen in the background opacity when hydrogen is not an active atom. Without it, passive hydrogen takes its populations from the atmosphere file, which must then give the populations of every level. Set it when the atmosphere gives only the total hydrogen density (for example a `columns` cube with `nhydr = 1`). A 1-D atmosphere without hydrogen populations uses LTE populations either way.

## background.allow_passive_bb

Include the bound-bound opacity of the lines of passive atoms (hydrogen included) in the background opacity. On by default. Setting it to `false` leaves out those lines.

## background.opacity_fudge_file

Optional file with an opacity fudge table: a count N, then N rows of `lambda f1 f2 f3`. The factors, interpolated linearly in wavelength, scale three parts of the background opacity: f1 the H⁻ opacity, f2 the scattering opacity, f3 the bound-free opacity of the metals. Omit the key for no fudge. An empty string or `"none"` is an error.

## background.kurucz.line_lists

A list of Kurucz line-list files, given as paths, to include as line opacity in the background. The default empty list uses no Kurucz lines. The keyword front end took the name of a file listing the line-list files; here you name the line-list files themselves.

## background.kurucz.scatter

Treat the Kurucz lines as scatterers in the background instead of as pure absorbers. It only matters when [`background.kurucz.line_lists`](#background-kurucz-line_lists) is not empty.

## background.kurucz.explicit_labels

Set this to `true` when the level labels in the Kurucz line lists carry explicit quantum numbers. Labels with and without explicit quantum numbers cannot be mixed in one run. It only matters when [`background.kurucz.line_lists`](#background-kurucz-line_lists) is not empty.

## background.scattering.n_max_scatter

Maximum number of lambda iterations of the scattering in the background, done before the main iterations start (and, as the same loop, before the final spectrum is made). The loop stops earlier when the change falls below [`solver.iter_limit`](#solver-iter_limit). At least 0.

## background.scattering.n_max_iter

The maximum number of iterations of the per-wavelength iteration of the background scattering. At least 0; 0 uses the plain lambda iteration instead. The iteration stops earlier when [`background.scattering.iter_limit`](#background-scattering-iter_limit) is reached. The default is rarely changed.

## background.scattering.iter_limit

The convergence limit of the background scattering iteration. It must be larger than 0 when [`background.scattering.n_max_iter`](#background-scattering-n_max_iter) is above 0. If you do not set it, it is 0.1 times the tighter of `solver.iter_limit` and `solver.error_limit` (the latter only if positive), and with `solver.method = "newton_krylov"` at most `solver.newton.noise`, so the background stays well inside what the main solver tests.

## background.scattering.anderson_depth

The depth (number of previous iterates) of the Anderson acceleration of the background scattering iteration. 0 to 50; 0 switches the acceleration off.

## background.scattering.operator

The approximate operator of the background scattering iteration. `tridiagonal` uses the tridiagonal part of the exact operator, which converges faster; `diagonal` uses only the diagonal (a Jacobi step).

## background.scattering.linear_albedo

The scattering albedo above which a wavelength is solved with the linear formal solver instead of the Bezier solver, so that its background scattering can be iterated. The cubic Bezier solver (`formal_solution.source = "bezier3"`, the default) has no positive operator, so the iteration needs this fall-back. The albedo that counts is the largest one at depths below the vertical optical depth [`background.scattering.linear_tau`](#background-scattering-linear_tau), measured from the top. At least 0; 1 or more switches the fall-back off, and the background scattering iteration is then refused with `bezier3`.

## background.scattering.linear_tau

Vertical optical depth, measured from the top, above which the largest scattering albedo is not looked at: only the layers deeper than this depth count for [`background.scattering.linear_albedo`](#background-scattering-linear_albedo), because above it the photons escape and the lambda iteration converges. At least 0.

## data.dir

Directory that holds the physics tables shipped with RH. Each table below is looked up as a file in this directory unless you give its own key. Change it only if you keep modified or additional copies of the tables elsewhere; a relative path is used as written.

## data.kurucz_pf

Path of the Kurucz partition-function table. Set it to use a different table; otherwise the file in [`data.dir`](#data-dir) is used.

## data.hminus_bf

Path of the H- bound-free table (an `.ecsv` file, after McLaughlin et al. 2017). Set it to use a different table; otherwise the file in [`data.dir`](#data-dir) is used.

## data.gaunt_ff

Path of the table of free-free Gaunt factors (after van Hoof et al. 2014). Set it to use a different table; otherwise the file in [`data.dir`](#data-dir) is used.

## data.barklem_sp

Path of the Barklem table for van der Waals broadening of s-p transitions. Otherwise the file in [`data.dir`](#data-dir) is used. There is rarely a reason to change it.

## data.barklem_pd

Path of the Barklem table for van der Waals broadening of p-d transitions. Otherwise the file in [`data.dir`](#data-dir) is used. There is rarely a reason to change it.

## data.barklem_df

Path of the Barklem table for van der Waals broadening of d-f transitions. Otherwise the file in [`data.dir`](#data-dir) is used. There is rarely a reason to change it.

## formal_solution.source

How the source function is interpolated along a ray between depth points in the intensity (unpolarized) formal solution. `"linear"` is piecewise linear; `"bezier3"` uses cubic Bezier segments. The default (`"bezier3"` in 1-D, `"bezier2_path"` in 2-D and 3-D) is the better choice for normal use; `"linear"` is mainly useful for comparison. `"bezier2_path"` uses quadratic Bezier segments in the path length with the opacity exponential along the step. The removed value `S_PARABOLIC` of the legacy keyword is an error.

## formal_solution.source_stokes

Interpolation method of the formal solution for polarized (Stokes) transfer. Only `"delo_bezier3"` exists (DELO method with cubic Bezier interpolation); the key is kept so that a second method can be added later, and you do not need to set it.

## formal_solution.source_longchar

Source-function interpolation used by the long-characteristics formal solution in two and three dimensions. `"linear"` is piecewise linear and `"bezier3"` uses cubic Bezier segments. It is an error in one-dimensional runs.

## formal_solution.interp_2d

Interpolation used in two-dimensional runs when a ray crosses grid cells: `"linear"` or `"bezier"`. It is an error outside the two-dimensional geometry.

## formal_solution.interp_3d

Interpolation used in three-dimensional runs when a ray crosses grid cells: `"linear"` or `"bicubic"`. It is an error outside the three-dimensional geometry.

## polarization.mode

Selects the polarization treatment. `"none"` solves unpolarized transfer. `"field_free"` iterates the populations and the PRD scattering field-free and applies the Zeeman components of the line profiles only for the final spectrum. `"full_stokes"` solves the full polarized transfer self-consistently with the magnetic field.

With [`polarization.field_file`](#polarization-field_file) the mode may not be `"none"`. Without a field file, `"field_free"` and `"full_stokes"` need [`polarization.background_polarization`](#polarization-background_polarization) set to `true`.

## polarization.field_file

Name of the file with the magnetic field of the atmosphere. If absent, no field is read. Setting it requires [`polarization.mode`](#polarization-mode) other than `"none"`, and you should also set [`polarization.b_char_tesla`](#polarization-b_char_tesla). The file format is chosen by [`polarization.field_format`](#polarization-field_format).

## polarization.field_format

Binary format of the magnetic-field file: `"xdr"` is portable XDR, `"native"` is native doubles of the machine. It is an error without [`polarization.field_file`](#polarization-field_file).

## polarization.b_char_tesla

Characteristic magnetic field strength in tesla (1 T = 10^4 G), used to set the wavelength grids of the lines. Set it to a typical field strength of the atmosphere when you read a field file; with a field file and a value of 0 (or unset) RH issues a warning. It is an error without [`polarization.field_file`](#polarization-field_file).

## polarization.magneto_optical

Switches magneto-optical effects on or off in the polarized transfer. Leave it at the default unless you want to test their influence.

## polarization.background_polarization

Includes scattering polarization in the background opacity. It is required, set to `true`, when [`polarization.mode`](#polarization-mode) is `"field_free"` or `"full_stokes"` and no [`polarization.field_file`](#polarization-field_file) is given.

## prd.n_max_iter

Number of partial-redistribution (PRD) sub-iterations done per main iteration; with `solver.method = "ng"` it is the maximum. Zero makes all lines complete redistribution (CRD). The value must be 0 or larger.

## prd.damping

Fraction of the change of the PRD ratio rho that is applied in each PRD sub-iteration; it must be in (0, 1]. Lower values are more cautious. If not set, it is 0.7, or 1.0 with [`solver.method`](#solver-method) = `"ng"`.

## prd.rebuild_factor

Only with [`prd.angle_dependence`](#prd-angle_dependence) = `"full"`: how long the PRD redistribution weights of a line are kept as the solution settles. The line profiles follow the populations and electron density of the solution, and when a line's damping has changed its weights, which take seconds to minutes per line to build, would be stale. They are kept while the relative change of the damping (and Doppler width) since they were built is at most this factor times the convergence measure of the latest iteration, the value compared with [`solver.iter_limit`](#solver-iter_limit); the weights then follow the damping as the iteration converges, with an error of the order of the stopping error. `0` rebuilds them at every change. The value must be 0 or larger; the default is 1.0. Before the first iteration is completed and at the end of the run the weights are always rebuilt. The run log and `stats.toml` count the builds and the refreshes that kept the weights.

## prd.angle_switch

Only with [`prd.angle_dependence`](#prd-angle_dependence) = `"full"`: when the solve switches to the angle-dependent PRD. The angle-dependent redistribution weights take seconds to minutes per line to build, the angle-averaged ones a few hundredths of a second, and the first iterations of a solve change the populations too much for the weights built then to be used for long. The solve therefore starts with the angle-averaged treatment and switches to the angle-dependent one after the first completed iteration whose convergence measure (the value compared with [`solver.iter_limit`](#solver-iter_limit)) is below this factor times `solver.iter_limit`; the run log says `PRD: angle-dependent from iteration k`, and `stats.toml` has `prd_full_from`. The switch is forced after 30 angle-averaged iterations, and when fewer than 10 iterations of [`solver.n_max_iter`](#solver-n_max_iter) remain. The solver restarts its acceleration history at the switch, and the run cannot be declared converged before three iterations of the angle-dependent stage. The output, the final formal solution and everything after the solver are angle-dependent as before; the result agrees with a run that is angle-dependent from the start to within the stopping error. `0` is angle-dependent PRD from the first iteration (the behaviour before this key). A run that is angle-dependent from the start anyway ignores the factor: a start from `OLD_J`, [`prd.xrd`](#prd-xrd) = `true`. The value must be 0 or larger and finite; the default is 10.

## prd.angle_dependence

Treatment of the angle dependence of PRD scattering. `"averaged"` uses angle-averaged redistribution, `"approximate"` the hybrid approximation (angle-averaged redistribution in the frame of the moving gas), and `"full"` the fully angle-dependent redistribution. `"full"` is not available with `[[output.rays]]` in run mode or with checkpoints.

In all three treatments the scattering integral interpolates the radiation field linearly in wavelength between the wavelength points of the line, so its accuracy is set by how finely the line core is sampled (`Nlambda` and `qcore` of the line in the atom file). In a test with FAL-C and the Ca II H and K lines at about 1.2 to 1.7 Doppler widths between points in the core, the interpolation changed the scattering integral by up to 7% near optical depth 1e-5 at 500 nm and the PRD ratio rho by at most 2%, and by less than 1e-5 deeper than optical depth 0.05; that is about the size of the change that four times as many wavelength points make in the mean intensity itself. If the line core matters, sample it more finely: the error of linear interpolation falls with the square of the spacing.

## prd.xrd

Turns on cross redistribution (XRD) for lines that share an upper level.

## prd.hybrid_limit_memory

Reduces memory of the hybrid PRD treatment ([`prd.angle_dependence`](#prd-angle_dependence) = `"approximate"`) by working without interpolation tables. The combination with other angle treatments is not checked.

## solver.method

Chooses the iteration scheme for the populations and radiation field. `"anderson"` is Anderson acceleration (the default), `"ng"` is Ng acceleration with its extra PRD and collisional-relaxation settings, `"fixed_point"` is the plain fixed-point iteration (with optional Ng acceleration), and `"newton_krylov"` is the Newton-Krylov solver.

Solver-specific settings go in `[solver.anderson]`, `[solver.newton]` and `[solver.ng]`; a table of a solver other than the chosen one is an error. `[solver.ng]` is also allowed with `"fixed_point"`, but its sub-tables are not.

## solver.n_max_iter

Maximum number of main iterations. Required. Must be 0 or larger.

## solver.iter_limit

Convergence limit on the populations: the run stops when the largest relative change, max |new - old| / |new| over the active populations, falls below it. It must be larger than 0. It is a stop criterion on the change, not a bound on the error; the remaining error is larger when convergence is slow, typically a few times the limit and more from a warm start. For a bound on the error use [`solver.error_limit`](#solver-error_limit).

At least one of this key and [`solver.error_limit`](#solver-error_limit) is required. With `"ng"` and `"fixed_point"` this key is required; with `"anderson"` and `"newton_krylov"` you may give only `error_limit`, and `iter_limit` then takes its value.

## solver.error_limit

Limit on the estimated error of the converged state, which must be larger than 0. The run stops when both the residual and an extrapolated estimate of the distance to the fixed point (populations, electron density, rho, J) are below it. Use it when the result needs an error bound, for example on restarts. The estimate costs extra evaluations, roughly 1.1 to 1.5 times the iterations of [`solver.iter_limit`](#solver-iter_limit) at the same value.

It works only with `"anderson"` and `"newton_krylov"`; with `"ng"` or `"fixed_point"` it is an error. If absent there is no error limit.

## solver.i_sum

The reference level of the statistical-equilibrium solution for an active atom: the GTH solver eliminates it last, and the LU solver replaces its equation by particle conservation. `-1` takes the level with the largest population (from the previous iteration) at each depth. Otherwise give a level index, which must be valid for every active atom; RH checks it against the number of levels of each one. The default is right for almost every run.

## solver.anderson.depth

Number of previous iterations that Anderson acceleration keeps and combines when it extrapolates. Allowed range is 0 to 50. `0` turns the extrapolation off and gives plain fixed-point iteration. A larger depth can speed up convergence but needs more memory (about three state vectors per step of depth). Change it only when tuning a hard case.

## solver.anderson.delay

Number of iterations before the first extrapolation. The history is collected from the first iteration, but the first extrapolation happens only after the iteration given here (and never before the second). Must be 0 or larger. Raise it if the first iterations are too far from the solution for extrapolation to help.

## solver.anderson.cond_max

Largest condition number allowed for the least-squares problem behind the extrapolation. While the condition number is above this value, the oldest stored iteration is dropped. Must be greater than 1. A smaller value makes the extrapolation more conservative, with a shorter effective history. Rarely needs changing.

## solver.anderson.safeguard

Tolerance of the check applied after each extrapolated step. The step is accepted if its residual norm does not exceed this factor times the largest residual among the most recent accepted steps ([`solver.anderson.safeguard_window`](#solver-anderson-safeguard_window)). If it fails, RH takes the plain iteration step instead and restarts the history. Must be 0 or larger; `0` switches the check off. Lower values reject more often. Change it for runs where the extrapolation misbehaves.

## solver.anderson.safeguard_window

Number of most recent accepted steps over which the safeguard of [`solver.anderson.safeguard`](#solver-anderson-safeguard) looks for the largest residual. Allowed range is 1 to 100. A window of 1 compares only with the newest accepted step, which is the strictest test. Has no effect when `solver.anderson.safeguard` is `0`.

## solver.anderson.variables

Choice of variables in which the acceleration works. With `log`, the logarithms of populations, rho, J and electron density are used, which keeps them positive and weights relative changes. With `relative`, the linear quantities are divided by fixed totals (for example a population by the total density of its element at that depth). The default is the better tested one; change it only to compare.

## solver.anderson.coefficients

Whether Anderson acceleration uses one set of mixing coefficients for the whole state (`global`) or a separate set for each block, meaning each atom, molecule or PRD line (`per_block`). Per-block coefficients correspond to how Ng acceleration treats each atom. `global` is the default and is the setting that was measured to work better; `per_block` is mainly for comparison.

## solver.anderson.extrapolate

Which parts of the state Anderson acceleration extrapolates. With `all`, populations, PRD rho, J and electron density are extrapolated. With `populations`, only the populations are; with `populations_rho`, the populations and the PRD rho. Entries that are not extrapolated take the value from the last plain iteration. The default is the same in every geometry (see the default shown): `populations_rho`; set it only if you want a different choice. Without PRD lines `populations_rho` is the same as `populations`.

## solver.newton.noise

Noise level of the iteration map, used to set the size of the finite-difference steps that approximate the Jacobian action in Newton-Krylov. Must lie between 0 and 1 (exclusive). It also caps the background-scattering iteration limit when that is derived (see `background.scattering.iter_limit`). An expert setting; change it only for testing.

## solver.newton.krylov_max

Maximum number of Krylov (GMRES) iterations in each Newton step. Allowed range is 1 to 200. If the inner tolerance is not met in that many iterations, the best step found is used. Raising it makes each Newton step more accurate and more costly.

## solver.newton.eta_max

Upper limit of the forcing term, which is the relative accuracy to which each Newton step solves its linear system. Must lie between 0 and 1 (exclusive). Values near 1 allow loose, cheap inner solves; smaller values force more accurate ones. An expert setting.

## solver.newton.variables

Choice of variables for the Newton-Krylov solver, as [`solver.anderson.variables`](#solver-anderson-variables) is for Anderson acceleration. With `log`, logarithms of the populations and related quantities are used, which keeps them positive. With `relative`, linear quantities are divided by fixed totals. Change it only to compare the two.

## solver.ng.delay

Iteration after which Ng acceleration may start. Must be 0 or larger. The first extrapolation comes at iteration max(`delay`, `order` + 2) - 1, so for small values [`solver.ng.order`](#solver-ng-order) sets the start. Has no effect while `order` is 0.

## solver.ng.order

Order of the Ng acceleration of the populations. `0` means no acceleration. Must be 0 or larger. The value is used with `ng` and, as an Ng acceleration of the map G, with `fixed_point`. Typical shipped examples use `2` (with [`solver.ng.period`](#solver-ng-period) 3).

## solver.ng.period

Number of iterations between Ng extrapolations. Must be 1 or larger when [`solver.ng.order`](#solver-ng-order) is above 0. With a period of at most `order`, the extrapolation window includes the previous extrapolated step.

## solver.ng.molecules

If `true`, Ng acceleration is applied to the populations of active molecules as well as to those of atoms. It uses the same [`solver.ng.order`](#solver-ng-order), delay and period. The default leaves molecular populations unaccelerated.

## solver.ng.prd.iter_limit

Convergence limit of the PRD sub-iterations that RH runs inside each main iteration, as a relative change of the PRD rho. A negative value uses the current maximum population change of the main iteration instead. Setting it to `0` means a fixed number of PRD sub-iterations, set by `prd.n_max_iter`. Only for `solver.method = "ng"`; the other methods always behave as if it were 0.

## solver.ng.prd.ng_delay

Iteration of the PRD sub-iteration after which Ng acceleration of rho may start. Must be 0 or larger. The PRD counterpart of [`solver.ng.delay`](#solver-ng-delay). Has no effect while [`solver.ng.prd.ng_order`](#solver-ng-prd-ng_order) is 0.

## solver.ng.prd.ng_order

Order of the Ng acceleration of the PRD sub-iterations. `0` (the default) turns it off. Must be 0 or larger. The PRD counterpart of [`solver.ng.order`](#solver-ng-order).

## solver.ng.prd.ng_period

Number of PRD sub-iterations between Ng extrapolations. Must be 1 or larger when [`solver.ng.prd.ng_order`](#solver-ng-prd-ng_order) is above 0. The PRD counterpart of [`solver.ng.period`](#solver-ng-period).

## solver.ng.collisional_relaxation.n_step

Number of initial iterations in which the collisional rates are scaled by a relaxation factor, to help a start far from equilibrium. `0` (the default) switches it off. Must be 0 or larger. The scaling weakens as the iteration count approaches `n_step`; see [`solver.ng.collisional_relaxation.factor`](#solver-ng-collisional_relaxation-factor). Only with `solver.method = "ng"`.

## solver.ng.collisional_relaxation.factor

Scale factor for collisional relaxation, effective during the first [`solver.ng.collisional_relaxation.n_step`](#solver-ng-collisional_relaxation-n_step) iterations. The collisional rates in iteration n are multiplied by `factor` raised to the power 1 - `n_step`/n. With `1.0` (the default) there is no change. Has no effect while `n_step` is 0.

## storage.dir

Directory in front of the names of the scratch files of the file stores, such as the background file, the PRD weight files and `Imu.dat`. A relative name is taken relative to the working directory of the run; an absolute name is used as it is. It is not put in front of files that the run reads (the `restart.*` keys). The directory must exist and be writable; RH checks this before reading or computing anything, as for `output.dir`. The default is the value of `output.dir`.

## storage.background.store

Where the background opacities are kept. With `memory`, they stay in memory, RH prints their size once after the first fill, and no background file and no `brs.out` is written. With `file`, they go to a scratch file named by [`storage.background.file`](#storage-background-file), which can be reused by a later run with [`storage.background.reuse`](#storage-background-reuse). A converted keyword file always gets `file`, as the keyword front end always used the file.

## storage.background.file

Name of the background scratch file, put after [`storage.dir`](#storage-dir). It is written with a header that records the data it was made from, so a later run can check that it fits. Allowed only with `storage.background.store = "file"`; with `memory` it is an error.

## storage.background.reuse

If `true`, RH opens the background file read-only and skips computing the background opacities. It is refused if the file was made from other data than the current run (the message says which of four hashes differs). Allowed only with `storage.background.store = "file"`. It conflicts with `chemistry.solve_ne = "iteration"` combined with a G solver (any `solver.method` other than `ng`).

## storage.background.double_precision

Stores the background opacities in double precision instead of single. The default is `true` when [`chemistry.solve_ne`](#chemistry-solve_ne) is `"iteration"` with a solver other than `"ng"`, otherwise `false`. In that combination, setting it to `false` is an error. Change it only if you want to trade memory for accuracy in the stored background.

## storage.prd_weights.store

Chooses where the folded redistribution weights of the PRD lines are kept: `"memory"` or `"file"` (one scratch file `PRD_<ID>_<j>-<i>.dat` per line, in [`storage.dir`](#storage-dir)). The memory store needs as much memory as the files would take, which can be large in 3-D (an estimate of 45 GB per line for 256 x 256 x 200 points), so choose `"file"` there.

## storage.imu.store

Chooses where the angle-dependent intensities are kept when [`prd.angle_dependence`](#prd-angle_dependence) is `"full"`: `"memory"` or `"file"` (the scratch file `Imu.dat` in [`storage.dir`](#storage-dir)). The key has no effect with other values of `prd.angle_dependence`. With the memory store, a restart fills it from [`restart.imu_file`](#restart-imu_file).

## restart.state_file

The `state.h5` file of an earlier run, from which this run takes its starting values. It is required, and allowed only, when something is restarted: [`restart.j`](#restart-j) or [`restart.jgas`](#restart-jgas) is `true`, an atom or molecule has `initial = "old_populations"`, or `run.mode = "ray"`. The path is relative to the working directory, not to [`output.dir`](#output-dir). The file is read and closed before the run writes anything, so it may be the `state.h5` that this run will overwrite. An empty string or `"none"` is an error.

## restart.j

Starts from the mean intensity J of the earlier run (and J20 with `background_polarization`), read from [`restart.state_file`](#restart-state_file), instead of a new one. The earlier run must have written it with [`output.j`](#output-j), and it must have used the same wavelength grid and atmosphere. Every active atom must then have `initial = "old_populations"`. Ray mode requires this key to be `true`.

## restart.jgas

Reads the gas-frame J of hybrid PRD from `/radiation/Jgas` of [`restart.state_file`](#restart-state_file). The earlier run must have written it with [`output.jgas`](#output-jgas); a state file without it is an error. It is read only when this key is `true`.

## restart.imu_file

The file with the angle-dependent intensities (`Imu.dat`) of the earlier run. It is required for a restart with [`prd.angle_dependence`](#prd-angle_dependence) = `"full"` and active PRD lines, and it is an error without [`restart.j`](#restart-j) = `true`. If it is the same file as the `Imu.dat` of the file store, that store opens it for update. Under another name it is left untouched and its contents are copied into the new store.

## checkpoint.file

Name of the checkpoint file, which lives in [`output.dir`](#output-dir): give a name without a `/`, and not one of the names in the `[output]` table. The program writes `<file>.tmp`, flushes it to disk and renames it, so a kill during the write leaves the previous checkpoint intact. Each checkpoint replaces the one before. Continue a run from it with `rh --restart`, or `rh --restart=FILE` for another file.

## checkpoint.every_iterations

Writes a checkpoint after every this many solver iterations; 0 writes none periodic ones. The run goes on in the same process and gives the same result as a run without checkpoints. Presence of a `[checkpoint]` table also makes a stop request (signal or [`run.stop_file`](#run-stop_file)) write a checkpoint and exit with status 75. The table is refused in ray and gcheck mode, for the geometry `columns`, with `solver.method = "ng"`, and with [`prd.angle_dependence`](#prd-angle_dependence) = `"full"`. A checkpoint that cannot be written is a warning, and the run continues.

## checkpoint.level

What a periodic checkpoint holds. `"exact"` stores the whole iteration state including J, so a restart reproduces the uninterrupted run bit for bit (same thread count and platform). `"compact"` stores only the populations, the PRD line rho and the electron density, so the file does not grow with the number of wavelengths; the restart then does one formal solution and starts a fresh solve, reaching the same solution within the convergence limit but not the same bits. Use `"compact"` for large multi-dimensional runs, where J is very large.

## checkpoint.level_on_stop

The level of the checkpoint written when a stop request arrives (SIGTERM, SIGINT, SIGUSR1 or the stop file), with the same values as [`checkpoint.level`](#checkpoint-level). It is separate because a scheduler may allow only a short time after SIGTERM: on a large multi-dimensional run, `"compact"` is the one that fits that time, while in 1-D `"exact"` is cheap and keeps the restart bit for bit. If not given, it equals [`checkpoint.level`](#checkpoint-level).

## output.dir

The directory in which every output of the run is written: the HDF5 files, `stats.toml`, the `.asc` table of a ray. It is not applied to inputs or to the `restart.*` files. The directory is not created. It must exist and be writable, or the run stops with status 70 before doing any work. The scratch files of the stores go to [`storage.dir`](#storage-dir), which defaults to this directory.

## output.result_file

Name of the HDF5 file with the results (see docs/OUTPUT.md). Give a name without a directory part; the directory is [`output.dir`](#output-dir). `"none"` writes no such file. An empty string, a name with a `/`, or a name that equals another file of the run (including the other HDF5 files) is an error.

## output.state_file

Name of the HDF5 file with the state of the run: populations, rates and, if requested, J and Jgas. It is the file that [`restart.state_file`](#restart-state_file) reads in a later run. Rules for the name are as for [`output.result_file`](#output-result_file); `"none"` writes no file.

## output.diagnostics_file

Name of the HDF5 file with diagnostics. It is written only if at least one of [`output.opacity`](#output-opacity), [`output.collrate`](#output-collrate), [`output.damping`](#output-damping), [`output.metals`](#output-metals) or [`output.background`](#output-background) is on. Rules for the name are as for [`output.result_file`](#output-result_file); `"none"` writes no file.

## output.rays_file

Name of the HDF5 file with the rays of ray mode and of the `[[output.rays]]` tables. Rules for the name are as for [`output.result_file`](#output-result_file); `"none"` writes no file. While this file is written, a ray's `name` may not be one of the names at the root of the file (for example `lambda`, `depth`, `ray`, `provenance`).

## output.columns_file

Name of the HDF5 file that the geometry `columns` writes: the emergent intensity of all columns. It is the only HDF5 file of that geometry. Give a name without a directory part, not `"none"`, and different from the names of the other four HDF5 files. The file is written as a `.tmp` and renamed at the end of the run.

## output.j

Writes the mean intensity J (and J20 with `background_polarization`) as `/radiation/J` in the state file. This is what [`restart.j`](#restart-j) reads. It is off by default because J is large in multi-dimensional runs (about 420 GB at 256 x 256 x 200 points).

## output.jgas

Writes the gas-frame J of hybrid PRD as `/radiation/Jgas` in the state file, which [`restart.jgas`](#restart-jgas) reads. It is written only if J is updated, the atoms have active PRD lines, and [`prd.angle_dependence`](#prd-angle_dependence) is `"approximate"`.

## output.opacity

Writes the opacities (`opacity.out` and `asrs.out` data) to the diagnostics file, which is then written (see [`output.diagnostics_file`](#output-diagnostics_file)).

## output.radrate

Writes the radiative rates of each active atom (the `Rij` and `Rji` datasets of the state file). These are also written whenever an atom has PRD lines, regardless of this key.

## output.collrate

Writes the collisional rates of each active atom to the diagnostics file, which is then written (see [`output.diagnostics_file`](#output-diagnostics_file)).

## output.damping

Writes the line damping parameters of each active atom to the diagnostics file, which is then written (see [`output.diagnostics_file`](#output-diagnostics_file)).

## output.metals

Writes the data of the passive atoms (abundance, weight, whether the atom is active, level labels) to the diagnostics file under `/diagnostics/passive_atoms`, which is then written (see [`output.diagnostics_file`](#output-diagnostics_file)). They are taken at every call of the background analysis, including the repeated ones with [`chemistry.solve_ne`](#chemistry-solve_ne) = `"iteration"`.

## output.background

Writes, per wavelength, whether the background has a line and whether it is polarized, to the diagnostics file under `/diagnostics/background`, which is then written (see [`output.diagnostics_file`](#output-diagnostics_file)). It replaces the `brs.out` of the keyword programs.

## output.stats

Writes `stats.toml`, the run statistics, in [`output.dir`](#output-dir) at the end of run mode and ray mode, also after a stop at an iteration boundary. It is not written after a fatal error or in gcheck mode. If the file cannot be written, the run warns and the status is unchanged.
