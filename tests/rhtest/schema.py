"""The schema of the HDF5 output files of a run (docs/OUTPUT.md, a draft of Q-97:
the writers of Q-99 are the reference), as data: one row per dataset or
attribute, with the file and field of a keyword run (XDR) it corresponds to.
rhtest.quantities names and shapes what it reads by these rows;
`python3 -m rhtest.schema` prints the tables that docs/OUTPUT.md contains
between its markers, and the unit test checks that the file is current.

Keys are HDF5 paths relative to the root of the files, prefixed by the file:
`result/spectrum/I`, `state/atoms/CA/n`. An attribute is `group@name`:
`result/run@xrd`. `<ID>` stands for an atom or molecule ID, trimmed.

Dimensions are in memory order, outermost first. `<space>` is `depth` (1-D),
`z, x` (2-D) or `z, y, x` (3-D); `<columns>` is nothing (1-D), `x` (2-D) or
`y, x` (3-D) (Nspace and Nplane index as k * Nplane + j * Nx + i).

side: "both" = a keyword run (XDR) and a TOML run (HDF5) have it; "xdr" =
only the keyword run's file; "h5" = only the HDF5 file (the reader of the
other side never yields the key; a comparison across formats lists it as not
compared, it does not fail)."""
import re

# (key, dims, dtype, units, long_name, when written, XDR file: field, side)
# dtype: f8 double, i4 int, b bool (int8 0/1), str string
ROWS = [
    # --- result.h5 -------------------------------------------------------------
    ("result@rh_file", "", "str", "", "kind of file: result", "always", "", "h5"),
    ("result@rh_schema", "", "str", "", "schema version, major.minor", "always", "", "h5"),
    ("result@rh_version", "", "str", "", "RH_GIT_DESCRIBE of the build that wrote the file", "always", "", "h5"),
    ("result@geometry", "", "str", "", "geometry: plane_1d, plane_2d, plane_3d", "always",
     "(`geometry.out` topology, as a number)", "h5"),
    ("result/lambda", "lambda", "f8", "nm", "wavelength in vacuum", "always",
     "`spectrum.out`: lambda, if vacuum_to_air = 0 (the file holds air wavelengths otherwise)", "both"),
    ("result/lambda_air", "lambda", "f8", "nm", "wavelength in air", "`vacuum_to_air`",
     "`spectrum.out`: lambda, if vacuum_to_air = 1", "both"),
    ("result/rays/mu_x", "ray", "f8", "1", "direction cosine along x", "2-D, 3-D",
     "`geometry.out`: mux", "both"),
    ("result/rays/mu_y", "ray", "f8", "1", "direction cosine along y", "2-D, 3-D",
     "`geometry.out`: muy", "both"),
    ("result/rays/mu_z", "ray", "f8", "1", "direction cosine along z (towards the observer)", "always",
     "1-D: `geometry.out`: muz; 2-D, 3-D: not in the file (follows from mux, muy)", "both"),
    ("result/rays/wmu", "ray", "f8", "1", "angle quadrature weight", "always", "`geometry.out`: wmu", "both"),
    ("result/depth", "depth", "f8", "m", "height", "1-D", "`geometry.out`: height", "both"),
    ("result/atmosphere/cmass", "depth", "f8", "kg m^-2", "column mass", "1-D", "`geometry.out`: cmass", "both"),
    ("result/atmosphere/tau_ref", "depth", "f8", "1", "optical depth at the reference wavelength", "1-D",
     "`geometry.out`: tau_ref", "both"),
    ("result/x", "x", "f8", "m", "x coordinate", "2-D (as read), 3-D (synthesized, i * dx)",
     "2-D: `geometry.out`: x; 3-D: not in the file", "both"),
    ("result/y", "y", "f8", "m", "y coordinate", "3-D (synthesized, j * dy)",
     "not in the file", "h5"),
    ("result/z", "z", "f8", "m", "z coordinate (height)", "2-D, 3-D", "`geometry.out`: z", "both"),
    ("result/atmosphere@dx", "", "f8", "m", "grid spacing in x", "3-D", "`geometry.out`: dx", "both"),
    ("result/atmosphere@dy", "", "f8", "m", "grid spacing in y", "3-D", "`geometry.out`: dy", "both"),
    ("result/atmosphere/v_x", "<space>", "f8", "m s^-1", "velocity along x", "2-D, 3-D",
     "`geometry.out`: vx", "both"),
    ("result/atmosphere/v_y", "<space>", "f8", "m s^-1", "velocity along y", "3-D", "`geometry.out`: vy", "both"),
    ("result/atmosphere/v_z", "<space>", "f8", "m s^-1", "velocity along z", "always",
     "`geometry.out`: 1-D vel, 2-D, 3-D vz", "both"),
    ("result/atmosphere@moving", "", "b", "", "the atmosphere has velocities that matter (moving)", "always",
     "`atmos.out`: moving", "both"),
    ("result/atmosphere@id", "", "str", "", "identification string of the atmosphere (as written, not "
     "trimmed)", "always", "`atmos.out`: atmosphere ID", "both"),
    ("result/atmosphere@depth_cut_index", "", "i4", "1", "index, in the depth points of the atmosphere as read, of the first point kept by the "
     "depth cut (0: nothing dropped)", "`atmosphere.depth_cut.t_max` (1-D)", "", "h5"),
    ("result/atmosphere@depth_cut_ndep_original", "", "i4", "1", "number of depth points of the atmosphere as read, before the depth cut",
     "`atmosphere.depth_cut.t_max` (1-D)", "", "h5"),
    ("result/atmosphere@depth_refine_points", "", "i4", "1", "number of depth points of the refined grid", "`atmosphere.depth_refine.enabled` (1-D)", "", "h5"),
    ("result/atmosphere@depth_refine_tau_max", "", "f8", "1", "tau500 at which the refined grid ends (`atmosphere.depth_refine.tau_max`)",
     "`atmosphere.depth_refine.enabled` (1-D)", "", "h5"),
    ("result/atmosphere@depth_refine_t_weight", "", "f8", "1", "factor of the temperature term of the measure of the refined grid (`atmosphere.depth_refine.t_weight`)",
     "`atmosphere.depth_refine.enabled` (1-D)", "", "h5"),
    ("result/atmosphere/T", "<space>", "f8", "K", "temperature", "always", "`atmos.out`: T", "both"),
    ("result/atmosphere/ne", "<space>", "f8", "m^-3", "electron density (final)", "always",
     "`atmos.out`: ne", "both"),
    ("result/atmosphere/vturb", "<space>", "f8", "m s^-1", "microturbulent velocity", "always",
     "`atmos.out`: vturb", "both"),
    ("result/atmosphere/hydrogen_populations", "level_H, <space>", "f8", "m^-3", "populations of the "
     "hydrogen atom model", "always", "`atmos.out`: H populations", "both"),
    ("result/atmosphere/B", "<space>", "f8", "T", "magnetic field strength", "magnetic",
     "`atmos.out`: B", "both"),
    ("result/atmosphere/gamma_B", "<space>", "f8", "rad", "inclination of the field", "magnetic",
     "`atmos.out`: gamma_B", "both"),
    ("result/atmosphere/chi_B", "<space>", "f8", "rad", "azimuth of the field", "magnetic",
     "`atmos.out`: chi_B", "both"),
    ("result/atmosphere/element_id", "element", "str", "", "element ID, as written (padded, not trimmed)", "always",
     "`atmos.out`: element ID", "both"),
    ("result/atmosphere/weight", "element", "f8", "u", "atomic weight", "always",
     "`atmos.out`: element weight", "both"),
    ("result/atmosphere/abundance", "element", "f8", "1", "abundance relative to hydrogen, linear", "always",
     "`atmos.out`: element abundance", "both"),
    ("result/spectrum/I", "lambda, ray, <columns>", "f8", "W m^-2 Hz^-1 sr^-1", "emergent intensity",
     "always", "`spectrum.out`: I", "both"),
    ("result/spectrum/Q", "lambda, ray, <columns>", "f8", "W m^-2 Hz^-1 sr^-1", "Stokes Q",
     "magnetic or `backgr_pol`", "`spectrum.out`: Q", "both"),
    ("result/spectrum/U", "lambda, ray, <columns>", "f8", "W m^-2 Hz^-1 sr^-1", "Stokes U",
     "magnetic or `backgr_pol`", "`spectrum.out`: U", "both"),
    ("result/spectrum/V", "lambda, ray, <columns>", "f8", "W m^-2 Hz^-1 sr^-1", "Stokes V",
     "magnetic or `backgr_pol`", "`spectrum.out`: V", "both"),
    ("result/spectrum/flux", "lambda, <columns>", "f8", "W m^-2 Hz^-1", "flux, 2 pi sum_mu I mu wmu",
     "always", "`flux.out`", "both"),
    ("result/run@stokes_mode", "", "str", "", "Stokes mode of the final formal solution: no_stokes, "
     "field_free, full_stokes", "always", "`input.out`: StokesMode (enum)", "both"),
    ("result/run@prd_angle_dependence", "", "b", "", "angle-dependent PRD in use", "always",
     "`input.out`: PRD_angle_dep", "both"),
    ("result/run@xrd", "", "b", "", "cross redistribution in use", "always", "`input.out`: XRD", "both"),
    ("result/run@start_j", "", "str", "", "starting solution: lte_populations, zero_radiation, "
     "old_populations, new_j, old_j", "always", "`input.out`: startJ (enum)", "both"),
    ("result/run@metallicity", "", "f8", "1", "metallicity", "always", "`input.out`: metallicity", "both"),
    ("result/run@magneto_optical", "", "b", "", "magneto-optical effects", "always",
     "`input.out`: magneto_optical", "both"),
    ("result/run@background_polarization", "", "b", "", "polarized background", "always",
     "`input.out`: backgr_pol", "both"),
    # --- state.h5 --------------------------------------------------------------
    ("state/atoms/<ID>@abundance", "", "f8", "1", "abundance of the element", "active atom",
     "`atom.<ID>.out`: abundance", "both"),
    ("state/atoms/<ID>@weight", "", "f8", "u", "atomic weight", "active atom", "`atom.<ID>.out`: weight", "both"),
    ("state/atoms/<ID>@active", "", "b", "", "the atom is active", "active atom", "`atom.<ID>.out`: active", "both"),
    ("state/atoms/<ID>@atmosphere_id", "", "str", "", "identification string of the atmosphere the "
     "populations are for (as written)", "active atom", "`pops.<ID>.out`: atmosphere ID", "both"),
    ("state/atoms/<ID>/label", "level_<ID>", "str", "", "level label (as written, not trimmed)", "active atom",
     "`atom.<ID>.out`: labels", "both"),
    ("state/atoms/<ID>/g", "level_<ID>", "f8", "1", "statistical weight", "active atom", "`atom.<ID>.out`: g", "both"),
    ("state/atoms/<ID>/E", "level_<ID>", "f8", "J", "level energy", "active atom", "`atom.<ID>.out`: E", "both"),
    ("state/atoms/<ID>/stage", "level_<ID>", "i4", "1", "ionization stage", "active atom",
     "`atom.<ID>.out`: stage", "both"),
    ("state/atoms/<ID>/line_type", "line_<ID>", "i4", "1", "type of the transition (enum type: 0 line)",
     "active atom", "`atom.<ID>.out`: line type", "both"),
    ("state/atoms/<ID>/line_nlambda", "line_<ID>", "i4", "1", "number of wavelengths of the line profile",
     "active atom", "`atom.<ID>.out`: line Nlambda", "both"),
    ("state/atoms/<ID>/line_nblue", "line_<ID>", "i4", "1", "number of the blue-side wavelengths",
     "active atom", "`atom.<ID>.out`: line Nblue", "both"),
    ("state/atoms/<ID>/line_i", "line_<ID>", "i4", "1", "lower level of the line (0-based)", "active atom",
     "`atom.<ID>.out`: line i", "both"),
    ("state/atoms/<ID>/line_j", "line_<ID>", "i4", "1", "upper level of the line (0-based)", "active atom",
     "`atom.<ID>.out`: line j", "both"),
    ("state/atoms/<ID>/line_lambda0", "line_<ID>", "f8", "nm", "line wavelength in vacuum", "active atom",
     "`atom.<ID>.out`: line lambda0, if vacuum_to_air = 0", "both"),
    ("state/atoms/<ID>/line_lambda0_air", "line_<ID>", "f8", "nm", "line wavelength in air (the XDR file's)",
     "never (keyword run only)", "`atom.<ID>.out`: line lambda0, if vacuum_to_air = 1", "xdr"),
    ("state/atoms/<ID>/line_shape", "line_<ID>", "i4", "1", "0 Gaussian, 1 Voigt, 2 PRD", "active atom",
     "`atom.<ID>.out`: line shape", "both"),
    ("state/atoms/<ID>/line_Aji", "line_<ID>", "f8", "s^-1", "Einstein A coefficient", "active atom",
     "`atom.<ID>.out`: line Aji", "both"),
    ("state/atoms/<ID>/continuum_type", "continuum_<ID>", "i4", "1", "type of the transition (enum type: 1 "
     "continuum)", "active atom", "`atom.<ID>.out`: continuum type", "both"),
    ("state/atoms/<ID>/continuum_nlambda", "continuum_<ID>", "i4", "1", "number of wavelengths of the "
     "continuum; splits `continuum_lambda` and `continuum_alpha` (a hydrogenic continuum has one wavelength in "
     "`continuum_lambda` and none in `continuum_alpha`)", "active atom", "`atom.<ID>.out`: continuum Nlambda",
     "both"),
    ("state/atoms/<ID>/continuum_nblue", "continuum_<ID>", "i4", "1", "number of the blue-side wavelengths",
     "active atom", "`atom.<ID>.out`: continuum Nblue", "both"),
    ("state/atoms/<ID>/continuum_i", "continuum_<ID>", "i4", "1", "lower level of the continuum (0-based)",
     "active atom", "`atom.<ID>.out`: continuum i", "both"),
    ("state/atoms/<ID>/continuum_j", "continuum_<ID>", "i4", "1", "upper level of the continuum (0-based)",
     "active atom", "`atom.<ID>.out`: continuum j", "both"),
    ("state/atoms/<ID>/continuum_lambda0", "continuum_<ID>", "f8", "nm", "edge wavelength in vacuum",
     "active atom", "`atom.<ID>.out`: continuum lambda0, if vacuum_to_air = 0", "both"),
    ("state/atoms/<ID>/continuum_lambda0_air", "continuum_<ID>", "f8", "nm", "edge wavelength in air (the XDR "
     "file's)", "never (keyword run only)", "`atom.<ID>.out`: continuum lambda0, if vacuum_to_air = 1", "xdr"),
    ("state/atoms/<ID>/continuum_shape", "continuum_<ID>", "i4", "1", "3 hydrogenic, 4 tabulated", "active atom",
     "`atom.<ID>.out`: continuum shape", "both"),
    ("state/atoms/<ID>/continuum_alpha0", "continuum_<ID>", "f8", "m^2", "cross section at the edge",
     "active atom", "`atom.<ID>.out`: continuum alpha0", "both"),
    ("state/atoms/<ID>/continuum_lambda", "continuum_point_<ID>", "f8", "nm", "wavelength table of the "
     "continua, concatenated (a hydrogenic continuum contributes one value)", "active atom",
     "`atom.<ID>.out`: continuum wavelength tables", "both"),
    ("state/atoms/<ID>/continuum_alpha", "continuum_table_<ID>", "f8", "m^2", "cross section table of the "
     "tabulated continua, concatenated", "active atom, if any continuum is tabulated",
     "`atom.<ID>.out`: continuum cross section tables", "both"),
    ("state/atoms/<ID>/fixed_type", "fixed_<ID>", "i4", "1", "type of the fixed transition (enum ftype)",
     "active atom with fixed transitions", "`atom.<ID>.out`: fixed type", "both"),
    ("state/atoms/<ID>/fixed_option", "fixed_<ID>", "i4", "1", "radiation temperature option (enum)",
     "active atom with fixed transitions", "`atom.<ID>.out`: fixed option", "both"),
    ("state/atoms/<ID>/fixed_i", "fixed_<ID>", "i4", "1", "lower level (0-based)",
     "active atom with fixed transitions", "`atom.<ID>.out`: fixed i", "both"),
    ("state/atoms/<ID>/fixed_j", "fixed_<ID>", "i4", "1", "upper level (0-based)",
     "active atom with fixed transitions", "`atom.<ID>.out`: fixed j", "both"),
    ("state/atoms/<ID>/fixed_lambda0", "fixed_<ID>", "f8", "nm", "wavelength in vacuum",
     "active atom with fixed transitions", "`atom.<ID>.out`: fixed lambda0, if vacuum_to_air = 0", "both"),
    ("state/atoms/<ID>/fixed_lambda0_air", "fixed_<ID>", "f8", "nm", "wavelength in air (the XDR file's)",
     "never (keyword run only)", "`atom.<ID>.out`: fixed lambda0, if vacuum_to_air = 1", "xdr"),
    ("state/atoms/<ID>/fixed_strength", "fixed_<ID>", "f8", "1", "strength", "active atom with fixed "
     "transitions", "`atom.<ID>.out`: fixed strength", "both"),
    ("state/atoms/<ID>/fixed_Trad", "fixed_<ID>", "f8", "K", "radiation temperature",
     "active atom with fixed transitions", "`atom.<ID>.out`: fixed Trad", "both"),
    ("state/atoms/<ID>/n", "level_<ID>, <space>", "f8", "m^-3", "NLTE population", "active atom",
     "`pops.<ID>.out`: n", "both"),
    ("state/atoms/<ID>/nstar", "level_<ID>, <space>", "f8", "m^-3", "LTE population", "active atom",
     "`pops.<ID>.out`: nstar", "both"),
    ("state/atoms/<ID>/Rij", "transition_<ID>, <space>", "f8", "s^-1", "radiative rate i to j; lines, then "
     "continua", "`output.radrate`, or the atom has PRD lines", "`radrate.<ID>.out`: Rij", "both"),
    ("state/atoms/<ID>/Rji", "transition_<ID>, <space>", "f8", "s^-1", "radiative rate j to i; lines, then "
     "continua", "`output.radrate`, or the atom has PRD lines", "`radrate.<ID>.out`: Rji", "both"),
    ("state/molecules/<ID>@id", "", "str", "", "molecule ID (as written, not trimmed)", "always",
     "`molecules.out`: ID", "both"),
    ("state/molecules/<ID>@atmosphere_id", "", "str", "", "identification string of the atmosphere the "
     "vibrational populations are for", "active molecule", "`pops_mol.<ID>.out`: atmosphere ID", "both"),
    ("state/molecules/<ID>@Nv", "", "i4", "1", "number of vibrational levels", "always",
     "`molecules.out`: Nv", "both"),
    ("state/molecules/<ID>@NJ", "", "i4", "1", "number of rotational levels", "always",
     "`molecules.out`: NJ", "both"),
    ("state/molecules/<ID>@Ediss", "", "f8", "J", "dissociation energy", "always", "`molecules.out`: Ediss", "both"),
    ("state/molecules/<ID>@Tmin", "", "f8", "K", "lower limit of the temperature range", "always",
     "`molecules.out`: Tmin", "both"),
    ("state/molecules/<ID>@Tmax", "", "f8", "K", "upper limit of the temperature range", "always",
     "`molecules.out`: Tmax", "both"),
    ("state/molecules/<ID>/n", "<space>", "f8", "m^-3", "number density", "always", "`molecules.out`: n", "both"),
    ("state/molecules/<ID>/E", "v_<ID>, J_<ID>", "f8", "J", "energy of the (v, J) level", "Nv, NJ > 0",
     "`molecules.out`: E", "both"),
    ("state/molecules/<ID>/nv", "v_<ID>, <space>", "f8", "m^-3", "NLTE population of vibrational level",
     "active molecule", "`pops_mol.<ID>.out`: n", "both"),
    ("state/molecules/<ID>/nvstar", "v_<ID>, <space>", "f8", "m^-3", "LTE population of vibrational level",
     "active molecule", "`pops_mol.<ID>.out`: nstar", "both"),
    ("state/molecules/nHmin", "<space>", "f8", "m^-3", "H- number density", "always",
     "`molecules.out`: nHmin", "both"),
    ("state/radiation/J", "lambda, <space>", "f8", "W m^-2 Hz^-1 sr^-1", "mean intensity", "`output.j`",
     "`J.dat`", "both"),
    ("state/radiation/J20", "lambda, <space>", "f8", "W m^-2 Hz^-1 sr^-1", "radiation anisotropy tensor "
     "component J20", "`output.j` and `backgr_pol`", "`J20.out`", "both"),
    ("state/radiation/Jgas", "lambda, <space>", "f8", "W m^-2 Hz^-1 sr^-1", "mean intensity of the gas "
     "(hybrid PRD)", "when the Jgas file would be written", "`Jgas.dat`", "both"),
    ("state/radiation/prd_rays/mux", "prd_ray", "f8", "1", "direction cosine along x of the angle quadrature of the "
     "Imu", "main run with full angle-dependent PRD and PRD lines", "", "h5"),
    ("state/radiation/prd_rays/muy", "prd_ray", "f8", "1", "direction cosine along y of the angle quadrature of the "
     "Imu", "main run with full angle-dependent PRD and PRD lines", "", "h5"),
    ("state/radiation/prd_rays/muz", "prd_ray", "f8", "1", "direction cosine along z of the angle quadrature of the "
     "Imu", "main run with full angle-dependent PRD and PRD lines", "", "h5"),
    ("state/radiation/prd_rays/wmu", "prd_ray", "f8", "1", "weight of the angle quadrature of the Imu",
     "main run with full angle-dependent PRD and PRD lines", "", "h5"),
    ("state/atmosphere/ne", "<space>", "f8", "m^-3", "electron density of the run (a ray run from this state takes it)",
     "always", "`atmos.out`: ne", "both"),
    ("state/atmosphere/nHtot", "<space>", "f8", "m^-3", "total hydrogen density of the run (a ray run from this "
     "state takes it)", "always", "", "h5"),
    ("state/atmosphere/cmass", "depth", "f8", "kg m^-2", "column mass of the hydrostatic atmosphere (a ray run from "
     "this state takes it as its depth scale)", "`atmosphere.hydrostatic` (1-D)", "", "h5"),
    # --- XDR only: fields of the keyword run's files with no HDF5 counterpart ---------
    ("xdr/geometry@topology", "", "i4", "1", "enum Topology of the geometry", "(keyword run)",
     "`geometry.out`: topology", "xdr"),
    ("xdr/geometry@angle_set", "", "i4", "1", "enum of the angle set", "(keyword run, 2-D, 3-D)",
     "`geometry.out`: angleSet", "xdr"),
    ("xdr/input@big_endian", "", "b", "", "byte order of the host, for J.dat", "(keyword run)",
     "`input.out`: big_endian", "xdr"),
    ("xdr/spectrum@vacuum_to_air", "", "b", "", "the file holds air wavelengths", "(keyword run)",
     "`spectrum.out`: vacuum_to_air", "xdr"),
    ("xdr/spectrum@vacuum_to_air_limit", "", "f8", "nm", "VACUUM_TO_AIR_LIMIT", "(keyword run)",
     "`spectrum.out`: the double after vacuum_to_air", "xdr"),
    ("xdr/atmos@stokes", "", "b", "", "the Stokes record follows (written only for a magnetic atmosphere)",
     "(keyword run)", "`atmos.out`: Stokes", "xdr"),
    ("xdr/metals@nmetal", "", "i4", "1", "Nmetal as written (Natom - 1 - Nactiveatom: one too few for the "
     "atoms that follow when hydrogen is active)", "(keyword run)", "`metals.out`: Nmetal", "xdr"),
    # --- diagnostics.h5 --------------------------------------------------------
    ("diagnostics/opacity/record", "lambda, ray", "i4", "1", "record of chi and eta of the wavelength (and "
     "ray) in the arrays; -1 = none. A static run has no ray dimension", "`output.opacity`",
     "`asrs.out`", "both"),
    ("diagnostics/opacity/chi", "active_record, <space>", "f8", "m^-1", "opacity of the active transitions",
     "`output.opacity`", "`opacity.out`: chi", "both"),
    ("diagnostics/opacity/eta", "active_record, <space>", "f8", "W m^-3 Hz^-1 sr^-1", "emissivity of the "
     "active transitions", "`output.opacity`", "`opacity.out`: eta", "both"),
    ("diagnostics/atoms/<ID>/C", "level_<ID>, level_<ID>_j, <space>", "f8", "s^-1", "collision rate i to j",
     "`output.collrate`", "`collrate.<ID>.out`", "both"),
    ("diagnostics/atoms/<ID>/vbroad", "<space>", "f8", "m s^-1", "Doppler width velocity",
     "`output.damping`", "`damping.<ID>.out`: vbroad", "both"),
    ("diagnostics/atoms/<ID>/adamp", "line_<ID>, <space>", "f8", "1", "damping parameter", "`output.damping`",
     "`damping.<ID>.out`: adamp", "both"),
    ("diagnostics/background/chi_c", "lambda, <space>", "f8", "m^-1", "background opacity (Stokes I part), "
     "of the record of the wavelength; a moving or polarized atmosphere has `lambda, ray, to_obs, <space>`",
     "`output.background`", "`background.dat` (scratch, Q-98)", "h5"),
    ("diagnostics/background/eta_c", "lambda, <space>", "f8", "W m^-3 Hz^-1 sr^-1", "background emissivity "
     "(Stokes I part); dimensions as `chi_c`", "`output.background`", "`background.dat` (scratch, Q-98)", "h5"),
    ("diagnostics/background/sca_c", "lambda, <space>", "f8", "m^-1", "background scattering; dimensions as "
     "`chi_c`", "`output.background`", "`background.dat` (scratch, Q-98)", "h5"),
    ("diagnostics/background/hasline", "lambda", "i4", "1", "the wavelength has a background line (0, 1)",
     "`output.background`", "`brs.out`: hasline", "h5"),
    ("diagnostics/background/ispolarized", "lambda", "i4", "1", "the background of the wavelength is "
     "polarized (0, 1)", "`output.background`", "`brs.out`: ispolarized", "h5"),
    # --- rays.h5: <ID> is the name of the ray (the XDR file's name) ------------------
    ("rays/<ID>@mux", "", "f8", "1", "direction cosine along x", "always", "ray file name: mux", "h5"),
    ("rays/<ID>@muy", "", "f8", "1", "direction cosine along y", "always", "ray file name: muy", "h5"),
    ("rays/<ID>@muz", "", "f8", "1", "direction cosine along z", "always", "ray file name: muz", "h5"),
    ("rays/<ID>/I", "lambda, <columns>", "f8", "W m^-2 Hz^-1 sr^-1", "emergent intensity along the ray",
     "always", "ray file: I", "h5"),
    ("rays/<ID>/Q", "lambda, <columns>", "f8", "W m^-2 Hz^-1 sr^-1", "Stokes Q", "magnetic or `backgr_pol`",
     "ray file: Q", "h5"),
    ("rays/<ID>/U", "lambda, <columns>", "f8", "W m^-2 Hz^-1 sr^-1", "Stokes U", "magnetic or `backgr_pol`",
     "ray file: U", "h5"),
    ("rays/<ID>/V", "lambda, <columns>", "f8", "W m^-2 Hz^-1 sr^-1", "Stokes V", "magnetic or `backgr_pol`",
     "ray file: V", "h5"),
    ("rays/<ID>/wave_index", "wave_<ID>", "i4", "1", "index of the wavelength (0-based) that `chi` and `S` are "
     "written for", "a list of wavelengths", "ray file: wave_index", "h5"),
    ("rays/<ID>/chi", "wave_<ID>, <space>", "f8", "m^-1", "opacity: active and background",
     "a list of wavelengths", "ray file: chi", "h5"),
    ("rays/<ID>/S", "wave_<ID>, <space>", "f8", "W m^-2 Hz^-1 sr^-1", "source function (scalar: Nspace values, "
     "also with polarization)", "a list of wavelengths", "ray file: S", "h5"),
    # --- columns.h5 (geometry "columns", Q-89) --------------------------------------
    ("columns@rh_file", "", "str", "", "kind of file: columns", "always", "", "h5"),
    ("columns@rh_schema", "", "str", "", "schema version, major.minor", "always", "", "h5"),
    ("columns@rh_version", "", "str", "", "RH_GIT_DESCRIBE of the build that wrote the file", "always", "", "h5"),
    ("columns@geometry", "", "str", "", "geometry: columns", "always", "", "h5"),
    ("columns@cube", "", "str", "", "name of the atmosphere cube (as configured)", "always", "", "h5"),
    ("columns@snapshot", "", "i4", "1", "index of the snapshot of the cube (columns.snapshot)", "always", "", "h5"),
    ("columns@snapshot_number", "", "i4", "1", "number of the snapshot (the cube's snapshot_number; the index if it has none)", "always", "", "h5"),
    ("columns@nx_cube", "", "i4", "1", "size of the cube in x", "always", "", "h5"),
    ("columns@ny_cube", "", "i4", "1", "size of the cube in y", "always", "", "h5"),
    ("columns@precision", "", "str", "", "precision of the arrays I, Q, U, V: single or double", "always", "", "h5"),
    ("columns@gravity_log10_cgs", "", "f8", "1", "log10 of the surface gravity in cm s^-2 (columns.gravity)", "always", "", "h5"),
    ("columns@complete", "", "b", "", "1 when every selected column was visited (a stop leaves 0)", "always", "", "h5"),
    ("columns@reruns", "", "i4", "1", "number of re-runs (columns.rerun) that solved columns of the file again; 0 for a file of a first run", "always", "", "h5"),
    ("columns/lambda", "lambda", "f8", "nm", "wavelength in vacuum", "always", "", "h5"),
    ("columns/lambda_air", "lambda", "f8", "nm", "wavelength in air", "`vacuum_to_air`", "", "h5"),
    ("columns/x", "x", "f8", "m", "x coordinate of the selected columns (from the cube)", "always", "", "h5"),
    ("columns/y", "y", "f8", "m", "y coordinate of the selected columns (from the cube)", "always", "", "h5"),
    ("columns/x_index", "x", "i4", "1", "index of the column in the x dimension of the cube", "always", "", "h5"),
    ("columns/y_index", "y", "i4", "1", "index of the column in the y dimension of the cube", "always", "", "h5"),
    ("columns/rays/mu_z", "ray", "f8", "1", "direction cosine along z (towards the observer)", "always", "", "h5"),
    ("columns/rays/wmu", "ray", "f8", "1", "angle quadrature weight", "always", "", "h5"),
    ("columns/I", "x, y, lambda, ray", "f4/f8", "W m^-2 Hz^-1 sr^-1", "emergent intensity (NaN: column failed, stopped or not run)",
     "always", "", "h5"),
    ("columns/Q", "x, y, lambda, ray", "f4/f8", "W m^-2 Hz^-1 sr^-1", "Stokes Q", "`polarization.mode` other than none", "", "h5"),
    ("columns/U", "x, y, lambda, ray", "f4/f8", "W m^-2 Hz^-1 sr^-1", "Stokes U", "`polarization.mode` other than none", "", "h5"),
    ("columns/V", "x, y, lambda, ray", "f4/f8", "W m^-2 Hz^-1 sr^-1", "Stokes V", "`polarization.mode` other than none", "", "h5"),
    ("columns/columns/status", "x, y", "i4", "1", "0 not run, 1 converged, 2 iteration limit, 3 failed, 4 stopped", "always", "", "h5"),
    ("columns/columns/error_code", "x, y", "i4", "1", "rh_status of a failed column (0: none)", "always", "", "h5"),
    ("columns/columns/niter", "x, y", "i4", "1", "iterations of the solve (-1: none)", "always", "", "h5"),
    ("columns/columns/previous", "x, y", "i4", "1", "position (x * ny + y, in the selection) of the column that this one was warm started from (-1: cold start)", "always", "", "h5"),
    ("columns/columns/pass", "x, y", "i4", "1", "pass in which the column was last solved: 0 the first run, n the n-th re-run (-1: never run)", "always", "", "h5"),
    ("columns/columns/last_change", "x, y", "f8", "1", "largest relative change of the populations in the last iteration", "always", "", "h5"),
    ("columns/columns/seconds", "x, y", "f8", "s", "wall time of the column", "always", "", "h5"),
    ("columns/columns/message", "x, y, strlen_256", "str", "", "message of a failed or stopped column (one line, 255 characters at most, characters along strlen_256)", "always", "", "h5"),
    ("columns/columns/depth_cut", "x, y", "i4", "1", "index, in the depth points of the cube, of the first point kept by the depth cut (0: no cut, or nothing dropped; -1: the column "
     "failed before its cut, or is not run)", "`atmosphere.depth_cut.t_max` or `atmosphere.depth_refine.enabled`", "", "h5"),
    ("columns/columns/ndep", "x, y", "i4", "1", "number of depth points of the column that was solved (after the cut and the refinement; -1: none)",
     "`atmosphere.depth_cut.t_max` or `atmosphere.depth_refine.enabled`", "", "h5"),
    ("columns/atmos/height", "x, y, depth", "f8", "m", "height of the depth points of the column that was set (NaN after the last point, and for a column "
     "that was not set); depth has the depth points of the cube, or `atmosphere.depth_refine.points` if that is more", "`atmosphere.depth_cut.t_max` or `atmosphere.depth_refine.enabled`", "", "h5"),
    ("columns/atmos/tau500", "x, y, depth", "f8", "1", "optical depth at the reference wavelength (500 nm) of the column that was set (NaN as height)",
     "`atmosphere.depth_cut.t_max` or `atmosphere.depth_refine.enabled`", "", "h5"),
]

# The structure of an atom, as the atom file and metals.out write it: the same
# rows as state/atoms/<ID>/<structure>, for the passive atoms of the diagnostics
PASSIVE_STRUCTURE = re.compile(r"^state/atoms/<ID>(@(abundance|weight|active)|/(label|g|E|stage|line_.*|continuum_.*|"
                               r"fixed_.*))$")
for _r in list(ROWS):
    if PASSIVE_STRUCTURE.match(_r[0]):
        ROWS.append(("diagnostics/passive_atoms/" + _r[0][len("state/atoms/"):],) + _r[1:3]
                    + (_r[3], _r[4], "`output.metals`",
                       _r[6].replace("`atom.<ID>.out`", "`metals.out`"), _r[7]))


# the root attributes of the other files (the same as the result file's)
for _f in ("state", "diagnostics", "rays"):
    ROWS.append(("%s@rh_file" % _f, "", "str", "", "kind of file: %s" % _f, "always", "", "h5"))
    ROWS.append(("%s@rh_schema" % _f, "", "str", "", "schema version, major.minor", "always", "", "h5"))
    ROWS.append(("%s@rh_version" % _f, "", "str", "", "RH_GIT_DESCRIBE of the build that wrote the file",
                 "always", "", "h5"))
    ROWS.append(("%s@geometry" % _f, "", "str", "", "geometry: plane_1d, plane_2d, plane_3d", "always", "", "h5"))

# other dimension lists that a row may have (a moving or polarized atmosphere has records per ray and direction)
ALT_DIMS = {"diagnostics/background/chi_c": ("lambda, ray, to_obs, <space>",),
            "diagnostics/background/eta_c": ("lambda, ray, to_obs, <space>",),
            "diagnostics/background/sca_c": ("lambda, ray, to_obs, <space>",)}

# rows whose trailing dimensions a run may lack (a static run has no ray dimension in the record table)
OPTIONAL_TRAILING = {"diagnostics/opacity/record"}


def _regex(key):
    return re.compile("^" + re.escape(key).replace(re.escape("<ID>"), "([^/@]+)") + "$")


_BY_KEY = [(_regex(r[0]), r) for r in ROWS]


def lookup(key):
    """(row, ID or None) of the schema row that describes key, or (None, None)."""
    for rx, row in _BY_KEY:
        m = rx.match(key)
        if m:
            return row, (m.group(1) if m.groups() else None)
    return None, None


def geometry_of(dims):
    """'1d', '2d' or '3d' from the dimension names (of one quantity or of all of a run), None if
    they do not tell."""
    if "depth" in dims:
        return "1d"
    if "y" in dims:
        return "3d"
    if "z" in dims:
        return "2d"
    return None


def expand_dims(spec, geometry, ident=None):
    """The dimension names (tuple) of a row's dims for a geometry ('1d', '2d', '3d')."""
    out = []
    for d in [t.strip() for t in spec.split(",") if t.strip()]:
        if d == "<space>":
            out += {"1d": ["depth"], "2d": ["z", "x"], "3d": ["z", "y", "x"]}[geometry]
        elif d == "<columns>":
            out += {"1d": [], "2d": ["x"], "3d": ["y", "x"]}[geometry]
        else:
            out.append(d.replace("<ID>", ident or ""))
    return tuple(out)


def one_sided_patterns():
    """fnmatch patterns of the keys that a comparison across formats expects on one side only."""
    pats = []
    for r in ROWS:
        if r[7] != "both":
            pats.append(r[0].replace("<ID>", "*"))
    pats.append("*/provenance*")
    return pats


def markdown(file):
    """The table of the rows of one file ('result', 'state', 'diagnostics', or 'xdr' for the XDR-only
    fields) for docs/OUTPUT.md."""
    lines = ["| key | dimensions | type | units | long name | written | XDR file and field | side |",
             "|---|---|---|---|---|---|---|---|"]
    for key, dims, dtype, units, long_name, when, xdr, side in ROWS:
        if key.split("/")[0].split("@")[0] != file:
            continue
        lines.append("| `%s` | %s | %s | %s | %s | %s | %s | %s |" % (
            key, dims or "(scalar)", dtype, units or "-", long_name, when, xdr or "-",
            {"both": "both", "xdr": "XDR only", "h5": "HDF5 only"}[side]))
    return "\n".join(lines)


if __name__ == "__main__":
    for f in ("result", "state", "diagnostics", "rays", "columns", "xdr"):
        print("<!-- schema:%s:begin -->" % f)
        print(markdown(f))
        print("<!-- schema:%s:end -->" % f)
