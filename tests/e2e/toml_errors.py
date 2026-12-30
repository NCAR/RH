#!/usr/bin/env python3
"""End-to-end test of the errors of the TOML reader (Q-72 b2).

usage: toml_errors.py --rh PATH [--src DIR] [--work DIR] [-v]

Each case edits the TOML twin of tests/rhtest/tomlcases.py once and runs the
program: it must stop at readInput with status 70, name the problem (and,
for a problem in a value, the line of the file), and write no output file.
Cases (about 100), by group: the document (unknown key, table, later-step
key, wrong type, integer too big, unknown enumeration value, the solver
sub-table of another method, TOML syntax errors with the line from the parser,
several problems at once); the geometry (run.geometry, keys of another
geometry: itop_file, n_rays, interp_2d, interp_3d, source_longchar,
source = "bezier2_path" (N-92), hydrostatic, in 1-D, 2-D and 3-D, with the geometry names right in the
message); the angle sets (n_rays with vertical, missing, zero, Gauss-Lobatto,
the sets of the other dimension, the gl counts and ranges); the keys required
until their step, the file store keys, restart.j_file, non_ice_file, a string of 160
characters; empty strings and "none"; every count and limit of CONFIG.md
section 3 (threads, n_max_iter, i_sum, limits, damping, reference_nm, the
Anderson, Newton, Ng, PRD and background-scattering ranges); conflicts
(hydrostatic with a G solver, solve_ne = "iteration" with reuse and with
single precision); polarization (mode and field file, the field-free modes
without a field); species (populations_file, zero_radiation on a passive atom
and on a molecule, old_populations, unknown initial and keys, no file, no
atoms). An integer is accepted for a float.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest import cli
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
PROGRAM = {"1d": a.rhf1d, "2d": a.rhsc2d, "3d": a.rhsc3d}


def rep(old, new):
    def f(text):
        assert old in text, old
        return text.replace(old, new, 1)
    return f


# name: (case, edits, text of the offending line (None: not a line problem),
#        strings the message must contain)
CASES = {}
EXTRA_ARGS = {}   # name: command-line arguments after -i run.toml


def case(name, case, edits, offending, *needles, args=()):
    assert name not in CASES, name
    CASES[name] = (case, edits, offending, list(needles))
    EXTRA_ARGS[name] = list(args)


def add(after, text):
    """An edit: text on the lines after the first line `after`."""
    return rep(after, after + "\n" + text)


# --- the document and its keys
case("unknown_key", "1d", [rep("threads = 1", "threads = 1\nbogus = 1")], "bogus = 1",
     'unknown key "run.bogus"', "the keys of [run] are geometry, mode, threads")
case("unknown_table", "1d", [rep("[prd]", "[prdx]\na = 1\n[prd]")], "[prdx]",
     'unknown table "prdx"', "the tables are run, ray, atmosphere")
case("later_step_table", "1d", [rep("[prd]", "[profile]\nx = 1\n[prd]")], "[profile]",
     'unknown table "profile"', "a later step of the library track", "the tables are run, ray, atmosphere")
case("run_stop_file_type", "1d", [rep('stop_file = "STOP_RH"', "stop_file = 3")], "stop_file = 3",
     "run.stop_file must be a string, not an integer")
case("run_stop_file_empty", "1d", [rep('stop_file = "STOP_RH"', 'stop_file = ""')], 'stop_file = ""',
     "run.stop_file is an empty string")
case("restart_unknown_key", "1d", [rep("[data]", '[restart]\nbogus = "x"\n\n[data]')], 'bogus = "x"',
     'unknown key "restart.bogus"', "the keys of [restart] are state_file, j, jgas, imu_file")
case("wrong_type", "1d", [rep("threads = 1", 'threads = "four"')], 'threads = "four"',
     "run.threads must be an integer, not a string")
case("integer_too_big", "1d", [rep("threads = 1", "threads = 99999999999")], "threads = 99999999999",
     "does not fit an integer")
case("unknown_enum", "1d", [rep('source = "bezier3"', 'source = "cubic"')], 'source = "cubic"',
     'formal_solution.source = "cubic" is not one of "linear", "bezier3" and "bezier2_path"')
case("other_method_table", "1d", [rep("[output]", "[solver.newton]\nnoise = 0.001\n[output]")], None,
     '[solver.newton] is only for solver.method = "newton_krylov"', 'solver.method is "anderson"')
case("syntax_error", "1d", [rep("threads = 1", "threads = = 1")], None, "not valid TOML", "(line 4)")
case("duplicate_key", "1d", [rep("threads = 1", "threads = 1\nthreads = 2")], None,
     "not valid TOML", "duplicate key", "(line 5)")
case("two_problems", "1d", [rep("threads = 1", 'threads = "four"\nbogus = 1')], None,
     "invalid configuration (2 problems)", "run.threads must be an integer", 'unknown key "run.bogus"')
case("missing_file", "1d", [], None, "Unable to open")

# --- run, geometry (L2b: the geometry names in the messages)
case("geometry_unknown", "1d", [rep("plane_1d", "plane_4d")], 'geometry = "plane_4d"',
     'run.geometry = "plane_4d" is not one of "plane_1d", "plane_2d", "plane_3d" and "columns"')
case("mode_unknown", "2d", [add('geometry = "plane_2d"', 'mode = "fast"')], 'mode = "fast"',
     'run.mode = "fast" is not one of "run", "gcheck" and "ray"')
case("ray_table_in_run_mode", "1d", [rep("[prd]", "[ray]\nmuz = 0.5\n\n[prd]")], "muz = 0.5",
     '[ray] is for run.mode = "ray" (this run\'s mode is "run")')
case("ray_key_wrong_type", "1d", [rep("[prd]", '[ray]\nmuz = "up"\n\n[prd]')], 'muz = "up"',
     "ray.muz must be a number, not a string")
case("mode_wrong_type", "3d", [add('geometry = "plane_3d"', "mode = 3")], "mode = 3",
     "run.mode must be a string, not an integer")
case("itop_file_in_2d", "2d", [add('file = "../../Atmos/FALC_03x82.atmos"', 'itop_file = "top.dat"')],
     'itop_file = "top.dat"', "atmosphere.itop_file is for plane_1d only (this program is for plane_2d)")
case("n_rays_in_2d", "2d", [add("[angles]", "n_rays = 3")], "n_rays = 3",
     "angles.n_rays is for plane_1d only (this program is for plane_2d)")
case("n_rays_in_3d", "3d", [add("[angles]", "n_rays = 3")], "n_rays = 3",
     "angles.n_rays is for plane_1d only (this program is for plane_3d)")
case("interp_2d_in_3d", "3d", [add("[formal_solution]", 'interp_2d = "bezier"')], 'interp_2d = "bezier"',
     "formal_solution.interp_2d is for plane_2d only (this program is for plane_3d)")
case("interp_2d_in_1d", "1d", [add("[formal_solution]", 'interp_2d = "bezier"')], 'interp_2d = "bezier"',
     "formal_solution.interp_2d is for plane_2d only (this program is for plane_1d)")
case("interp_3d_in_2d", "2d", [add("[formal_solution]", 'interp_3d = "bicubic"')], 'interp_3d = "bicubic"',
     "formal_solution.interp_3d is for plane_3d only (this program is for plane_2d)")
case("source_longchar_in_1d", "1d", [add("[formal_solution]", 'source_longchar = "linear"')],
     'source_longchar = "linear"',
     "formal_solution.source_longchar is for plane_2d and plane_3d only (this program is for plane_1d)")
case("source_bezier2_path_in_1d", "1d", [rep('source = "bezier3"', 'source = "bezier2_path"')],
     'source = "bezier2_path"',
     'formal_solution.source = "bezier2_path" is for plane_2d and plane_3d only (this program is for plane_1d)',
     "not implemented yet (N-93)")
case("source_longchar_bezier2_path", "2d", [rep('source_longchar = "linear"', 'source_longchar = "bezier2_path"')],
     'source_longchar = "bezier2_path"',
     'formal_solution.source_longchar = "bezier2_path" is not one of "linear" and "bezier3"')
case("hydrostatic_in_2d", "2d", [add("[atmosphere]", "hydrostatic = true")], "hydrostatic = true",
     "hydrostatic equilibrium can only be calculated in plane_1d (this program is for plane_2d)")

# --- angles
case("n_rays_with_vertical", "1d", [rep("n_rays = 5", 'set = "vertical"\nn_rays = 5')], "n_rays = 5",
     'angles.n_rays is not used with angles.set = "vertical"')
case("n_rays_with_eddington", "1d", [rep("n_rays = 5", 'set = "eddington"\nn_rays = 5')], "n_rays = 5",
     'angles.n_rays is not used with angles.set = "eddington"')
case("n_rays_missing", "1d", [rep("n_rays = 5", 'set = "gauss_lobatto"')], 'set = "gauss_lobatto"',
     "angles.n_rays is required with")
case("n_rays_zero", "1d", [rep("n_rays = 5", "n_rays = 0")], "n_rays = 0", "angles.n_rays = 0 must be larger than 0")
case("n_rays_lobatto", "1d", [rep("n_rays = 5", 'set = "gauss_lobatto"\nn_rays = 5')], "n_rays = 5",
     'angles.n_rays must be 2 or 3 for angles.set = "gauss_lobatto"')
case("angle_set_2d_in_1d", "1d", [rep("n_rays = 5", 'set = "a4"')], 'set = "a4"',
     'angles.set = "a4" is a set for 2-D and 3-D')
case("angle_set_of_1d_in_2d", "2d", [rep('set = "gl"', 'set = "gauss_lobatto"')], 'set = "gauss_lobatto"',
     'angles.set = "gauss_lobatto"')
case("eddington_in_2d", "2d", [rep('set = "gl"', 'set = "eddington"')], 'set = "eddington"',
     "available in 1-D plane geometry only")
case("angle_set_missing_2d", "2d", [rep('set = "gl"\n', "")], None, "angles.set is required in plane_2d")
case("gl_inclination_zero", "2d", [rep("n_inclination = 3", "n_inclination = 0")], "n_inclination = 0",
     "angles.n_inclination = 0 must be in 1 .. 9")
case("gl_azimuth_too_big", "2d", [rep("n_azimuth = 2", "n_azimuth = 6")], "n_azimuth = 6",
     "angles.n_azimuth = 6 must be in 1 .. 5")
case("gl_azimuth_missing", "2d", [rep("n_azimuth = 2\n", "")], None,
     'angles.set = "gl" needs angles.n_inclination and angles.n_azimuth')
case("gl_inclination_missing", "2d", [rep("n_inclination = 3\n", "")], None,
     'angles.set = "gl" needs angles.n_inclination and angles.n_azimuth')
# B-121: one ray (vertical) with full angle-dependent PRD is 0/0 in 2-D and 3-D; 1-D has no such problem, and an
# angle set with more rays is fine
for g in ("2d", "3d"):
    case(f"vertical_full_prd_{g}", g, [rep('set = "gl"\nn_inclination = 3\nn_azimuth = 2', 'set = "vertical"'),
                                       rep('angle_dependence = "averaged"', 'angle_dependence = "full"')],
         'set = "vertical"', 'angles.set = "vertical" is one ray', 'prd.angle_dependence = "full" in plane_%s' % g,
         'or prd.angle_dependence = "averaged" or "approximate"')
case("inclination_without_gl", "2d", [rep('set = "gl"', 'set = "a4"')], "n_inclination = 3",
     'angles.n_inclination is used only with angles.set = "gl"')

# --- the keys required until their step, restart, non_ice, strings
case("background_file_needs_file_store", "1d", [rep('[storage.background]\nstore = "file"\n', "[storage.background]\n")],
     'file = "background.dat"', 'storage.background.file needs storage.background.store = "file"')
case("background_reuse_needs_file_store", "1d", [rep('[storage.background]\nstore = "file"\nfile = "background.dat"\n',
                                                      "[storage.background]\nreuse = true\n")],
     "reuse = true", 'storage.background.reuse needs storage.background.store = "file"')
case("background_store_unknown", "1d", [rep('[storage.background]\nstore = "file"', '[storage.background]\nstore = "disk"')], 'store = "disk"',
     'storage.background.store = "disk" should be "memory" or "file"')
case("prd_weights_store_unknown", "1d", [rep('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "disk"')],
     'store = "disk"', 'storage.prd_weights.store = "disk" should be "memory" or "file"')
case("imu_store_unknown", "1d", [rep('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "disk"')],
     'store = "disk"', 'storage.imu.store = "disk" should be "memory" or "file"')
case("ray_file_needs_file_store", "1d", [rep('[storage.background]\nstore = "file"\nfile = "background.dat"\n', ""),
                                         rep("[output]", '[ray]\nbackground_file = "bg.ray"\n\n[output]')],
     'background_file = "bg.ray"', 'ray.background_file needs storage.background.store = "file"')
# output.j_file is optional since Q-78 c; the new keys of [output] are checked as the others
case("output_dir_empty", "1d", [rep('j = true\n', 'j = true\ndir = ""\n')], 'dir = ""',
     "output.dir is an empty string")
case("output_result_file_empty", "1d", [rep('j = true\n', 'j = true\nresult_file = ""\n')], 'result_file = ""',
     "output.result_file is an empty string")
case("output_state_file_path", "1d", [rep('j = true\n', 'j = true\nstate_file = "state.h5/x"\n')], 'state_file = "state.h5/x"',
     "output.state_file = \"state.h5/x\" has a '/': the file goes to output.dir")
case("output_diagnostics_file_dir", "1d", [rep('j = true\n', 'j = true\ndiagnostics_file = "sub/d.h5"\n')],
     'diagnostics_file = "sub/d.h5"', "output.diagnostics_file = \"sub/d.h5\" has a '/'")
case("output_h5_files_equal", "1d", [rep('j = true\n', 'j = true\nrays_file = "result.h5"\n')], 'rays_file = "result.h5"',
     "output.result_file and output.rays_file are both \"result.h5\": the files must differ")
case("output_result_file_not_string", "1d", [rep('j = true\n', 'j = true\nresult_file = true\n')], 'result_file = true',
     "output.result_file must be a string, not a boolean")
case("output_j_file_removed", "1d", [rep('j = true\n', 'j_file = "J.dat"\n')], 'j_file = "J.dat"',
     'key "output.j_file" has been removed: output.j = true writes J.dat')
case("output_opacity_file_removed", "1d", [rep('opacity = true\n', 'opacity_file = "opacity.out"\n')],
     'opacity_file = "opacity.out"', 'key "output.opacity_file" has been removed: output.opacity = true writes opacity.out')
case("output_molecules_removed", "1d", [rep('metals = true\n', 'metals = true\nmolecules = true\n')],
     'molecules = true', 'key "output.molecules" has been removed: molecules.out is always written')
case("output_brs_removed", "1d", [rep('background = true\n', 'brs = true\n')], 'brs = true',
     'key "output.brs" has been removed: output.background = true writes brs.out')
case("output_metals_not_boolean", "1d", [rep("metals = true", 'metals = "yes"')], 'metals = "yes"',
     "output.metals must be a boolean (true or false), not a string")
case("output_stats_not_boolean", "1d", [rep("stats = true", 'stats = "yes"')], 'stats = "yes"',
     "output.stats must be a boolean (true or false), not a string")
case("missing_required_atmosphere", "1d", [rep('[atmosphere]\nfile = "../../Atmos/FALC_82.atmos"\n', "")],
     None, "the key atmosphere.file is required")
_restart = rep("[output]", '[restart]\nstate_file = "state.h5"\nj = true\n[output]')
case("restart_j_file_removed", "1d", [rep("[output]", '[restart]\nj_file = "J.dat"\n[output]')], 'j_file = "J.dat"',
     'key "restart.j_file" has been removed', "restart.state_file", "restart.j = true")
case("restart_jgas_file_removed", "1d", [rep("[output]", '[restart]\njgas_file = "Jgas.dat"\n[output]')],
     'jgas_file = "Jgas.dat"', 'key "restart.jgas_file" has been removed', "restart.state_file", "restart.jgas = true")
case("restart_imu_file_without_j", "1d", [rep("[output]", '[restart]\nimu_file = "Imu.dat"\n[output]')],
     'imu_file = "Imu.dat"', "restart.imu_file is the angle-dependent intensities of the J of an earlier run and needs"
     " restart.j = true")
case("restart_imu_file_empty", "1d", [rep("[output]", '[restart]\nstate_file = "state.h5"\nj = true\nimu_file = ""\n[output]')],
     'imu_file = ""', "restart.imu_file is an empty string")
case("restart_state_file_empty", "1d", [rep("[output]", '[restart]\nstate_file = ""\n[output]')],
     'state_file = ""', "restart.state_file is an empty string")
case("restart_state_file_none", "1d", [rep("[output]", '[restart]\nstate_file = "none"\n[output]')],
     'state_file = "none"', 'restart.state_file = "none"')
case("restart_j_without_state_file", "1d", [rep("[output]", '[restart]\nj = true\n[output]')],
     "j = true", "restart.j = true needs restart.state_file")
case("restart_jgas_without_state_file", "1d", [rep("[output]", '[restart]\njgas = true\n[output]')],
     "jgas = true", "restart.jgas = true needs restart.state_file")
case("restart_state_file_unused", "1d", [rep("[output]", '[restart]\nstate_file = "state.h5"\n[output]')],
     'state_file = "state.h5"', "restart.state_file is not used")
case("radrate_file_removed", "1d", [rep('{ file = "../../Atoms/C.atom" }',
                                        '{ file = "../../Atoms/C.atom", active = true, radrate_file = "r.out" }')],
     'radrate_file = "r.out"', "radrate_file has been removed", "restart.state_file")
case("populations_file_removed", "1d", [rep('{ file = "../../Atoms/C.atom" }',
                                            '{ file = "../../Atoms/C.atom", populations_file = "x.out" }')],
     'populations_file = "x.out"', "populations_file has been removed", "restart.state_file")
case("molecule_radrate_file", "1d", [rep('{ file = "../../Molecules/H2.molecule" }',
                                         '{ file = "../../Molecules/H2.molecule", radrate_file = "r.out" }')],
     'radrate_file = "r.out"', 'unknown key "radrate_file" in species.molecules[1]')
case("molecule_populations_file_removed", "1d", [rep('{ file = "../../Molecules/H2.molecule" }',
                                                     '{ file = "../../Molecules/H2.molecule", populations_file = "p.out" }')],
     'populations_file = "p.out"', "populations_file has been removed")
case("restart_needs_old_populations", "1d", [_restart],
     None, "restart.j is true, so every active atom must have initial = \"old_populations\"")
case("non_ice", "1d", [rep("[wavelengths]", "[chemistry]\nnon_ice = true\n[wavelengths]")], "non_ice = true",
     "chemistry.non_ice = true needs chemistry.non_ice_file")
case("non_ice_file_without_non_ice", "1d",
     [rep("[wavelengths]", '[chemistry]\nnon_ice_file = "molecules.out"\n[wavelengths]')], "non_ice_file",
     "chemistry.non_ice_file needs chemistry.non_ice = true")
case("non_ice_none", "1d",
     [rep("[wavelengths]", '[chemistry]\nnon_ice = true\nnon_ice_file = "none"\n[wavelengths]')],
     'non_ice_file = "none"', 'chemistry.non_ice_file = "none": name the file')
case("long_string", "1d", [rep('file = "background.dat"', 'file = "%s"' % ("x" * 200))], "xxxxxxxx",
     "storage.background.file is longer than 159 characters")

# --- empty strings and "none" (L2f)
case("empty_string", "1d", [rep('file = "background.dat"', 'file = ""')], 'file = ""',
     "storage.background.file is an empty string")
case("empty_atmosphere_file", "1d", [rep('file = "../../Atmos/FALC_82.atmos"', 'file = ""')], 'file = ""',
     "atmosphere.file is an empty string")
case("none_itop_file", "1d", [add("[atmosphere]", 'itop_file = "none"')], 'itop_file = "none"',
     'atmosphere.itop_file = "none": omit the key for none')
case("none_field_file", "1d", [rep('field_file = "./FALC_82_500G_45.B"', 'field_file = "none"')],
     'field_file = "none"', 'polarization.field_file = "none": omit the key for none')
case("output_opacity_not_boolean", "1d", [rep('opacity = true', 'opacity = "opacity.out"')],
     'opacity = "opacity.out"', "output.opacity must be a boolean (true or false), not a string")
case("none_table_file", "1d", [add("[wavelengths]", 'table_file = "none"')], 'table_file = "none"',
     'wavelengths.table_file = "none": omit the key for none')
case("none_fudge_file", "1d", [rep("[data]", '[background]\nopacity_fudge_file = "none"\n\n[data]')],
     'opacity_fudge_file = "none"', 'background.opacity_fudge_file = "none": omit the key for none')
case("empty_line_list", "1d", [rep("[data]", '[background.kurucz]\nline_lists = ["a.kur", ""]\n[data]')],
     'line_lists = ["a.kur", ""]', "background.kurucz.line_lists[2] is an empty string")
case("empty_species_file", "1d", [rep('{ file = "../../Atoms/C.atom" }', '{ file = "" }')], '{ file = "" }',
     "species.atoms[2].file is an empty string")

# --- counts and limits (L2c, L2e)
case("threads_zero", "1d", [rep("threads = 1", "threads = 0")], "threads = 0", "run.threads = 0 must be at least 1")
case("threads_negative", "1d", [rep("threads = 1", "threads = -2")], "threads = -2", "run.threads = -2 must be at least 1")
case("solver_n_max_iter_negative", "1d", [rep("n_max_iter = 3\niter_limit", "n_max_iter = -1\niter_limit")],
     "n_max_iter = -1", "solver.n_max_iter = -1 must be at least 0")
case("prd_n_max_iter_negative", "1d", [rep("[prd]\nn_max_iter = 3", "[prd]\nn_max_iter = -1")],
     "n_max_iter = -1", "prd.n_max_iter = -1 must be at least 0")
case("i_sum_below_minus_one", "1d", [add("[solver]", "i_sum = -2")], "i_sum = -2", "solver.i_sum = -2 must be -1")
case("iter_limit_zero", "1d", [rep("iter_limit = 1.0e-2", "iter_limit = 0")], "iter_limit = 0",
     "solver.iter_limit = 0 must be positive")
case("error_limit_zero", "1d", [add("[solver]", "error_limit = 0.0")], "error_limit = 0.0",
     "solver.error_limit = 0 must be positive")
case("error_limit_with_ng", "1d", [add("[solver]", 'method = "ng"\nerror_limit = 1.0e-3')], "error_limit = 1.0e-3",
     'solver.error_limit is set, but solver.method = "ng" has no error estimate')
case("no_limit", "1d", [rep("iter_limit = 1.0e-2\n", "")], None, "set solver.iter_limit")
case("no_limit_ng", "1d", [rep("iter_limit = 1.0e-2", 'method = "ng"')], None,
     'solver.iter_limit is required with solver.method = "ng"')
case("damping_zero", "1d", [rep('angle_dependence = "averaged"', 'angle_dependence = "averaged"\ndamping = 0')],
     "damping = 0", "prd.damping = 0 should be in (0, 1]")
case("damping_above_one", "1d", [rep('angle_dependence = "averaged"', 'angle_dependence = "averaged"\ndamping = 1.5')],
     "damping = 1.5", "prd.damping = 1.5 should be in (0, 1]")
case("rebuild_factor_negative", "1d", [rep('angle_dependence = "averaged"', 'angle_dependence = "averaged"\nrebuild_factor = -1')],
     "rebuild_factor = -1", "prd.rebuild_factor = -1 should be a finite number of at least 0")
case("angle_switch_negative", "1d", [rep('angle_dependence = "averaged"', 'angle_dependence = "averaged"\nangle_switch = -1')],
     "angle_switch = -1", "prd.angle_switch = -1 should be a finite number of at least 0")
case("reference_nm_zero_1d", "1d", [add("[wavelengths]", "reference_nm = 0.0")], "reference_nm = 0.0",
     "wavelengths.reference_nm = 0 should be larger than 0.0 in plane_1d")
case("reference_nm_negative_2d", "2d", [rep("reference_nm = 0.0", "reference_nm = -1.0")], "reference_nm = -1.0",
     "wavelengths.reference_nm = -1 should be larger than or equal to 0.0")
case("anderson_depth", "1d", [rep("[output]", "[solver.anderson]\ndepth = 51\n[output]")], "depth = 51",
     "solver.anderson.depth = 51 is out of range (0 .. 50)", "1 setting conflicts with it")
case("anderson_delay", "1d", [rep("[output]", "[solver.anderson]\ndelay = -1\n[output]")], "delay = -1",
     "solver.anderson.delay = -1 is out of range")
case("anderson_cond_max", "1d", [rep("[output]", "[solver.anderson]\ncond_max = 1.0\n[output]")], "cond_max = 1.0",
     "solver.anderson.cond_max = 1 is out of range (> 1)")
case("anderson_safeguard", "1d", [rep("[output]", "[solver.anderson]\nsafeguard = -1.0\n[output]")], "safeguard = -1.0",
     "solver.anderson.safeguard = -1 is out of range")
case("anderson_window", "1d", [rep("[output]", "[solver.anderson]\nsafeguard_window = 0\n[output]")],
     "safeguard_window = 0", "solver.anderson.safeguard_window = 0 is out of range (1 .. ")
case("anderson_two_conflicts", "1d", [rep("[output]", "[solver.anderson]\ndepth = 51\ndelay = -1\n[output]")], None,
     "solver.anderson.depth = 51", "solver.anderson.delay = -1", "2 settings conflict with it")
NEWTON = lambda body: [rep("iter_limit = 1.0e-2", 'iter_limit = 1.0e-2\nmethod = "newton_krylov"'),
                       rep("[output]", "[solver.newton]\n%s\n[output]" % body)]
case("newton_noise", "1d", NEWTON("noise = 1.0"), "noise = 1.0", "solver.newton.noise = 1 is out of range (0 .. 1)")
case("newton_krylov_max", "1d", NEWTON("krylov_max = 0"), "krylov_max = 0",
     "solver.newton.krylov_max = 0 is out of range (1 .. 200)")
case("newton_eta_max", "1d", NEWTON("eta_max = 1.0"), "eta_max = 1.0", "solver.newton.eta_max = 1 is out of range (0 .. 1)")
NG = lambda body, method="ng": [rep("iter_limit = 1.0e-2", 'iter_limit = 1.0e-2\nmethod = "%s"' % method),
                                rep("[output]", "[solver.ng]\n%s\n[output]" % body)]
case("ng_order_negative", "1d", NG("order = -1"), "order = -1", "solver.ng.order = -1 must be at least 0")
case("ng_delay_negative", "1d", NG("delay = -1"), "delay = -1", "solver.ng.delay = -1 must be at least 0")
case("ng_period_zero", "1d", NG("order = 2\nperiod = 0", "fixed_point"), "period = 0",
     "solver.ng.period = 0 must be at least 1 when solver.ng.order > 0")
case("ng_prd_order_negative", "1d", [rep("iter_limit = 1.0e-2", 'iter_limit = 1.0e-2\nmethod = "ng"'),
                                     rep("[output]", "[solver.ng.prd]\nng_order = -1\n[output]")],
     "ng_order = -1", "solver.ng.prd.ng_order = -1 must be at least 0")
case("ng_prd_period_zero", "1d", [rep("iter_limit = 1.0e-2", 'iter_limit = 1.0e-2\nmethod = "ng"'),
                                  rep("[output]", "[solver.ng.prd]\nng_order = 1\nng_period = 0\n[output]")],
     "ng_period = 0", "solver.ng.prd.ng_period = 0 must be at least 1")
case("ng_prd_with_fixed_point", "1d", [rep("iter_limit = 1.0e-2", 'iter_limit = 1.0e-2\nmethod = "fixed_point"'),
                                       rep("[output]", "[solver.ng.prd]\nng_order = 1\n[output]")], None,
     '[solver.ng.prd] is only for solver.method = "ng"')
case("coll_relax_n_step", "1d", [rep("iter_limit = 1.0e-2", 'iter_limit = 1.0e-2\nmethod = "ng"'),
                                 rep("[output]", "[solver.ng.collisional_relaxation]\nn_step = -1\n[output]")],
     "n_step = -1", "solver.ng.collisional_relaxation.n_step = -1 must be at least 0")
case("bg_n_max_scatter", "1d", [rep("n_max_scatter = 2", "n_max_scatter = -1")], "n_max_scatter = -1",
     "background.scattering.n_max_scatter = -1 should be at least 0")
case("bg_n_max_iter", "1d", [add("[background.scattering]", "n_max_iter = -1")], "n_max_iter = -1",
     "background.scattering.n_max_iter = -1 should be at least 0")
case("bg_anderson_depth", "1d", [add("[background.scattering]", "anderson_depth = 51")], "anderson_depth = 51",
     "background.scattering.anderson_depth = 51 should be in 0 .. 50")
case("bg_iter_limit", "1d", [add("[background.scattering]", "iter_limit = 0.0")], "iter_limit = 0.0",
     "background.scattering.iter_limit = 0 should be larger than 0")
case("bg_linear_albedo", "1d", [add("[background.scattering]", "linear_albedo = -0.5")], "linear_albedo = -0.5",
     "background.scattering.linear_albedo = -0.5 should be at least 0")
case("bg_linear_tau", "1d", [add("[background.scattering]", "linear_tau = -1.0")], "linear_tau = -1.0",
     "background.scattering.linear_tau = -1 should be at least 0")

# --- conflicts between keys (L2g)
case("hydrostatic_with_g_solver", "1d", [add("[atmosphere]", "hydrostatic = true"),
                                         rep("iter_limit = 1.0e-2", 'iter_limit = 1.0e-2\nmethod = "fixed_point"')],
     "hydrostatic = true", "atmosphere.hydrostatic = true changes the atmosphere between iterations",
     'solver.method = "fixed_point": 1 setting conflicts with it')
case("hydrostatic_with_anderson", "1d", [add("[atmosphere]", "hydrostatic = true")], "hydrostatic = true",
     'use solver.method = "ng" (now "anderson")')
case("solve_ne_iteration_with_reuse", "1d", [rep("[wavelengths]", '[chemistry]\nsolve_ne = "iteration"\n[wavelengths]'),
                                             rep('file = "background.dat"', 'file = "background.dat"\nreuse = true')],
     "reuse = true", 'solve_ne = "iteration" recomputes the background from the state')
case("solve_ne_iteration_single_precision", "1d",
     [rep("[wavelengths]", '[chemistry]\nsolve_ne = "iteration"\n[wavelengths]'),
      rep('file = "background.dat"', 'file = "background.dat"\ndouble_precision = false')],
     "double_precision = false", "the background must then be stored in double")

# --- polarization
case("mode_none_with_field_file", "1d", [rep('mode = "field_free"', 'mode = "none"')], 'mode = "none"',
     'polarization.mode is "none", but polarization.field_file is given')
case("mode_default_with_field_file", "1d", [rep('mode = "field_free"\n', "")], 'field_file =',
     'polarization.mode is "none", but polarization.field_file is given')
case("full_stokes_without_field", "2d", [rep("[prd]", '[polarization]\nmode = "full_stokes"\n[prd]')],
     'mode = "full_stokes"', 'polarization.mode = "full_stokes" without a magnetic field file needs',
     "polarization.background_polarization = true")
case("field_free_without_field", "2d", [rep("[prd]", '[polarization]\nmode = "field_free"\n[prd]')], 'mode = "field_free"',
     "without a magnetic field file needs")
case("b_char_without_field", "2d", [rep("[prd]", "[polarization]\nb_char_tesla = 0.0\n[prd]")], "b_char_tesla = 0.0",
     "polarization.b_char_tesla is set, but no magnetic field is read")
case("field_format_without_field", "2d", [rep("[prd]", '[polarization]\nfield_format = "xdr"\n[prd]')],
     'field_format = "xdr"', "polarization.field_format is set, but no magnetic field is read")

# --- species (rules that need no model file)
case("zero_radiation_passive", "1d", [rep('{ file = "../../Atoms/C.atom" }',
                                          '{ file = "../../Atoms/C.atom", initial = "zero_radiation" }')],
     'initial = "zero_radiation"', 'initial = "zero_radiation" is for active atoms only')
case("molecule_zero_radiation", "1d", [rep('{ file = "../../Molecules/H2.molecule" }',
                                           '{ file = "../../Molecules/H2.molecule", initial = "zero_radiation" }')],
     'H2.molecule", initial = "zero_radiation"', 'species.molecules[1].initial = "zero_radiation" is not one of',
     'molecules have no "zero_radiation"')
case("old_populations_without_file", "1d", [rep('{ file = "../../Atoms/C.atom" }',
                                                '{ file = "../../Atoms/C.atom", initial = "old_populations" }')],
     None, 'has initial = "old_populations" and the run names no restart.state_file')
case("unknown_initial", "1d", [rep('{ file = "../../Atoms/C.atom" }',
                                   '{ file = "../../Atoms/C.atom", initial = "cold" }')],
     'initial = "cold"', 'species.atoms[2].initial = "cold" is not one of')
case("species_unknown_key", "1d", [rep('{ file = "../../Atoms/C.atom" }',
                                       '{ file = "../../Atoms/C.atom", abundance = 8 }')],
     "abundance = 8", 'unknown key "abundance" in species.atoms[2]')
case("species_no_file", "1d", [rep('{ file = "../../Atoms/C.atom" }', "{ active = false }")],
     "{ active = false }", "species.atoms[2] has no file")
case("species_active_not_boolean", "1d", [rep('{ file = "../../Atoms/C.atom" }',
                                              '{ file = "../../Atoms/C.atom", active = "yes" }')],
     'active = "yes"', "species.atoms[2].active must be a boolean")
case("no_atoms", "1d", [lambda t: re.sub(r"atoms = \[.*?\n\]\n", "atoms = []\n", t, count=1, flags=re.S)], None, "species.atoms must have at least one entry")

for name, (case, edits, offending, needles) in CASES.items():
    d = tomlcases.setup(work, name, case, "toml", edits)
    before = set(os.listdir(d))
    toml_name = "run.toml"
    if name == "missing_file":
        toml_name = "absent.toml"
    r = subprocess.run(cli.argv(PROGRAM[case], "-i", toml_name, *EXTRA_ARGS[name]), cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True, timeout=120)
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and ("readConfigToml" in flat or name == "missing_file"),
             f"{name}: stops at input with status 70", f"(status {r.returncode})\n{r.stdout[-600:]}")
    for n in needles:
        ck.check(n in flat, f"{name}: message has {n!r}", f"\n{r.stdout[-800:]}")
    if offending is not None:
        with open(os.path.join(d, "run.toml")) as f:
            lines = f.read().splitlines()
        n = next(i + 1 for i, l in enumerate(lines) if offending in l)
        ck.check(f"run.toml:{n}:" in flat, f"{name}: the line is {n}", f"\n{r.stdout[-800:]}")
    new = set(os.listdir(d)) - before
    ck.check(not new, f"{name}: no output file written", f"({sorted(new)})")

# an integer is accepted for a float
d = tomlcases.setup(work, "int_for_float", "1d", "toml",
                    [rep("vmicro_kms = 3.0", "vmicro_kms = 3"), rep("n_max_iter = 3", "n_max_iter = 1")])
r = subprocess.run(cli.argv(a.rhf1d, "-i", "run.toml", "--show-config"), cwd=d, stdout=subprocess.PIPE,
                   stderr=subprocess.PIPE, text=True, timeout=120)
ck.check(r.returncode == 0 and "vmicro_kms = 3.0" in r.stdout,
         "an integer is accepted for a float", f"(status {r.returncode}) {r.stderr[-400:]}")

# B-121: "full" PRD with the vertical set is accepted in 1-D, and in 2-D and 3-D with a set of more rays
for label, g, edits in (("vertical in 1-D", "1d", [rep("n_rays = 5", 'set = "vertical"'),
                                                   rep('angle_dependence = "averaged"', 'angle_dependence = "full"')]),
                        ("gl in 2-D", "2d", [rep('angle_dependence = "averaged"', 'angle_dependence = "full"')]),
                        ("gl in 3-D", "3d", [rep('angle_dependence = "averaged"', 'angle_dependence = "full"')])):
    d = tomlcases.setup(work, "full_prd_ok_" + label.replace(" ", "_"), g, "toml", edits)
    r = subprocess.run(cli.argv(PROGRAM[g], "-i", "run.toml", "--show-config"), cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, text=True, timeout=120)
    ck.check(r.returncode == 0, f'"full" PRD with {label} is accepted', f"(status {r.returncode}) {r.stderr[-400:]}")

# --- rh reads no keyword file (Q-123): it parses the file as TOML whatever its name, and a parse error of a file that
# looks like a keyword.input (its first line that is neither empty nor a comment is KEYWORD = value, in capitals) says
# to convert it with rh-convert. Status 70 as for every input error (64 is the command line), no output file
for case_name, geom in (("1d", "plane_1d"), ("2d", "plane_2d")):
    d = tomlcases.setup(work, f"keyword_file_{case_name}", case_name, "legacy")
    before = set(os.listdir(d))
    with open(os.path.join(d, "keyword.input")) as f:
        text = f.read()
    for label, name, args, extra in (("named", "keyword.input", ("-i", "keyword.input"), ""),
                                     ("with --geometry", "keyword.input", ("-i", "keyword.input", f"--geometry={geom}"), ""),
                                     ("with comments first", "commented.input", ("-i", "commented.input"), "# the first line is a comment\n\n"),
                                     ("named .toml", "wrong.toml", ("-i", "wrong.toml"), "")):
        with open(os.path.join(d, name), "w") as f:
            f.write(extra + text)
        r = subprocess.run(cli.argv(PROGRAM[case_name], *args), cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                           timeout=120)
        flat = " ".join(r.stdout.split())
        tag = f"a keyword file, {case_name}, {label}"
        ck.check(r.returncode == EXIT_FATAL, f"{tag}: status 70", f"(status {r.returncode})\n{r.stdout[-600:]}")
        for n in (f"{name}: not valid TOML", "This looks like a keyword.input file, which rh no longer reads",
                  "convert it to a TOML configuration with rh-convert", f"rh-convert --geometry=plane_1d|plane_2d|plane_3d -i {name} -o run.toml"):
            ck.check(n in flat, f"{tag}: the message has {n!r}", f"\n{r.stdout[-800:]}")
        new = set(os.listdir(d)) - before - {"commented.input", "wrong.toml"}
        ck.check(not new, f"{tag}: no output file written", f"({sorted(new)})")

# a TOML syntax error of a file that does not look like keywords gets no hint, however it is named; nor does a file
# that parses
d = tomlcases.setup(work, "broken_toml", "1d", "toml")
for label, name, text in (("an unterminated table", "run.toml", "[run\ngeometry = \"plane_1d\"\n"),
                          ("a missing value", "run.toml", "[run]\ngeometry =\n"),
                          ("lower case keys, not TOML", "lower.input", "atoms_input = atoms.input\n"),
                          ("a comment and then TOML", "run.toml", "# NG = TRUE\n[run\n"),
                          ("a capital in the middle of a line", "run.toml", "x = 1 FOO = 2\n")):
    with open(os.path.join(d, name), "w") as f:
        f.write(text)
    r = subprocess.run(cli.argv(PROGRAM["1d"], "-i", name), cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       timeout=120)
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and f"{name}: not valid TOML" in flat, f"broken TOML, {label}: status 70, not valid TOML",
             f"(status {r.returncode})\n{r.stdout[-600:]}")
    ck.check("rh-convert" not in flat and "keyword" not in flat, f"broken TOML, {label}: no hint", f"\n{r.stdout[-800:]}")

ck.finish("toml_errors", work)
