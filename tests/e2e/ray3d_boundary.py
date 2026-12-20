#!/usr/bin/env python3
"""End-to-end test of the boundary condition in 3-D ray mode, B-102.

usage: ray3d_boundary.py --rh PATH [--src DIR] [--work DIR] [-v]

The 3-D ray run did not read the boundary condition of the atmosphere file
(ray_reads_boundary was FALSE), so with an IRRADIATED top or bottom boundary
grid->Itop and grid->Ibottom stayed NULL and the formal solution of the ray
dereferenced them: a segmentation fault. 1-D and 2-D read it.

Small 3-D case (the top 40 depth points of examples/rhsc3d's FALC_04x04x82, thin
enough that the incident radiation reaches the top; hydrogen passive, six
wavelengths, one thread, about a second per run): the atmosphere file is written
here with the boundary values of each case and, for the irradiated ones, the
radiation after the atmosphere data (Itop, Ibottom: values that change with the
wavelength and the column, so that a wrong index changes the result). For each
case a main run (angles gl, 1 x 1: four rays), then a ray run (run.mode = "ray",
restart.state_file = its state.h5) in the direction of the first ray of the main
run, given to full double precision. The ray's spectrum is that of the main run
for that ray (the largest difference relative to the largest intensity: 1e-10;
the two are the same formal solution of the same atmosphere, so it is 0 in
practice). Cases: bottom IRRADIATED (top ZERO), top and bottom IRRADIATED, and
ZERO top with THERMALIZED bottom and THERMALIZED top with ZERO bottom, whose
ray runs are unchanged by the fix.

Needs numpy and h5py (status 77, skipped, without them). Exit status 0 = pass.
"""
import os
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

try:
    import h5py
    import numpy as np
except ImportError:
    print("ray3d_boundary: numpy or h5py is not installed: skipped")
    sys.exit(77)

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import copy_dir, execute, template
from rhtest.workdir import WorkDir

a = parse(required=("rhsc3d", "solveray3d"), verbose=True,
          src_help="RH source tree (Atoms/, Atmos/, Molecules/, examples/)")
src = a.src
work = WorkDir(src, a.work)
ck = Checker(a.verbose)

ZERO, THERMALIZED, IRRADIATED = 1, 2, 0     # the values of the file (geometry.h)
NZ = 40                                     # the depth points kept (from the top)
WAVES = [300.0, 400.0, 500.0, 656.3, 850.0, 1600.0]
EXTRA = 4                                   # more rows of boundary radiation than wavelengths: not read


def rep(old, new):
    def f(text):
        assert old in text, old
        return text.replace(old, new, 1)
    return f


def write_atmos(dst, top, bottom):
    """The top NZ depth points of FALC_04x04x82.atmos with the boundary values top and bottom and, for each IRRADIATED
    one, its radiation after the atmosphere data: Nspect rows of Nplane values, in file order Itop, Ibottom."""
    with open(os.path.join(src, "Atmos", "FALC_04x04x82.atmos"), "rb") as f:
        d = f.read()
    Nx, Ny, Nz, NH = struct.unpack(">4i", d[:16])
    dx, dy = struct.unpack(">2d", d[24:40])
    Np, Ns = Nx * Ny, Nx * Ny * Nz
    v = np.frombuffer(d[40:], dtype=">f8")
    assert v.size == Nz + 6 * Ns + NH * Ns, "FALC_04x04x82.atmos: unexpected size"
    out = struct.pack(">4i2i2d", Nx, Ny, NZ, NH, top, bottom, dx, dy) + v[:NZ].tobytes()
    for i in range(6):                                          # T, ne, vturb, vx, vy, vz: depth slowest, top first
        out += v[Nz + i * Ns:Nz + (i + 1) * Ns].reshape(Nz, Np)[:NZ].tobytes()
    out += v[Nz + 6 * Ns:].reshape(NH, Nz, Np)[:, :NZ].tobytes()
    la = np.arange(len(WAVES) + EXTRA)[:, None]
    col = np.arange(Np)[None, :]
    for which, bc in (("top", top), ("bottom", bottom)):
        if bc == IRRADIATED:
            scale = 2.0e-8 if which == "top" else 3.0e-8
            out += (scale * (1.0 + 0.05 * la + 0.01 * col)).astype(">f8").tobytes()
    with open(dst, "wb") as f:
        f.write(out)
    os.utime(dst, (1000000000, 1000000000))                     # the modification time is in the atmosphere ID


def one_case(name, top, bottom):
    d = copy_dir(work, name, template(src, "rhsc3d"))
    with open(os.path.join(d, "wave.tab"), "wb") as f:
        f.write(struct.pack(">i%dd" % len(WAVES), len(WAVES), *WAVES))
    write_atmos(os.path.join(d, "irr.atmos"), top, bottom)
    with open(os.path.join(d, "run.toml")) as f:
        text = f.read()
    i = text.index("[species]")
    text = text[:i] + ('[species]\natoms = [ { file = "../../Atoms/H.atom" } ]\n'
                       'molecules = [ { file = "../../Molecules/H2.molecule" } ]\n')
    for old, new in (('file = "../../Atmos/FALC_04x04x82.atmos"', 'file = "irr.atmos"'),
                     ("threads = 4", "threads = 1"), ("n_inclination = 3", "n_inclination = 1"),
                     ("n_azimuth = 2", "n_azimuth = 1"),
                     ("reference_nm = 0.0", 'reference_nm = 0.0\ntable_file = "wave.tab"')):
        text = rep(old, new)(text)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)
    r = execute(a.rhsc3d, d, args=("-i", "run.toml"), timeout=300)
    if not ck.check(r.ran, f"{name}: main run completes", f"(status {r.returncode})\n{r.tail(10)}"):
        return
    with h5py.File(os.path.join(d, "result.h5")) as f:
        mux, muy = float(f["rays/mu_x"][0]), float(f["rays/mu_y"][0])
        M = np.asarray(f["spectrum/I"])[:, 0]                   # (wavelength, ray, x, y): the first ray
    ray = text.replace("[run]\n", '[run]\nmode = "ray"\n', 1).replace(
        "[output]\n", f"[restart]\nstate_file = \"state.h5\"\nj = true\n\n[ray]\nmux = {mux!r}\nmuy = {muy!r}\n\n[output]\n", 1)
    assert 'mode = "ray"' in ray and "[ray]" in ray
    with open(os.path.join(d, "ray.toml"), "w") as f:
        f.write(ray)
    r = execute(a.solveray3d, d, args=("-i", "ray.toml"), timeout=300, log="ray.log")
    if not ck.check(r.ran, f"{name}: ray run completes", f"(status {r.returncode})\n{r.tail(10)}"):
        return
    with h5py.File(os.path.join(d, "rays.h5")) as f:
        groups = [k for k in f if isinstance(f[k], h5py.Group) and "I" in f[k]]
        if not ck.check(len(groups) == 1, f"{name}: rays.h5 has one ray group", f"({groups})"):
            return
        I = np.asarray(f[groups[0]]["I"])
    ck.check(I.shape == M.shape and np.all(np.isfinite(I)), f"{name}: the spectrum is finite and has the shape of the main run's",
             f"({I.shape} against {M.shape})")
    ck.value(f"{name}: ray against the main run's ray, relative to the largest intensity",
             float(np.abs(I - M).max() / np.abs(M).max()), 1e-10)
    return I


I = one_case("bottom_irradiated", ZERO, IRRADIATED)
if I is not None:
    # the radiation from the irradiated bottom crosses the thin atmosphere: about its value (3e-8 and up, with the
    # wavelength and the column), and it varies over the columns
    ck.check(I[-1].min() > 2.5e-8 and np.ptp(I[-1]) > 0.0,
             "bottom_irradiated: the spectrum at 1600 nm is that of the incident radiation", f"({I[-1].min():.3e}, {np.ptp(I[-1]):.3e})")
one_case("both_irradiated", IRRADIATED, IRRADIATED)
one_case("zero_thermalized", ZERO, THERMALIZED)
one_case("thermalized_zero", THERMALIZED, ZERO)

ck.finish("ray3d_boundary", work)
