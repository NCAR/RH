"""
Main class definition for rhanalyze

    out = rhanalyze.rhout(rhdir='.', format='auto')

reads the output of a run of RH into the objects inputs, geometry, atmos, spectrum, rays, atoms and opacity.
format is 'hdf5' (result.h5 and the other HDF5 files of a TOML run, docs/OUTPUT.md; needs h5py), 'xdr' (the XDR
files of an old run: one made by the tag keyword-final or an earlier build of this fork, or by upstream RH; the
current rh writes HDF5 only, and the XDR readers stay for such runs), or 'auto': hdf5 when <rhdir>/result.h5 exists, xdr
otherwise (so a directory of an old run is read as XDR, with no h5py). out.format says which
was read. With 'auto' and result.h5 present the HDF5 path is taken and needs h5py: there is no fallback to XDR when
h5py is missing, and a directory with both (a Q-99-era run) is read as HDF5; pass format='xdr' to read its XDR files. The
objects have the same attributes, shapes and axis order whichever the format, with these
exceptions.

Names of the files (HDF5): result_file, state_file, diagnostics_file and rays_file (relative to rhdir; "none":
no file) override result.h5, state.h5, diagnostics.h5 and rays.h5, as the keys of [output] do. A file that a
run did not write (state.h5 is in every TOML run; diagnostics.h5 and rays.h5 are opt-in) leaves its attributes
absent: no atoms, molecules and Hminus without state.h5; no backgrflags without diagnostics.h5; no rays without
rays.h5. opacity.read() raises FileNotFoundError, naming the file and the key that writes what is missing, without
diagnostics.h5 (output.background), without its group opacity (output.opacity) and without state.h5 or its radiation/J
(output.j), as the XDR path does for a missing file.

Only with format 'hdf5':
    out.provenance            dict: 'root' the root attributes of result.h5, 'provenance' the group
                              /provenance (attributes, subgroups and datasets as nested dicts: the
                              configuration text, hashes of the inputs, build, platform, run)
    out.passive_atoms         list of atoms: hydrogen and the passive atoms (structure only; out.atoms holds
                              the active ones, as for XDR files); from diagnostics.h5, with output.metals
    out.spectrum.waves_vacuum the wavelengths in vacuum (waves are air wavelengths with vacuum_to_air, as XDR)
    out.spectrum.J20, .Jgas   from state.h5, when the run wrote them (axes in reverse order, like I)
    out.geometry.x, .y        3-D: the coordinates i*dx and j*dy (in 2-D geometry.x is there for XDR as well)
    out.rays[i].name          the name of the group of rays.h5 (the XDR file name, or the name of the entry)
    atoms[i].fixed            filled (the XDR reader leaves it empty; the fixed transitions are also, as for
                              XDR, in atoms[i].transition after the lines and continua)
Not set with 'hdf5' (XDR only): inputs.big_endian, geometry.AngleSet, opacity.bg_recno, bg_bytes, bg_etaexp,
bg_layout and as_recno. The files do not hold the order of the molecules and rays of the run, but /provenance
holds the configuration: the molecules are in the order of [species] molecules (matched to the IDs by the stem of the
file name, see rhh5.order_molecules) and the rays in that of [[output.rays]] (Python 3.11 or later, for tomllib), else
in the order of their names; the passive atoms are in the order of their names. opacity.read() gives chi_as, eta_as, chi_c, eta_c, scatt and J shaped in
space like the other arrays ([Nx, Nz], [Nx, Ny, Nz]); the XDR path leaves them flat.
"""
import os
import fnmatch

import rhanalyze.rhinputs
import rhanalyze.rhgeometry
import rhanalyze.rhatmos
import rhanalyze.rhspectrum
import rhanalyze.rhatom
import rhanalyze.rhopacity
from rhanalyze import rhh5


class rhout:

    FORMATS = ('auto', 'hdf5', 'xdr')

    def __init__(self, rhdir='.', format='auto', result_file=None, state_file=None,
                 diagnostics_file=None, rays_file=None):

        if format not in self.FORMATS:
            raise ValueError("rhout: format = {0!r}, not one of {1}".format(format, self.FORMATS))

        self.rhdir = rhdir

        names = dict(state_file=state_file, diagnostics_file=diagnostics_file, rays_file=rays_file)
        given = [k for k, v in dict(result_file=result_file, **names).items() if v is not None]

        if format == 'xdr' and given:
            raise ValueError("rhout: {0} name HDF5 files, but format is 'xdr'".format(", ".join(given)))

        result = rhh5.file_path(rhdir, result_file if result_file is not None else "result.h5")
        if format == 'auto':
            if result is not None and os.path.exists(result):
                format = 'hdf5'
            elif result is not None and given:
                raise FileNotFoundError("rhout: no result file {0}".format(result))
            else:
                format = 'xdr'
                if not os.path.exists(os.path.join(rhdir, "input.out")):
                    raise FileNotFoundError("rhout: format 'auto' found no result file ({0}) and no XDR file {1}".format(
                        result if result is not None else "result_file is 'none'", os.path.join(rhdir, "input.out")))

        self.format = format
        if format == 'hdf5':
            self._read_hdf5(result, names)
        else:
            self._read_xdr()

    def _read_xdr(self):

        rhdir = self.rhdir

        self.inputs = rhinputs.inputs(os.path.join(self.rhdir, "input.out"))

        self.geometry = rhgeometry.geometry(os.path.join(self.rhdir, "geometry.out"))
        self.atmos = rhatmos.atmos(self.geometry, \
                                   filename=os.path.join(self.rhdir, "atmos.out"),
                                   molfile=os.path.join(self.rhdir, "molecules.out"))
        
        self.spectrum = rhspectrum.spectrum(self.inputs,\
                                            self.geometry,\
                                            self.atmos,\
                                            filename=os.path.join(self.rhdir, "spectrum.out"), \
                                            fluxfile=os.path.join(self.rhdir, "flux.out"))

        self.rays = []
        for file in sorted(os.listdir(rhdir)):
            if fnmatch.fnmatch(file, 'spectrum_?.??*'):
                self.rays.append(rhspectrum.rays(self.inputs,\
                                                 self.geometry,\
                                                 self.spectrum,\
                                                 filename=os.path.join(self.rhdir, file)))
        self.Nray = len(self.rays)

        self.atoms = []
        for file in sorted(os.listdir(rhdir)):
            if fnmatch.fnmatch(file, 'atom.*.out'):
                self.atoms.append(rhatom.atoms(self.geometry, \
                                               path=os.path.join(self.rhdir, file)))
        self.Natom = len(self.atoms)

        self.opacity = rhopacity.opacity(self.inputs, self.geometry,\
                                         self.atmos, self.spectrum, \
                                         self.rhdir)

    def _read_hdf5(self, result, names):
        """The same objects from result.h5 and the other HDF5 files (see the docstring of the module)."""

        rhdir = self.rhdir
        if result is None or not os.path.isfile(result):
            raise FileNotFoundError("rhout: no result file {0}".format(result))

        defaults = dict(state_file="state.h5", diagnostics_file="diagnostics.h5", rays_file="rays.h5")
        paths = {}
        for key, default in defaults.items():
            name = names[key] if names[key] is not None else default
            path = rhh5.file_path(rhdir, name)
            if names[key] is not None and path is not None and not os.path.isfile(path):
                raise FileNotFoundError("rhout: no {0} {1}".format(key, path))
            paths[key] = path if path is not None and os.path.isfile(path) else None
        state, diagnostics, rays = paths["state_file"], paths["diagnostics_file"], paths["rays_file"]

        rf = rhh5.open_h5(result)
        sf = rhh5.open_h5(state) if state else None
        df = rhh5.open_h5(diagnostics) if diagnostics else None
        yf = rhh5.open_h5(rays) if rays else None
        try:
            self.provenance = {'root': {k: rhh5.value(v) for k, v in rf.attrs.items()},
                               'provenance': rhh5.tree(rf["provenance"]) if "provenance" in rf else {}}

            self.inputs   = rhinputs.inputs.from_hdf5(rf, filename=result)
            self.geometry = rhgeometry.geometry.from_hdf5(rf, filename=result)
            config = rhh5.run_config(rf)
            self.atmos    = rhatmos.atmos.from_hdf5(self.geometry, rf, sf, filename=result,
                                                    molfile=state or result, config=config)
            self.spectrum = rhspectrum.spectrum.from_hdf5(rf, sf, filename=result)

            self.rays = []
            if yf is not None:
                groups = {name: yf[name] for name in yf if hasattr(yf[name], "keys") and "I" in yf[name]}
                for name in rhh5.order_rays(groups, config):
                    self.rays.append(rhspectrum.rays.from_hdf5(self.geometry, groups[name], filename=rays))
            self.Nray = len(self.rays)

            vacuum_to_air = bool(self.spectrum.vacuum_to_air)
            self.atoms = []
            if sf is not None and "atoms" in sf:
                # (sorted as the names of the files atom.<ID>.out of the XDR path are)
                for ID in sorted(sf["atoms"], key=lambda ID: "atom.{0}.out".format(ID)):
                    dgroup = df["atoms"][ID] if df is not None and "atoms" in df and ID in df["atoms"] else None
                    self.atoms.append(rhatom.atoms.from_hdf5(sf["atoms"][ID], ID, diag=dgroup,
                                                             vacuum_to_air=vacuum_to_air, filename=state))
            self.Natom = len(self.atoms)

            if df is not None and "passive_atoms" in df:
                self.passive_atoms = []
                for ID in sorted(df["passive_atoms"], key=lambda ID: "atom.{0}.out".format(ID)):
                    self.passive_atoms.append(rhatom.atoms.from_hdf5(df["passive_atoms"][ID], ID,
                                                                     vacuum_to_air=vacuum_to_air,
                                                                     filename=diagnostics))

            self.opacity = rhopacity.opacity.from_hdf5(self.inputs, self.geometry, self.atmos, self.spectrum,
                                                       self.rhdir, state_file=state, diagnostics_file=diagnostics)
        finally:
            for f in (rf, sf, df, yf):
                if f is not None:
                    f.close()
