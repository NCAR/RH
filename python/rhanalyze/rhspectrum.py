from rhanalyze import xdr

import numpy as np

import rhanalyze.rhgeometry
from rhanalyze.rhtools import read_farray, read_string
from rhanalyze.rhtools import vacuum_to_air, air_to_vacuum
from rhanalyze import rhh5

class spectrum:
    
    def __init__(self, inputs, geometry, atmos, filename='spectrum.out', \
                 fluxfile='flux.out'):

        self.filename = filename
        self.fluxfile = fluxfile
        self.read(inputs, geometry, atmos)
        self.read_flux(geometry)


    def read(self, inputs, geometry, atmos):

        f  = open(self.filename, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()

        self.Nspect = up.unpack_int()
        self.waves = read_farray(self.Nspect, up, "double")

        if geometry.type == "ONE_D_PLANE" or\
           geometry.type == 'SPHERICAL_SYMMETRIC':
            dim = [geometry.Nrays, self.Nspect]

        elif geometry.type == 'TWO_D_PLANE':
            dim = [geometry.Nx, geometry.Nrays, self.Nspect]
        elif geometry.type == 'THREE_D_PLANE':
            dim = [geometry.Nx, geometry.Ny, geometry.Nrays, self.Nspect]

        self.I = read_farray(dim, up, "double")

        self.vacuum_to_air = up.unpack_int()
        self.air_limit     = float(up.unpack_double())

        if atmos.stokes or inputs.backgr_pol:
            self.Q = read_farray(dim, up, "double")
            self.U = read_farray(dim, up, "double")
            self.V = read_farray(dim, up, "double")

        up.done()


    # The limit (nm) of vacuum_to_air of the C code (VACUUM_TO_AIR_LIMIT in spectrum.h), which XDR files hold as air_limit
    AIR_LIMIT = 200.0

    @classmethod
    def from_hdf5(cls, rf, sf=None, filename='result.h5'):
        """The spectrum from result.h5 (rf; and J20, Jgas of state.h5, sf, when it has them); open h5py files.

        waves are the air wavelengths (lambda_air) when the run had vacuum_to_air on, as the XDR file holds
        them, and the vacuum wavelengths (lambda) otherwise; waves_vacuum (HDF5 only) are always the latter.
        J20 and Jgas (HDF5 only, with the options that write them) have the axes in reverse order, like I."""
        self = cls.__new__(cls)
        self.filename = filename
        self.fluxfile = filename
        spec = rf["spectrum"]

        self.waves_vacuum  = np.asarray(rf["lambda"][()])
        self.vacuum_to_air = 1 if "lambda_air" in rf else 0
        self.air_limit     = cls.AIR_LIMIT
        self.waves         = np.asarray(rf["lambda_air"][()]) if self.vacuum_to_air else self.waves_vacuum
        self.Nspect        = int(self.waves.shape[0])

        for name in ("I", "Q", "U", "V"):
            if name in spec:
                setattr(self, name, rhh5.rev(spec[name]))
        self.flux = rhh5.rev(spec["flux"])

        if sf is not None and "radiation" in sf:
            for name in ("J20", "Jgas"):
                if name in sf["radiation"]:
                    setattr(self, name, rhh5.rev(sf["radiation"][name]))
        return self

    def read_flux(self, geometry):

        f  = open(self.fluxfile, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()
        
        match geometry.type:
            case "ONE_D_PLANE" | "SPHERICAL_SYMMETRIC":
                dim = [self.Nspect]
            case "TWO_D_PLANE":
                dim = [geometry.Nx, self.Nspect]
            case "THREE_D_PLANE":
                dim = [geometry.Nx, geometry.Ny, self.Nspect]

        self.flux = read_farray(dim, up, "double")
        up.done()


class rays:

    def __init__(self, inputs, geometry, spectrum, filename='spectrum_1.00'):
        self.filename = filename
        self.read(inputs, geometry, spectrum)
 
    def read(self, inputs, geometry, spectrum):

        f  = open(self.filename, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()
        
        if geometry.type == "ONE_D_PLANE":
            self.muz = up.unpack_double()
            
            dim1 = [spectrum.Nspect]
            dim2 = [geometry.Ndep]
            
        elif geometry.type == 'SPHERICAL_SYMMETRIC':
            self.muz = up.unpack_double()
           
            dim1 = [spectrum.Nspect]
            dim2 = [geometry.Nradius]
            
        elif geometry.type == 'TWO_D_PLANE':
            self.mux = up.unpack_double()
            self.muz = up.unpack_double()

            dim1 = [geometry.Nx, spectrum.Nspect]
            dim2 = [geometry.Nx, geometry.Nz]

        elif geometry.type == 'THREE_D_PLANE':
            self.mux = up.unpack_double()
            self.muy = up.unpack_double()

            dim1 = [geometry.Nx, geometry.Ny, spectrum.Nspect]
            dim2 = [geometry.Nx, geometry.Ny, geometry.Nz]


        self.I = read_farray(dim1, up, "double")

        self.Nopac = up.unpack_int()
        if self.Nopac > 0:
            self.opac = {}
            for n in range(self.Nopac):
                self.opac[n] = opac(dim2, up)

        try: spectrum.Q
        except AttributeError:
            up.done()
            return
        else:
            self.Q = read_farray(dim1, up, "double")
            self.U = read_farray(dim1, up, "double")
            self.V = read_farray(dim1, up, "double")

            up.done()


    @classmethod
    def from_hdf5(cls, geometry, group, filename='rays.h5'):
        """A ray from its group of rays.h5 (an open h5py group; the group name is the file name of the
        XDR ray, or the name of the entry; it is also set as name, HDF5 only). The direction cosines are
        those of the XDR file: muz in 1-D, mux and muz in 2-D, mux and muy in 3-D."""
        self = cls.__new__(cls)
        self.filename = filename
        self.name     = group.name.lstrip("/")

        if geometry.type == "ONE_D_PLANE":
            self.muz = rhh5.attr_float(group, "muz")
        elif geometry.type == 'TWO_D_PLANE':
            self.mux = rhh5.attr_float(group, "mux")
            self.muz = rhh5.attr_float(group, "muz")
        elif geometry.type == 'THREE_D_PLANE':
            self.mux = rhh5.attr_float(group, "mux")
            self.muy = rhh5.attr_float(group, "muy")

        self.I = rhh5.rev(group["I"])

        wave_index = rhh5.get(group, "wave_index")
        self.Nopac = 0 if wave_index is None else int(wave_index.shape[0])
        if self.Nopac > 0:
            index = np.asarray(wave_index[()])
            chi, S = group["chi"], group["S"]
            self.opac = {}
            for n in range(self.Nopac):
                self.opac[n] = opac.from_values(index[n], chi[n].T, S[n].T)

        if "Q" in group:
            self.Q = rhh5.rev(group["Q"])
            self.U = rhh5.rev(group["U"])
            self.V = rhh5.rev(group["V"])
        return self


class opac:

    def __init__(self, dim, up):
        self.read(dim, up)
        
    def read(self, dim, up):
        self.nspect = up.unpack_int()
        self.chi    = read_farray(dim, up, "double")
        self.S      = read_farray(dim, up, "double")

    @classmethod
    def from_values(cls, nspect, chi, S):
        """From the values (the HDF5 path): nspect is the index of the wavelength, 0-based as in the XDR file."""
        self = cls.__new__(cls)
        self.nspect = int(nspect)
        self.chi    = np.asarray(chi)
        self.S      = np.asarray(S)
        return self
