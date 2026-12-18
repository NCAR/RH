from rhanalyze import xdr

import numpy as np
import os.path

import rhanalyze.rhgeometry
from rhanalyze.rhtools import read_farray, read_string, rh_vacuum_to_air
from rhanalyze import rhh5


class atoms:

    def __init__(self, geometry, path='./atom.H.out'):
        self.filename = path
        self.read(geometry)

        (dirname, filename) = os.path.split(path)
        
        popsfile = '{0}/pops.{1}.out'.format(dirname, self.atomID)
        if os.path.exists(popsfile):
            self.readpops(geometry, popsfile)

        ratesfile = '{0}/radrate.{1}.out'.format(dirname, self.atomID)
        if os.path.exists(ratesfile):
            self.readrates(geometry, ratesfile)

        dampingfile = '{0}/damping.{1}.out'.format(dirname, self.atomID)
        if os.path.exists(dampingfile):
            self.readdamping(geometry, dampingfile)

        collisionfile = '{0}/collrate.{1}.out'.format(dirname, self.atomID)
        if os.path.exists(collisionfile):
            self.readcollisions(geometry, collisionfile)
            
    def read(self, geometry):

        f  = open(self.filename, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()

        self.active = up.unpack_int()
        self.Nlevel = up.unpack_int()
        self.Nline  = up.unpack_int()
        self.Ncont  = up.unpack_int()
        self.Nfixed = up.unpack_int()

        self.abund  = up.unpack_double()
        self.weight = up.unpack_double()

        self.labels = []
        for i in range(self.Nlevel):
            self.labels.append(read_string(up))
            
        self.atomID = self.labels[0][0:2].strip()

        self.g     = read_farray([self.Nlevel], up, "double")
        self.E     = read_farray([self.Nlevel], up, "double")
        self.stage = read_farray([self.Nlevel], up, "int")

        Nrad = self.Nline + self.Ncont

        self.transition = []
        for kr in range(Nrad):
            self.transition.append(atoms.transition(up))

        for kr in range(self.Nline, Nrad):
            if self.transition[kr].shape == "HYDROGENIC":
                self.transition[kr].waves = up.unpack_double()
            else:
                self.transition[kr].waves =\
                read_farray([self.transition[kr].Nwave], up, "double")
                self.transition[kr].alpha =\
                read_farray([self.transition[kr].Nwave], up, "double")
            
        self.fixed = []
        for kr in range(self.Nfixed):
            self.transition.append(atoms.fixed(up))

        up.done()

 
    @classmethod
    def from_hdf5(cls, group, ID, diag=None, vacuum_to_air=False, filename='state.h5'):
        """An atom from its group of state.h5 (state/atoms/<ID>, an open h5py group; or of diagnostics.h5,
        diagnostics/passive_atoms/<ID>, for a passive atom, which has the structure only). diag is the group
        diagnostics/atoms/<ID> of diagnostics.h5 or None (vbroad, adamp, Cij).

        As the XDR reader gives it: transition holds the lines, then the continua, then the fixed transitions
        (which are also, filled, in fixed: the XDR reader leaves that list empty). With vacuum_to_air
        (the run had it on) the lambda0 are converted to air wavelengths as the C code does for the XDR file
        (the wavelengths of the continuum tables are not converted there either)."""
        def lam0(x):
            return float(rh_vacuum_to_air(x)) if vacuum_to_air else float(x)

        self = cls.__new__(cls)
        self.filename = filename
        self.atomID   = ID
        self.active   = rhh5.attr_int(group, "active")
        self.abund    = rhh5.attr_float(group, "abundance")
        self.weight   = rhh5.attr_float(group, "weight")

        self.g      = np.asarray(group["g"][()])
        self.E      = np.asarray(group["E"][()])
        self.stage  = rhh5.ints(group["stage"])
        self.labels = rhh5.strings(group["label"])
        self.Nlevel = len(self.labels)

        def column(name):          # (a dataset of length 0 is not in the file)
            return [] if name not in group else group[name][()].tolist()

        line = {k: column("line_" + k) for k in ("type", "i", "j", "nlambda", "nblue", "shape", "lambda0", "Aji")}
        cont = {k: column("continuum_" + k)
                for k in ("type", "i", "j", "nlambda", "nblue", "shape", "lambda0", "alpha0")}
        fix  = {k: column("fixed_" + k) for k in ("type", "option", "i", "j", "lambda0", "strength", "Trad")}
        self.Nline  = len(line["i"])
        self.Ncont  = len(cont["i"])
        self.Nfixed = len(fix["i"])

        line_shapes = {0: "GAUSS", 1: "VOIGT", 2: "PRD"}
        cont_shapes = {3: "HYDROGENIC", 4: "EXPLICIT"}
        types       = {0: "ATOMIC_LINE", 1: "ATOMIC_CONTINUUM"}

        self.transition = []
        for k in range(self.Nline):
            self.transition.append(cls.transition.from_values(
                types[line["type"][k]], line["i"][k], line["j"][k], line["nlambda"][k], line["nblue"][k],
                lam0(line["lambda0"][k]), line_shapes[line["shape"][k]], line["Aji"][k]))

        points = np.asarray(group["continuum_lambda"][()]) if self.Ncont > 0 else np.zeros(0)
        table  = np.asarray(group["continuum_alpha"][()]) if "continuum_alpha" in group else np.zeros(0)
        npoint = ntable = 0
        for k in range(self.Ncont):
            t = cls.transition.from_values(
                types[cont["type"][k]], cont["i"][k], cont["j"][k], cont["nlambda"][k], cont["nblue"][k],
                lam0(cont["lambda0"][k]), cont_shapes[cont["shape"][k]], cont["alpha0"][k])
            if t.shape == "HYDROGENIC":
                t.waves = float(points[npoint])
                npoint += 1
            else:
                n = t.Nwave
                t.waves = points[npoint:npoint + n].copy()
                t.alpha = table[ntable:ntable + n].copy()
                npoint += n
                ntable += n
            self.transition.append(t)

        self.fixed = []
        for k in range(self.Nfixed):
            f = cls.fixed.from_values(fix["type"][k], fix["option"][k], fix["i"][k], fix["j"][k],
                                      lam0(fix["lambda0"][k]), fix["strength"][k], fix["Trad"][k])
            self.fixed.append(f)
            self.transition.append(f)

        # --- populations and rates (state.h5, options as in the run) ---

        Nrad = self.Nline + self.Ncont
        if "n" in group:
            self.n     = rhh5.rev(group["n"])
            self.nstar = rhh5.rev(group["nstar"])
        if "Rij" in group:
            Rij, Rji = group["Rij"][()], group["Rji"][()]
            for kr in range(Nrad):
                self.transition[kr].Rij = Rij[kr].T
                self.transition[kr].Rji = Rji[kr].T

        # --- damping and collision rates (diagnostics.h5) ---

        if diag is not None:
            if "vbroad" in diag:
                self.vbroad = rhh5.rev(diag["vbroad"])
                adamp = diag["adamp"][()] if "adamp" in diag else []
                for kr in range(min(self.Nline, len(adamp))):
                    self.transition[kr].adamp = adamp[kr].T
            if "C" in diag:
                self.Cij = rhh5.rev(diag["C"])
        return self

    def readpops(self, geometry, popsfile):
        
        f  = open(popsfile, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()

        atmosID     = read_string(up)
        Nlevel      = up.unpack_int()
        Nspace      = up.unpack_int()

        if geometry.type == "ONE_D_PLANE":
            dim = [geometry.Ndep, self.Nlevel]
        elif geometry.type == 'SPHERICAL_SYMMETRIC':
            dim = [geometry.Nradius, self.Nlevel]
        elif geometry.type == 'TWO_D_PLANE':
            dim = [geometry.Nx, geometry.Nz, self.Nlevel]
        elif geometry.type == 'THREE_D_PLANE':
            dim = [geometry.Nx, geometry.Ny, geometry.Nz, self.Nlevel]

        self.n     = read_farray(dim, up, "double")
        self.nstar = read_farray(dim, up, "double")

        up.done()

    def readrates(self, geometry, filename):
        
        f  = open(filename, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()

        Nrad = self.Nline + self.Ncont
        
        if geometry.type == "ONE_D_PLANE":   
            dim = [geometry.Ndep]
        elif geometry.type == 'SPHERICAL_SYMMETRIC':
            dim = [geometry.Nradius]
        elif geometry.type == 'TWO_D_PLANE':
            dim = [geometry.Nx, geometry.Nz]
        elif geometry.type == 'THREE_D_PLANE':
            dim = [geometry.Nx, geometry.Ny, geometry.Nz]

        for kr in range(Nrad):
            self.transition[kr].Rij = read_farray(dim, up, "double")
            self.transition[kr].Rji = read_farray(dim, up, "double")
        up.done()
 
    def readdamping(self, geometry, filename):
        
        f  = open(filename, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()
         
        if geometry.type == "ONE_D_PLANE":   
            dim = [geometry.Ndep]
        elif geometry.type == 'SPHERICAL_SYMMETRIC':
            dim = [geometry.Nradius]
        elif geometry.type == 'TWO_D_PLANE':
            dim = [geometry.Nx, geometry.Nz]
        elif geometry.type == 'THREE_D_PLANE':
            dim = [geometry.Nx, geometry.Ny, geometry.Nz]

        self.vbroad = read_farray(dim, up, "double")
        
        for kr in range(self.Nline):
            self.transition[kr].adamp =\
                read_farray(dim, up, "double")
        up.done()
        
    def readcollisions(self, geometry, filename):
        
        f  = open(filename, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()

        if geometry.type == "ONE_D_PLANE":   
            dim = [geometry.Ndep, self.Nlevel, self.Nlevel]
        elif geometry.type == 'SPHERICAL_SYMMETRIC':
            dim = [geometry.Nradius, self.Nlevel, self.Nlevel]
        elif geometry.type == 'TWO_D_PLANE':
            dim = [geometry.Nx, geometry.Nz, self.Nlevel, self.Nlevel]
        elif geometry.type == 'THREE_D_PLANE':
            dim = [geometry.Nx, geometry.Ny, geometry.Nz,\
                   self.Nlevel, self.Nlevel]

        self.Cij = read_farray(dim, up, "double")
        
        up.done()
 
    class transition:

        def __init__(self, up):
            self.read(up)

        def read(self, up):

            shapes = {0:"GAUSS", 1: "VOIGT", 2: "PRD",\
                      3: "HYDROGENIC", 4: "EXPLICIT"}
        
            types  = {0: "ATOMIC_LINE", 1: "ATOMIC_CONTINUUM"}
        
            self.type     = types[up.unpack_int()]
            self.i        = up.unpack_int()
            self.j        = up.unpack_int()
            self.Nwave    = up.unpack_int()
            self.Nblue    = up.unpack_int()
            self.lambda0  = up.unpack_double()            
            self.shape    = shapes[up.unpack_int()]
            self.strength = up.unpack_double()

        @classmethod
        def from_values(cls, type, i, j, Nwave, Nblue, lambda0, shape, strength):
            """A line or continuum from its values (the HDF5 path); shape is the name ("GAUSS", ...)."""
            self = cls.__new__(cls)
            self.type     = type
            self.i        = int(i)
            self.j        = int(j)
            self.Nwave    = int(Nwave)
            self.Nblue    = int(Nblue)
            self.lambda0  = float(lambda0)
            self.shape    = shape
            self.strength = float(strength)
            return self

            
    class fixed:
        def __init__(self, up):
            self.read(up)

        def read(self, up):
            self.type     = up.unpack_int()
            self.option   = up.unpack_int()
            self.i        = up.unpack_int()
            self.j        = up.unpack_int()
            self.lambda0  = up.unpack_double()
            self.strength = up.unpack_double()
            self.Trad     = up.unpack_double()

        @classmethod
        def from_values(cls, type, option, i, j, lambda0, strength, Trad):
            """A fixed transition from its values (the HDF5 path)."""
            self = cls.__new__(cls)
            self.type     = int(type)
            self.option   = int(option)
            self.i        = int(i)
            self.j        = int(j)
            self.lambda0  = float(lambda0)
            self.strength = float(strength)
            self.Trad     = float(Trad)
            return self
