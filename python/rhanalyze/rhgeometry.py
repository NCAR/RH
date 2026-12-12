from rhanalyze import xdr

import numpy as np

from rhanalyze.rhtools import read_farray
from rhanalyze import rhh5


class geometry:
    
    def __init__(self, filename='geometry.out'):
        self.filename = filename
        self.read()
         
    def read(self):

        geometry_types = ['ONE_D_PLANE', 'TWO_D_PLANE',
                          'SPHERICAL_SYMMETRIC', 'THREE_D_PLANE']

        f  = open(self.filename, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()

        self.type  = geometry_types[up.unpack_int()]
        self.Nrays = up.unpack_int()

        if self.type == 'ONE_D_PLANE':

            self.Ndep = up.unpack_int()

            self.xmu    = read_farray(self.Nrays, up, "double")
            self.wmu    = read_farray(self.Nrays, up, "double")
            
            self.height = read_farray(self.Ndep, up, "double")
            self.cmass  = read_farray(self.Ndep, up, "double")
            self.tau500 = read_farray(self.Ndep, up, "double")
            self.vz     = read_farray(self.Ndep, up, "double")
            
        elif self.type == 'SPHERICAL_SYMMETRIC':

            self.Nradius = up.unpack_int()
            self.Ncore   = up.unpack_int()
            self.radius  = up.unpack_double()

            self.xmu    = read_farray(self.Nrays, up, "double")
            self.wmu    = read_farray(self.Nrays, up, "double")
            
            self.r      = read_farray(self.Nradius, up, "double")
            self.cmass  = read_farray(self.Nradius, up, "double")
            self.tau500 = read_farray(self.Nradius, up, "double")
            self.vr     = read_farray(self.Nradius, up, "double")
            
        elif self.type == 'TWO_D_PLANE':

            self.Nx  = up.unpack_int()
            self.Nz  = up.unpack_int()

            self.AngleSet = up.unpack_int()
            self.xmu = read_farray(self.Nrays, up, "double")
            self.ymu = read_farray(self.Nrays, up, "double")
            self.wmu = read_farray(self.Nrays, up, "double")

            self.x = read_farray(self.Nx, up, "double")
            self.z = read_farray(self.Nz, up, "double")

            dim = [self.Nx, self.Nz]
            self.vx = read_farray(dim, up, "double")
            self.vz = read_farray(dim, up, "double")
            
        elif self.type == 'THREE_D_PLANE':
            
            self.Nx  = up.unpack_int()
            self.Ny  = up.unpack_int()
            self.Nz  = up.unpack_int()

            self.AngleSet = up.unpack_int()
            self.xmu = read_farray(self.Nrays, up, "double")
            self.ymu = read_farray(self.Nrays, up, "double")
            self.wmu = read_farray(self.Nrays, up, "double")

            self.dx = up.unpack_double()
            self.dy = up.unpack_double()
            self.z  = read_farray(self.Nz, up, "double")

            dim = [self.Nx, self.Ny, self.Nz]
            self.vx = read_farray(dim, up, "double")
            self.vy = read_farray(dim, up, "double")
            self.vz = read_farray(dim, up, "double")
        
        up.done()

    @classmethod
    def from_hdf5(cls, rf, filename='result.h5'):
        """The geometry from result.h5 (rf, an open h5py file). Not set: AngleSet (XDR only). In 3-D
        also x and y, the coordinates i*dx and j*dy that the file holds (the XDR file has dx and dy only)."""
        types = {'plane_1d': 'ONE_D_PLANE', 'plane_2d': 'TWO_D_PLANE', 'plane_3d': 'THREE_D_PLANE'}

        self = cls.__new__(cls)
        self.filename = filename
        self.type  = types[rhh5.text(rf.attrs["geometry"])]
        rays = rf["rays"]
        atm  = rf["atmosphere"]
        self.Nrays = int(rays["wmu"].shape[0])

        if self.type == 'ONE_D_PLANE':
            self.Ndep   = int(rf["depth"].shape[0])
            self.xmu    = np.asarray(rays["mu_z"][()])
            self.wmu    = np.asarray(rays["wmu"][()])
            self.height = np.asarray(rf["depth"][()])
            self.cmass  = np.asarray(atm["cmass"][()])
            self.tau500 = np.asarray(atm["tau_ref"][()])
            self.vz     = np.asarray(atm["v_z"][()])

        elif self.type == 'TWO_D_PLANE':
            self.Nx = int(rf["x"].shape[0])
            self.Nz = int(rf["z"].shape[0])
            self.xmu = np.asarray(rays["mu_x"][()])
            self.ymu = np.asarray(rays["mu_y"][()])
            self.wmu = np.asarray(rays["wmu"][()])
            self.x = np.asarray(rf["x"][()])
            self.z = np.asarray(rf["z"][()])
            self.vx = rhh5.rev(atm["v_x"])
            self.vz = rhh5.rev(atm["v_z"])

        else:
            self.Nx = int(rf["x"].shape[0])
            self.Ny = int(rf["y"].shape[0])
            self.Nz = int(rf["z"].shape[0])
            self.xmu = np.asarray(rays["mu_x"][()])
            self.ymu = np.asarray(rays["mu_y"][()])
            self.wmu = np.asarray(rays["wmu"][()])
            self.dx = rhh5.attr_float(atm, "dx")
            self.dy = rhh5.attr_float(atm, "dy")
            self.x = np.asarray(rf["x"][()])
            self.y = np.asarray(rf["y"][()])
            self.z = np.asarray(rf["z"][()])
            self.vx = rhh5.rev(atm["v_x"])
            self.vy = rhh5.rev(atm["v_y"])
            self.vz = rhh5.rev(atm["v_z"])
        return self
