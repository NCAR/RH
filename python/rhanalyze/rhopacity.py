from rhanalyze import xdr

import numpy as np
import os

import rhanalyze.rhgeometry
from rhanalyze.rhtools import read_farray, read_string
from rhanalyze import rhh5


class backgrflags:

    def __init__(self, hasline, ispolarized):
        self.hasline = hasline
        self.ispolarized = ispolarized

class opacity:
    
    def __init__(self, inputs, geometry, atmos, spectrum, rhdir):
        
        self.rhdir    = rhdir
        self.inputs   = inputs
        self.geometry = geometry
        self.atmos    = atmos
        self.spectrum = spectrum

        self.read_BRS()
        self.read_ASRS()

    # 'xdr', or 'hdf5' for an object made by from_hdf5, whose read() takes the records from diagnostics.h5
    format = 'xdr'

    @classmethod
    def from_hdf5(cls, inputs, geometry, atmos, spectrum, rhdir, state_file=None, diagnostics_file=None):
        """The opacity of a run of the HDF5 files, read lazily by read(): state_file and diagnostics_file are
        the paths of state.h5 (J) and diagnostics.h5 (the records of the background and of the active
        transitions), or None when the run has none. Nothing is read here but the flags of the background
        wavelengths (backgrflags), when diagnostics.h5 has them: bg_recno, bg_bytes, bg_etaexp, bg_layout
        and as_recno are XDR only (the HDF5 files hold the records by wavelength and ray, in physical
        values)."""
        self = cls.__new__(cls)
        self.format   = 'hdf5'
        self.rhdir    = rhdir
        self.inputs   = inputs
        self.geometry = geometry
        self.atmos    = atmos
        self.spectrum = spectrum
        self.state_file       = state_file
        self.diagnostics_file = diagnostics_file

        if diagnostics_file is not None and os.path.isfile(diagnostics_file):
            with rhh5.open_h5(diagnostics_file) as f:
                if "background" in f and "hasline" in f["background"]:
                    self.backgrflags = backgrflags(rhh5.ints(f["background/hasline"]),
                                                   rhh5.ints(f["background/ispolarized"]))
                    # (what the layout record of brs.out says of the run)
                    self.bg_nrays  = geometry.Nrays
                    self.bg_moving = bool(atmos.moving)
                    self.bg_stokes = bool(atmos.stokes)
                    self.bg_magneto_optical = bool(inputs.magneto_optical)
        return self

    def _read_hdf5(self, waveno, rayno):
        """read() of an opacity from the HDF5 files: one slice of each dataset, by hyperslab, flat in the
        order of the records of the XDR files and (2-D, 3-D) shaped in space like the other arrays
        ([Nx, Nz], ...), which the XDR path does not do (its reshape is discarded; the arrays stay flat)."""
        diag = self.diagnostics_file
        if diag is None or not os.path.isfile(diag):
            raise FileNotFoundError("diagnostics.h5 not found in {0}: the opacity records need a run with "
                                    "output.background (and output.opacity for the active "
                                    "transitions, output.j for J)".format(self.rhdir))

        if waveno >= self.spectrum.Nspect:
            print("waveno {0} >= "
                  "spectrum.Nspect = {1}".format(waveno, self.spectrum.Nspect))
            waveno = 0

        if rayno >= self.geometry.Nrays:
            print("rayno {0} >= "
                  "geometry.Nrays = {1}".format(rayno, self.geometry.Nrays))
            rayno = 0

        self.waveno = waveno
        self.rayno  = rayno

        shape = rhh5.space_shape(self.geometry)

        def space(a):
            """A record (file order: z outermost) in the order of rhanalyze, [Nx, Nz]"""
            return np.asarray(a, dtype=np.float64).reshape(shape[::-1]).T

        with rhh5.open_h5(diag) as f:
            if "background" not in f:
                raise FileNotFoundError("{0}: no background records (run with output.background)".format(diag))

            # --- Active set: the record of the wavelength (and ray) of the table, -1 for none ---

            if "opacity" not in f:
                raise FileNotFoundError("{0}: no opacity records of the active transitions (group opacity): "
                                        "run with output.opacity".format(diag))
            op = f["opacity"]
            record = op["record"]
            index = (waveno, rayno) if record.ndim == 2 else (waveno,)
            rec = int(record[index])
            if rec != -1:
                self.chi_as = space(op["chi"][rec])
                self.eta_as = space(op["eta"][rec])
            else:
                self.chi_as = np.zeros(shape, dtype='float')
                self.eta_as = np.zeros(shape, dtype='float')

            # --- Background: [lambda, ray, to_obs, space] when it depends on the direction; the XDR
            #     path reads the record of the upward ray (to_obs = 1) ---

            bg = f["background"]
            angle = bg["chi_c"].ndim == len(shape) + 3
            index = (waveno, rayno, 1) if angle else (waveno,)
            self.chi_c = space(bg["chi_c"][index])
            self.eta_c = space(bg["eta_c"][index])
            self.scatt = space(bg["sca_c"][index])

        # --- J of state.h5 ---

        if self.state_file is None or not os.path.isfile(self.state_file):
            raise FileNotFoundError("state.h5 not found in {0}: J is read from it (output.j)".format(self.rhdir))
        with rhh5.open_h5(self.state_file) as f:
            if "radiation" not in f or "J" not in f["radiation"]:
                raise FileNotFoundError("{0}: no radiation/J: run with output.j".format(self.state_file))
            self.J = space(f["radiation/J"][waveno])

    def read_BRS(self):

        brsfile = '{0}/brs.out'.format(self.rhdir)
        f  = open(brsfile, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()

        atmosID = read_string(up)
        Nspace  = up.unpack_int()
        
        Nspect  = up.unpack_int()

        hasline     = read_farray(Nspect, up, "int")
        ispolarized = read_farray(Nspect, up, "int")
        self.backgrflags = backgrflags(hasline, ispolarized)
        
        # The size of the record table follows the run that wrote brs.out.
        # Newer versions of RH append a layout record to brs.out (below),
        # which says what that run was; older files do not, and then the
        # atmosphere and geometry given here must be those of the run.

        self.bg_nrays  = self.geometry.Nrays
        self.bg_moving = self.atmos.moving
        self.bg_stokes = self.atmos.stokes
        self.bg_magneto_optical = self.inputs.magneto_optical
        self.bg_layout = None   # the ints of the layout record, if any

        tail = self._brs_layout_tail(up, Nspect)
        if tail is not None:
            (self.bg_nrays, self.bg_moving, self.bg_stokes,
             self.bg_magneto_optical) = tail

        if self.bg_moving or self.bg_stokes:
            dim = 2*Nspect * self.bg_nrays
        else:
            dim = Nspect

        self.bg_recno = read_farray(dim, up, "int")

        # Newer versions of RH append two ints to brs.out: the number of
        # bytes per value in background.dat (4 = float, 8 = double), and
        # etaexp: the emissivity records (eta, including Stokes eta) in
        # background.dat are stored as value * 2**etaexp (chi, chi_p and
        # scatt are not scaled). Older brs.out files have neither: then
        # background.dat is double precision and etaexp = 0.

        self.bg_bytes = 8
        self.bg_etaexp = 0
        if up.get_position() < len(up.get_buffer()):
            self.bg_bytes = up.unpack_int()
            self.bg_etaexp = up.unpack_int()

        # The layout record: a version (1), then Nrays, moving, Stokes
        # and magneto_optical of the run that wrote the file (all ints,
        # read above from the end of the file; 5 ints, 20 bytes).

        if self.bg_layout is not None:
            for i in range(self.LAYOUT_NINTS):
                up.unpack_int()
        up.done()

        if self.bg_bytes not in (4, 8):
            raise ValueError("brs.out: unsupported bytes per value in "
                             "background.dat: {0}".format(self.bg_bytes))
        
    LAYOUT_VERSION = 1
    LAYOUT_NINTS = 5

    def _brs_layout_tail(self, up, Nspect):
        """The layout record at the end of brs.out as (Nrays, moving,
        stokes, magneto_optical), or None for a file of an
        older RH. The record is the last 5 ints (version 1 first); in an
        older file these are table entries (never 1: a block takes 3 or
        more records) and the format ints. Found from the end of the
        buffer, as the table length depends on it."""
        buf = up.get_buffer()
        n = 4 * self.LAYOUT_NINTS
        if len(buf) - up.get_position() < n + 8 + 4 * Nspect:
            return None
        v = xdr.Unpacker(buf[len(buf) - n:])
        ints = [v.unpack_int() for i in range(self.LAYOUT_NINTS)]
        if ints[0] != self.LAYOUT_VERSION:
            return None
        self.bg_layout = ints
        return (ints[1], bool(ints[2]), bool(ints[3]), bool(ints[4]))

    def read_ASRS(self):

        asrsfile = '{0}/asrs.out'.format(self.rhdir)
        if not os.path.isfile(asrsfile):
            self.as_recno = None
            return
        
        f  = open(asrsfile, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()

        if self.atmos.moving or self.atmos.stokes or\
           self.inputs.PRD_angle_dep:
            dim = self.spectrum.Nspect * self.geometry.Nrays
        else:
            dim = self.spectrum.Nspect

        self.as_recno = read_farray(dim, up, "int")
        up.done()
                    
    def read(self, waveno, rayno):

        if self.format == 'hdf5':
            return self._read_hdf5(waveno, rayno)

        SIZE_OF_DOUBLE = 8
        # background.dat may be float (4) or double (8), see read_BRS
        SIZE_OF_BG = self.bg_bytes
        bg_dtype = np.float32 if SIZE_OF_BG == 4 else np.float64

        if waveno >= self.spectrum.Nspect:
            print("waveno {0} >= "
                  "spectrum.Nspect = {1}".format(waveno, self.spectrum.Nspect))
            waveno = 0
            
        if rayno >= self.geometry.Nrays:
            print("rayno {0} >= "
                  "geometry.Nrays = {1}".format(rayno, self.geometry.Nrays))
            rayno = 0
            
        self.waveno = waveno
        self.rayno  = rayno

        if self.geometry.type == "ONE_D_PLANE":           
            reclen_as = 2 * self.geometry.Ndep * SIZE_OF_DOUBLE
            reclen_bg = self.geometry.Ndep * SIZE_OF_BG
            
            dim1 = self.geometry.Ndep
            
        elif self.geometry.type == 'SPHERICAL_SYMMETRIC':
            reclen_as = 2 * self.geometry.Nradius * SIZE_OF_DOUBLE
            reclen_bg = self.geometry.Nradius * SIZE_OF_BG

            dim1 = self.geometry.Nradius
            
        elif self.geometry.type == 'TWO_D_PLANE':
            reclen_as = 2 * (self.geometry.Nx*self.geometry.Nz) * SIZE_OF_DOUBLE
            reclen_bg = (self.geometry.Nx*self.geometry.Nz) * SIZE_OF_BG

            dim1 = self.geometry.Nx * self.geometry.Nz
            
        elif self.geometry.type == 'THREE_D_PLANE':
            reclen_as = 2 * (self.geometry.Nx*self.geometry.Ny*\
                             self.geometry.Nz) * SIZE_OF_DOUBLE
            reclen_bg = (self.geometry.Nx*self.geometry.Ny*\
                         self.geometry.Nz) * SIZE_OF_BG

            dim1 = self.geometry.Nx * self.geometry.Ny *self.geometry.Nz
            

        if self.atmos.moving or self.atmos.stokes or \
           self.inputs.PRD_angle_dep:
            index_as = waveno*self.geometry.Nrays + rayno
        else:
            index_as = waveno

            
        if self.as_recno[index_as] != -1:

            file_as = open('{0}/opacity.out'.format(self.rhdir), 'rb')

            offset_as = self.as_recno[index_as] * reclen_as
            chunk_as  = 2 * dim1 * SIZE_OF_DOUBLE
            file_as.seek(offset_as, 0)
            up_as = xdr.Unpacker(file_as.read(chunk_as))

            self.chi_as = read_farray(dim1, up_as, "double")
            self.eta_as = read_farray(dim1, up_as, "double")
            file_as.close()
            up_as.done()
        else:
            self.chi_as = np.zeros(dim1, dtype='float')
            self.eta_as = np.zeros(dim1, dtype='float')


        if self.bg_moving or self.bg_stokes:
            index_bg = 2 * (waveno * self.bg_nrays + rayno) + 1
        else:
            index_bg = waveno


        file_bg = open('{0}/background.dat'.format(self.rhdir), 'rb')
        offset_bg = self.bg_recno[index_bg] * reclen_bg
        file_bg.seek(offset_bg, 0)
        
        if self.bg_stokes and self.backgrflags.ispolarized[waveno]:
            chunk_bg = 9 * dim1 * SIZE_OF_BG
            if self.bg_magneto_optical:
                chunk_bg += 3 * dim1 * SIZE_OF_BG
        else:
            chunk_bg = 3 * dim1 * SIZE_OF_BG

        buffer_bg = file_bg.read(chunk_bg)   
        self.chi_c = np.frombuffer(buffer_bg, dtype=bg_dtype, count=dim1)

        if self.bg_stokes and self.backgrflags.ispolarized[waveno]:
            offset = 4 * dim1 * SIZE_OF_BG
            if self.bg_magneto_optical:
                offset += 3 * dim1 * SIZE_OF_BG
        else:
            offset = dim1 * SIZE_OF_BG
            
        self.eta_c = np.frombuffer(buffer_bg, dtype=bg_dtype, count=dim1, \
                                   offset=offset)
        
        if self.bg_stokes and self.backgrflags.ispolarized[waveno]:
            offset += 4 * dim1 * SIZE_OF_BG
        else:
            offset += dim1 * SIZE_OF_BG

        self.scatt = np.frombuffer(buffer_bg, dtype=bg_dtype, count=dim1, \
                                   offset=offset)

        file_bg.close()

        # Return double precision whatever the file precision

        self.chi_c = self.chi_c.astype(np.float64)
        self.eta_c = np.ldexp(self.eta_c.astype(np.float64), -self.bg_etaexp)
        self.scatt = self.scatt.astype(np.float64)

        if self.geometry.type == 'TWO_D_PLANE':
            np.reshape(self.chi_as, [self.geometry.Nx, self.geometry.Nz])
            np.reshape(self.eta_as, [self.geometry.Nx, self.geometry.Nz])

            np.reshape(self.chi_c, [self.geometry.Nx, self.geometry.Nz])
            np.reshape(self.eta_c, [self.geometry.Nx, self.geometry.Nz])
            np.reshape(self.scatt, [self.geometry.Nx, self.geometry.Nz])
            
        elif self.geometry.type == 'THREE_D_PLANE':
            np.reshape(self.chi_as, [self.geometry.Nx, self.geometry.Ny,\
                                     self.geometry.Nz])
            np.reshape(self.eta_as, [self.geometry.Nx, self.geometry.Ny,\
                                     self.geometry.Nz])

            np.reshape(self.chi_c, [self.geometry.Nx, self.geometry.Ny,\
                                    self.geometry.Nz])
            np.reshape(self.eta_c, [self.geometry.Nx, self.geometry.Ny,\
                                    self.geometry.Nz])
            np.reshape(self.scatt, [self.geometry.Nx, self.geometry.Ny,\
                                    self.geometry.Nz])
            
        
        self.read_J()

    def read_J(self):

        SIZE_OF_DOUBLE = 8

        if self.geometry.type == "ONE_D_PLANE":           
            dim1 = self.geometry.Ndep
        elif self.geometry.type == 'SPHERICAL_SYMMETRIC':
            dim1 = self.geometry.Nradius
        elif self.geometry.type == 'TWO_D_PLANE':
            dim1 = self.geometry.Nx * self.geometry.Nz
        elif self.geometry.type == 'THREE_D_PLANE':
            dim1 = self.geometry.Nx * self.geometry.Ny *self.geometry.Nz

        Jfile  = '{0}/J.dat'.format(self.rhdir)
        offset = self.waveno * dim1 * SIZE_OF_DOUBLE
        self.J = np.fromfile(Jfile, dtype='float', count=dim1, offset=offset)

        if self.geometry.type == 'TWO_D_PLANE':
            np.reshape(self.J, [self.geometry.Nx, self.geometry.Nz])
        elif self.geometry.type == 'THREE_D_PLANE':
            np.reshape(self.J, [self.geometry.Nx, self.geometry.Ny,\
                                self.geometry.Nz])
            
    def Source(self):

        chi_tot = self.chi_as + self.chi_c
        self.S  = (self.eta_as + self.eta_c + self.J * self.scatt) / chi_tot

        
    def Planck(self, HZ=True):
        
        CLIGHT     = 2.99792458E+08
        HPLANCK    = 6.626176E-34
        KBOLTZMANN = 1.380662E-23

        CM_TO_M      = 1.0E-02
        NM_TO_M      = 1.0E-09
        ERG_TO_JOULE = 1.0E-07

        lambda_m   = NM_TO_M * self.spectrum.waves[self.waveno]

        hc_kl      = (HPLANCK * CLIGHT) / (KBOLTZMANN * lambda_m)
        twohnu3_c2 = (2.0*HPLANCK*CLIGHT) / lambda_m**3

        if HZ:
            
            ## --- In [J m^-2 s^-1 Hz^-1 sr^-1] --     --------------- ;

            self.Bp = twohnu3_c2 / (np.exp(hc_kl/self.atmos.T) - 1.0)
        else:

            ## --- In [erg cm^-2 s^-1 nm^-1 sr^-1] --  --------------- ;

            C = NM_TO_M * CM_TO_M^2 / ERG_TO_JOULE

            self.Bp =  C * twohnu3_c2 * (CLIGHT/lambda_m**2) / \
                (np.exp(hc_kl/self.atmos.T) - 1.0)

    def get_tau(self, center=False):

        if center:
            xmu = 1.0
        else:
            xmu = self.geometry.xmu[rayno]

        if self.geometry.type == "ONE_D_PLANE":
            N    = self.geometry.Ndep
            tau  = np.zeros(N, dtype='float')
            path = self.geometry.height / xmu

            chi = self.chi_c + self.chi_as
            
            tau[0] = 0.0
            for k in range(1, N, 1):
                dtau = 0.5*(chi[k-1] + chi[k]) * (path[k-1] - path[k])
                tau[k] = tau[k-1] + dtau
            
                self.tau = tau
