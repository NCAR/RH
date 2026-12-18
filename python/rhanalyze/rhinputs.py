from rhanalyze import xdr
from rhanalyze import rhh5

    
class inputs:
    
    def __init__(self, filename='input.out'):
        self.filename = filename
        self.read()
         
    def read(self):
        
        stokes_mode = ["NO_STOKES", "FIELD_FREE", "FULL_STOKES"]
        
        f  = open(self.filename, 'rb')
        up = xdr.Unpacker(f.read())
        f.close()
        
        self.magneto_optical = up.unpack_int()
        self.PRD_angle_dep   = up.unpack_int()
        self.XRD             = up.unpack_int()
        self.start_solution  = up.unpack_int()
        
        sm = up.unpack_int()
        self.stokes_mode     = stokes_mode[sm]
        
        self.metallicity     = float(up.unpack_double())
        self.backgr_pol      = up.unpack_int()
        self.big_endian      = up.unpack_int()
        
        up.done()

    # The values of the enumerations of the XDR file, by the strings of result.h5 (run@start_j, run@stokes_mode)
    START_SOLUTION = ["lte_populations", "zero_radiation", "old_populations", "new_j", "old_j"]
    STOKES_MODE    = ["no_stokes", "field_free", "full_stokes"]

    @classmethod
    def from_hdf5(cls, rf, filename='result.h5'):
        """The inputs from the group run of result.h5 (rf, an open h5py file). Not set: big_endian,
        which only concerns the XDR files."""
        self = cls.__new__(cls)
        self.filename = filename
        run = rf["run"]

        self.magneto_optical = rhh5.attr_int(run, "magneto_optical")
        self.PRD_angle_dep   = rhh5.attr_int(run, "prd_angle_dependence")
        self.XRD             = rhh5.attr_int(run, "xrd")
        self.start_solution  = cls.START_SOLUTION.index(rhh5.text(run.attrs["start_j"]))
        self.stokes_mode     = rhh5.text(run.attrs["stokes_mode"]).upper()
        self.metallicity     = rhh5.attr_float(run, "metallicity")
        self.backgr_pol      = rhh5.attr_int(run, "background_polarization")
        return self
