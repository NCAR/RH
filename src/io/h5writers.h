/* ------- file: -------------------------- h5writers.h ---------------

	   The HDF5 files of a TOML run (rh_io, Q-99; the layout is
	   docs/OUTPUT.md). Written after the solve, on the calling thread,
	   from the state of the run: the XDR files of today stay (the TOML
	   restarts read them until Q-100). A keyword file run writes none of
	   these.

	   The parts that depend on the geometry (the rays, the coordinates
	   and velocities, the flux) are written by the geometry's own writer
	   (h5result.c of src/geometry/<geometry>, in rh_io_geom1d, 2d, 3d,
	   which use the types of their geometry.h), called through
	   rhResultGeometryH5 and rhResultFluxH5 (geomwriters.c) by topology.

	   --------------------------                      ----------RH-- */

#ifndef __H5WRITERS_H__
#define __H5WRITERS_H__

#include "rh.h"
#include "h5out.h"

/* The name of the file of the results, in [output] dir (Q-99 stage 1: fixed) */
#define RESULT_DOT_H5 "result.h5"

/* result.h5: the spectrum, the flux, the geometry, the atmosphere and the
   run as the XDR files input.out, atmos.out, geometry.out, spectrum.out
   and flux.out hold them, and /provenance. */
RH_NODISCARD rh_status rhWriteResultH5(RHState *rh);

/* /provenance of a file (h5provenance.c): what the run was made from, the
   build, the platform, the run; no time and no host name, so the same
   run writes the same bytes. */
void h5WriteProvenance(RHState *rh, H5Out *out);

/* The geometry's part of result.h5 (geomwriters.c, by topology): the
   dimensions ray and the space, /rays, the coordinates and velocities
   of /atmosphere; and /spectrum/flux. */
void rhResultGeometryH5(RHState *rh, H5Out *out);

/* The coordinates every file with a quantity in space declares first: the
   dimension scales of the space (depth; x, z; x, y, z) with their values
   (rhCoordinatesH5, by topology) and the wavelengths in vacuum (lambda,
   h5Lambda). */
void rhCoordinatesH5(RHState *rh, H5Out *out);
void h5Lambda(RHState *rh, H5Out *out);

/* The names of the dimensions of the space, "depth", "z,x" or "z,y,x" (static string) */
const char *h5SpaceDims(RHState *rh);
void rhResultFluxH5(RHState *rh, H5Out *out);

#endif /* !__H5WRITERS_H__ */

/* ------- end ---------------------------- h5writers.h --------------- */
