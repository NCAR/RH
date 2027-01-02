/* ------- file: -------------------------- geometryprogram.h -------

	   What a program calls of its geometry (Q-73): the program side
	   of the geometries, which the core library knows nothing of.
	   The core calls the geometry through the GeometryOps of
	   rh->ops (src/transfer/geometryops.h); the programs read the
	   atmosphere, set up the mesh and free the geometry
	   through the GeometryProgram of the geometry, one table per
	   geometry (geometryProgram1D, ... in src/geometry/<name>/
	   program.c), chosen by rhSelectGeometry from the topology.

	   Include after rh.h and state.h. The types Geometry and Grid
	   are those of each geometry (src/geometry/<name>/geometry.h):
	   this header does not see them, and a program that includes
	   both this and a geometry.h passes its own Geometry through
	   the entries.

	   --                                              -------------- */

#ifndef RH_GEOMETRYPROGRAM_H
#define RH_GEOMETRYPROGRAM_H

#include <stddef.h>

#include "inputs.h"
#include "atmosio.h"

struct Geometry;
struct GeometryOps;

typedef struct GeometryProgram {
	const char               *name;
	enum Topology             topology;
	const struct GeometryOps *ops; /* what rhSelectGeometry sets rh->ops to */

	/* --- Sizes of the records of the geometry (Geometry and Grid)
		   for a program that allocates them (the one program, Q-73
		   part 2) --                                   -------------- */

	size_t geometry_size, grid_size;

	/* --- The calls of a program, in the order of its main --------- */

	void (*link_geometry)(RHState *rh);
	RH_NODISCARD rh_status (*init_rays)(RHState *rh);

	/* the atmosphere from what the program parsed of its file (atmosio.h;
	   Q-74 c): the core builds rh->atmos and the grid, and writes in
	   the reader context the boundary radiation that the file holds
	   after the atmosphere (BoundaryPlan). It adopts the arrays of
	   *ad. The program parses before, and calls this at the time the
	   atmosphere was read (rhReadAtmosphere, program/atmosread.c) */
	RH_NODISCARD rh_status (*build_atmos)(RHState *rh, AtmosData *ad, AtmosReader *ctx);
	RH_NODISCARD rh_status (*Bproject)(RHState *rh);

	/* the mesh of the stencils: NULL in 1-D */
	RH_NODISCARD rh_status (*fill_mesh)(RHState *rh, struct Geometry *geometry);

	/* the boundary radiation, parsed by the program after SortLambda
	   (it needs Nspect and Nrays; rhReadBoundary), becomes the grid's;
	   adopts the arrays of *bd */
	RH_NODISCARD rh_status (*assign_boundary)(RHState *rh, BoundaryData *bd);

	/* the depth scales (the column mass and tau scales of the atmosphere,
	   the hydrostatic equilibrium): 1-D only, NULL else */
	RH_NODISCARD rh_status (*convert_scales)(RHState *rh, struct Geometry *geometry);

	/* the depth scale of the output of a hydrostatic run (rh->model->hydrostatic,
	   which only 1-D allows): the column mass, converted as convert_scales does;
	   NULL in 2-D and 3-D */
	RH_NODISCARD rh_status (*rescale_column_mass)(RHState *rh);

	/* the depth scale a hydrostatic main run left (Q-80 a): a ray state of that run takes
	   it from the main state, `from`, instead of making its own from the atmosphere file
	   (1-D: the column mass, and the scale set to COLUMN_MASS, as rescale_column_mass
	   leaves them); called by the ray state after its atmosphere is read, only when
	   from is hydrostatic. NULL in 2-D and 3-D, which have no hydrostatic equilibrium */
	RH_NODISCARD rh_status (*adopt_depth_scale)(RHState *to, const RHState *from);

	/* the same from a column mass that a standalone ray run read from the state.h5 of a hydrostatic main run
	   (B-112, /atmosphere/cmass): Ndep values; NULL in 2-D and 3-D */
	RH_NODISCARD rh_status (*adopt_column_mass)(RHState *to, const double *cmass);

	/* freeGeometry, then freeGrid, then freeRun; both NULL-safe */
	void (*free_geometry)(RHState *rh, struct Geometry *geometry);
	void (*free_grid)(RHState *rh);

	/* --- Ray mode (Q-73 c, ray.c), the steps in which the three
		   solveray programs differed. ray_columns: the number of columns of the emergent intensity
		   (1 in 1-D, atmos.N[0] in 2-D, the number of columns of the
		   plane in 3-D); ray_file_name: the name of the file of the
		   spectrum, from the direction; ray_header: the doubles that
		   head that file (1-D: muz; 2-D: mux, muz; 3-D: mux, muy), their
		   number is returned. The files of the geometry (geometry.out,
		   flux.out, the ASCII table of 1-D) are written by rh_io
		   (src/io/geomwriters.h, Q-78 b) -- ------------------------ */

	/* the velocity arrays of the atmosphere (Nspace values each, NULL entries
	   skipped), for the digest that a checkpoint carries (checkpoint.c):
	   returns how many it points to in v */
	int (*velocities)(RHState *rh, const double *v[3]);

	/* the depth scales of the atmosphere that is set (read only, Nspace values each, valid until the next set): the
	   height [m] and the optical depth at the reference wavelength (tau_ref, 1); returns the number of depth points.
	   1-D only (the columns geometry records them, Q-171), NULL else */
	int (*depth_scales)(const RHState *rh, const double **height, const double **tau_ref);

	/* the column mass [kg m^-2] of the atmosphere that is set (read only, Nspace values, valid until the next set; what
	   a warm start on another depth grid moves the kept solution by, Q-173); returns how many, 0 for none. 1-D only,
	   NULL else */
	int (*column_mass)(const RHState *rh, const double **cmass);

	int (*ray_columns)(RHState *rh);
	void (*ray_file_name)(const RayOptions *ray, char *name, size_t size);
	int (*ray_header)(const RayOptions *ray, double value[2]);
} GeometryProgram;

extern const GeometryProgram geometryProgram1D;
extern const GeometryProgram geometryProgram2D;
extern const GeometryProgram geometryProgram3D;

/* --- Select the geometry of rh from rh->model->topology: sets rh->ops
	   and returns the table of the program side in *program. Call it
	   before anything uses the geometry. RH_E_INPUT, with rh->ops and
	   *program left NULL, for a topology that has no geometry linked
	   in (SPHERICAL_SYMMETRIC) -- ----------------------------------- */

RH_NODISCARD rh_status rhSelectGeometry(RHState *rh, const GeometryProgram **program);

#endif /* RH_GEOMETRYPROGRAM_H */

/* ------- end ---------------------------- geometryprogram.h ------- */
