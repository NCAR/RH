/* ------- file: -------------------------- geometryprogram.h -------

	   What a program calls of its geometry (Q-73): the program side
	   of the geometries, which the core library knows nothing of.
	   The core calls the geometry through the GeometryOps of
	   rh->ops (src/transfer/geometryops.h); the programs read the
	   atmosphere, set up the mesh, write the geometry and free it
	   through the GeometryProgram of the geometry, one table per
	   geometry (geometryProgram1D, ... in src/geometry/<name>/
	   program.c), chosen by rhSelectGeometry from the topology.

	   Include after rh.h and state.h. The types Geometry and Grid
	   are those of each geometry (src/geometry/<name>/geometry.h):
	   this header does not see them, and a program that includes
	   both this and a geometry.h passes its own Geometry through
	   the entries.

	   --                                              -------------- */

#ifndef __GEOMETRYPROGRAM_H__
#define __GEOMETRYPROGRAM_H__

#include <stddef.h>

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

	/* the atmosphere: MULTIatmos of 1-D, readAtmos of 2-D and 3-D */
	RH_NODISCARD rh_status (*read_atmos)(RHState *rh);
	void (*Bproject)(RHState *rh);

	/* the mesh of the stencils: NULL in 1-D */
	RH_NODISCARD rh_status (*fill_mesh)(RHState *rh, struct Geometry *geometry);
	RH_NODISCARD rh_status (*get_boundary)(RHState *rh);

	/* the depth scales (the column mass and tau scales of the atmosphere,
	   the hydrostatic equilibrium): 1-D only, NULL else */
	RH_NODISCARD rh_status (*convert_scales)(RHState *rh, struct Geometry *geometry);

	/* the depth scale of the output of a hydrostatic run (rh->model.hydrostatic,
	   which only 1-D allows): the column mass, converted as convert_scales does;
	   NULL in 2-D and 3-D */
	RH_NODISCARD rh_status (*rescale_column_mass)(RHState *rh);

	RH_NODISCARD rh_status (*write_geometry)(RHState *rh, struct Geometry *geometry);
	RH_NODISCARD rh_status (*write_flux)(RHState *rh, char *fileName);

	/* freeGeometry, then freeGrid, then freeRun; both NULL-safe */
	void (*free_geometry)(RHState *rh, struct Geometry *geometry);
	void (*free_grid)(RHState *rh);
} GeometryProgram;

extern const GeometryProgram geometryProgram1D;
extern const GeometryProgram geometryProgram2D;
extern const GeometryProgram geometryProgram3D;

/* --- Select the geometry of rh from rh->model.topology: sets rh->ops
	   and returns the table of the program side in *program. Call it
	   before anything uses the geometry. RH_E_INPUT, with rh->ops and
	   *program left NULL, for a topology that has no geometry linked
	   in (SPHERICAL_SYMMETRIC) -- ----------------------------------- */

RH_NODISCARD rh_status rhSelectGeometry(RHState *rh, const GeometryProgram **program);

#endif /* !__GEOMETRYPROGRAM_H__ */

/* ------- end ---------------------------- geometryprogram.h ------- */
