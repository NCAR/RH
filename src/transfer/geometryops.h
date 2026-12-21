/* ------- file: -------------------------- geometryops.h -----------

	   The operations a geometry provides to the core: the transfer
	   driver (Formal(), src/transfer/formal.c) and the three
	   functions the physics calls where it depends on the geometry
	   (docs/LIBRARY.md §3.4, Q-42, Q-73).

	   Includes rh.h and spectrum.h (RHState, bool_t, ActiveBuffers).

	   --                                              -------------- */

#ifndef RH_GEOMETRYOPS_H
#define RH_GEOMETRYOPS_H

#include "rh.h"
#include "spectrum.h"
#include "negtau.h"
#include "atmos.h"

/* --- Each geometry (src/geometry/<name>/formal.c) defines one table
	   (geometryOps1D, geometryOps2D, geometryOps3D), through which the
	   core does everything that depends on the geometry: it calls
	   rh->ops->x, with rh->ops set by rhSelectGeometry from the
	   topology (Q-73). The entries marked optional may be NULL --- */

typedef struct GeometryOps {
	const char *name;

	/* --- Ray mu (0 .. model.rays.Nrays - 1): its direction cosine to the
		   vertical and its quadrature weight --       -------------- */

	double (*muz)(RHState *rh, int mu);
	double (*wmu)(RHState *rh, int mu);

	/* --- One ray in one direction (to_obs): the intensity I and, if
		   Psi is not NULL, the diagonal of the operator, from chi and
		   the source function S. If Tri is not NULL, the row of the
		   tridiagonal operator goes there (background scattering,
		   N-51); lin asks for the linear solver (N-52). A geometry
		   without these never gets Tri or lin. Returns a status (a
		   boundary condition the solver does not have, Q-59) -- ---- */

	rh_status (*solve)(RHState *rh, int nspect, int mu, bool_t to_obs, double *chi,
					   double *S, double *I, double *Psi, double *Tri, bool_t lin);

	/* --- The same for I, Q, U and V: S and I are [4][Nspace], Psi the
		   diagonal for I --                           -------------- */

	rh_status (*solve_stokes)(RHState *rh, int nspect, int mu, bool_t to_obs,
							  double *chi, double **S, double **I, double *Psi);

	/* --- The negative optical depth check (N-40) of ray mu in the
		   direction to_obs (-1: both, for an angle-independent chi) on
		   the columns of the geometry; and the quadrature with which
		   its Bezier solvers integrate chi (B-68) -- ------------ */

	rh_status (*check_tau)(RHState *rh, int nspect, int mu, int to_obs,
						   const double *chi, enum negtau_quadrature quad,
						   bool_t *negative);
	enum negtau_quadrature negtau_bezier;

	/* --- Store the emergent intensity of ray mu in spectrum: I, and
		   Q, U and V from Ipol[1 .. 3] if Ipol is not NULL -- ---- */

	void (*emergent)(RHState *rh, int nspect, int mu, const double *I,
					 double **Ipol);

	/* --- Background scattering iteration (N-51): NULL if the geometry
		   has it, else the reason it has not; whether wavelengths it
		   iterates switch to the linear solver (N-52). Optional where it
		   is not supported: the largest albedo below
		   BACKGROUND_LINEAR_TAU (N-52), and adding the row Tri of the
		   operator of one ray to A[3k + i] = dJ_k / du_k-1+i -- -- */

	const char *(*bg_supported)(RHState *rh);
	bool_t (*bg_linear_fallback)(RHState *rh);
	double (*bg_max_albedo)(RHState *rh, const ActiveBuffers *ab);
	void (*bg_add_operator)(int Nspace, bool_t to_obs, double wmu,
							const double *Tri, const double *sca_c,
							const double *chi, double *A);

	/* --- What the physics asks of the geometry: the redistribution
		   function of a line between the directions n1 (emitted) and n2
		   (absorbed) (RII; called once with v 0 to initialize; same: the
		   pair is the same direction, which 2-D and 3-D leave out as the
		   singular theta = 0 term, 1-D ignores it), the projection of the
		   velocity of depth point k on ray mu (vproject) or on a direction
		   (vproject_dir), and the hydrostatic
		   equilibrium iteration of a model atmosphere (all three
		   geometries have one; those of 2-D and 3-D only reject the
		   request) -- ------------------------------------------- */

	double (*rii)(RHState *rh, double v_emit, double v_abs, double adamp, const RayDir *n1,
				  const RayDir *n2, bool_t same);
	double (*vproject)(RHState *rh, int k, int mu);
	double (*vproject_dir)(RHState *rh, int k, const RayDir *n);
	rh_status (*hydrostatic)(RHState *rh, int NmaxIter, double iterLimit);
} GeometryOps;

/* --- The tables, one per geometry, defined in its formal.c; the
	   program side picks one (rhSelectGeometry) -- --------------- */

extern const GeometryOps geometryOps1D;
extern const GeometryOps geometryOps2D;
extern const GeometryOps geometryOps3D;

#endif /* RH_GEOMETRYOPS_H */

/* ------- end ---------------------------- geometryops.h ----------- */
