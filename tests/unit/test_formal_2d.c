/* ------- file: -------------------------- test_formal_2d.c --------

	   2-D formal solvers on a horizontally uniform, periodic slab, where
	   every column must reproduce the 1-D analytic intensities along the
	   ray's vertical direction cosine muz (slab_exact.h).

	   Two meshes:
	   -- "layers": columns so wide that every upwind and downwind point
		  of the short characteristics lies on the layer above or below,
		  where the interpolation is exact for uniform data: the 2-D
		  solvers then reduce to the 1-D ones;
	   -- "columns": columns narrow enough that deep layers are crossed
		  at column lines, where S, chi and I are interpolated
		  vertically between layers (monotonic cubic Bezier, N-37).

	   Checks: all columns agree; I+ is exact for linear S (a linear
	   function of height survives any of the interpolations), and so is
	   I- on the "layers" mesh; convergence order on a cubic S; Psi of
	   the linear solver against the response to a unit S; Psi of the
	   Bezier3 solver never above the weight of S in I (B-66).

	   The stencils of fillMesh_2D, short and long characteristics, on an
	   uneven mesh: exact for linear fields, and for quadratic ones
	   where all four points are present.

	   The interpolation itself (Interp_2D): exact for linear and
	   quadratic data, never outside the range of the two values it
	   interpolates between, and continuous in the data; and the
	   INTERPOLATE_2D = LINEAR_2D option on "columns".

	   Polarized (Piece_Stokes_Bezier3_2D) with a constant propagation
	   matrix and an unpolarized source vector (stokes_exact.h): with
	   K' = 0 it must equal the unpolarized Bezier3 solver; I+ is exact
	   for linear S; the emergent Stokes vector converges for cubic S.
	   -v prints the measured errors.
	   --                                              -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "inputs.h"
#include "check.h"

/* --- Largest |pol| / I in check_cone: with the interpolation (B-63)
	   and the Bezier control points of S (N-47) in the cone, the
	   solution is in it too: 0.99957 on "uneven" (1.023 before N-47)
	   --                                              -------------- */

#define CONE_BOUND (1.0 + 1.0e-12)
#include "stokes_exact.h"
#include "state.h"

/* --- Rays: (muz, mux), both signs of mux and a vertical one -- ---- */

#define NRAYS 5
static const double ray_muz[NRAYS] = {0.5, 0.5, 0.15, 0.9, 1.0};
static const double ray_mux[NRAYS] = {0.6, -0.6, 0.7, -0.3, 0.0};

#define NX 6

typedef rh_status (*Solver2D)(RHState *, Geometry *, int, int, bool_t, double *,
							  double *, double *, double *);

/* --- A periodic slab of Nz layers, logarithmic in optical depth
	   from 1e-4 to 1e2, unit opacity (height = -tau), columns DX
	   apart. Meshes stay allocated (and reachable) to the end -- ---- */

typedef struct {
	Geometry geo;
	Rays     rays;
	Grid     grid;
	int      Nz;
	double  *tau, *chi, *S, *I, *Psi, *S1;
} Slab;

static Slab *slab_new(int Nz, double DX, bool_t uneven)
{
	Slab     *slab   = calloc(1, sizeof(Slab));
	Geometry *geo    = &slab->geo;
	int       Nspace = NX * Nz;

	geo->rays = &slab->rays;
	geo->grid = &slab->grid;
	slab->Nz  = Nz;
	slab->tau = malloc(Nz * sizeof(double));
	slab->chi = malloc(Nspace * sizeof(double));
	slab->S   = malloc(Nspace * sizeof(double));
	slab->S1  = malloc(Nspace * sizeof(double));
	slab->I   = malloc(Nspace * sizeof(double));
	slab->Psi = malloc(Nspace * sizeof(double));

	geo->grid->hboundary      = PERIODIC;
	geo->grid->bvalue[TOP]    = ZERO;
	geo->grid->bvalue[BOTTOM] = IRRADIATED;
	geo->grid->Nx             = NX;
	geo->grid->Nz             = Nz;
	geo->rays->Nrays          = NRAYS;

	geo->grid->x  = malloc(NX * sizeof(double));
	geo->grid->dx = malloc(NX * sizeof(double));
	for (int l = 0; l < NX; l++) {
		geo->grid->dx[l] = uneven ? DX * ((l % 2) ? 1.4 : 0.6) : DX;
		geo->grid->x[l]  = (l == 0) ? 0.0 : geo->grid->x[l - 1] + geo->grid->dx[l - 1];
	}
	geo->grid->z  = malloc(Nz * sizeof(double));
	geo->grid->dz = malloc(Nz * sizeof(double));
	for (int k = 0; k < Nz; k++) {
		slab->tau[k]    = 1.0e-4 * pow(1.0e6, (double) k / (Nz - 1));
		geo->grid->z[k] = -slab->tau[k];
	}
	for (int k = 0; k < Nz - 1; k++) geo->grid->dz[k] = geo->grid->z[k] - geo->grid->z[k + 1];
	geo->grid->dz[Nz - 1] = 0.0;
	for (int n = 0; n < Nspace; n++) slab->chi[n] = 1.0;

	geo->rays->mux = malloc(NRAYS * sizeof(double));
	geo->rays->muy = malloc(NRAYS * sizeof(double));
	geo->rays->muz = malloc(NRAYS * sizeof(double));
	geo->rays->wmu = malloc(NRAYS * sizeof(double));
	for (int mu = 0; mu < NRAYS; mu++) {
		geo->rays->mux[mu] = ray_mux[mu];
		geo->rays->muz[mu] = ray_muz[mu];
		geo->rays->muy[mu] = sqrt(MAX(0.0, 1.0 - SQ(ray_mux[mu]) - SQ(ray_muz[mu])));
		geo->rays->wmu[mu] = 1.0 / NRAYS;
	}
	geo->grid->Itop    = matrix_double(rh, 1, NX);
	geo->grid->Ibottom = matrix_double(rh, 1, NX);

	CHECK_OK(fillMesh_2D(rh, geo));
	return slab;
}

/* --- Free what fillMesh_2D allocated and the arrays of the mesh (RH
	   itself keeps its mesh to the end of the run). Long
	   characteristics: DOWN sweep from layer 1, UP sweep to layer
	   Nz - 2, with stencils where Nlc > 0 --         -------------- */

static void mesh_free(Geometry *geo)
{
	for (int mu = 0; mu < geo->rays->Nrays; mu++) {
		free(geo->stencil[mu]);
		if (geo->longchar == NULL) continue;
		for (int k = 1; k < geo->grid->Nz; k++)
			if (geo->longchar[mu][DOWN * geo->grid->Nz + k].Nlc > 0)
				free(geo->longchar[mu][DOWN * geo->grid->Nz + k].stencil);
		for (int k = 0; k < geo->grid->Nz - 1; k++)
			if (geo->longchar[mu][UP * geo->grid->Nz + k].Nlc > 0)
				free(geo->longchar[mu][UP * geo->grid->Nz + k].stencil);
		free(geo->longchar[mu]);
	}
	free(geo->stencil);
	free(geo->longchar);
	if (geo->grid->Itop != NULL) freeMatrix(rh, (void **) geo->grid->Itop);
	if (geo->grid->Ibottom != NULL) freeMatrix(rh, (void **) geo->grid->Ibottom);
	free(geo->grid->x);
	free(geo->grid->dx);
	free(geo->grid->z);
	free(geo->grid->dz);
	free(geo->rays->mux);
	free(geo->rays->muy);
	free(geo->rays->muz);
	free(geo->rays->wmu);
}

static void slab_free(Slab *slab)
{
	mesh_free(&slab->geo);
	free(slab->tau);
	free(slab->chi);
	free(slab->S);
	free(slab->S1);
	free(slab->I);
	free(slab->Psi);
	free(slab);
}

static void set_source(Slab *slab, const double s[NPOLY])
{
	for (int k = 0; k < slab->Nz; k++) {
		double t = slab->tau[k];
		for (int l = 0; l < NX; l++)
			slab->S[k * NX + l] = s[0] + t * (s[1] + t * (s[2] + t * s[3]));
	}
}

/* --- Solve one ray; the irradiated lower boundary has one value per
	   column for all rays, so it is set per ray --   -------------- */

static void solve(Solver2D solver, Slab *slab, const double s[NPOLY], int mu,
				  bool_t to_obs, double *Psi)
{
	double Ib = I_exact(s, slab->tau[slab->Nz - 1], 0.0, ray_muz[mu], TRUE);

	for (int l = 0; l < NX; l++) {
		slab->geo.grid->Itop[0][l]    = 0.0;
		slab->geo.grid->Ibottom[0][l] = Ib;
	}
	CHECK_OK(solver(rh, &slab->geo, 0, mu, to_obs, slab->chi, slab->S, slab->I, Psi));
}

/* --- Errors relative to the exact solution: emergent I+ (top
	   layer), the interior, and the two layers nearest either end;
	   and the largest difference between columns -- -------------- */

typedef struct {
	double emergent, interior, ends, columns;
} Errors;

static void accumulate(Errors *e, Slab *slab, const double s[NPOLY], int mu,
					   bool_t to_obs)
{
	int Nz = slab->Nz;

	for (int k = 0; k < Nz; k++) {
		double want = I_exact(s, slab->tau[k], slab->tau[0], ray_muz[mu], to_obs);

		for (int l = 0; l < NX; l++) {
			double got = slab->I[k * NX + l],
				   err = fabs(got - want) / MAX(fabs(want), 1.0e-300);

			if (k <= 1 || k >= Nz - 2)
				e->ends = MAX(e->ends, err);
			else
				e->interior = MAX(e->interior, err);
			if (to_obs && k == 0) e->emergent = MAX(e->emergent, err);
			e->columns = MAX(e->columns, fabs(got - slab->I[k * NX]) /
											 MAX(fabs(slab->I[k * NX]), 1.0e-300));
		}
	}
}

static Errors ray_errors(Solver2D solver, Slab *slab, const double s[NPOLY],
						 bool_t only_to_obs)
{
	Errors e = {0.0, 0.0, 0.0, 0.0};

	set_source(slab, s);
	for (int mu = 0; mu < NRAYS; mu++)
		for (int to_obs = only_to_obs ? 1 : 0; to_obs <= 1; to_obs++) {
			solve(solver, slab, s, mu, to_obs, NULL);
			accumulate(&e, slab, s, mu, to_obs);
		}
	return e;
}

/* --- The meshes: [r][m] for refinement r (Nz = 41 ... 321, 7 to 53
	   points per decade) and m = 0 "layers" (DX = 1e8), 1 "columns"
	   (DX = 0.05), 2 "uneven" (columns alternately 0.03 and 0.07
	   wide) --                                        -------------- */

enum { NREFINE = 4,
	   NMESH   = 3 };

static Slab        *slabs[NREFINE][NMESH];
static const char  *mesh_name[NMESH]   = {"layers", "columns", "uneven"};
static const double mesh_dx[NMESH]     = {1.0e8, 0.05, 0.05};
static const bool_t mesh_uneven[NMESH] = {FALSE, FALSE, TRUE};

/* --- Bounds, about twice the measured values (gcc, x86-64), per
	   solver and mesh --                              -------------- */

typedef struct {
	const char     *name;
	Solver2D        solver;
	enum S_interpol S_interpolation; /* S_BEZIER2_PATH: the G2 step in Piecewise_Bezier3_2D (N-92) */
	double          exact_up[NMESH], exact_down[NMESH];
	double          order_emergent[NMESH], err_emergent[NMESH], err_interior[NMESH];
	double          columns;
} Method;

/* --- Measured (gcc, x86-64), "layers" / "columns" ("uneven" as
	   "columns", down 7.1e-4, columns agree to 7.5e-3):
	   LINEAR   linear S up 1.3e-15 / 2.6e-15, down 1.3e-15 / 7.6e-4;
				order 2.00; Nz = 161: emergent 9.7e-4, interior 3.2e-3
				on both meshes (the same as in 1-D)
	   BEZIER3  linear S up 2.8e-13 / 1.0e-13, down 4.0e-13 / 7.6e-4;
				"layers": order 2.82, emergent 2.5e-5, interior 1.2e-4;
				"columns": order 2.58, emergent 1.0e-4, interior 4.6e-4
				("uneven" 2.58, 1.1e-4, 4.3e-4). The upwind control
				point uses the slope of the quadratic Bezier curve,
				2 x secant - local derivative (N-24; with the secant
				alone: order 1.99, emergent 4.8e-4 on all meshes). On
				"columns" the vertical interpolation of I limits the
				order
	   Columns of the uniform slab agree to 8.0e-3 on "columns" (in
	   the two layers nearest the bottom), exactly on "layers".
	   G2       (S_BEZIER2_PATH, N-92) linear S up 1.3e-14 / 1.1e-14,
				down 2.4e-14 / 7.6e-4; cubic S as BEZIER3 to the
				digits printed: chi is constant here, so the step is
				the same curve in s as in tau, and the cubic of
				BEZIER3 with the N-24 upwind slope is the degree
				elevation of G2's quadratic; the bounds are those of
				BEZIER3 -- ------------------------------------- */

/* clang-format off */
static const Method methods[] = {
	{"LINEAR", Piecewise_Linear_2D, S_LINEAR,
	 {1e-14, 1e-14, 1e-14}, {1e-14, 1.6e-3, 1.5e-3}, {1.7, 1.7, 1.7},
	 {2e-3, 2e-3, 2e-3}, {7e-3, 7e-3, 7e-3}, 1.6e-2},
	{"BEZIER3", Piecewise_Bezier3_2D, S_BEZIER3,
	 {1e-12, 1e-12, 1e-12}, {1e-12, 1.6e-3, 1.5e-3}, {2.6, 2.4, 2.4},
	 {5e-5, 2e-4, 2e-4}, {2.5e-4, 1e-3, 1e-3}, 1.6e-2},
	{"G2", Piecewise_Bezier3_2D, S_BEZIER2_PATH,
	 {1e-12, 1e-12, 1e-12}, {1e-12, 1.6e-3, 1.5e-3}, {2.6, 2.4, 2.4},
	 {5e-5, 2e-4, 2e-4}, {2.5e-4, 1e-3, 1e-3}, 1.6e-2}};
/* clang-format on */

#define N_METHODS (int) (sizeof(methods) / sizeof(methods[0]))

static void check_method(const Method *m, bool_t verbose)
{
	const double          lin[NPOLY] = {1.0, 2.0, 0.0, 0.0}, cub[NPOLY] = {1.0, 1.0, 0.5, 0.1};
	const enum S_interpol saved = rh->options->input.S_interpolation;

	rh->options->input.S_interpolation = m->S_interpolation;
	for (int mesh = 0; mesh < NMESH; mesh++) {
		const char *mn = mesh_name[mesh];
		Errors      up = ray_errors(m->solver, slabs[1][mesh], lin, TRUE), all;
		Errors      e[NREFINE];
		double      down = 0.0, order = HUGE_VAL, columns;

		/* --- Linear S: exact upward, and downward on "layers" -- -- */

		all  = ray_errors(m->solver, slabs[1][mesh], lin, FALSE);
		down = MAX(all.interior, all.ends);
		if (verbose)
			printf("%-8s %-8s linear S: up %.2e, down %.2e\n", m->name, mn,
				   MAX(up.interior, up.ends), down);
		CHECK(MAX(up.interior, up.ends) <= m->exact_up[mesh],
			  "%s, %s, linear S, upward: error %.3g > %.3g", m->name, mn,
			  MAX(up.interior, up.ends), m->exact_up[mesh]);
		CHECK(down <= m->exact_down[mesh],
			  "%s, %s, linear S, both directions: error %.3g > %.3g", m->name,
			  mn, down, m->exact_down[mesh]);

		/* --- Cubic S: convergence --                   -------------- */

		columns = 0.0;
		for (int r = 0; r < NREFINE; r++) {
			e[r]    = ray_errors(m->solver, slabs[r][mesh], cub, FALSE);
			columns = MAX(columns, e[r].columns);
			if (verbose)
				printf("  %-8s %-8s Nz %4d  emergent %.3e  interior %.3e  ends %.3e\n",
					   m->name, mn, slabs[r][mesh]->Nz, e[r].emergent,
					   e[r].interior, e[r].ends);
			if (r > 0) order = MIN(order, log2(e[r - 1].emergent / e[r].emergent));
		}
		if (verbose)
			printf("%-8s %-8s order emergent %.2f; columns agree to %.2e\n",
				   m->name, mn, order, columns);

		CHECK(order >= m->order_emergent[mesh], "%s, %s: order %.2f < %.2f",
			  m->name, mn, order, m->order_emergent[mesh]);
		CHECK(e[2].emergent <= m->err_emergent[mesh],
			  "%s, %s: emergent error %.3g > %.3g", m->name, mn, e[2].emergent,
			  m->err_emergent[mesh]);
		CHECK(e[2].interior <= m->err_interior[mesh],
			  "%s, %s: interior error %.3g > %.3g", m->name, mn, e[2].interior,
			  m->err_interior[mesh]);
		CHECK(columns <= m->columns, "%s, %s: columns differ by %.3g > %.3g",
			  m->name, mn, columns, m->columns);
	}
	rh->options->input.S_interpolation = saved;
}

/* --- Psi of the linear solver against the response to a unit S at
	   (k, l) with zero incident radiation (its I is linear in S). On
	   the "layers" mesh Psi is that response exactly. On "columns" the
	   periodic row couples S(k, l) back into the upwind intensity of
	   (k, l) through the column-line interpolation, which Psi leaves
	   out by design: reported, not checked --          -------------- */

static double psi_error(Slab *slab)
{
	int    Nspace = NX * slab->Nz;
	double err    = 0.0;

	for (int mu = 0; mu < NRAYS; mu++)
		for (int to_obs = 0; to_obs <= 1; to_obs++) {
			for (int n = 0; n < Nspace; n++) slab->S[n] = 1.0 + slab->tau[n / NX];
			for (int l = 0; l < NX; l++)
				slab->geo.grid->Itop[0][l] = slab->geo.grid->Ibottom[0][l] = 0.0;
			CHECK_OK(Piecewise_Linear_2D(rh, &slab->geo, 0, mu, to_obs, slab->chi, slab->S,
										 slab->I, slab->Psi));

			for (int n = 0; n < Nspace; n += 7) {
				memset(slab->S1, 0, Nspace * sizeof(double));
				slab->S1[n] = 1.0;
				CHECK_OK(Piecewise_Linear_2D(rh, &slab->geo, 0, mu, to_obs, slab->chi,
											 slab->S1, slab->I, NULL));
				if (slab->Psi[n] == 0.0 && slab->I[n] == 0.0) continue;
				err = MAX(err, fabs(slab->Psi[n] - slab->I[n]) /
								   MAX(fabs(slab->I[n]), 1.0e-300));
			}
		}
	return err;
}

static void check_psi_linear(double bound, bool_t verbose)
{
	double layers = psi_error(slabs[0][0]), columns = psi_error(slabs[0][1]);

	if (verbose)
		printf("LINEAR   Psi vs response to unit S: layers %.2e, columns %.2e\n",
			   layers, columns);
	CHECK(layers <= bound, "LINEAR, layers: Psi differs from dI/dS by %.3g > %.3g",
		  layers, bound);
}

/* --- Psi of the Bezier3 solver never exceeds the weight of S at the
	   point in I there: I - Psi S >= 0 on every ray (B-66), on all
	   three meshes, with zero incident radiation, for a source function
	   that rises steeply outward, one hot top layer over optically
	   thick layers, and a random one that varies along x too --- */

static void check_psi_bound(bool_t verbose)
{
	for (int m = 0; m < NMESH; m++) {
		Slab  *slab   = slabs[0][m];
		int    Nspace = NX * slab->Nz;
		double worst  = -1.0;

		for (int profile = 0; profile < 3; profile++) {
			unsigned int seed  = 54321u + profile;
			double       scale = (profile == 1) ? 1.0e6 : 1.0;

			for (int n = 0; n < Nspace; n++) {
				double x = (double) (n / NX) / (slab->Nz - 1);

				switch (profile) {
				case 0:
					slab->S[n] = pow(10.0, 6.0 * (1.0 - x));
					break;
				case 1:
					slab->S[n] = (n < NX) ? 1.0e4 : 1.0;
					break;
				default:
					seed       = 1103515245u * seed + 12345u;
					slab->S[n] = pow(10.0, 4.0 * (seed >> 8) / 16777216.0);
				}
				slab->chi[n] *= scale;
			}
			for (int mu = 0; mu < NRAYS; mu++)
				for (int to_obs = 0; to_obs <= 1; to_obs++) {
					for (int l = 0; l < NX; l++)
						slab->geo.grid->Itop[0][l] = slab->geo.grid->Ibottom[0][l] = 0.0;
					CHECK_OK(Piecewise_Bezier3_2D(rh, &slab->geo, 0, mu, to_obs, slab->chi,
												  slab->S, slab->I, slab->Psi));
					for (int n = 0; n < Nspace; n++) {
						if (slab->I[n] <= 0.0) continue;
						worst = MAX(worst, (slab->Psi[n] * slab->S[n] - slab->I[n]) /
											   slab->I[n]);
					}
				}
			for (int n = 0; n < Nspace; n++) slab->chi[n] /= scale;
		}
		if (verbose)
			printf("BEZIER3  Psi S - I, %s: max %.2e of I\n", mesh_name[m], worst);
		CHECK(worst <= 1.0e-12, "BEZIER3, %s: Psi S exceeds I by %.3g of I",
			  mesh_name[m], worst);
	}
}

/* --- Polarized: constant K' = kscale K_ELEMENTS in every point,
	   source vector K (S, 0, 0, 0). Arrays for the Stokes vectors are
	   per slab and stay allocated --                  -------------- */

static double **stokes_S[NREFINE][NMESH], **stokes_I[NREFINE][NMESH];

static void stokes_set(Slab *slab, double **Sv, const double s[NPOLY], double kscale)
{
	int            Nspace = NX * slab->Nz;
	ActiveBuffers *ab     = &rh->solver->opacity.buf[0];
	Mat            K;

	rh->atmos->Nspace = Nspace;
	ab->chi_c         = realloc(ab->chi_c, 4 * Nspace * sizeof(double));
	ab->chip_c        = realloc(ab->chip_c, 3 * Nspace * sizeof(double));
	full_K(K_ELEMENTS, kscale, K);
	set_source(slab, s);
	for (int n = 0; n < Nspace; n++) {
		ab->chi_c[n]               = 1.0;
		ab->chi_c[Nspace + n]      = K[0][1];
		ab->chi_c[2 * Nspace + n]  = K[0][2];
		ab->chi_c[3 * Nspace + n]  = K[0][3];
		ab->chip_c[n]              = K[2][3]; /* rho_Q */
		ab->chip_c[Nspace + n]     = K[3][1]; /* rho_U */
		ab->chip_c[2 * Nspace + n] = K[1][2]; /* rho_V */
		for (int i = 0; i < 4; i++) Sv[i][n] = K[i][0] * slab->S[n];
	}
}

/* --- Largest error of any Stokes component relative to I, over the
	   layers with tau <= 10 (deeper, the boundary condition Q = U = V
	   = 0 at the bottom differs from the semi-infinite solution) and
	   all columns; and of the emergent vector --     -------------- */

static void stokes_errors(Slab *slab, double **I, const double s[NPOLY], int mu,
						  bool_t to_obs, double *interior, double *emergent)
{
	Mat K;

	full_K(K_ELEMENTS, 1.0, K);
	for (int k = (to_obs ? 0 : 1); k < slab->Nz && slab->tau[k] <= 10.0; k++) {
		Vec want;

		I_exact_pol(s, K, slab->tau[k], slab->tau[0], ray_muz[mu], to_obs, want);
		for (int l = 0; l < NX; l++)
			for (int n = 0; n < 4; n++) {
				double err = fabs(I[n][k * NX + l] - want[n]) / fabs(want[0]);
				if (k == 0)
					*emergent = MAX(*emergent, err);
				else
					*interior = MAX(*interior, err);
			}
	}
}

static void stokes_solve(Slab *slab, double **Sv, double **I, const double s[NPOLY],
						 int mu, bool_t to_obs)
{
	double Ib = I_exact(s, slab->tau[slab->Nz - 1], 0.0, ray_muz[mu], TRUE);

	for (int l = 0; l < NX; l++) {
		slab->geo.grid->Itop[0][l]    = 0.0;
		slab->geo.grid->Ibottom[0][l] = Ib;
	}
	CHECK_OK(Piece_Stokes_Bezier3_2D(rh, &slab->geo, 0, mu, to_obs, slab->chi, Sv, I, NULL));
}

/* --- Measured (gcc, x86-64): K' = 0 equal to the unpolarized solver
	   to 4.6e-16 on all meshes; linear S, I+ exact to 2.9e-13 on
	   "layers". On "columns" and "uneven" the upwind points lie on
	   columns, where the Bezier interpolation takes the polarization
	   from the rapidity (B-63), exact only for a constant fraction
	   (Q / I of the linear solution changes with depth): 1.15e-4 and
	   1.06e-4 (component by component, before B-63: 1.1e-13;
	   before the fix of B-26 the emergent vector was
	   computed with the source vector of a point in the layer below:
	   error 1.8e-9, and 38% at K' = 0 in the bottom layer of I-);
	   cubic S on "layers": order 2.80, emergent 3.3e-5 at Nz = 161,
	   as unpolarized (N-24; with the secant upwind slope order 1.96,
	   emergent 5.8e-4) --                            -------------- */

static void check_stokes(bool_t verbose)
{
	const enum S_interpol lc_saved   = rh->options->input.S_interpolation_longchar;
	const double          lin[NPOLY] = {1.0, 2.0, 0.0, 0.0}, cub[NPOLY] = {1.0, 1.0, 0.5, 0.1};

	rh->model->spectrum.as                            = calloc(1, sizeof(ActiveSet));
	rh->solver->opacity.buf                           = calloc(1, sizeof(ActiveBuffers));
	rh->solver->opacity.Nbuf                          = 1;
	rh->solver->background.backgrflags                = calloc(1, sizeof(flags));
	rh->solver->background.backgrflags[0].ispolarized = TRUE;
	rh->options->input.magneto_optical                = TRUE;

	for (int r = 0; r < NREFINE; r++)
		for (int m = 0; m < NMESH; m++) {
			stokes_S[r][m] = matrix_double(rh, 4, NX * slabs[r][m]->Nz);
			stokes_I[r][m] = matrix_double(rh, 4, NX * slabs[r][m]->Nz);
		}

	for (int mesh = 0; mesh < NMESH; mesh++) {
		const char *mn   = mesh_name[mesh];
		Slab       *slab = slabs[1][mesh];
		double    **Sv = stokes_S[1][mesh], **I = stokes_I[1][mesh];
		/* --- Both long-characteristic schemes (N-41): the K' = 0
			   comparison is with the unpolarized solver using the same
			   scheme --                                    -------------- */

		for (int lc = 0; lc < 2; lc++) {
			const char *lcname = lc ? "BEZIER3" : "LINEAR";

			rh->options->input.S_interpolation_longchar = lc ? S_BEZIER3 : S_LINEAR;
			double unpol = 0.0, quv = 0.0, lin_err = 0.0, lin_em = 0.0;

			/* --- K' = 0: the unpolarized solution, Q = U = V = 0 -- --- */

			stokes_set(slab, Sv, cub, 0.0);
			for (int mu = 0; mu < NRAYS; mu++)
				for (int to_obs = 0; to_obs <= 1; to_obs++) {
					stokes_solve(slab, Sv, I, cub, mu, to_obs);
					solve(Piecewise_Bezier3_2D, slab, cub, mu, to_obs, NULL);
					for (int n = 0; n < NX * slab->Nz; n++) {
						unpol = MAX(unpol, fabs(I[0][n] - slab->I[n]) / fabs(slab->I[n]));
						for (int i = 1; i < 4; i++) quv = MAX(quv, fabs(I[i][n]));
					}
				}

			/* --- Linear S: I+ exact --                     -------------- */

			stokes_set(slab, Sv, lin, 1.0);
			for (int mu = 0; mu < NRAYS; mu++) {
				stokes_solve(slab, Sv, I, lin, mu, TRUE);
				stokes_errors(slab, I, lin, mu, TRUE, &lin_err, &lin_em);
			}
			if (verbose)
				printf("STOKES   %-8s LC %-7s K' = 0 vs unpolarized %.2e (QUV %.1e); linear S up "
					   "%.2e, emergent %.2e\n",
					   mn, lcname, unpol, quv, lin_err, lin_em);
			CHECK(unpol <= 1.0e-13 && quv == 0.0,
				  "STOKES, %s, LC %s: K' = 0 differs from unpolarized by %.3g (QUV %.3g)", mn, lcname,
				  unpol, quv);
			CHECK(MAX(lin_err, lin_em) <= ((mesh == 0) ? 1.0e-12 : 2.0e-4),
				  "STOKES, %s, LC %s: linear S, I+ error %.3g", mn, lcname, MAX(lin_err, lin_em));
		}
	}

	rh->options->input.S_interpolation_longchar = lc_saved;

	/* --- Cubic S on "layers": emergent Stokes vector converges -- */

	double em[NREFINE], order = HUGE_VAL;
	for (int r = 0; r < NREFINE; r++) {
		double interior = 0.0;
		em[r]           = 0.0;
		stokes_set(slabs[r][0], stokes_S[r][0], cub, 1.0);
		for (int mu = 0; mu < NRAYS; mu++) {
			stokes_solve(slabs[r][0], stokes_S[r][0], stokes_I[r][0], cub, mu, TRUE);
			stokes_errors(slabs[r][0], stokes_I[r][0], cub, mu, TRUE, &interior, &em[r]);
		}
		if (verbose)
			printf("  STOKES   layers   Nz %4d  emergent %.3e  interior %.3e\n",
				   slabs[r][0]->Nz, em[r], interior);
		if (r > 0) order = MIN(order, log2(em[r - 1] / em[r]));
	}
	if (verbose) printf("STOKES   layers   order emergent %.2f\n", order);
	CHECK(order >= 2.6, "STOKES, layers: order %.2f < 2.6", order);
	CHECK(em[2] <= 7.0e-5, "STOKES, layers: emergent error %.3g > 7e-5", em[2]);
}

/* --- Interp_2D on a stencil over four points with uneven spacing,
	   with both, one or neither neighbour of the interval -- -------- */

static double interp_at(const double v[4], const double h[3], double t,
						bool_t left, bool_t right)
{
	Stencil st = {0};

	st.order[UPWIND]    = SC_BEZIER;
	st.fraction[UPWIND] = t;
	for (int n = 0; n < 4; n++) st.index[UPWIND][n] = n;
	double hs[3] = {left ? h[0] : 0.0, h[1], right ? h[2] : 0.0};

	if (!left) st.index[UPWIND][0] = -1;
	if (!right) st.index[UPWIND][3] = -1;
	setStencilWeights(&st, UPWIND, hs);
	return Interp_2D(v, &st, UPWIND);
}

static void check_interp(bool_t verbose)
{
	const double h[3] = {0.7, 1.0, 1.6}, x[4] = {0.0, 0.7, 1.7, 3.3};
	double       lin[4], quad[4], err_lin = 0.0, err_quad = 0.0;

	/* --- Exact for linear data with any neighbours, and for this
		   quadratic (monotonic and gentle enough that the Steffen
		   limiter does not act) with at least one -- -------------- */

	for (int n = 0; n < 4; n++) {
		lin[n]  = 2.0 - 3.0 * x[n];
		quad[n] = x[n] * (x[n] + 3.0);
	}
	for (int m = 0; m < 4; m++)
		for (int i = 0; i <= 20; i++) {
			double t = i / 20.0, xi = x[1] + t * h[1];
			bool_t left = m & 1, right = m & 2;

			err_lin = MAX(err_lin, fabs(interp_at(lin, h, t, left, right) -
										(2.0 - 3.0 * xi)));
			if (left || right)
				err_quad = MAX(err_quad, fabs(interp_at(quad, h, t, left, right) -
											  xi * (xi + 3.0)));
		}
	if (verbose)
		printf("INTERP   linear data %.1e, quadratic %.1e\n", err_lin, err_quad);
	CHECK(err_lin <= 1.0e-14, "Interp_2D: linear data, error %.3g", err_lin);
	CHECK(err_quad <= 1.0e-13, "Interp_2D: quadratic data, error %.3g", err_quad);

	/* --- Bounded by the two values and continuous: sweep the value
		   of one neighbour across the others, where the quadratic
		   interpolation with its switch to linear jumped -- --------- */

	const double base[3][4] = {{0.0, 1.0, 1.2, 0.0}, {2.0, 1.0, 1.2, 3.0}, {1.0, 0.0, 1.0, 0.0}};
	double       out = 0.0, jump = 0.0;
	const int    Nsweep = 4000;

	for (int b = 0; b < 3; b++)
		for (int side = 0; side <= 3; side += 3)
			for (int i = 1; i <= 20; i++) {
				double t = i / 21.0, v[4], prev = 0.0;

				for (int j = 0; j <= Nsweep; j++) {
					memcpy(v, base[b], sizeof(v));
					v[side]  = -3.0 + 6.0 * j / Nsweep;
					double y = interp_at(v, h, t, TRUE, TRUE);

					out = MAX(out, MAX(MIN(v[1], v[2]) - y, y - MAX(v[1], v[2])));
					if (j > 0) jump = MAX(jump, fabs(y - prev) / (6.0 / Nsweep));
					prev = y;
				}
			}
	if (verbose)
		printf("INTERP   outside [y0, y1] by %.1e; largest dI/dv %.2f\n", out, jump);
	CHECK(out <= 0.0, "Interp_2D: outside the range of the end values by %.3g", out);
	CHECK(jump <= 1.0, "Interp_2D: dI/dv of a neighbour %.3g, not continuous", jump);
}

/* --- INTERPOLATE_2D = LINEAR_2D: linear S still exact upward;
	   on "columns" (Nz = 161) the Bezier3 solver's emergent error for
	   cubic S grows from 1.0e-4 to 4.1e-3 -- ------------------------ */

static void check_linear_interp(bool_t verbose)
{
	const double lin[NPOLY] = {1.0, 2.0, 0.0, 0.0}, cub[NPOLY] = {1.0, 1.0, 0.5, 0.1};

	rh->options->input.interpolate_2D = LINEAR_2D;
	Slab  *slab                       = slab_new(161, mesh_dx[1], FALSE);
	Errors up                         = ray_errors(Piecewise_Bezier3_2D, slab, lin, TRUE),
		   cubic                      = ray_errors(Piecewise_Bezier3_2D, slab, cub, TRUE);
	rh->options->input.interpolate_2D = BEZIER_2D;

	if (verbose)
		printf("LINEAR_2D columns Nz 161: linear S up %.2e; cubic S emergent %.2e\n",
			   MAX(up.interior, up.ends), cubic.emergent);
	CHECK(MAX(up.interior, up.ends) <= 1.0e-12, "LINEAR_2D: linear S, I+ error %.3g",
		  MAX(up.interior, up.ends));
	CHECK(cubic.emergent >= 2.0e-3 && cubic.emergent <= 8.0e-3,
		  "LINEAR_2D: emergent error %.3g not in [2e-3, 8e-3]", cubic.emergent);
	slab_free(slab);
}

/* --- The stencils of fillMesh_2D on a periodic mesh with uneven
	   spacing in x and z, rays of either sign of mux and both shallow
	   and steep (long characteristics): every short- and long-
	   characteristic stencil reproduces a field linear in x and z at
	   its crossing point, and, where all four points are present, x^2
	   (horizontal crossings) or z^2 (vertical ones). Stencils that wrap
	   around the periodic boundary are skipped: their coordinates are
	   not monotonic. Measured (gcc, x86-64): 13336 short-
	   characteristic stencils, linear 1.1e-13; 7184 with four points,
	   quadratic 6.8e-13 (values up to 2.5e3); 574 long-characteristic
	   ones, linear 5.7e-14 --                    -------------- */

static void check_stencils(bool_t verbose)
{
	enum { Nx    = 40,
		   Nz    = 30,
		   Nrays = 6 };
	const double mux[Nrays] = {0.6, -0.6, 0.95, -0.95, 0.2, -0.2},
				 muz[Nrays] = {0.5, 0.5, 0.15, 0.15, 0.9, 0.9};
	Geometry geo            = {0};
	Rays     rays           = {0};
	Grid     grid           = {0};
	double   X[Nx * Nz], Z[Nx * Nz], L[Nx * Nz], Qx[Nx * Nz], Qz[Nx * Nz];
	double   err_lin = 0.0, err_quad = 0.0, err_long = 0.0;
	int      n_lin = 0, n_quad = 0, n_long = 0;

	geo.rays            = &rays;
	geo.grid            = &grid;
	geo.grid->hboundary = PERIODIC;
	geo.grid->Nx        = Nx;
	geo.grid->Nz        = Nz;
	geo.rays->Nrays     = Nrays;
	geo.grid->x         = malloc(Nx * sizeof(double));
	geo.grid->dx        = malloc(Nx * sizeof(double));
	geo.grid->z         = malloc(Nz * sizeof(double));
	geo.grid->dz        = malloc(Nz * sizeof(double));
	geo.rays->mux       = malloc(Nrays * sizeof(double));
	geo.rays->muy       = malloc(Nrays * sizeof(double));
	geo.rays->muz       = malloc(Nrays * sizeof(double));
	geo.rays->wmu       = malloc(Nrays * sizeof(double));
	for (int l = 0; l < Nx; l++) {
		geo.grid->dx[l] = (l % 3 == 0) ? 0.7 : ((l % 3 == 1) ? 1.0 : 1.3);
		geo.grid->x[l]  = (l == 0) ? 10.0 : geo.grid->x[l - 1] + geo.grid->dx[l - 1];
	}
	for (int k = 0; k < Nz; k++)
		geo.grid->z[k] = (k == 0) ? -10.0 : geo.grid->z[k - 1] - ((k % 2) ? 0.4 : 0.9);
	for (int k = 0; k < Nz - 1; k++) geo.grid->dz[k] = geo.grid->z[k] - geo.grid->z[k + 1];
	geo.grid->dz[Nz - 1] = 0.0;
	for (int mu = 0; mu < Nrays; mu++) {
		geo.rays->mux[mu] = mux[mu];
		geo.rays->muz[mu] = muz[mu];
		geo.rays->muy[mu] = sqrt(MAX(0.0, 1.0 - SQ(mux[mu]) - SQ(muz[mu])));
		geo.rays->wmu[mu] = 1.0 / Nrays;
	}
	CHECK_OK(fillMesh_2D(rh, &geo));

	for (int k = 0; k < Nz; k++)
		for (int l = 0; l < Nx; l++) {
			int n = k * Nx + l;
			X[n]  = geo.grid->x[l];
			Z[n]  = geo.grid->z[k];
			L[n]  = 3.0 + 2.0 * X[n] - 5.0 * Z[n];
			Qx[n] = SQ(X[n]);
			Qz[n] = SQ(Z[n]);
		}

	/* --- Short characteristics: UPWIND below the top layer, DOWNWIND
		   above the bottom one --                       -------------- */

	for (int mu = 0; mu < Nrays; mu++)
		for (int d = UPWIND; d <= DOWNWIND; d++)
			for (int n = 0; n < Nx * Nz; n++) {
				const Stencil *st   = &geo.stencil[mu][n];
				const int     *ix   = st->index[d];
				const double   t    = st->fraction[d];
				bool_t         wrap = FALSE;

				if ((d == UPWIND && n < Nx) || (d == DOWNWIND && n >= (Nz - 1) * Nx))
					continue;
				for (int m = 0; m < 3; m++)
					if (ix[m] >= 0 && ix[m + 1] >= 0 && fabs(X[ix[m + 1]] - X[ix[m]]) > 2.0)
						wrap = TRUE;
				if (wrap) continue;

				double xc = (1.0 - t) * X[ix[1]] + t * X[ix[2]],
					   zc = (1.0 - t) * Z[ix[1]] + t * Z[ix[2]];

				err_lin = MAX(err_lin, fabs(Interp_2D(L, st, d) - (3.0 + 2.0 * xc - 5.0 * zc)));
				n_lin++;
				if (ix[0] >= 0 && ix[3] >= 0) {
					double q = (st->intersect[d] == HORIZONTAL)
								   ? fabs(Interp_2D(Qx, st, d) - SQ(xc))
								   : fabs(Interp_2D(Qz, st, d) - SQ(zc));
					err_quad = MAX(err_quad, q);
					n_quad++;
				}
			}

	/* --- Long characteristics: DOWN sweep below the top layer, UP
		   sweep above the bottom one --                 -------------- */

	for (int mu = 0; mu < Nrays; mu++)
		for (int sweep = DOWN; sweep <= UP; sweep++)
			for (int k = (sweep == DOWN) ? 1 : 0; k < ((sweep == DOWN) ? Nz : Nz - 1); k++) {
				const LongChar *lc = &geo.longchar[mu][sweep * Nz + k];

				for (int j = 0; j < lc->Nlc; j++) {
					const Stencil *st = &lc->stencil[j];
					const int     *ix = st->index[UPWIND];
					const double   t  = st->fraction[UPWIND];

					if (fabs(X[ix[2]] - X[ix[1]]) > 2.0) continue;
					double xc = (1.0 - t) * X[ix[1]] + t * X[ix[2]],
						   zc = (1.0 - t) * Z[ix[1]] + t * Z[ix[2]];

					err_long = MAX(err_long, fabs(Interp_2D(L, st, UPWIND) -
												  (3.0 + 2.0 * xc - 5.0 * zc)));
					n_long++;
				}
			}

	if (verbose)
		printf("STENCILS short: %d linear %.1e, %d quadratic %.1e; long: %d linear %.1e\n",
			   n_lin, err_lin, n_quad, err_quad, n_long, err_long);
	CHECK(n_lin > 10000 && n_quad > 5000 && n_long > 100,
		  "stencils: too few checked (%d short, %d quadratic, %d long)", n_lin, n_quad,
		  n_long);
	CHECK(err_lin <= 1.0e-12, "stencils: linear field, error %.3g", err_lin);
	CHECK(err_quad <= 2.0e-12, "stencils: quadratic field, error %.3g", err_quad);
	CHECK(err_long <= 1.0e-12, "long characteristics: linear field, error %.3g", err_long);
	mesh_free(&geo);
}

/* --- The Stokes cone (B-63): opacity and polarization that change
	   strongly from column to column, every grid value physical. Per
	   column chi_I = CONE_I and chi_Q = CONE_Q (|eta'| <= 0.996, no
	   magneto-optical terms), and the source vector (CONE_I, CONE_Q,
	   0, 0) / 30: between the second and third column I rises 30
	   times while Q / I stays 0.96, and Q has an extremum at the third
	   column where I has none, so the Steffen-limited Bezier
	   interpolation of each component on its own puts I on its low
	   path and Q on its high one (|eta'| 3.46 halfway). Every Stokes
	   vector of the solution must stay in the cone, I >= |(Q, U,
	   V)|. With that interpolation (before B-63) I went negative here
	   (-0.060 on "columns", -3.9 on "uneven") --      -------------- */

static const double CONE_I[NX] = {27.0, 1.0, 30.0, 200.0, 200.0, 27.0},
					CONE_Q[NX] = {-26.9, 0.96, 28.8, 20.0, 20.0, -26.9};

static void check_cone(bool_t verbose)
{
	ActiveBuffers *ab = &rh->solver->opacity.buf[0];

	for (int mesh = 0; mesh < NMESH; mesh++) {
		Slab    *slab   = slabs[1][mesh];
		int      Nspace = NX * slab->Nz;
		double **Sv = stokes_S[1][mesh], **I = stokes_I[1][mesh], worst = 0.0, Imin = HUGE_VAL;
		double  *chi = malloc(Nspace * sizeof(double));

		rh->atmos->Nspace = Nspace;
		ab->chi_c         = realloc(ab->chi_c, 4 * Nspace * sizeof(double));
		ab->chip_c        = realloc(ab->chip_c, 3 * Nspace * sizeof(double));
		for (int n = 0; n < Nspace; n++) {
			int l = n % NX;

			chi[n]                    = CONE_I[l];
			ab->chi_c[n]              = CONE_I[l];
			ab->chi_c[Nspace + n]     = CONE_Q[l];
			ab->chi_c[2 * Nspace + n] = 0.0;
			ab->chi_c[3 * Nspace + n] = 0.0;
			for (int i = 0; i < 3; i++) ab->chip_c[i * Nspace + n] = 0.0;
			Sv[0][n] = CONE_I[l] / 30.0;
			Sv[1][n] = CONE_Q[l] / 30.0;
			Sv[2][n] = Sv[3][n] = 0.0;
		}
		for (int mu = 0; mu < NRAYS; mu++)
			for (int to_obs = 0; to_obs <= 1; to_obs++) {
				for (int l = 0; l < NX; l++) {
					slab->geo.grid->Itop[0][l]    = 0.0;
					slab->geo.grid->Ibottom[0][l] = 1.0;
				}
				CHECK_OK(Piece_Stokes_Bezier3_2D(rh, &slab->geo, 0, mu, to_obs, chi, Sv, I, NULL));
				for (int n = 0; n < Nspace; n++) {
					double p = sqrt(SQ(I[1][n]) + SQ(I[2][n]) + SQ(I[3][n]));

					Imin  = MIN(Imin, I[0][n]);
					worst = MAX(worst, (I[0][n] > 0.0) ? p / I[0][n] : (p > 0.0 ? HUGE_VAL : 0.0));
				}
			}
		free(chi);
		if (verbose)
			printf("CONE     %-8s min I %.3e, max |pol| / I %.6f\n", mesh_name[mesh], Imin, worst);
		CHECK(Imin >= 0.0 && worst <= CONE_BOUND, "cone, %s: min I %.3g, max |pol| / I %.6g",
			  mesh_name[mesh], Imin, worst);
	}
}

int main(int argc, char *argv[])
{
	bool_t verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);

	/* --- fillMesh_2D reports the number of long characteristics -- */

	rh->commandline.logfile           = stdout;
	rh->commandline.quiet             = !verbose;
	rh->options->input.interpolate_2D = BEZIER_2D;

	for (int r = 0; r < NREFINE; r++)
		for (int m = 0; m < NMESH; m++)
			slabs[r][m] = slab_new(40 * (1 << r) + 1, mesh_dx[m], mesh_uneven[m]);

	for (int n = 0; n < N_METHODS; n++) check_method(&methods[n], verbose);
	check_psi_linear(1.0e-14, verbose); /* layers: 2.2e-16 */
	check_psi_bound(verbose);
	check_interp(verbose);
	check_stencils(verbose);
	check_linear_interp(verbose);
	check_stokes(verbose);
	check_cone(verbose);

	free(rh->solver->opacity.buf[0].chi_c);
	free(rh->solver->opacity.buf[0].chip_c);
	free(rh->solver->opacity.buf);
	rh->solver->opacity.buf  = NULL;
	rh->solver->opacity.Nbuf = 0;

	return check_summary("test_formal_2d");
}
