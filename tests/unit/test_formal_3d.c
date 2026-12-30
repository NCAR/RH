/* ------- file: -------------------------- test_formal_3d.c --------

	   3-D formal solvers (ShortChar: linear and cubic Bezier short
	   characteristics, bilinear and bicubic horizontal interpolation)
	   on a horizontally uniform, periodic slab, where every column must
	   reproduce the 1-D analytic intensities along the ray's vertical
	   direction cosine muz (slab_exact.h).

	   As in test_formal_2d.c, two meshes: "layers" (columns so wide
	   that every upwind point lies on the layer above or below) and
	   "columns" (narrow columns: deep layers are crossed at vertical
	   planes, with long characteristics back to the next layer).

	   Checks: all columns agree; I+ is exact for linear S; convergence
	   order on a cubic S; Psi of the Bezier3 solver never above the
	   weight of S in I (B-66). -v prints the measured errors.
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
	   solution is in it too: 0.99675 (linear) and 0.99630 (bicubic) on
	   "columns" (1.33 and 1.49 before N-47) --        -------------- */

#define CONE_BOUND (1.0 + 1.0e-12)
#include "stokes_exact.h"
#include "state.h"

/* --- Rays (mux, muy, muz) in different octants and a vertical one - */

#define NRAYS 5
static const double ray_mu[NRAYS][3] = {{0.6, 0.3, 0.7416198487095663},
										{-0.5, 0.5, 0.7071067811865476},
										{0.7, -0.6, 0.3872983346207417},
										{-0.2, -0.3, 0.9327379053088815},
										{0.0, 0.0, 1.0}};

#define NX 4
#define NY 4

/* --- A periodic slab of Nz layers, logarithmic in optical depth
	   from 1e-4 to 1e2, unit opacity (height = -tau), columns DX
	   apart in x and y. Meshes stay allocated (and reachable) to the
	   end --                                          -------------- */

typedef struct {
	Geometry geo;
	Rays     rays;
	Grid     grid;
	int      Nz;
	double  *tau, *chi, *S, *I;
} Slab;

static Slab *slab_new(int Nz, double DX)
{
	Slab     *slab   = calloc(1, sizeof(Slab));
	Geometry *geo    = &slab->geo;
	int       Nplane = NX * NY, Nspace = Nplane * Nz;

	geo->rays = &slab->rays;
	geo->grid = &slab->grid;
	slab->Nz  = Nz;
	slab->tau = malloc(Nz * sizeof(double));
	slab->chi = malloc(Nspace * sizeof(double));
	slab->S   = malloc(Nspace * sizeof(double));
	slab->I   = malloc(Nspace * sizeof(double));

	geo->grid->x_boundary = geo->grid->y_boundary = PERIODIC;
	geo->grid->z_boundary_value[TOP]              = ZERO;
	geo->grid->z_boundary_value[BOTTOM]           = IRRADIATED;
	geo->grid->Nx                                 = NX;
	geo->grid->Ny                                 = NY;
	geo->grid->Nz                                 = Nz;
	geo->grid->Nplane                             = Nplane;
	geo->rays->Nrays                              = NRAYS;
	geo->grid->dx = geo->grid->dy = DX;

	geo->grid->z = malloc(Nz * sizeof(double));
	for (int k = 0; k < Nz; k++) {
		slab->tau[k]    = 1.0e-4 * pow(1.0e6, (double) k / (Nz - 1));
		geo->grid->z[k] = -slab->tau[k];
	}
	for (int n = 0; n < Nspace; n++) slab->chi[n] = 1.0;

	geo->rays->mux = malloc(NRAYS * sizeof(double));
	geo->rays->muy = malloc(NRAYS * sizeof(double));
	geo->rays->muz = malloc(NRAYS * sizeof(double));
	geo->rays->wmu = malloc(NRAYS * sizeof(double));
	for (int mu = 0; mu < NRAYS; mu++) {
		geo->rays->mux[mu] = ray_mu[mu][0];
		geo->rays->muy[mu] = ray_mu[mu][1];
		geo->rays->muz[mu] = ray_mu[mu][2];
		geo->rays->wmu[mu] = 1.0 / NRAYS;
	}
	geo->grid->Itop    = matrix_double(rh, 1, Nplane);
	geo->grid->Ibottom = matrix_double(rh, 1, Nplane);

	CHECK_OK(fillMesh_3D(rh, geo));
	return slab;
}

static void set_source(Slab *slab, const double s[NPOLY])
{
	int Nplane = NX * NY;

	for (int k = 0; k < slab->Nz; k++) {
		double t = slab->tau[k];
		for (int n = 0; n < Nplane; n++)
			slab->S[k * Nplane + n] = s[0] + t * (s[1] + t * (s[2] + t * s[3]));
	}
}

/* --- Errors relative to the exact solution: emergent I+ (top
	   layer), the interior, the two layers nearest either end, and
	   the largest difference between columns --      -------------- */

typedef struct {
	double emergent, interior, ends, columns;
} Errors;

static Errors ray_errors(Slab *slab, const double s[NPOLY], bool_t only_to_obs)
{
	int    Nz = slab->Nz, Nplane = NX * NY;
	Errors e = {0.0, 0.0, 0.0, 0.0};

	set_source(slab, s);
	for (int mu = 0; mu < NRAYS; mu++)
		for (int to_obs = only_to_obs ? 1 : 0; to_obs <= 1; to_obs++) {
			double muz = ray_mu[mu][2],
				   Ib  = I_exact(s, slab->tau[Nz - 1], 0.0, muz, TRUE);

			for (int n = 0; n < Nplane; n++) {
				slab->geo.grid->Itop[0][n]    = 0.0;
				slab->geo.grid->Ibottom[0][n] = Ib;
			}
			ShortChar(rh, &slab->geo, 0, mu, to_obs, slab->chi, slab->S, slab->I,
					  NULL);

			for (int k = 0; k < Nz; k++) {
				double want = I_exact(s, slab->tau[k], slab->tau[0], muz, to_obs);

				for (int n = 0; n < Nplane; n++) {
					double got = slab->I[k * Nplane + n],
						   ref = slab->I[k * Nplane],
						   err = fabs(got - want) / MAX(fabs(want), 1.0e-300);

					if (k <= 1 || k >= Nz - 2)
						e.ends = MAX(e.ends, err);
					else
						e.interior = MAX(e.interior, err);
					if (to_obs && k == 0) e.emergent = MAX(e.emergent, err);
					e.columns = MAX(e.columns, fabs(got - ref) / MAX(fabs(ref), 1.0e-300));
				}
			}
		}
	return e;
}

/* --- Meshes [i][r][m]: horizontal interpolation i (the stencils are
	   built for it by fillMesh_3D), refinement r (Nz = 41 ... 321, 7 to 53
	   points per decade), m = 0 "layers" (DX = 1e8), 1 "columns"
	   (DX = 0.05) --                                  -------------- */

enum { NINTERP = 2,
	   NREFINE = 4,
	   NMESH   = 2 };

static Slab        *slabs[NINTERP][NREFINE][NMESH];
static const char  *mesh_name[NMESH] = {"layers", "columns"};
static const double mesh_dx[NMESH]   = {1.0e8, 0.05};

/* --- Bounds, about twice the measured values (gcc, x86-64), per
	   solver, horizontal interpolation and mesh --    -------------- */

typedef struct {
	const char     *name;
	enum S_interpol S_interpolation;
	enum order_3D   interpolate_3D;
	double          exact_up[NMESH], exact_down[NMESH], order_emergent[NMESH];
	double          err_emergent[NMESH], err_interior[NMESH], columns;
} Method;

/* --- Measured (gcc, x86-64), "layers" / "columns", Nz = 161:
	   linear S, upward 1.7e-15 / 2.0e-15 (LINEAR), 1.2e-13 / 1.0e-13
	   (BEZIER3); both directions exact on "layers", 1.5e-3 on
	   "columns" (I- is not linear in height). On "layers" the same as
	   2-D and, for LINEAR, 1-D (BEZIER3: order 2.82, emergent 2.5e-5,
	   interior 1.2e-4 with the quadratic Bezier upwind slope of N-24;
	   order 1.99, emergent 4.8e-4 with the secant). On
	   "columns" the vertical interpolation between two layers and the
	   long characteristics limit the order to ~1.5 at these
	   resolutions: emergent 3.8e-3 to 3.9e-3, interior 9.5e-3 to
	   9.8e-3; columns of the uniform slab agree to 3.0e-2 at Nz = 41,
	   5.6e-3 at 161. G2 (S_BEZIER2_PATH, N-92): linear S up 2.3e-14 /
	   1.1e-14, the cubic S as BEZIER3 to the digits printed (chi is
	   constant: the same curve, test_formal_2d.c); the bounds of
	   BEZIER3 -- --------------------------------------------------- */

/* clang-format off */
static const Method methods[] = {
	{"LINEAR/bilinear", S_LINEAR, LINEAR_3D,
	 {1e-14, 1e-14}, {1e-14, 3.1e-3}, {1.7, 1.2}, {2e-3, 8e-3}, {7e-3, 2e-2}, 6.1e-2},
	{"LINEAR/bicubic", S_LINEAR, BICUBIC_3D,
	 {1e-14, 1e-14}, {1e-14, 3.1e-3}, {1.7, 1.2}, {2e-3, 8e-3}, {7e-3, 2e-2}, 6.1e-2},
	{"BEZIER3/bilinear", S_BEZIER3, LINEAR_3D,
	 {1e-12, 1e-12}, {1e-12, 3.1e-3}, {2.6, 1.2}, {5e-5, 8e-3}, {2.5e-4, 2e-2}, 6.1e-2},
	{"BEZIER3/bicubic", S_BEZIER3, BICUBIC_3D,
	 {1e-12, 1e-12}, {1e-12, 3.1e-3}, {2.6, 1.2}, {5e-5, 8e-3}, {2.5e-4, 2e-2}, 6.1e-2},
	{"G2/bilinear", S_BEZIER2_PATH, LINEAR_3D,
	 {1e-12, 1e-12}, {1e-12, 3.1e-3}, {2.6, 1.2}, {5e-5, 8e-3}, {2.5e-4, 2e-2}, 6.1e-2},
	{"G2/bicubic", S_BEZIER2_PATH, BICUBIC_3D,
	 {1e-12, 1e-12}, {1e-12, 3.1e-3}, {2.6, 1.2}, {5e-5, 8e-3}, {2.5e-4, 2e-2}, 6.1e-2}};
/* clang-format on */

#define N_METHODS (int) (sizeof(methods) / sizeof(methods[0]))

static void check_method(const Method *m, bool_t verbose)
{
	const double lin[NPOLY] = {1.0, 2.0, 0.0, 0.0}, cub[NPOLY] = {1.0, 1.0, 0.5, 0.1};

	rh->options->input.S_interpolation = m->S_interpolation;
	rh->options->input.interpolate_3D  = m->interpolate_3D;

	for (int mesh = 0; mesh < NMESH; mesh++) {
		Slab      **sl = &slabs[m->interpolate_3D][0][0];
		const char *mn = mesh_name[mesh];
		Errors      up = ray_errors(sl[1 * NMESH + mesh], lin, TRUE), e[NREFINE],
			   all     = ray_errors(sl[1 * NMESH + mesh], lin, FALSE);
		double exact = MAX(up.interior, up.ends), down = MAX(all.interior, all.ends),
			   order = HUGE_VAL, columns = 0.0;

		for (int r = 0; r < NREFINE; r++) {
			e[r]    = ray_errors(sl[r * NMESH + mesh], cub, FALSE);
			columns = MAX(columns, e[r].columns);
			if (verbose)
				printf("  %-16s %-8s Nz %4d  emergent %.3e  interior %.3e  ends %.3e  columns %.2e\n",
					   m->name, mn, sl[r * NMESH + mesh]->Nz, e[r].emergent,
					   e[r].interior, e[r].ends, e[r].columns);
			if (r > 0) order = MIN(order, log2(e[r - 1].emergent / e[r].emergent));
		}
		if (verbose)
			printf("%-16s %-8s linear S up %.2e, down %.2e; order emergent %.2f; columns agree to %.2e\n",
				   m->name, mn, exact, down, order, columns);

		CHECK(exact <= m->exact_up[mesh], "%s, %s, linear S, upward: error %.3g > %.3g",
			  m->name, mn, exact, m->exact_up[mesh]);
		CHECK(down <= m->exact_down[mesh], "%s, %s, linear S, both directions: error %.3g > %.3g",
			  m->name, mn, down, m->exact_down[mesh]);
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
}

/* --- Polarized (ShortChar_Stokes, DELO-Bezier), as in
	   test_formal_2d: constant K' = kscale K_ELEMENTS, source vector
	   K (S, 0, 0, 0) --                               -------------- */

static double **stokes_S[NINTERP][NMESH], **stokes_I[NINTERP][NMESH];

static void stokes_set(Slab *slab, double **Sv, const double s[NPOLY], double kscale)
{
	int            Nspace = NX * NY * slab->Nz;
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

static void set_boundary(Slab *slab, const double s[NPOLY], int mu)
{
	double Ib = I_exact(s, slab->tau[slab->Nz - 1], 0.0, ray_mu[mu][2], TRUE);

	for (int n = 0; n < NX * NY; n++) {
		slab->geo.grid->Itop[0][n]    = 0.0;
		slab->geo.grid->Ibottom[0][n] = Ib;
	}
}

/* --- Measured (gcc, x86-64), both interpolations and meshes, Nz =
	   81: K' = 0 equal to the unpolarized Bezier3 solver to 4.6e-16;
	   linear S, I+ (tau <= 10, all columns, any Stokes component
	   relative to I) exact to 1.2e-13 --              -------------- */

static void check_stokes(bool_t verbose)
{
	const enum S_interpol lc_saved   = rh->options->input.S_interpolation_longchar;
	const double          lin[NPOLY] = {1.0, 2.0, 0.0, 0.0}, cub[NPOLY] = {1.0, 1.0, 0.5, 0.1};
	int                   Nplane = NX * NY;

	rh->model->spectrum.as                            = calloc(1, sizeof(ActiveSet));
	rh->solver->opacity.buf                           = calloc(1, sizeof(ActiveBuffers));
	rh->solver->opacity.Nbuf                          = 1;
	rh->solver->background.backgrflags                = calloc(1, sizeof(flags));
	rh->solver->background.backgrflags[0].ispolarized = TRUE;
	rh->options->input.magneto_optical                = TRUE;
	rh->options->input.S_interpolation                = S_BEZIER3;
	rh->options->input.S_interpolation_stokes         = DELO_BEZIER3;

	for (int i = 0; i < NINTERP; i++) {
		rh->options->input.interpolate_3D = (i == 0) ? LINEAR_3D : BICUBIC_3D;
		for (int mesh = 0; mesh < NMESH; mesh++) {
			Slab    *slab   = slabs[i][1][mesh];
			int      Nspace = Nplane * slab->Nz;
			double **Sv = stokes_S[i][mesh] = matrix_double(rh, 4, Nspace),
				   **I = stokes_I[i][mesh] = matrix_double(rh, 4, Nspace);
			/* --- Both long-characteristic schemes (N-41): the K' = 0
				   comparison is with the unpolarized solver using the
				   same scheme --                          -------------- */

			for (int lc = 0; lc < 2; lc++) {
				const char *lcname = lc ? "BEZIER3" : "LINEAR";

				rh->options->input.S_interpolation_longchar = lc ? S_BEZIER3 : S_LINEAR;
				double unpol = 0.0, quv = 0.0, lin_err = 0.0;
				Mat    K;

				/* --- K' = 0: the unpolarized solution --     -------------- */

				stokes_set(slab, Sv, cub, 0.0);
				for (int mu = 0; mu < NRAYS; mu++)
					for (int to_obs = 0; to_obs <= 1; to_obs++) {
						set_boundary(slab, cub, mu);
						CHECK(ShortChar_Stokes(rh, &slab->geo, 0, mu, to_obs, slab->chi, Sv, I, NULL) == RH_OK, "ShortChar_Stokes failed");
						ShortChar(rh, &slab->geo, 0, mu, to_obs, slab->chi, slab->S, slab->I, NULL);
						for (int n = 0; n < Nspace; n++) {
							unpol = MAX(unpol, fabs(I[0][n] - slab->I[n]) / fabs(slab->I[n]));
							for (int j = 1; j < 4; j++) quv = MAX(quv, fabs(I[j][n]));
						}
					}

				/* --- Linear S: I+ exact --                   -------------- */

				stokes_set(slab, Sv, lin, 1.0);
				full_K(K_ELEMENTS, 1.0, K);
				for (int mu = 0; mu < NRAYS; mu++) {
					set_boundary(slab, lin, mu);
					CHECK(ShortChar_Stokes(rh, &slab->geo, 0, mu, TRUE, slab->chi, Sv, I, NULL) == RH_OK, "ShortChar_Stokes failed");
					for (int k = 0; k < slab->Nz && slab->tau[k] <= 10.0; k++) {
						Vec want;
						I_exact_pol(lin, K, slab->tau[k], slab->tau[0], ray_mu[mu][2], TRUE, want);
						for (int n = 0; n < Nplane; n++)
							for (int j = 0; j < 4; j++)
								lin_err = MAX(lin_err, fabs(I[j][k * Nplane + n] - want[j]) / want[0]);
					}
				}
				if (verbose)
					printf("STOKES %-7s %-8s LC %-7s K' = 0 vs unpolarized %.2e (QUV %.1e); linear S up %.2e\n",
						   i ? "bicubic" : "linear", mesh_name[mesh], lcname, unpol, quv, lin_err);
				CHECK(unpol <= 1.0e-13 && quv == 0.0,
					  "STOKES, %s, LC %s: K' = 0 differs from unpolarized by %.3g (QUV %.3g)",
					  mesh_name[mesh], lcname, unpol, quv);
				CHECK(lin_err <= 1.0e-12, "STOKES, %s, LC %s: linear S, I+ error %.3g",
					  mesh_name[mesh], lcname, lin_err);
			}
		}
	}
	rh->options->input.S_interpolation_longchar = lc_saved;
}

/* --- Positions of the long-characteristic points (B-52, B-53): x, y and z
	   interpolated with each stencil of fillMesh_3D from coordinate
	   arrays, against the ray, for both horizontal interpolations. On
	   a 128 x 128 mesh with dx = 1/64 and layers 0.25 to 0.9 apart
	   (uneven, so that the layer gaps above and below a point differ)
	   every oblique ray crosses vertical planes before the next layer
	   (12 to 80 points); the local point is mid-mesh and no
	   characteristic reaches the periodic wrap, where interpolating
	   the coordinates would mean nothing. UPWIND stencils (upwind of
	   the downward sweep) lie along +(mux, muy, muz), DOWNWIND ones
	   (upwind of the upward sweep, B-52) along -(mux, muy, muz); the
	   uneven layers make the gaps above and below the local point,
	   which the two use, differ. The meshes stay
	   reachable to the end, as the slabs do --       -------------- */

static Geometry *pos_mesh[2][NINTERP];

/* --- B-54: rays whose crossings of the x and y planes come close to
	   a cell corner. With ux = 0.6 and uy = 0.502 (and the same in the
	   other octants, with the roles swapped) the 5th y plane (s =
	   9.96 dx) and the 6th x plane (10 dx) lie 0.040 dx apart and the
	   10th y plane (19.92 dx) and the 12th x plane (20 dx) 0.080 dx,
	   less than MIN_FRAC * dx = 0.1 dx: the second of each pair is
	   discarded, and the ds of the neighbouring stencils must still
	   reach from point to point. (The 15th y and 18th x plane, 0.12 dx
	   apart, are both kept.) The test requires that crossings are
	   discarded (exactly 2 per corner ray, the pairs above; others may discard
	   coincident ones), so that a change of mesh or of MIN_FRAC cannot
	   silently remove the coverage. The other rays only pass a corner
	   at the same s (both crossings at once) or not at all --
	   -------------- */

static const double corner_mu[3][3] = {{0.6, 0.502, 0.6228932492811269},
									   {-0.6, 0.502, 0.6228932492811269},
									   {0.502, -0.6, 0.6228932492811269}};

static void check_longchar_positions_rays(bool_t verbose, int set,
										  const double rays[][3], int Nrays);

static void check_longchar_positions(bool_t verbose)
{
	check_longchar_positions_rays(verbose, 0, ray_mu, NRAYS);
	check_longchar_positions_rays(verbose, 1, corner_mu, 3);
}

static void check_longchar_positions_rays(bool_t verbose, int set,
										  const double rays[][3], int Nrays)
{
	const int N = 128, Nz = 17, Nplane = N * N, Nspace = Nplane * Nz, k = 8,
			  l = 64, m = 64;
	const double  dx = 1.0 / 64, dtau = 0.25;
	enum order_3D saved = rh->options->input.interpolate_3D;
	double       *xyz[3];
	int           Noblique = 0;

	for (int mu = 0; mu < Nrays; mu++)
		if (rays[mu][0] != 0.0 || rays[mu][1] != 0.0) Noblique++;
	for (int c = 0; c < 3; c++) xyz[c] = malloc(Nspace * sizeof(double));

	for (int i = 0; i < NINTERP; i++) {
		Geometry   *geo = pos_mesh[set][i] = calloc(1, sizeof(Geometry));
		const char *iname                  = (i == 0) ? "linear" : "bicubic";

		geo->rays                         = calloc(1, sizeof(Rays)); /* kept with the mesh */
		geo->grid                         = calloc(1, sizeof(Grid)); /* kept with the mesh */
		rh->options->input.interpolate_3D = (i == 0) ? LINEAR_3D : BICUBIC_3D;
		geo->grid->x_boundary = geo->grid->y_boundary = PERIODIC;
		geo->grid->Nx = geo->grid->Ny = N;
		geo->grid->Nz                 = Nz;
		geo->grid->Nplane             = Nplane;
		geo->rays->Nrays              = Nrays;
		geo->grid->dx = geo->grid->dy = dx;
		geo->grid->z                  = malloc(Nz * sizeof(double));
		for (int kk = 0; kk < Nz; kk++) geo->grid->z[kk] = -dtau * kk * (1.0 + 0.04 * kk);
		geo->rays->mux = malloc(Nrays * sizeof(double));
		geo->rays->muy = malloc(Nrays * sizeof(double));
		geo->rays->muz = malloc(Nrays * sizeof(double));
		geo->rays->wmu = malloc(Nrays * sizeof(double));
		for (int mu = 0; mu < Nrays; mu++) {
			geo->rays->mux[mu] = rays[mu][0];
			geo->rays->muy[mu] = rays[mu][1];
			geo->rays->muz[mu] = rays[mu][2];
			geo->rays->wmu[mu] = 1.0 / Nrays;
		}
		CHECK_OK(fillMesh_3D(rh, geo));

		for (int kk = 0; kk < Nz; kk++)
			for (int mm = 0; mm < N; mm++)
				for (int ll = 0; ll < N; ll++) {
					int n     = kk * Nplane + mm * N + ll;
					xyz[0][n] = ll * dx;
					xyz[1][n] = mm * dx;
					xyz[2][n] = geo->grid->z[kk];
				}

		for (int wind = 0; wind < 2; wind++) {
			const char *wname = wind ? "DOWNWIND" : "UPWIND";
			double      sgn   = wind ? -1.0 : 1.0;
			int         Nlong = 0;

			for (int mu = 0; mu < Nrays; mu++) {
				Stencil  *st  = wind ? &geo->stencil_dw[mu][k] : &geo->stencil_uw[mu][k];
				Longchar *lc  = st->longchar;
				double    err = 0.0, s = 0.0, x0[3] = {l * dx, m * dx, geo->grid->z[k]};

				if (lc == NULL) continue;
				Nlong++;

				/* --- s: path length from the local point, summed
					   from the last stencil (whose ds reaches the local
					   point) back --                       ---------- */

				for (int n = lc->Nst - 1; n >= 0; n--) {
					s += lc->stencil[n].ds;
					for (int c = 0; c < 3; c++) {
						double got = Interpolate_3D(rh, xyz[c], geo, &lc->stencil[n], l, m) - x0[c];

						err = MAX(err, fabs(got - sgn * rays[mu][c] * s));
					}
				}

				/* --- The ds add up to the path to the layer above
					   (below): the 1-D distance over muz --  ---------- */

				{
					double dz    = wind ? geo->grid->z[k] - geo->grid->z[k + 1] : geo->grid->z[k - 1] - geo->grid->z[k],
						   dpath = dz / rays[mu][2];

					CHECK(fabs(s - dpath) <= 1.0e-12 * dpath,
						  "%s, ray %d (%+.3f, %+.3f), %s long characteristic: ds add up to %.12g, path is %.12g",
						  iname, mu, rays[mu][0], rays[mu][1], wname, s, dpath);
				}

				/* --- Crossings of the vertical planes before the next
					   layer, and the number discarded: Nst counts the
					   start on the layer and the valid crossings --  --- */

				{
					double dz    = wind ? geo->grid->z[k] - geo->grid->z[k + 1] : geo->grid->z[k - 1] - geo->grid->z[k],
						   dpath = dz / rays[mu][2];
					int ncross   = (int) floor(fabs(rays[mu][0]) * dpath / dx) + (int) floor(fabs(rays[mu][1]) * dpath / dx),
						ndisc    = ncross + 1 - lc->Nst;

					if (verbose)
						printf("LONGCHAR %-7s ray %d (%+.3f %+.3f) %-8s: %d crossings, %d discarded\n",
							   iname, mu, rays[mu][0], rays[mu][1], wname, ncross, ndisc);
					CHECK(set ? ndisc == 2 : ndisc >= 0,
						  "%s, ray %d (%+.3f, %+.3f), %s long characteristic: %d of %d crossings discarded",
						  iname, mu, rays[mu][0], rays[mu][1], wname, ndisc, ncross);
				}
				if (verbose)
					printf("LONGCHAR %-7s ray %d (%+.3f %+.3f) %-8s: %2d points, position error %.1e\n",
						   iname, mu, rays[mu][0], rays[mu][1], wname, lc->Nst, err);
				CHECK(err <= 1.0e-12,
					  "%s, ray %d (%+.3f, %+.3f), %s long characteristic: points off by %.3g (dx = %.3g)",
					  iname, mu, rays[mu][0], rays[mu][1], wname, err, dx);
			}

			/* --- Every oblique ray (mux or muy not zero) must have been
				   checked --                                  -------------- */

			CHECK(Nlong == Noblique, "%s: %d of %d oblique rays have a %s long characteristic",
				  iname, Nlong, Noblique, wname);
		}
	}
	for (int c = 0; c < 3; c++) free(xyz[c]);
	rh->options->input.interpolate_3D = saved;
}

/* --- The Stokes cone (B-63), as in test_formal_2d: per column in x
	   chi_I = CONE_I, chi_Q = CONE_Q (|eta'| <= 0.996, no
	   magneto-optical terms), the source vector (CONE_I, CONE_Q, 0,
	   0) / 30, the same in y. Every Stokes vector of the solution must
	   stay in the cone; with the interpolation of each component on
	   its own (before B-63) I went down to -4.7e4 here (bicubic on
	   "columns") --                                   -------------- */

static const double CONE_I[NX] = {27.0, 1.0, 30.0, 200.0}, CONE_Q[NX] = {-26.9, 0.96, 28.8, 20.0};

static void check_cone(bool_t verbose)
{
	ActiveBuffers *ab     = &rh->solver->opacity.buf[0];
	int            Nplane = NX * NY;

	for (int i = 0; i < NINTERP; i++) {
		rh->options->input.interpolate_3D = (i == 0) ? LINEAR_3D : BICUBIC_3D;
		for (int mesh = 0; mesh < NMESH; mesh++) {
			Slab    *slab   = slabs[i][1][mesh];
			int      Nspace = Nplane * slab->Nz;
			double **Sv = stokes_S[i][mesh], **I = stokes_I[i][mesh], worst = 0.0,
				   Imin = HUGE_VAL;
			double *chi = malloc(Nspace * sizeof(double));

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
				for (int j = 0; j < 3; j++) ab->chip_c[j * Nspace + n] = 0.0;
				Sv[0][n] = CONE_I[l] / 30.0;
				Sv[1][n] = CONE_Q[l] / 30.0;
				Sv[2][n] = Sv[3][n] = 0.0;
			}
			for (int mu = 0; mu < NRAYS; mu++)
				for (int to_obs = 0; to_obs <= 1; to_obs++) {
					for (int n = 0; n < Nplane; n++) {
						slab->geo.grid->Itop[0][n]    = 0.0;
						slab->geo.grid->Ibottom[0][n] = 1.0;
					}
					CHECK(ShortChar_Stokes(rh, &slab->geo, 0, mu, to_obs, chi, Sv, I, NULL) == RH_OK, "ShortChar_Stokes failed");
					for (int n = 0; n < Nspace; n++) {
						double p = sqrt(SQ(I[1][n]) + SQ(I[2][n]) + SQ(I[3][n]));

						Imin  = MIN(Imin, I[0][n]);
						worst = MAX(worst, (I[0][n] > 0.0) ? p / I[0][n] : (p > 0.0 ? HUGE_VAL : 0.0));
					}
				}
			free(chi);
			if (verbose)
				printf("CONE     %-7s %-8s min I %.3e, max |pol| / I %.6f\n", i ? "bicubic" : "linear",
					   mesh_name[mesh], Imin, worst);
			CHECK(Imin >= 0.0 && worst <= CONE_BOUND, "cone, %s, %s: min I %.3g, max |pol| / I %.6g",
				  i ? "bicubic" : "linear", mesh_name[mesh], Imin, worst);
		}
	}
}

/* --- Psi of the Bezier3 solver never exceeds the weight of S at the
	   point in I there: I - Psi S >= 0 on every ray (B-66), for both
	   horizontal interpolations and meshes, with zero incident
	   radiation: a source function rising steeply outward, one hot top
	   layer over optically thick layers, and a random one that varies
	   in x and y too --                               -------------- */

static void check_psi_bound(bool_t verbose)
{
	int Nplane = NX * NY;

	rh->options->input.S_interpolation = S_BEZIER3;
	for (int i = 0; i < NINTERP; i++) {
		rh->options->input.interpolate_3D = (i == 0) ? LINEAR_3D : BICUBIC_3D;
		for (int m = 0; m < NMESH; m++) {
			Slab  *slab   = slabs[i][0][m];
			int    Nspace = Nplane * slab->Nz;
			double worst = -1.0, *Psi = malloc(Nspace * sizeof(double));

			rh->atmos->Nspace = Nspace;
			for (int profile = 0; profile < 3; profile++) {
				unsigned int seed  = 24680u + profile;
				double       scale = (profile == 1) ? 1.0e6 : 1.0;

				for (int n = 0; n < Nspace; n++) {
					double x = (double) (n / Nplane) / (slab->Nz - 1);

					switch (profile) {
					case 0:
						slab->S[n] = pow(10.0, 6.0 * (1.0 - x));
						break;
					case 1:
						slab->S[n] = (n < Nplane) ? 1.0e4 : 1.0;
						break;
					default:
						seed       = 1103515245u * seed + 12345u;
						slab->S[n] = pow(10.0, 4.0 * (seed >> 8) / 16777216.0);
					}
					slab->chi[n] *= scale;
				}
				for (int mu = 0; mu < NRAYS; mu++)
					for (int to_obs = 0; to_obs <= 1; to_obs++) {
						for (int n = 0; n < Nplane; n++)
							slab->geo.grid->Itop[0][n] = slab->geo.grid->Ibottom[0][n] = 0.0;
						ShortChar(rh, &slab->geo, 0, mu, to_obs, slab->chi, slab->S,
								  slab->I, Psi);
						for (int n = 0; n < Nspace; n++) {
							if (slab->I[n] <= 0.0) continue;
							worst = MAX(worst, (Psi[n] * slab->S[n] - slab->I[n]) /
												   slab->I[n]);
						}
					}
				for (int n = 0; n < Nspace; n++) slab->chi[n] /= scale;
			}
			free(Psi);
			if (verbose)
				printf("BEZIER3  Psi S - I, %-7s %-8s: max %.2e of I\n",
					   i ? "bicubic" : "linear", mesh_name[m], worst);
			CHECK(worst <= 1.0e-12, "BEZIER3, %s, %s: Psi S exceeds I by %.3g of I",
				  i ? "bicubic" : "linear", mesh_name[m], worst);
		}
	}
}

int main(int argc, char *argv[])
{
	bool_t verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);

	rh->commandline.logfile = stdout;
	rh->commandline.quiet   = !verbose;

	for (int i = 0; i < NINTERP; i++) {
		rh->options->input.interpolate_3D = (i == 0) ? LINEAR_3D : BICUBIC_3D;
		for (int r = 0; r < NREFINE; r++)
			for (int m = 0; m < NMESH; m++)
				slabs[i][r][m] = slab_new(40 * (1 << r) + 1, mesh_dx[m]);
	}

	for (int n = 0; n < N_METHODS; n++) check_method(&methods[n], verbose);
	check_stokes(verbose);
	check_cone(verbose);
	check_longchar_positions(verbose);
	check_psi_bound(verbose);

	free(rh->solver->opacity.buf[0].chi_c);
	free(rh->solver->opacity.buf[0].chip_c);
	free(rh->solver->opacity.buf);
	rh->solver->opacity.buf  = NULL;
	rh->solver->opacity.Nbuf = 0;

	return check_summary("test_formal_3d");
}
