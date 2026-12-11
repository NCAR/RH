/* ------- file: -------------------------- test_formal_stokes.c ----

	   Polarized 1-D formal solver (src/geometry/plane1d/bezier_1D.c,
	   Piece_Stokes_Bezier3_1D, DELO-Bezier) on slabs with known
	   solutions.

	   Along a ray with direction cosine mu, in optical depth tau of
	   Stokes I (increasing inward), the transfer equation for the
	   Stokes vector I is

		 mu dI/dtau = K (I - S),   K = 1 + K',

	   with K' the reduced propagation matrix of StokesK() (absorption
	   eta_Q,U,V / chi_I, magneto-optical rho_Q,U,V / chi_I) and S the
	   source vector of Unno-Rachkovsky form, S = (S(tau), 0, 0, 0)
	   (an unpolarized source function, as in LTE). RH is passed the
	   emission vector over chi_I, K S.

	   For constant K and polynomial S(tau) the solution is the matrix
	   form of the scalar one in slab_exact.h, with mu -> mu K^-1:

		 outgoing:  I+(tau) = sum_j (mu K^-1)^j S^(j)(tau),
		 incoming, I-(tau0) = 0 at the top:
				   I-(tau) = P-(tau) - exp(-K (tau - tau0) / mu) P-(tau0),
				   P-(tau) = sum_j (-mu K^-1)^j S^(j)(tau).

	   Checks:
	   -- with K' = 0 the polarized solver must give the unpolarized
		  Bezier3 solution of Piecewise_Bezier3_1D, and Q = U = V = 0;
	   -- I+ exact (to rounding) for linear S and constant K, where the
		  solution is linear in tau (away from the lower boundary,
		  where the solver sets Q = U = V = 0);
	   -- convergence order of I+ and I- for cubic S, against the exact
		  solution;
	   -- convergence order with depth-dependent K, from three grids
		  (no closed form; Richardson);
	   -- the derivative limiter turns with the reference frame (N-25):
		  for random data, cent_deriv_vec and cent_deriv_mat of the
		  rotated input equal the rotated output, and with U and the
		  U-elements of K (eta_U, rho_U) constant they reduce to
		  Steffen's limiter of each element, to rounding.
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
#include "bezier.h"
#include "check.h"
#include "stokes_exact.h"
#include "state.h"

void Piecewise_Bezier3_1D(RHState *rh, int nspect, int mu, bool_t to_obs, double *chi,
						  double *S, double *I, double *Psi);
void Piece_Stokes_Bezier3_1D(RHState *rh, int nspect, int mu, bool_t to_obs, double *chi,
							 double **S, double **I, double *Psi);

#define NMU 3
static double mus[NMU] = {0.1, 0.5, 1.0};

/* --- Slab of Ndep points logarithmic in tau, constant chi = 1
	   (height = -tau). K'(tau) = f(tau) K_ELEMENTS, f = 1 or varying -- */

typedef struct {
	int     Ndep;
	double *tau, *chi, **S, **I, *Is;
	bool_t  vary;
} Slab;

#define TAU_MIN 1.0e-4
#define TAU_MAX 1.0e2

static double K_scale(const Slab *slab, double tau)
{
	return slab->vary ? 1.0 / (1.0 + 0.5 * tau) : 1.0;
}

static void slab_init(Slab *slab, int Ndep, bool_t vary, double kscale)
{
	slab->Ndep = Ndep;
	slab->vary = vary;
	slab->tau  = malloc(Ndep * sizeof(double));
	slab->chi  = malloc(Ndep * sizeof(double));
	slab->Is   = malloc(Ndep * sizeof(double));
	slab->S    = matrix_double(rh, 4, Ndep);
	slab->I    = matrix_double(rh, 4, Ndep);

	rh->solver->geometry->grid->Ndep   = Ndep;
	rh->atmos->Nspace                  = Ndep;
	rh->solver->geometry->grid->height = realloc(rh->solver->geometry->grid->height, Ndep * sizeof(double));

	ActiveBuffers *ab = &rh->solver->opacity.buf[0];
	ab->chi_c         = realloc(ab->chi_c, 4 * Ndep * sizeof(double));
	ab->chip_c        = realloc(ab->chip_c, 3 * Ndep * sizeof(double));

	for (int k = 0; k < Ndep; k++) {
		double t = TAU_MIN * pow(TAU_MAX / TAU_MIN, (double) k / (Ndep - 1)),
			   f = kscale * K_scale(slab, t);

		slab->tau[k]                          = t;
		slab->chi[k]                          = 1.0;
		rh->solver->geometry->grid->height[k] = -t;

		/* --- StokesK: K[0][1..3] = chi_c[Q,U,V], K[1][2] = chip_c[2N]
			   (rho_V), K[1][3] = -chip_c[N] (rho_U), K[2][3] = chip_c[0]
			   (rho_Q), all over chi_I = 1 --          -------------- */

		ab->chi_c[k]             = 1.0;
		ab->chi_c[Ndep + k]      = f * K_ELEMENTS[0];
		ab->chi_c[2 * Ndep + k]  = f * K_ELEMENTS[1];
		ab->chi_c[3 * Ndep + k]  = f * K_ELEMENTS[2];
		ab->chip_c[k]            = f * K_ELEMENTS[3];
		ab->chip_c[Ndep + k]     = f * K_ELEMENTS[4];
		ab->chip_c[2 * Ndep + k] = f * K_ELEMENTS[5];
	}
}

static void slab_free(Slab *slab)
{
	free(slab->tau);
	free(slab->chi);
	free(slab->Is);
	freeMatrix(rh, (void **) slab->S);
	freeMatrix(rh, (void **) slab->I);
}

/* --- Emission vector over chi_I, K S for S = (S(tau), 0, 0, 0) -- */

static void set_source(Slab *slab, const double s[NPOLY], double kscale)
{
	for (int k = 0; k < slab->Ndep; k++) {
		Mat K;
		full_K(K_ELEMENTS, kscale * K_scale(slab, slab->tau[k]), K);
		double St = S_deriv(s, 0, slab->tau[k]);
		for (int n = 0; n < 4; n++) slab->S[n][k] = K[n][0] * St;
	}
	for (int mu = 0; mu < NMU; mu++) {
		rh->solver->geometry->grid->Itop[0][mu]    = 0.0;
		rh->solver->geometry->grid->Ibottom[0][mu] = S_deriv(s, 0, TAU_MAX) + mus[mu] * s[1] +
													 2.0 * mus[mu] * mus[mu] * s[2] +
													 6.0 * pow(mus[mu], 3) * s[3];
	}
}

/* --- Largest error of any Stokes component, relative to Stokes I,
	   at the emergent point and at interior points with tau below
	   TAU_CHECK (deeper, the lower boundary condition Q = U = V = 0
	   differs from the semi-infinite solution) --    -------------- */

#define TAU_CHECK 10.0

typedef struct {
	double emergent, interior;
} Errors;

static void errors_exact(Errors *e, Slab *slab, const double s[NPOLY],
						 double kscale, int mu, bool_t to_obs)
{
	Mat K;
	full_K(K_ELEMENTS, kscale, K);
	Piece_Stokes_Bezier3_1D(rh, 0, mu, to_obs, slab->chi, slab->S, slab->I, NULL);
	for (int k = 0; k < slab->Ndep && slab->tau[k] <= TAU_CHECK; k++) {
		Vec    Ie;
		double err = 0.0;

		I_exact_pol(s, K, slab->tau[k], slab->tau[0], mus[mu], to_obs, Ie);
		if (k == 0 && !to_obs) continue; /* boundary value */
		for (int n = 0; n < 4; n++)
			err = MAX(err, fabs(slab->I[n][k] - Ie[n]) / fabs(Ie[0]));
		if (k == 0)
			e->emergent = MAX(e->emergent, err);
		else
			e->interior = MAX(e->interior, err);
	}
}

static const double s_linear[NPOLY] = {1.0, 1.0, 0.0, 0.0};
static const double s_cubic[NPOLY]  = {1.0, 1.0, 0.5, 0.1};

/* --- K' = 0: same as the unpolarized solver -- ----------------- */

static void check_unpolarized(bool_t verbose)
{
	Slab   slab;
	double dI = 0.0, dQUV = 0.0;

	slab_init(&slab, 81, FALSE, 0.0);
	set_source(&slab, s_cubic, 0.0);
	for (int mu = 0; mu < NMU; mu++)
		for (int to_obs = 0; to_obs <= 1; to_obs++) {
			Piece_Stokes_Bezier3_1D(rh, 0, mu, to_obs, slab.chi, slab.S, slab.I, NULL);
			Piecewise_Bezier3_1D(rh, 0, mu, to_obs, slab.chi, slab.S[0], slab.Is, NULL);
			for (int k = 0; k < slab.Ndep; k++) {
				dI = MAX(dI, fabs(slab.I[0][k] - slab.Is[k]) / MAX(fabs(slab.Is[k]), 1e-300));
				for (int n = 1; n < 4; n++) dQUV = MAX(dQUV, fabs(slab.I[n][k]));
			}
		}
	if (verbose)
		printf("K' = 0: polarized vs unpolarized Bezier3 I %.2e, max |QUV| %.2e\n",
			   dI, dQUV);
	CHECK(dI <= 1.0e-13, "K' = 0: polarized and unpolarized I differ by %.3g", dI);
	CHECK(dQUV == 0.0, "K' = 0: Q, U, V not zero (%.3g)", dQUV);
	slab_free(&slab);
}

/* --- Linear S, constant K: I+ is linear in tau and exact -- ---- */

static void check_linear(bool_t verbose)
{
	Slab   slab;
	Errors e = {0.0, 0.0};

	slab_init(&slab, 41, FALSE, 1.0);
	set_source(&slab, s_linear, 1.0);
	for (int mu = 0; mu < NMU; mu++) errors_exact(&e, &slab, s_linear, 1.0, mu, TRUE);
	if (verbose)
		printf("linear S: I+ emergent %.2e, interior %.2e\n", e.emergent, e.interior);
	CHECK(e.emergent <= 1.0e-13 && e.interior <= 1.0e-13,
		  "linear S: I+ not exact (emergent %.3g, interior %.3g)", e.emergent,
		  e.interior);
	slab_free(&slab);
}

/* --- Cubic S, constant K: errors and order against the exact
	   solution, both directions. Measured (gcc, x86-64): I+ emergent
	   order 4.00, 9.9e-7 at Ndep = 161 (the unpolarized solver: 9.3e-7),
	   interior 2.1e-5; I- interior order 2.92, 2.3e-5 (the one-sided
	   derivatives at the ends, carried along the ray, as unpolarized).
	   Bounds about twice the errors --                -------------- */

enum { NREFINE = 4 };

static void check_cubic(bool_t verbose)
{
	const double min_order[2] = {2.6, 3.7}, max_err[2] = {5.0e-5, 2.0e-6};

	for (int to_obs = 0; to_obs <= 1; to_obs++) {
		Errors e[NREFINE];
		double order = HUGE_VAL;

		for (int r = 0; r < NREFINE; r++) {
			Slab slab;
			int  Ndep = 40 * (1 << r) + 1;

			e[r].emergent = e[r].interior = 0.0;
			slab_init(&slab, Ndep, FALSE, 1.0);
			set_source(&slab, s_cubic, 1.0);
			for (int mu = 0; mu < NMU; mu++)
				errors_exact(&e[r], &slab, s_cubic, 1.0, mu, to_obs);
			slab_free(&slab);
			if (verbose)
				printf("  cubic S, %s Ndep %4d  emergent %.3e  interior %.3e\n",
					   to_obs ? "I+" : "I-", Ndep, e[r].emergent, e[r].interior);
			if (r > 0) {
				double ee = to_obs ? e[r].emergent : e[r].interior,
					   ep = to_obs ? e[r - 1].emergent : e[r - 1].interior;
				order     = MIN(order, log2(ep / ee));
			}
		}
		double err161 = to_obs ? e[2].emergent : e[2].interior;
		CHECK(err161 <= max_err[to_obs], "cubic S, %s: error %.3g > %.3g at Ndep = 161",
			  to_obs ? "I+ emergent" : "I- interior", err161, max_err[to_obs]);
		if (verbose)
			printf("cubic S, %s: order %.2f\n", to_obs ? "I+ emergent" : "I- interior",
				   order);
		CHECK(order >= min_order[to_obs], "cubic S, %s: order %.2f < %.2f",
			  to_obs ? "I+" : "I-", order, min_order[to_obs]);
	}
}

/* --- Depth-dependent K: order of the emergent Stokes vector from
	   grids N, 2N, 4N. Measured 4.00 (1.02 with the sign error of dK
	   at the central point, B-25) --                  -------------- */

static void check_varying_K(bool_t verbose, double min_order)
{
	enum { NR = 5 };
	double Iem[NR][NMU][4], order = HUGE_VAL;

	for (int r = 0; r < NR; r++) {
		Slab slab;
		slab_init(&slab, 40 * (1 << r) + 1, TRUE, 1.0);
		set_source(&slab, s_cubic, 1.0);
		for (int mu = 0; mu < NMU; mu++) {
			Piece_Stokes_Bezier3_1D(rh, 0, mu, TRUE, slab.chi, slab.S, slab.I, NULL);
			for (int n = 0; n < 4; n++) Iem[r][mu][n] = slab.I[n][0];
		}
		slab_free(&slab);
	}
	for (int r = 2; r < NR; r++) {
		double d1 = 0.0, d2 = 0.0;
		for (int mu = 0; mu < NMU; mu++)
			for (int n = 0; n < 4; n++) {
				d1 = MAX(d1, fabs(Iem[r - 1][mu][n] - Iem[r - 2][mu][n]) / Iem[r][mu][0]);
				d2 = MAX(d2, fabs(Iem[r][mu][n] - Iem[r - 1][mu][n]) / Iem[r][mu][0]);
			}
		if (verbose)
			printf("  varying K: Ndep %4d  change %.3e  order %.2f\n", 40 * (1 << r) + 1,
				   d2, log2(d1 / d2));
		order = MIN(order, log2(d1 / d2));
	}
	if (verbose) printf("varying K: order %.2f\n", order);
	CHECK(order >= min_order, "varying K: order %.2f < %.2f", order, min_order);
}

/* --- Frame rotation by angle t: (Q, U) and the pairs of K that hold
	   (eta_Q, eta_U) and (rho_Q, rho_U) turn by 2 t, K -> R K R^T -- */

static void rot_vec(double out[4], const double in[4], double t)
{
	double c = cos(2.0 * t), s = sin(2.0 * t);

	out[0] = in[0];
	out[1] = c * in[1] - s * in[2];
	out[2] = s * in[1] + c * in[2];
	out[3] = in[3];
}

static void rot_mat(double out[4][4], double in[4][4], double t)
{
	double R[4][4] = {{0}}, tmp[4][4];
	double c = cos(2.0 * t), s = sin(2.0 * t);

	R[0][0] = R[3][3] = 1.0;
	R[1][1] = R[2][2] = c;
	R[1][2]           = -s;
	R[2][1]           = s;
	for (int i = 0; i < 4; i++)
		for (int j = 0; j < 4; j++) {
			tmp[i][j] = 0.0;
			for (int k = 0; k < 4; k++) tmp[i][j] += R[i][k] * in[k][j];
		}
	for (int i = 0; i < 4; i++)
		for (int j = 0; j < 4; j++) {
			out[i][j] = 0.0;
			for (int k = 0; k < 4; k++) out[i][j] += tmp[i][k] * R[j][k];
		}
}

static void random_K(double K[4][4])
{
	/* --- Structure of K' (see StokesK): symmetric eta, antisymmetric
		   rho, ones on the diagonal --                   -------------- */

	double eQ = drand48() - 0.5, eU = drand48() - 0.5, eV = drand48() - 0.5,
		   rQ = drand48() - 0.5, rU = drand48() - 0.5, rV = drand48() - 0.5;
	double k[4][4] = {{1.0, eQ, eU, eV},
					  {eQ, 1.0, rV, -rU},
					  {eU, -rV, 1.0, rQ},
					  {eV, rU, -rQ, 1.0}};

	memcpy(K, k, sizeof(k));
}

static double reldiff(double x, double y)
{
	double m = fmax(fabs(x), fabs(y));

	return (m == 0.0) ? 0.0 : fabs(x - y) / m;
}

static void check_limiter(bool_t verbose)
{
	double worst_vec = 0.0, worst_mat = 0.0, worst_scalar = 0.0;

	srand48(25);
	for (int n = 0; n < 2000; n++) {
		double dup = 0.1 + drand48(), ddn = 0.1 + drand48(),
			   t = 2.0 * M_PI * drand48();
		double su[4], s0[4], sd[4], d[4], rsu[4], rs0[4], rsd[4], rd[4], dr[4];
		double Ku[4][4], K0[4][4], Kd[4][4], dK[4][4], rKu[4][4], rK0[4][4],
			rKd[4][4], rdK[4][4], dKr[4][4];

		for (int i = 0; i < 4; i++) {
			su[i] = drand48() - 0.5;
			s0[i] = drand48() - 0.5;
			sd[i] = drand48() - 0.5;
		}
		cent_deriv_vec(d, dup, ddn, su, s0, sd);
		rot_vec(rsu, su, t);
		rot_vec(rs0, s0, t);
		rot_vec(rsd, sd, t);
		cent_deriv_vec(dr, dup, ddn, rsu, rs0, rsd);
		rot_vec(rd, d, t);
		for (int i = 0; i < 4; i++)
			worst_vec = fmax(worst_vec, fabs(dr[i] - rd[i]));

		random_K(Ku);
		random_K(K0);
		random_K(Kd);
		cent_deriv_mat(dK, dup, ddn, Ku, K0, Kd);
		rot_mat(rKu, Ku, t);
		rot_mat(rK0, K0, t);
		rot_mat(rKd, Kd, t);
		cent_deriv_mat(dKr, dup, ddn, rKu, rK0, rKd);
		rot_mat(rdK, dK, t);
		for (int i = 0; i < 4; i++)
			for (int j = 0; j < 4; j++)
				worst_mat = fmax(worst_mat, fabs(dKr[i][j] - rdK[i][j]));

		/* --- U constant: (Q, U) limited as Q alone --  -------------- */

		su[2] = s0[2] = sd[2] = 0.3;
		cent_deriv_vec(d, dup, ddn, su, s0, sd);
		for (int i = 0; i < 4; i++)
			worst_scalar = fmax(worst_scalar,
								reldiff(d[i], cent_deriv(dup, ddn, su[i], s0[i], sd[i])));

		/* --- eta_U and rho_U constant: K limited per element -- --- */

		Ku[0][2] = Ku[2][0] = K0[0][2] = K0[2][0] = Kd[0][2] = Kd[2][0] = 0.2;
		Ku[1][3] = K0[1][3] = Kd[1][3] = -0.1;
		Ku[3][1] = K0[3][1] = Kd[3][1] = 0.1;
		cent_deriv_mat(dK, dup, ddn, Ku, K0, Kd);
		for (int i = 0; i < 4; i++)
			for (int j = 0; j < 4; j++)
				worst_scalar = fmax(worst_scalar,
									reldiff(dK[i][j], cent_deriv(dup, ddn, Ku[i][j],
																 K0[i][j], Kd[i][j])));
	}
	if (verbose)
		printf("limiter: rotated input vs rotated derivative: vector %.2e, "
			   "matrix %.2e; U constant vs Steffen per element (relative) %.2e\n",
			   worst_vec, worst_mat, worst_scalar);
	CHECK(worst_vec <= 1.0e-14, "limiter, vector: not frame covariant (%.3g)", worst_vec);
	CHECK(worst_mat <= 1.0e-14, "limiter, matrix: not frame covariant (%.3g)", worst_mat);
	CHECK(worst_scalar <= 1.0e-14, "limiter, U constant: differs from Steffen (%.3g)",
		  worst_scalar);
}

/* --- The approximate operator (B-67): I >= Psi S_I at every point
	   of every ray, so that I - Psi eta in the preconditioned rates
	   cannot be negative. S_I rising over six decades outward and
	   inward, a jump of 10^4 at tau = 1, a random log-uniform
	   profile; K' = 0, the test's K' and a dichroic one without
	   magneto-optical terms (|eta'| = 0.94). With the scalar beta +
	   theta, I - Psi S_I reached -0.29 I with K' = 0 and -0.54 I
	   with the dichroic K' --                         -------------- */

static void set_profile(Slab *slab, int p, const double e[6])
{
	int N = slab->Ndep;

	for (int k = 0; k < N; k++) {
		double x = (double) k / (N - 1), s;
		switch (p) {
		case 0: s = pow(10.0, 6.0 * (1.0 - x)); break;         /* rises outward */
		case 1: s = pow(10.0, 6.0 * x); break;                 /* rises inward */
		case 2: s = (slab->tau[k] < 1.0) ? 1.0e4 : 1.0; break; /* jump at tau = 1 */
		default: s = pow(10.0, 4.0 * drand48()); break;
		}
		slab->S[0][k] = s;
		for (int n = 1; n < 4; n++) slab->S[n][k] = e[n - 1] * s;
	}
	for (int mu = 0; mu < NMU; mu++) {
		rh->solver->geometry->grid->Itop[0][mu]    = 0.0;
		rh->solver->geometry->grid->Ibottom[0][mu] = slab->S[0][N - 1];
	}
}

static void check_psi_bound(bool_t verbose)
{
	static const double dichroic[6] = {0.8, 0.0, 0.5, 0.0, 0.0, 0.0};
	const double       *eset[3]     = {NULL, K_ELEMENTS, dichroic};
	double              worst       = 0.0, *Psi;
	Slab                slab;

	slab_init(&slab, 81, FALSE, 0.0);
	Psi = malloc(slab.Ndep * sizeof(double));
	for (int s = 0; s < 3; s++) {
		static const double zero[6] = {0.0};
		const double       *e       = eset[s] ? eset[s] : zero;
		ActiveBuffers      *ab      = &rh->solver->opacity.buf[0];
		int                 N       = slab.Ndep;

		for (int k = 0; k < N; k++) {
			for (int n = 0; n < 3; n++) ab->chi_c[(n + 1) * N + k] = e[n];
			for (int n = 0; n < 3; n++) ab->chip_c[n * N + k] = e[3 + n];
		}
		for (int p = 0; p < 4; p++) {
			double w = 0.0;
			set_profile(&slab, p, e);
			for (int mu = 0; mu < NMU; mu++)
				for (int to_obs = 0; to_obs <= 1; to_obs++) {
					Piece_Stokes_Bezier3_1D(rh, 0, mu, to_obs, slab.chi, slab.S, slab.I, Psi);
					for (int k = 0; k < N; k++) {
						double d = Psi[k] * slab.S[0][k] - slab.I[0][k];
						if (d > 0.0) w = MAX(w, d / fabs(slab.I[0][k]));
					}
				}
			if (verbose) printf("Psi bound: K' set %d, profile %d: max (Psi S - I) / I %.3g\n", s, p, w);
			worst = MAX(worst, w);
		}
	}
	CHECK(worst <= 1.0e-14, "Psi S_I exceeds I by %.3g of I", worst);
	free(Psi);
	slab_free(&slab);
}

int main(int argc, char *argv[])
{
	bool_t verbose = (argc > 1 && strcmp(argv[1], "-v") == 0);

	rh->solver->geometry->rays->Nrays             = NMU;
	rh->solver->geometry->rays->muz               = mus;
	rh->solver->geometry->grid->Itop              = matrix_double(rh, 1, NMU);
	rh->solver->geometry->grid->Ibottom           = matrix_double(rh, 1, NMU);
	rh->solver->geometry->grid->vboundary[TOP]    = ZERO;
	rh->solver->geometry->grid->vboundary[BOTTOM] = IRRADIATED;

	rh->model->spectrum.as                            = calloc(1, sizeof(ActiveSet));
	rh->solver->opacity.buf                           = calloc(1, sizeof(ActiveBuffers));
	rh->solver->opacity.Nbuf                          = 1;
	rh->solver->background.backgrflags                = calloc(1, sizeof(flags));
	rh->solver->background.backgrflags[0].ispolarized = TRUE;
	rh->model->input.magneto_optical                  = TRUE;

	check_unpolarized(verbose);
	check_linear(verbose);
	check_cubic(verbose);
	check_varying_K(verbose, 3.7);
	check_limiter(verbose);
	check_psi_bound(verbose);

	free(rh->solver->opacity.buf[0].chi_c);
	free(rh->solver->opacity.buf[0].chip_c);
	free(rh->solver->opacity.buf);
	rh->solver->opacity.buf  = NULL;
	rh->solver->opacity.Nbuf = 0;

	return check_summary("test_formal_stokes");
}
