/* ------- file: -------------------------- bezier.h ----------------

   Cubic DELO-Bezier (polarized) and cubic short-char Bezier solvers.

   References: de la Cruz Rodriguez & Piskunov (2013), Auer (2003)
			   (Derivatives) Fritsch & Butland (1984),

   Coded by J. de la Cruz Rodriguez (ISP-SU 2017)

	   --------------------------                      ----------RH-- */

#ifndef RH_BEZIER_H
#define RH_BEZIER_H

#include "rh.h"

/* --- Macros --                                       -------------- */

#define SWAP(a, b, c) (c = a, a = b, b = c)

/* --- Prototypes auxiliary functions -                -------------- */

static inline double signFortran(const double val)
{
	return ((val >= 0.0) ? 1.0 : -1.0);
}

/* --- Matrix inversion Cramer method SSE instructions -- ----------- */

void SIMD_MatInv(float *src);

/* --- Matrix inversion Shipley-Coleman (not used) --  -------------- */

void m4inv(double MI[4][4]);

void m4v(float a[4][4], double b[4], double c[4]);
void m4m(double a[4][4], double b[4][4], double c[4][4]);

void cent_deriv_vec(double wprime[4], double dsup, double dsdn,
					double chiup[4], double chic[4], double chidn[4]);

void cent_deriv_mat(double wprime[4][4], double dsup, double dsdn,
					double chiup[4][4], double chic[4][4],
					double chidn[4][4]);

double cent_deriv(double dsup, double dsdn, double chiup,
				  double chic, double chidn);
void   Svec(int k, double **S, double *Sf);

void   Bezier3_coeffs(double dt, double *alpha, double *beta,
					  double *gamma, double *theta, double *eps);
double Bezier3_psi(double beta, double theta, double S_loc, double C_loc);

/* --- The G2 step (N-91, bezier_g2.c): S a quadratic Bezier curve in the
	   path length, chi log-linear in it. The moments M[3] of the step for
	   the optical depth h >= 0 and L = ln(chi_0 / chi_uw), |L| <= 700;
	   bezier3_g2_step returns 0 (nothing done) when it cannot be taken --- */

void   bezier3_g2_moments(double h, double L, double M[3]);
int    bezier3_g2_step(double ds_uw, double ds_dw, double chi_uw, double chi_0, double S_uw,
					   double S_0, double S_dw, double I_uw, double *I_0, double *Psi);
double Stokes_psi(double psi, double I_loc, double S_loc);

void solveLinearFast(double A[4][4], double B[4]);

/* --- One step by matrix exponentials, K' = K'_uw on the first half and
	   K'_loc on the second, cubic S (B-55); I_uw and I_loc must not
	   overlap --                                     -------------- */

void Stokes_Exp_step(double dtau, double K_uw[4][4], double K_loc[4][4],
					 double S_uw[4], double S_loc[4], double dS_uw[4],
					 double dS_loc[4], double I_uw[4], double I_loc[4]);

/* --- One step with constant K' and cubic S (the half steps of
	   Stokes_Exp_step) by the closed form only (FALSE where it does
	   not apply) or by the Taylor series and squarings only: for the
	   unit test --                                     -------------- */

bool_t Stokes_Exp_const_closed(double dtau, double K[4][4], double S_uw[4],
							   double S_loc[4], double dS_uw[4], double dS_loc[4],
							   double I_uw[4], double I_loc[4]);
void   Stokes_Exp_const_taylor(double dtau, double K[4][4], double S_uw[4],
							   double S_loc[4], double dS_uw[4], double dS_loc[4],
							   double I_uw[4], double I_loc[4]);

/* --- One step of the polarized DELO-Bezier solver (Q-25); I_uw and
	   I_loc must not overlap --                       -------------- */

double Bezier3_Stokes_step(double dtau_uw, double K_uw[4][4],
						   double K_loc[4][4], double dK_uw[4][4],
						   double dK_loc[4][4], double S_uw[4],
						   double S_loc[4], double dS_uw[4],
						   double dS_loc[4], double I_uw[4],
						   double I_loc[4]);

/* --- One section of a long characteristic (2-D, 3-D) -- ---------- */

double LongChar_Bezier3(double ds_uw, double ds_dw, double chi_uw,
						double chi_loc, double chi_dw, double S_uw,
						double S_loc, double S_dw, double I_uw);
double LongChar_Linear(double ds_uw, double chi_uw, double chi_loc,
					   double S_uw, double S_loc, double I_uw);

/* --- The same for the Stokes vector (N-41) --        -------------- */

void LongChar_Stokes_Bezier3(double ds_uw, double ds_dw, double chi_uw,
							 double chi_loc, double chi_dw,
							 double K_uw[4][4], double K_loc[4][4],
							 double K_dw[4][4], double S_uw[4],
							 double S_loc[4], double S_dw[4],
							 double I_uw[4], double I_loc[4]);
void LongChar_Stokes_Linear(double ds_uw, double chi_uw, double chi_loc,
							double K_uw[4][4], double K_loc[4][4],
							double S_uw[4], double S_loc[4],
							double I_uw[4], double I_loc[4]);

#endif /* RH_BEZIER_H */

/* ---------------------------------------- bezier.h ---------------- */
