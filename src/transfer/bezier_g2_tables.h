/* ------- file: -------------------------- bezier_g2_tables.h -------

   The generated tables of bezier3_g2_moments (bezier_g2.c) and the
   parameters they were made with (tools/g2tables/g2tables.cfg: the
   generator is told the same numbers). The array sizes below are the
   ones the generator writes: a table made with other parameters does not
   compile against this header.

   near: |L| <= 2, h < 260;  far: |L| <= 15, h < 60. Cells uniform in
   z = h / (H0 + h) (NZ of them from 0 to HMAX / (H0 + HMAX)) and in L
   (NL of them from -LMAX to LMAX); NT terms of total degree <= DEG per
   cell, NG = 11 coefficients of G per z cell. The layout is documented
   in bezier_g2.c.

	   --------------------------                      ----------RH-- */

#ifndef RH_BEZIER_G2_TABLES_H
#define RH_BEZIER_G2_TABLES_H

#define G2_NEAR_LMAX 2.0
#define G2_NEAR_NL   16
#define G2_NEAR_HMAX 260.0
#define G2_NEAR_H0   10.0
#define G2_NEAR_NZ   20
#define G2_NEAR_DEG  7
#define G2_NEAR_NT   36 /* (DEG + 1) (DEG + 2) / 2 */

#define G2_FAR_LMAX 15.0
#define G2_FAR_NL   30
#define G2_FAR_HMAX 60.0
#define G2_FAR_H0   10.0
#define G2_FAR_NZ   16
#define G2_FAR_DEG  8
#define G2_FAR_NT   45

#define G2_NG 11 /* coefficients of G per z cell (degree 10) */

extern const double bezier3_g2_near_c[G2_NEAR_NZ * G2_NEAR_NL * G2_NEAR_NT * 2];
extern const double bezier3_g2_near_g[G2_NEAR_NZ * G2_NG];
extern const double bezier3_g2_far_c[G2_FAR_NZ * G2_FAR_NL * G2_FAR_NT * 2];
extern const double bezier3_g2_far_g[G2_FAR_NZ * G2_NG];

#endif
