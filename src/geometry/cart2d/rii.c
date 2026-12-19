/* ------- file: -------------------------- rii.c -------------------

	   Version:       rh2.0, 2-D Cartesian
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Oct 18 16:06:21 2000 --

	   --------------------------                      ----------RH-- */

/* --- Evaluates angle-dependent general redistribution function RII for
	   ordinary and cross redistribution of lines with sharp lower and
	   broadened upperlevels.

  See: - D. G. Hummer 1962, MNRAS, 125, 21-37.

	   - I. Huben\'y, 1982, JQSRT 27, 593.


	   Parameters:

		 v_abs  -- Frequency absorbed photon (Doppler units).
		 v_emit -- Frequency emitted photon (Doppler units).
		 adamp  -- Damping parameter line.
		 n1, n2 -- Directions of the emitted and the absorbed photon (cosines).
		 same   -- The two are the same direction: the singular theta = 0 term, left out.

	   Note: The dipole phase function is used:

		 g(n, n') = 3/4 (1 + cos^2(theta)).

	   --                                              -------------- */

#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "constant.h"
#include "error.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- RII.c ------------------- */

double RII_2D(RHState *rh, double v_emit, double v_abs, double adamp, const RayDir *n1, const RayDir *n2, bool_t same)
{
	double vmin, vplus, rii,
		sin_theta, cos_theta, sec_theta, csc_theta2;

	(void) rh;
	if (same) return 0.0;

	/* --- cos_theta is the cosine of the acute angle between incoming
		   and outgoing photons. --                      -------------- */

	cos_theta = n1->mux * n2->mux + n1->muy * n2->muy + n1->muz * n2->muz;
	if (cos_theta < 0.0) cos_theta = -cos_theta;

	sin_theta  = sqrt(1.0 - SQ(cos_theta));
	sec_theta  = sqrt(2.0 / (1.0 + cos_theta));
	csc_theta2 = 2.0 / (1.0 - cos_theta);

	vmin  = (v_emit - v_abs) / 2.0;
	vplus = (v_emit + v_abs) / 2.0;

	rii = ((1.0 + SQ(cos_theta)) / sin_theta) * exp(-SQ(vmin) * csc_theta2) *
		  Voigt(adamp * sec_theta, vplus * sec_theta, NULL);

	return 3.0 / (16.0 * SQ(PI)) * rii;
}
/* ------- end ---------------------------- RII.c-------------------- */
