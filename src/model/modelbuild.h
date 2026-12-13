/* ------- file: -------------------------- modelbuild.h ------------

	   The build of the model in two calls (Q-87 a): what run.c did
	   between the reading of the files and the first atmosphere, as
	   core functions, so that a client of the library needs no
	   program for it.

	   rhModelBuildBegin  the rays of the geometry (init_rays, through
						  the GeometryProgram that rhSelectGeometry
						  stored in the solver) and the abundances
	   rhModelBuildEnd    the atomic and molecular models, the
						  wavelength grid (SortLambda) and the lines of
						  the background

	   The files are read before (rhReadData, rh_io), the grid flags of
	   the model are set between the two calls (rhSetGridFlags or
	   rhSetModelGridFlags, setatmos.h: the wavelength grid is made in
	   the second call), and what a program does with the atmosphere
	   before the model is built (2-D and 3-D read it, the populations
	   restart of OLD_POPULATIONS is read) also goes between them.

	   --------------------------                      ----------RH-- */

#ifndef __MODELBUILD_H__
#define __MODELBUILD_H__

#include "rh.h"

RH_NODISCARD rh_status rhModelBuildBegin(RHState *rh);
RH_NODISCARD rh_status rhModelBuildEnd(RHState *rh);

#endif /* !__MODELBUILD_H__ */

/* ------- end ---------------------------- modelbuild.h ------------ */
