/* ------- file: -------------------------- atmosdata.c -------------

	   freeFieldData, freeAtmosData and freeBoundaryData (atmosio.h):
	   they free what the parsers allocated and the build did not adopt.
	   In the core since Q-87 a, because rhSetAtmos (setatmos.c) copies a
	   descriptor into such structures and frees them: they touch no file.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atmos.h"
#include "state.h"
#include "atmosio.h"

/* ------- begin -------------------------- atmosdata.c ----------- */

static void freeRows(RHState *rh, double ***m)
{
	if (*m != NULL) freeMatrix(rh, (void **) *m);
	*m = NULL;
}

void freeFieldData(FieldData *field)
{
	free(field->B);
	free(field->gamma_B);
	free(field->chi_B);
	memset(field, 0, sizeof(*field));
}

void freeAtmosData(RHState *rh, AtmosData *ad)
{
	Atmos1DData *d1 = &ad->u.d1;
	Atmos2DData *d2 = &ad->u.d2;
	Atmos3DData *d3 = &ad->u.d3;

	switch (ad->topology) {
	case ONE_D_PLANE:
		free(d1->dscale);
		free(d1->T);
		free(d1->ne);
		free(d1->vel);
		free(d1->vturb);
		freeRows(rh, &d1->nH);
		break;
	case TWO_D_PLANE:
		free(d2->dx);
		free(d2->z);
		free(d2->T);
		free(d2->ne);
		free(d2->vturb);
		free(d2->vx);
		free(d2->vz);
		freeRows(rh, &d2->nH);
		break;
	case THREE_D_PLANE:
		free(d3->z);
		free(d3->T);
		free(d3->ne);
		free(d3->vturb);
		free(d3->vx);
		free(d3->vy);
		free(d3->vz);
		freeRows(rh, &d3->nH);
		break;
	default:
		break;
	}
	freeFieldData(&ad->field);
	memset(&ad->u, 0, sizeof(ad->u));
}

void freeBoundaryData(RHState *rh, BoundaryData *bd)
{
	freeRows(rh, &bd->Itop);
	freeRows(rh, &bd->Ibottom);
	freeRows(rh, &bd->Ileft);
	freeRows(rh, &bd->Iright);
}
/* ------- end ---------------------------- atmosdata.c ----------- */
