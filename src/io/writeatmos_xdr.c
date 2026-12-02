/* ------- file: -------------------------- writeatmos_xdr.c --------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri May  7 16:10:15 2021 --

	   --------------------------                      ----------RH-- */

/* --- Writes atmospheric data to output file.
	   XDR (external data representation) version. --  -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- xdr_counted_string.c ---- */

bool_t xdr_counted_string(XDR *xdrs, char **p)
{
	bool_t output = (xdrs->x_op == XDR_ENCODE) ? TRUE : FALSE;
	short  length;

	/* --- Reads or writes string of length length from or to xdr stream
		   pointed to by xdrs.

	  See: IDL User's Guide 17-34
		   --                                            -------------- */

	if (output) length = strlen(*p);

	if (!xdr_short(xdrs, &length)) return FALSE;
	if (!output) {
		*p           = (char *) mallocOrAbort((length + 1) * sizeof(char));
		(*p)[length] = '\0';
	}
	return (length ? xdr_string(xdrs, p, length) : TRUE);
}
/* ------- end ---------------------------- xdr_counted_string.c ---- */

/* ------- begin -------------------------- writeAtmos.c ------------ */

rh_status writeAtmos(RHState *rh, Atmosphere *atmos)
{
	const char   routineName[] = "writeAtmos";
	register int n;

	bool_t    result = TRUE;
	int       Nspace = atmos->Nspace;
	char     *elemID, *atmosID;
	FILE     *fp_out;
	XDR       xdrs;
	rh_status status = RH_OK;

	if (!strcmp(rh->input.atmos_output, "none")) return RH_OK;

	if ((fp_out = fopen(rh->input.atmos_output, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", rh->input.atmos_output);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	result &= xdr_int(&xdrs, &atmos->H->Nlevel);
	result &= xdr_int(&xdrs, &atmos->Nelem);
	result &= xdr_bool(&xdrs, &atmos->moving);

	result &= xdr_vector(&xdrs, (char *) atmos->T, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) atmos->ne, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) atmos->vturb, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) atomState(rh, atmos->H)->n[0],
						 Nspace * atmos->H->Nlevel,
						 sizeof(double), (xdrproc_t) rh_xdr_double);

	atmosID = atmos->ID;
	result &= xdr_counted_string(&xdrs, &atmosID);

	for (n = 0; n < atmos->Nelem; n++) {
		elemID = atmos->elements[n].ID;
		result &= xdr_counted_string(&xdrs, &elemID);
		result &= xdr_double(&xdrs, &atmos->elements[n].weight);
		result &= xdr_double(&xdrs, &atmos->elements[n].abund);
	}
	/* --- In case magnetic fields were present --       -------------- */

	if (atmos->Stokes) {
		result &= xdr_bool(&xdrs, &atmos->Stokes);

		result &= xdr_vector(&xdrs, (char *) atmos->B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) atmos->gamma_B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) atmos->chi_B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}

	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write proper amount to output file %s",
					  rh->input.atmos_output);
	}
	xdr_destroy(&xdrs);
	fclose(fp_out);
	return status;
}
/* ------- end ---------------------------- writeAtmos.c ------------ */

/* ------- begin -------------------------- freeAtmos.c ------------- */

void freeAtmos(RHState *rh, Atmosphere *atmos)
{
	register int n;

	/* --- Free memory associated with atmospheric structure -- ------- */

	free(atmos->elements);

	free(atmos->T);
	free(atmos->ne);
	free(atmos->nHtot);
	free(atmos->nHmin);

	if (atmos->Stokes) {
		free(atmos->B);
		free(atmos->gamma_B);
		free(atmos->chi_B);

		freeMatrix(rh, (void **) atmos->cos_gamma);
		freeMatrix(rh, (void **) atmos->cos_2chi);
		freeMatrix(rh, (void **) atmos->sin_2chi);
	}

	for (n = 0; n < atmos->Natom; n++) {
		if (atmos->atoms[n].active ||
			atmos->hydrostatic ||
			rh->input.solve_ne == ITERATION)
			freeAtom(rh, &atmos->atoms[n]);
	}
	free(atmos->activeatoms);

	for (n = 0; n < atmos->Nmolecule; n++) {
		if (atmos->molecules[n].active ||
			atmos->hydrostatic ||
			rh->input.solve_ne == ITERATION)
			freeMolecule(rh, &atmos->molecules[n]);
	}
	free(atmos->activemols);

	free(atmos->backgrrecno);
	free(atmos->backgrflags);
}
/* ------- end ---------------------------- freeAtmos.c ------------- */
