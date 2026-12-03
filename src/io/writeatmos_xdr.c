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

rh_status writeAtmos(RHState *rh)
{
	const char   routineName[] = "writeAtmos";
	register int n;

	bool_t    result = TRUE;
	int       Nspace = rh->atmos.Nspace;
	char     *elemID, *atmosID;
	FILE     *fp_out;
	XDR       xdrs;
	rh_status status = RH_OK;

	if (!strcmp(rh->model.input.atmos_output, "none")) return RH_OK;

	if ((fp_out = fopen(rh->model.input.atmos_output, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", rh->model.input.atmos_output);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	result &= xdr_int(&xdrs, &rh->model.H->Nlevel);
	result &= xdr_int(&xdrs, &rh->model.Nelem);
	result &= xdr_bool(&xdrs, &rh->atmos.moving);

	result &= xdr_vector(&xdrs, (char *) rh->atmos.T, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) rh->atmos.ne, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) rh->atmos.vturb, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(&xdrs, (char *) atomState(rh, rh->model.H)->n[0],
						 Nspace * rh->model.H->Nlevel,
						 sizeof(double), (xdrproc_t) rh_xdr_double);

	atmosID = rh->atmos.ID;
	result &= xdr_counted_string(&xdrs, &atmosID);

	for (n = 0; n < rh->model.Nelem; n++) {
		elemID = rh->model.elements[n].ID;
		result &= xdr_counted_string(&xdrs, &elemID);
		result &= xdr_double(&xdrs, &rh->model.elements[n].weight);
		result &= xdr_double(&xdrs, &rh->model.elements[n].abund);
	}
	/* --- In case magnetic fields were present --       -------------- */

	if (rh->atmos.Stokes) {
		result &= xdr_bool(&xdrs, &rh->atmos.Stokes);

		result &= xdr_vector(&xdrs, (char *) rh->atmos.B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) rh->atmos.gamma_B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) rh->atmos.chi_B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}

	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write proper amount to output file %s",
					  rh->model.input.atmos_output);
	}
	xdr_destroy(&xdrs);
	fclose(fp_out);
	return status;
}
/* ------- end ---------------------------- writeAtmos.c ------------ */

/* ------- begin -------------------------- freeAtmos.c ------------- */

void freeAtmos(RHState *rh)
{
	register int n;

	/* --- Free memory associated with atmospheric structure -- ------- */

	free(rh->model.elements);

	free(rh->atmos.T);
	free(rh->atmos.ne);
	free(rh->atmos.nHtot);
	free(rh->solver.nHmin);

	if (rh->atmos.Stokes) {
		free(rh->atmos.B);
		free(rh->atmos.gamma_B);
		free(rh->atmos.chi_B);

		freeMatrix(rh, (void **) rh->solver.cos_gamma);
		freeMatrix(rh, (void **) rh->solver.cos_2chi);
		freeMatrix(rh, (void **) rh->solver.sin_2chi);
	}

	for (n = 0; n < rh->model.Natom; n++) {
		if (rh->model.atoms[n].active ||
			rh->model.hydrostatic ||
			rh->model.input.solve_ne == ITERATION)
			freeAtom(rh, &rh->model.atoms[n]);
	}
	free(rh->model.activeatoms);

	for (n = 0; n < rh->model.Nmolecule; n++) {
		if (rh->model.molecules[n].active ||
			rh->model.hydrostatic ||
			rh->model.input.solve_ne == ITERATION)
			freeMolecule(rh, &rh->model.molecules[n]);
	}
	free(rh->model.activemols);

	free(rh->solver.background.backgrrecno);
	free(rh->solver.background.backgrflags);
}
/* ------- end ---------------------------- freeAtmos.c ------------- */
