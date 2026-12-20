/* ------- file: -------------------------- writedamp_xdr.c ---------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Jul 29 10:47:04 2002 --

	   --------------------------                      ----------RH-- */

/* --- Routines for writing line broadening velocity vbroad and damping
	   parameter adamp for each line to file.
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
#include "outputpath.h"

/* --- Function prototypes --                          -------------- */

bool_t xdr_damping(RHState *rh, XDR *xdrs, Atom *atom);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeDamping.c ---------- */

rh_status writeDamping(RHState *rh, Atom *atom)
{
	const char routineName[] = "writeDamping";

	rh_status status;
	char      dampfile[15];
	char      path[OUTPUT_PATH_LENGTH];
	FILE     *fp_damp;
	XDR       xdrs;

	/* --- Write broadening velocity and damping parameter -- --------- */

	if (!strcmp(rh->options->input.dampingFile, "none")) return RH_OK;

	sprintf(dampfile, (atom->ID[1] == ' ') ? "damping.%.1s.out" : "damping.%.2s.out", atom->ID);
	RH_TRY(rhOutputPath(rh, routineName, dampfile, path, sizeof(path)));
	if ((fp_damp = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s", path);
	}
	xdrstdio_create(&xdrs, fp_damp, XDR_ENCODE);

	if (!xdr_damping(rh, &xdrs, atom)) {
		if (Failed(rh)) { /* an allocation failed (RH_E_NOMEM, recorded): not a write error */
			status = rh->error.code;
			xdr_destroy(&xdrs);
			fclose(fp_damp);
			return status;
		}
		Warning(rh, routineName, "Unable to write to output file %s", path);
	}
	xdr_destroy(&xdrs);
	fclose(fp_damp);
	return RH_OK;
}
/* ------- end ---------------------------- writeDamping.c -------- */

/* ------- begin -------------------------- xdr_damping.c ----------- */

bool_t xdr_damping(RHState *rh, XDR *xdrs, Atom *atom)
{
	register int kr, k;

	bool_t  result = TRUE;
	double *adamp;

	result += xdr_vector(xdrs, (char *) atomState(rh, atom)->vbroad, rh->atmos->Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);

	/* --- We only export the damping parameters and don't do anything
		   on import since we do not store adamp in any structure -- -- */

	if (xdrs->x_op == XDR_ENCODE) {
		adamp = (double *) mallocOrAbort(rh->atmos->Nspace * sizeof(double));

		for (kr = 0; kr < atom->Nline; kr++) {
			if (atom->line[kr].Voigt) {
				if (Damping(rh, &atom->line[kr], adamp) != RH_OK) {
					free(adamp);
					return FALSE; /* the status is recorded in rh->error */
				}
			} else
				for (k = 0; k < rh->atmos->Nspace; k++) adamp[k] = 0.0;

			result += xdr_vector(xdrs, (char *) adamp, rh->atmos->Nspace,
								 sizeof(double), (xdrproc_t) rh_xdr_double);
		}
		free(adamp);
	}

	return result;
}
/* ------- end ---------------------------- xdr_damping.c ----------- */
