/* ------- file: -------------------------- xdrutil.c --------------

	   What the XDR readers and writers of both sides share. It opens
	   no file: it works on a stream the caller made, so it stays in the
	   core (librh.a) when the writers are in rh_io (Q-78 a).

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "xdr.h"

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
