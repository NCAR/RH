/* ------- file: -------------------------- xdr.h -------------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Sep 21 13:36:03 2004 --

	   --------------------------                      ----------RH-- */

#ifndef __XDR_H__
#define __XDR_H__

/* --- To be included in routines that use the XDR (see ``man xdr'').
	   (eXternal Data Representation) format to read/write data.
	   --                                              -------------- */

#include <math.h>
#include <rpc/xdr.h>

#include "atom.h"
#include "atmos.h"

/* --- Element routines for xdr_vector() and xdr_array(). These have
	   exactly the xdrproc_t signature of Apple's <rpc/xdr.h>,
	   (XDR *, void *, unsigned int), so passing them involves no cast
	   between incompatible function types (calling xdr_double and the
	   like through xdrproc_t would be undefined behaviour). With the
	   variadic xdrproc_t of glibc/libtirpc the (xdrproc_t) cast at the
	   call sites is still needed and is harmless.
	   --                                              -------------- */

static inline bool_t rh_xdr_double(XDR *xdrs, void *p, unsigned int n)
{
	(void) n;
	return xdr_double(xdrs, (double *) p);
}

static inline bool_t rh_xdr_int(XDR *xdrs, void *p, unsigned int n)
{
	(void) n;
	return xdr_int(xdrs, (int *) p);
}

static inline bool_t rh_xdr_bool(XDR *xdrs, void *p, unsigned int n)
{
	(void) n;
	return xdr_bool(xdrs, (bool_t *) p);
}

/* --- Doubles of two XDR files compared by value (B-150): a == b, or both NaN, or |a - b| <= rtol max(|a|, |b|). *maxRel
	   (if not NULL) is raised to the largest relative difference seen (not reset here); the whole vector is looked at, so it
	   is the largest of all the numbers, not of the first that fails. Numbers that two machines compute (FMA, libm) differ
	   in the last bits: the files of a run made on Linux/x86 are not those of macOS/arm64 byte for byte.
	   --                                              -------------- */

static inline bool_t rh_close_doubles(const double *a, const double *b, size_t n, double rtol, double *maxRel)
{
	bool_t ok = TRUE;

	for (size_t i = 0; i < n; i++) {
		double rel;

		if (a[i] == b[i] || (isnan(a[i]) && isnan(b[i]))) continue;
		rel = fabs(a[i] - b[i]) / fmax(fabs(a[i]), fabs(b[i]));
		if (!(rel <= rtol)) ok = FALSE;
		if (maxRel != NULL && isfinite(rel) && rel > *maxRel) *maxRel = rel;
	}
	return ok;
}

/* --- Associated function prototypes --               -------------- */

void                   convertJ(FILE *fp_J, int Nspect, enum xdr_op xdrOperation);
RH_NODISCARD rh_status writeMetals(RHState *rh, char *fileName, bool_t *written);
bool_t                 xdr_atom(RHState *rh, XDR *xdrs, Atom *atom);
bool_t                 xdr_counted_string(XDR *xdrs, char **p);
RH_NODISCARD rh_status xdr_BRS(RHState *rh, XDR *xdrs, bool_t *ok);

#endif /* !__XDR_H__ */

/* ------- end ---------------------------- xdr.h ------------------- */
