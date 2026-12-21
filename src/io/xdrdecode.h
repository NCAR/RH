/* ------- file: -------------------------- xdrdecode.h -------------

	   An own decoder for the XDR (RFC 4506) of the three model inputs that
	   are binary: the Kurucz partition functions, the wavelength table and
	   NON_ICE (molecules.out). It reads the bytes the loader gave (Q-146),
	   so that librh.so needs no libtirpc (Q-147). What the readers need
	   and no more: a 4-byte signed integer, an 8-byte IEEE double (both big
	   endian), vectors of doubles, and the counted string of the IDL
	   writer (a short, itself 4 bytes, then the characters padded to 4).
	   Every call returns FALSE, and changes nothing but the position, when
	   the bytes end first. tests/unit/test_xdrdecode.c compares it with
	   libtirpc on the shipped files.
	   --                                              -------------- */

#ifndef RH_XDRDECODE_H
#define RH_XDRDECODE_H

#include <stddef.h>
#include <stdint.h>

#include "rh.h"

typedef struct RHXdr {
	const unsigned char *data;
	size_t               size, pos;
} RHXdr;

void   rhXdrInit(RHXdr *x, const void *data, size_t size);
size_t rhXdrPos(const RHXdr *x); /* bytes read so far (xdr_getpos) */

bool_t rhXdrInt(RHXdr *x, int *v);                             /* xdr_int: 4 bytes */
bool_t rhXdrDouble(RHXdr *x, double *v);                       /* xdr_double: 8 bytes */
bool_t rhXdrDoubles(RHXdr *x, double *v, size_t n);            /* xdr_vector of n doubles */
bool_t rhXdrCountedString(RHXdr *x, char **s, size_t *length); /* xdr_counted_string: malloc'ed, NUL terminated; the caller frees */

#endif /* RH_XDRDECODE_H */
