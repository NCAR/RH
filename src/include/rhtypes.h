/* ------- file: -------------------------- rhtypes.h ----------------

	   The boolean type of the core and its two constants (Q-9).
	   --                                              -------------- */

/* --- bool_t and TRUE/FALSE came from <rpc/types.h> (libtirpc, glibc,
	   Apple's libc), which made every translation unit include the XDR
	   headers. The project defines them itself. The typedef is the one
	   of all those headers (int, or int32_t, which is int on every
	   platform the code builds on), so a unit that also includes
	   <rpc/xdr.h> (xdr.h) repeats it with the same type, which C11
	   allows; the macros are guarded. --                -------------- */

#ifndef RH_RHTYPES_H
#define RH_RHTYPES_H

typedef int bool_t;

#ifndef TRUE
#define TRUE 1
#endif
#ifndef FALSE
#define FALSE 0
#endif

#endif /* RH_RHTYPES_H */
