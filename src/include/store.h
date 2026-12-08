/* ------- file: -------------------------- store.h -----------------

	   The store interface (Q-75, phase 5 of the library track,
	   docs/LIBRARY.md 3.7): where the core puts the arrays that are too
	   large to keep as a matter of course. The core addresses a store by
	   record number: a record is atmos.Nspace values, of bytes (4 or 8)
	   each, and a store holds the records put into it. The core does the
	   arithmetic (which record a wavelength, ray and direction have, how
	   many records a block takes: backgroundRecords, backgrrecno) and the
	   conversion of the values (float and the emissivity scale, in
	   backgroundIO), so that what a store holds is the same whichever
	   store it is, byte for byte.

	   The operations are function pointers: the program supplies the
	   store that writes a file (the CLIENT policy of LIBRARY 3.7), the
	   core supplies the one that keeps the records in memory. A store
	   belongs to a state (rh->solver.background.store), never to a
	   file-level static; the state frees it.

	   The lifecycle, as the core calls it (Background() in background.c):

		 set_format        bytes per value and the emissivity exponent: from
						   the keyword (BACKGROUND_DOUBLE) before begin_write,
						   from the index of the file on reuse
		 begin_write       start a new set of records: the store is empty
						   afterwards (file: open, truncate). Nrecmax is the
						   largest number of records the core will address
		 put               store nrec records from record number recno
		 finish            all records are put; they are read from now on
						   (file: map the file)
		 save_index        the index of the records beside the file (brs.out),
						   called under write_analyze_output only
		 attach_reuse      the records of an earlier run (OLD_BACKGROUND):
						   open them, read the index into the state's
						   backgrflags and backgrrecno, set the format
						   (for_ray: the caller is ray mode, which attaches the
						   main run's index whatever OLD_BACKGROUND says; it
						   only changes the advice of an error message)
		 get, map          read records; map gives a read-only pointer to
						   them in the store's memory, or NULL if the store
						   cannot give one (the caller then uses get)
		 reset             discard all records and release what the store
						   holds on to (file: unmap, close); begin_write or
						   attach_reuse follow
		 close             release everything, including the implementation

	   Threads: put of different records may run concurrently (the
	   workers of the background), get and map of any record too once
	   finish has been called; begin_write, finish, attach_reuse,
	   save_index, reset and close are called with nothing else in
	   flight. put, get and map do not touch the state: they return
	   whether it worked (NULL for map), and the caller makes the error.
	   The other operations make their own (Fail), with the messages of
	   the file code of before the interface.

	   --------------------------                      ----------RH-- */

#ifndef __STORE_H__
#define __STORE_H__

#include "rh.h"

typedef struct RHStore RHStore;

typedef struct RHStoreOps {
	const char *name; /* "file", "memory" */

	void (*set_format)(RHStore *st, int bytes, int etaexp);
	rh_status (*begin_write)(RHState *rh, RHStore *st, const char *path, int Nrecmax);
	bool_t (*put)(RHStore *st, int recno, const void *src, int nrec);
	rh_status (*finish)(RHState *rh, RHStore *st);
	rh_status (*save_index)(RHState *rh, RHStore *st);
	rh_status (*attach_reuse)(RHState *rh, RHStore *st, const char *path, const char *who, bool_t for_ray);
	bool_t (*get)(RHStore *st, int recno, void *dst, int nrec);
	const void *(*map)(RHStore *st, int recno, int nrec); /* may be NULL, or return NULL */
	void (*reset)(RHStore *st);
	void (*close)(RHStore *st);
} RHStoreOps;

struct RHStore {
	const RHStoreOps *ops;
	int               bytes;  /* per value: 4 (float) or 8 (double)                        */
	int               etaexp; /* the emissivities are stored times 2^etaexp (background.h) */
	int               Nspace; /* values per record, atmos.Nspace when the records were begun */
	void             *impl;   /* the implementation's own data                              */
};

/* --- The file store (rh_io, io/filestore.c): the program makes it
	   with rhAttachStores before the first Background() and the state
	   owns it from then on; the index beside the file (brs.out,
	   brs_xdr.c) is read and written by the store's own operations -- */

RHStore               *fileStoreCreate(void);
RHStore               *fileStoreFromFd(RHState *rh, int fd); /* a store over an open file (the unit tests) */
int                    fileStoreFd(const RHStore *st);       /* -1: no file */
RH_NODISCARD rh_status rhAttachStores(RHState *rh);
RH_NODISCARD rh_status writeBRS(RHState *rh);
RH_NODISCARD rh_status readBRS(RHState *rh, const char *who, const char *bgfile, bool_t for_ray);

/* --- The memory store (runtime/memstore.c): the records in the process,
	   a block per put -- ------------------------------------------- */

RHStore *memoryStoreCreate(void);

/* --- A store is freed with storeDestroy (close, free, *st = NULL; runtime/store.c) --- */

void storeDestroy(RHStore **st);

#endif /* !__STORE_H__ */

/* ------- end ---------------------------- store.h ----------------- */
