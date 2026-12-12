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
	   belongs to a state (rh->solver->background.store), never to a
	   file-level static; the state frees it.

	   The lifecycle, as the core calls it (Background() in background.c):

		 set_format        bytes per value and the emissivity exponent: from
						   the keyword (BACKGROUND_DOUBLE) before begin_write,
						   from the index of the file on reuse
		 begin_write       start a new set of records: the store is empty
						   afterwards (file: open, truncate). Nrecmax is the
						   largest number of records the core will address.
						   A headed store has st->layout (Q-98) and writes its
						   header
		 put               store nrec records from record number recno
		 finish            all records are put; they are read from now on
						   (file: map the file)
		 save_index        the index of the records beside the file (brs.out),
						   called under analyze only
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
#include "atmos.h" /* flags */

typedef struct RHStore RHStore;

/* --- The layout of the blocks of the background records (Q-98), for a
	   store of the headed flavour (below): known before any record is
	   computed, from the flags of the wavelengths (the pre-pass,
	   backgroundFlagsPrepass), so that a record's place in the file does
	   not depend on the order in which the workers finish. A block is
	   what one writeBackground puts: the records of a wavelength (and
	   ray and direction) that lie together. first[b] is the record
	   number of its first record, nrec[b] their number; the blocks are
	   in the order of the record numbers, which have no gaps (the file
	   has: a block of 64 KiB or more starts on a 4 KiB boundary). fl is
	   the flags of the Nspect wavelengths. Made by backgroundLayout
	   (background.c); a store that keeps it copies it -- ---------- */

typedef struct RHBackgroundLayout {
	int          Nblock;
	int         *first, *nrec;
	long long    Nrec; /* the records of all blocks */
	int          Nspect;
	const flags *fl;
} RHBackgroundLayout;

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

	/* --- The flavour of a file store (Q-98): legacy, the file of a
		   keyword-file run (records from byte 0, in the order the workers
		   finish, the index in brs.out), or headed, that of a TOML run (a
		   header with the provenance and the flags of the wavelengths, the
		   records at offsets from the layout, no brs.out). rhAttachStores
		   sets it (headed = the run is a TOML one); the core makes the
		   layout (set before begin_write) only for a headed store, and
		   a headed file store needs it. The memory store is legacy -- --- */

	bool_t                    headed;
	const RHBackgroundLayout *layout;
};

/* --- The file store (rh_io, io/filestore.c): the program makes it
	   with rhAttachStores before the first Background() and the state
	   owns it from then on; the index beside the file (brs.out,
	   brs_xdr.c) is read and written by the store's own operations -- */

RHStore               *fileStoreCreate(void);
RHStore               *fileStoreFromFd(RHState *rh, int fd); /* a store over an open file (the unit tests) */
int                    fileStoreFd(const RHStore *st);       /* -1: no file */
RH_NODISCARD rh_status rhAttachStores(RHState *rh);
RH_NODISCARD rh_status writeBRS(RHState *rh);                     /* the file store's brs.out of the working directory */
RH_NODISCARD rh_status writeBRSTo(RHState *rh, const char *path); /* the same index, to path (rh_io, Q-78 c) */
RH_NODISCARD rh_status readBRS(RHState *rh, const char *who, const char *bgfile, bool_t for_ray);

/* --- The memory store (runtime/memstore.c): the records in the process,
	   a block per put -- ------------------------------------------- */

RHStore *memoryStoreCreate(void);

/* --- A store is freed with storeDestroy (close, free, *st = NULL; runtime/store.c) --- */

void storeDestroy(RHStore **st);

/* ------- The block store (Q-76 b): the weights of the PRD scattering
	   integral. The record store above did not fit: its records are
	   all Nspace values long and addressed by one number, written once
	   by whoever has the data. A line's weights are a block per
	   location of a size of its own (the number of weights depends on
	   the location's grid, and for each subordinate line of cross
	   redistribution there is one set of blocks), and each worker
	   handles a contiguous range of locations: it writes its blocks on
	   the first call of the atmosphere and every later call reads them
	   all, in the order of the locations. So the interface is by
	   location, through a cursor per worker.

	   The core keeps the sizes (prd_block of the line's state, which it
	   computes with the weights) and hands them in with set_sizes;
	   the file store makes the offsets from them and keeps the
	   windows of several MB per worker (the one big read or write per
	   window is what the disk and the OS cache handle well); the
	   memory store keeps a block per location and returns a pointer to
	   it.

	   The lifecycle, as scatter.c calls it:

		 begin        the store is empty and the file (if any) is made, at
					  the first call of a PRD line for an atmosphere
		 set_sizes    the sizes of the blocks of subordinate line sub (in
					  the order sub = 0, 1, ...); called every call
					  with the core's own array, which the store copies
		 open_range   a cursor for the locations kbeg .. kend - 1 of
					  subordinate line sub, to write (the call that
					  computes the weights) or to read
		 block        the weights of location k, which must be in the
					  range, in order (the pointer is valid until the next
					  call of block of the cursor); written in place
		 close_range  flush (write) and free the cursor; with flush FALSE
					  only free (after a failure)
		 finish       after the call that filled the store (the memory
					  store reports its size)
		 reset        discard everything (the call that filled the store
					  failed, or a new atmosphere); begin follows
		 close        release everything, including the implementation

	   Threads: the cursors of different ranges are used concurrently
	   (one per worker; the ranges do not overlap); begin, set_sizes,
	   finish, reset and close are called with nothing else in flight.
	   The operations that can fail make their own error (Fail, who
	   names the routine), with the texts of the code of before the
	   interface.

	   --------------------------                      ----------RH-- */

typedef float prdw_t; /* a stored folded weight */

typedef struct RHBlockStore RHBlockStore;

typedef struct RHBlockRange {
	RHBlockStore *st;
	int           sub, kbeg, kend;
	bool_t        write;
} RHBlockRange; /* the flavour's cursor starts with these */

typedef struct RHBlockStoreOps {
	const char *name; /* "file", "memory" */

	rh_status (*begin)(RHState *rh, RHBlockStore *st, const char *who, const char *file, const char *label,
					   int Nsub, int Nspace);
	void (*set_sizes)(RHBlockStore *st, int sub, const long *size);
	rh_status (*open_range)(RHState *rh, RHBlockStore *st, int sub, int kbeg, int kend, bool_t write,
							RHBlockRange **r);
	rh_status (*block)(RHState *rh, RHBlockRange *r, int k, const char *who, prdw_t **block);
	rh_status (*close_range)(RHState *rh, RHBlockRange **r, const char *who, bool_t flush);
	void (*finish)(RHState *rh, RHBlockStore *st);
	void (*reset)(RHBlockStore *st);
	void (*close)(RHBlockStore *st);
} RHBlockStoreOps;

struct RHBlockStore {
	const RHBlockStoreOps *ops;
	bool_t                 begun; /* begin was called and no reset since: the weights are being or have been made */
	int                    Nsub, Nspace;
	void                  *impl;
};

/* --- The flavours: the memory one is the core's (runtime/blockstore.c),
	   the file one rh_io's (io/prdfilestore.c), which the program hands
	   to the state with rhAttachStores (the factory below) -- ------- */

RHBlockStore *memoryBlockStoreCreate(void);
RHBlockStore *fileBlockStoreCreate(void);
void          blockStoreDestroy(RHBlockStore **st);

/* ------- The Imu store (Q-76 c): the specific intensity of angle-dependent
	   PRD (PRD_ANGLE_DEP = full), one row of Nspace doubles for every
	   (PRD wavelength, ray, direction), at the record
	   2 (PRDindex Nrays + mu) + to_obs. Written by the formal-solution
	   workers (each row by one worker, the rows of a call by whoever
	   solves that wavelength), read whole, all rows, by the calling
	   thread between the sweeps. Records are overwritten, never cleared:
	   the file flavour opens as the code before the interface did (no
	   O_TRUNC, the size of an older file is kept), the memory flavour is
	   one array, zero at the start.

		 open     start (IMU_OPEN_NEW: a new run's, made if need be;
				  IMU_OPEN_UPDATE, IMU_OPEN_INPUT: the file of an earlier
				  run, read-write or read-only: the file flavour only, the
				  memory flavour has none and fails: the program fills a
				  memory store from the file of the earlier run instead,
				  Q-77 b). Nrows
				  rows are addressed. Returns whether it worked (errno for
				  the file); the caller makes the error
		 put, get one row (Nspace doubles) by record number; whether it
				  worked (errno is set when it did not, for the message)
		 reset    release what is held (close the file, free the array);
				  open follows
		 close    release everything, including the implementation

	   Threads: put of different rows may run concurrently, get of any
	   row too between the sweeps; open, reset and close with nothing in
	   flight.

	   --------------------------                      ----------RH-- */

typedef struct RHImuStore RHImuStore;

enum { IMU_OPEN_NEW,
	   IMU_OPEN_UPDATE,
	   IMU_OPEN_INPUT };

typedef struct RHImuStoreOps {
	const char *name; /* "file", "memory" */

	bool_t (*open)(RHState *rh, RHImuStore *st, const char *path, int mode, long Nrows, int Nspace);
	bool_t (*put)(RHImuStore *st, long recno, const double *src);
	bool_t (*get)(RHImuStore *st, long recno, double *dst);
	void (*reset)(RHImuStore *st);
	void (*close)(RHImuStore *st);
} RHImuStoreOps;

struct RHImuStore {
	const RHImuStoreOps *ops;
	void                *impl;
};

RHImuStore *memoryImuStoreCreate(void);
RHImuStore *fileImuStoreCreate(void);
void        imuStoreDestroy(RHImuStore **st);

/* --- What the program gives the core to make its file stores with
	   (rhAttachStores, rh->solver->factories); NULL: the program has
	   none, and a state that asks for a file store fails -- ------- */

typedef struct {
	RHBlockStore *(*prd_weights)(void);
	RHImuStore *(*imu)(void);
} RHStoreFactories;

#endif /* !__STORE_H__ */

/* ------- end ---------------------------- store.h ----------------- */
