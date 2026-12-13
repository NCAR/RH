/* ------- file: -------------------------- scratchfile.h ------------

	   The header of the scratch files of a TOML run (Q-98, rh_io):
	   the background file, the PRD weight files and the Imu file start
	   with a header that says what they are, how their records are laid
	   out, and what they were made from, so that a later run can check
	   them before it reads them (the keyword file runs keep their
	   headerless files and brs.out). docs/OUTPUT.md and
	   tests/rhtest/scratch.py read the same layout.

	   Native byte order (the byte-order mark says which); every number
	   an unsigned 32-bit or 64-bit integer or a signed 32-bit one:

		 off  size  field
		   0    10  magic "RHSCRATCH\0" (6 zero bytes follow)
		  16     4  version (SCRATCH_VERSION)
		  20     4  kind: 1 background, 2 prd_weights, 3 imu
		  24     4  byte-order mark 0x01020304
		  28     4  value size in bytes (4 or 8)
		  32     4  etaexp (background: the emissivities are stored
					times 2^etaexp), signed
		  36     4  header size in bytes (the records start there)
		  40     8  record size in bytes (Nspace * value size; 0 for
					the PRD weights, whose blocks have sizes of their own)
		  48     8  record count: background, the records of all
					blocks; imu, the rows; prd_weights, the weights
					written. 0 until the file is finished: a file with
					0 is a run that did not end, and is refused on reuse
		  56     4  Nrays      (signed; layout ints of the background:
		  60     4  moving      the properties of the run that decide
		  64     4  Stokes      the shape of the blocks, as the layout
		  68     4  magneto_optical  record of brs.out had them)
		  72     4  Nspect (background; else 0)
		  76     4  Nspace
		  80    32  SHA-256 of the atmosphere (background)
		 112    32  SHA-256 of the wavelength grid
		 144    32  SHA-256 of the model files and the abundances
		 176    32  SHA-256 of the options that change the records
		 208    32  key: SHA-256 of the four above
		 240   Nspect bytes: per wavelength bit 0 hasline, bit 1
					ispolarized (background)
	   The header is padded with zero bytes to header size: 4096, or
	   the next multiple of 4096 above 240 + Nspect.

	   --------------------------                      ----------RH-- */

#ifndef __SCRATCHFILE_H__
#define __SCRATCHFILE_H__

#include <stdint.h>

#include "rh.h"
#include "atmos.h"

#define SCRATCH_MAGIC     "RHSCRATCH"
#define SCRATCH_VERSION   1
#define SCRATCH_BOM       0x01020304u
#define SCRATCH_FIXED     240
#define SCRATCH_ALIGN     4096
#define SCRATCH_BIG_BLOCK 65536 /* a block of this size or more starts on a SCRATCH_ALIGN boundary */
#define SCRATCH_HASH      32

enum { SCRATCH_BACKGROUND  = 1,
	   SCRATCH_PRD_WEIGHTS = 2,
	   SCRATCH_IMU         = 3 };

typedef struct {
	uint32_t version, kind, bom, valuesize, headersize, Nspect, Nspace;
	int32_t  etaexp, Nrays, moving, Stokes, magneto_optical;
	uint64_t recsize, reccount;
	uint8_t  atmosphere[SCRATCH_HASH], grid[SCRATCH_HASH], model[SCRATCH_HASH], options[SCRATCH_HASH], key[SCRATCH_HASH];
	uint8_t *fl;              /* [Nspect] (owned) */
	char     unreadable[512]; /* not in the file: the first named input file the provenance could not read, or "" */
} ScratchHeader;

/* --- The hashes of the input files, made once for a state: the store
	   keeps one and gives it to every provenance it makes -- ------ */

typedef struct {
	int    N, Nalloc;
	char **path;
	uint8_t (*digest)[32];
	char *tag;
} ScratchHashCache;

void scratchHashCacheFree(ScratchHashCache *cache);

size_t scratchHeaderSize(int Nspect);
void   scratchHeaderInit(ScratchHeader *h, int kind, int valuesize, int Nspect);
void   scratchHeaderFree(ScratchHeader *h);

/* --- Write the header at the start of the file (0 bytes of the records
	   are touched), read it back and check it as a header: magic,
	   version, byte order, the size of the file. A failure is made with
	   who and the path (Fail) --  ------------------------------------ */

RH_NODISCARD rh_status scratchHeaderWrite(RHState *rh, const char *who, int fd, const char *path, const ScratchHeader *h);
bool_t                 scratchHeaderSetCount(int fd, uint64_t count); /* the record count of the header only; no Fail */
RH_NODISCARD rh_status scratchHeaderRead(RHState *rh, const char *who, int fd, const char *path, ScratchHeader *h);

/* --- The provenance of the background of this run: the layout ints,
	   the four hashes and the key, into h (the flags are the caller's) -- */

RH_NODISCARD rh_status scratchBackgroundProvenance(RHState *rh, const char *who, ScratchHeader *h, ScratchHashCache *cache);

/* --- Whether the file of header file fits a run of header run, else the
	   status, with a message that names what differs. what: "the
	   background file", path for the message; for_ray: ray mode -- --- */

RH_NODISCARD rh_status scratchBackgroundCheck(RHState *rh, const char *who, const char *path, const ScratchHeader *file,
											  const ScratchHeader *run, bool_t for_ray);

/* --- SHA-256 of the bytes of a file; FALSE if it cannot be opened. A
	   file above 256 MiB is not read: its size is hashed instead, and
	   *unhashed is set -- ------------------------------------------- */

bool_t scratchHashFile(const char *path, uint8_t out[SCRATCH_HASH], bool_t *unhashed);

/* --- The hash of a named input file through a cache (NULL: none): the
	   tag says what d is: 'f' the bytes of the file, 'u' its path and
	   size (above the limit), 'a' the file cannot be opened (d is not
	   set), 'n' no name. The provenance of the HDF5 files (Q-99) uses it -- */

char scratchInputDigest(ScratchHashCache *cache, const char *path, uint8_t d[SCRATCH_HASH]);

#endif /* !__SCRATCHFILE_H__ */

/* ------- end ---------------------------- scratchfile.h ------------ */
