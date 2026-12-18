/* ------- file: -------------------------- outputpath.h ------------

	   Where the outputs go (rh_io, Q-78 c): the directory of
	   [output] dir (input.outputDir, empty for the keyword file front
	   end) in front of the name of every file a run writes. The names
	   stay as the core stores them; the writers make the path when
	   they open the file. Not for the inputs, the files of an earlier
	   run (restart.*) nor the scratch files of the stores
	   (storage.*.file, PRD_*.dat, Imu.dat), which are in storage.dir
	   (Q-98; the working directory for the keyword file front end).

	   --------------------------                      ----------RH-- */

#ifndef __OUTPUTPATH_H__
#define __OUTPUTPATH_H__

#include "rh.h"
#include "inputs.h"

/* --- A name is at most MAX_VALUE_LENGTH - 1 characters, so is the
	   directory; the path has room for both and the slash -- ------- */

#define OUTPUT_PATH_LENGTH (2 * MAX_VALUE_LENGTH + 2)

/* --- The statistics of a run (statsio.h) -- ------------------------ */

#define STATS_DOT_OUT "stats.toml"

/* The path of the output name: name if there is no directory (empty, "."
   or "./") or name is absolute, else dir/name, in path[size]. RH_E_DATA (who is the routine
   named in the message) when it does not fit. */
RH_NODISCARD rh_status rhOutputPath(RHState *rh, const char *who, const char *name, char *path, size_t size);

/* The program checks output.dir before it computes anything: it exists, is
   a directory and can be written to (RH_E_INPUT, the text names dir). No
   directory: the working directory can be written to (the text says
   output directory "."; B-119). */
RH_NODISCARD rh_status rhCheckOutputDir(RHState *rh);

/* The path of a scratch file of a store (Q-98): name in storage.dir
   (input.storageDir; default output.dir), as rhOutputPath does it for an
   output. The file stores make it when they open the file. */
RH_NODISCARD rh_status rhStoragePath(RHState *rh, const char *who, const char *name, char *path, size_t size);

/* The program checks storage.dir when a store is a file one: as
   rhCheckOutputDir (the text says storage.dir). */
RH_NODISCARD rh_status rhCheckStorageDir(RHState *rh);

/* The J20.out that goes with the J file jpath (written or read): in the
   directory of jpath for a TOML run, "J20.out" of the working directory
   for the keyword file front end, as before. */
RH_NODISCARD rh_status rhJ20Path(RHState *rh, const char *who, const char *jpath, char *path, size_t size);

#endif /* !__OUTPUTPATH_H__ */

/* ------- end ---------------------------- outputpath.h ------------ */
