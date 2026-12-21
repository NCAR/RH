/* ------- file: -------------------------- fileloader.h ------------

	   The programs and the tests: a state that reads its model data from
	   files (include/rh/fileloader.h, src/io/fileloader.c, Q-146). The
	   core opens no file; whoever makes a state that reads must say how.
	   --                                              -------------- */

#ifndef RH_IO_FILELOADER_H
#define RH_IO_FILELOADER_H

#include "loader.h"
#include "rh/fileloader.h"
#include "state.h"

#define RH_FILE_LOADER {rh_file_load, rh_file_release, NULL}

static inline void rhUseFileLoader(RHState *rh)
{
	const RHLoader files = RH_FILE_LOADER;

	rh->loader = files;
}

#endif /* RH_IO_FILELOADER_H */
