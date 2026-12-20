/* ------- file: -------------------------- rh/fileloader.h ---------

	   A loader that reads files (Q-146): for the clients of librh that
	   keep their model data in files, as RH does. The library opens no
	   file itself (rh_env_set_loader, rh/rh.h); this helper is outside
	   it, in the static library librh_fileloader (src/io/fileloader.c, ISO
	   C and POSIX, no other dependency).

		   rh_env_set_loader(env, rh_file_load, rh_file_release, NULL);

	   rh_file_load reads the whole file name (relative to the working
	   directory, as fopen does) into a block of memory that
	   rh_file_release frees; the errno value of the failure is
	   returned (ENOENT for a file that is not there, ...). user is not
	   used. Headers: <stddef.h> only.
	   --                                              -------------- */

#ifndef RH_FILELOADER_H
#define RH_FILELOADER_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

int  rh_file_load(void *user, const char *name, const void **data, size_t *size);
void rh_file_release(void *user, const void *data, size_t size);

#ifdef __cplusplus
}
#endif

#endif
