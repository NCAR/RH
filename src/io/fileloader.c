/* ------- file: -------------------------- fileloader.c ------------

	   The loader that reads files (include/rh/fileloader.h, Q-146):
	   outside librh.so, in the static library librh_fileloader that the
	   programs and the C tests link. No RH header: a client may take
	   this file as it is.
	   --                                              -------------- */

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>

#include "rh/fileloader.h"

int rh_file_load(void *user, const char *name, const void **data, size_t *size)
{
	FILE  *fp;
	char  *bytes = NULL, *grown;
	size_t used = 0, alloc = 0, n;

	(void) user;
	if ((fp = fopen(name, "rb")) == NULL) return (errno != 0) ? errno : ENOENT;
	for (;;) {
		if (used == alloc) {
			alloc = (alloc == 0) ? 65536 : 2 * alloc;
			grown = (char *) realloc(bytes, alloc);
			if (grown == NULL) {
				free(bytes);
				fclose(fp);
				return ENOMEM;
			}
			bytes = grown;
		}
		n = fread(bytes + used, 1, alloc - used, fp);
		used += n;
		if (n == 0) break;
	}
	if (ferror(fp)) {
		int err = (errno != 0) ? errno : EIO;

		free(bytes);
		fclose(fp);
		return err;
	}
	fclose(fp);
	*data = bytes;
	*size = used;
	return 0;
}

void rh_file_release(void *user, const void *data, size_t size)
{
	(void) user;
	(void) size;
	free((void *) data);
}
