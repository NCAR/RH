/* ------- file: -------------------------- filehash.c --------------
	   The hash of an input file (scratchfile.h, Q-98). It was in scratchfile.c, then in
	   rh_io_read (Q-87 c); the only caller is the file store (scratchfile.c),
	   and librh.so reads no file, so it is in rh_io_write (Q-148).
	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>
#include <sys/stat.h>

#include "sha256.h"
#include "rh.h"
#include "scratchfile.h"

#define SCRATCH_HASH_LIMIT (256LL * 1024 * 1024)

bool_t scratchHashFile(const char *path, uint8_t out[SCRATCH_HASH], bool_t *unhashed)
{
	SHA256_CTX  c;
	struct stat st;
	FILE       *fp;
	uint8_t     buf[65536];
	size_t      n;

	*unhashed = FALSE;
	sha256_init(&c);
	if ((fp = fopen(path, "rb")) == NULL) return FALSE;
	if (fstat(fileno(fp), &st) != 0) {
		fclose(fp);
		return FALSE;
	}
	if ((long long) st.st_size > SCRATCH_HASH_LIMIT) {
		long long size = (long long) st.st_size;

		sha256_update(&c, (const BYTE *) path, strlen(path));
		sha256_update(&c, (const BYTE *) &size, sizeof(size));
		*unhashed = TRUE;
	} else {
		while ((n = fread(buf, 1, sizeof buf, fp)) > 0) sha256_update(&c, buf, n);
	}
	fclose(fp);
	sha256_final(&c, out);
	return TRUE;
}
