/* Control of ctest librh_so_no_files_control (Q-149): a shared library that uses each kind of
   forbidden symbol. The check must fail on it and name them. Not part of the library; built as a
   shared library only for the control. The prototypes are written out so that no XDR header is
   needed. */
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <fcntl.h>

int  xdr_int(void *xdrs, int *ip);
void xdrmem_create(void *xdrs, char *addr, unsigned size, int op);

int controlUse(const char *path)
{
	struct stat st;
	char        buf[16];
	int         n = 0;
	FILE       *f = fopen(path, "r");
	FILE       *m = fmemopen(buf, sizeof buf, "r");

	n += (f != NULL) + (m != NULL);
	n += stat(path, &st);
	n += open(path, O_RDONLY);
	xdrmem_create(buf, buf, sizeof buf, 0);
	n += xdr_int(buf, &n);
	free(malloc(1));
	return n;
}
