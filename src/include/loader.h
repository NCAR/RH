/* ------- file: -------------------------- loader.h ----------------

	   The loader (Q-146): how the readers of model data get their
	   bytes. The core opens no file; a reader asks the loader of the
	   state for a name, as the core resolves it (relative to the working
	   directory of the client, data.dir for the tables), and parses the
	   bytes it gets. The loader is the client's: the library API takes
	   it on the env (rh_env_set_loader, include/rh/rh.h), the programs
	   install the one that reads files (fileloader.c of rh_io_read).

	   RHBuf is a loaded name read in memory: bufOpen, bufClose and the
	   readers of lines, tokens and bytes (loadbuf.c). No FILE, no fmemopen.
	   --                                              -------------- */

#ifndef RH_LOADER_H
#define RH_LOADER_H

#include <stddef.h>

#include "rh.h"

struct RHState;

typedef struct RHLoader {
	rh_load_fn    load; /* NULL: no loader; the readers then fail with RH_E_STATE */
	rh_release_fn release;
	void         *user;
} RHLoader;

typedef struct RHBuf {
	const char *data; /* what the loader gave: NUL termination is not promised */
	size_t      size, pos;
	RHLoader    loader; /* to release it with */
} RHBuf;

/* --- Loads name into *b. 0: done; else an errno value (also left in
	   errno), the loader's, or ENOSYS if the state has no loader. A
	   loader that gives no bytes (data NULL) gives an empty buffer --- */

int  bufOpen(const RHLoader *loader, const char *name, RHBuf *b);
void bufClose(RHBuf *b);

/* --- fgets on the buffer: reads at most n - 1 bytes, up to and
	   including a newline, and ends s with a NUL; NULL at the end -- */

char *bufGets(char *s, int n, RHBuf *b);
int   bufGetc(RHBuf *b); /* the next byte, EOF at the end */
void  bufRewind(RHBuf *b);
#define bufEof(b) ((b)->pos >= (b)->size) /* as feof after a read: the end was reached */

/* --- The "%lf" of fscanf: 1 if a number was read into *x, 0 if not; leaves
	   the buffer behind the number -- ------------------------------ */

int bufScanDouble(RHBuf *b, double *x);

/* --- The lines of the formatted input files (readlines.c has the same
	   for a FILE): inputs.h says what a line is. NULL length: not wanted -- */

RH_NODISCARD rh_status bufGetLineOrEOF(struct RHState *rh, RHBuf *b, const char *file, const char *commentChar,
									   char *line, int *length);
RH_NODISCARD rh_status bufGetLine(struct RHState *rh, RHBuf *b, const char *file, const char *commentChar,
								  char *line);

#endif /* RH_LOADER_H */
