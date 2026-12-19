/* ------- file: -------------------------- loadbuf.c ---------------

	   Q-146: the bytes of a named input from the loader of the state,
	   and the readers of lines, tokens and bytes on them (loader.h).
	   The core opens no file; the readers of model data, which
	   fopen'ed the file and read it with fgets, fgetc and fscanf, ask
	   the loader and read the buffer.
	   --                                              -------------- */

#include <ctype.h>
#include <errno.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "loader.h"

/* ------- begin -------------------------- bufOpen.c --------------- */

int bufOpen(const RHLoader *loader, const char *name, RHBuf *b)
{
	const void *data = NULL;
	size_t      size = 0;
	int         err;

	memset(b, 0, sizeof(*b));
	if (loader == NULL || loader->load == NULL) {
		errno = ENOSYS;
		return ENOSYS;
	}
	err = loader->load(loader->user, name, &data, &size);
	if (err != 0) {
		errno = err;
		return err;
	}
	b->data   = (data != NULL) ? (const char *) data : "";
	b->size   = (data != NULL) ? size : 0;
	b->loader = *loader;
	if (data == NULL) b->loader.release = NULL;
	return 0;
}

void bufClose(RHBuf *b)
{
	/* --- (Twice is harmless: the loader's release is called once) -- */

	if (b->loader.release != NULL) b->loader.release(b->loader.user, b->data, b->size);
	memset(b, 0, sizeof(*b));
}
/* ------- end ---------------------------- bufOpen.c --------------- */

/* ------- begin -------------------------- bufGets.c --------------- */

int bufGetc(RHBuf *b)
{
	return (b->pos < b->size) ? (unsigned char) b->data[b->pos++] : EOF;
}

void bufRewind(RHBuf *b)
{
	b->pos = 0;
}

char *bufGets(char *s, int n, RHBuf *b)
{
	int count = 0;

	if (n <= 0 || b->pos >= b->size) return NULL;
	while (count < n - 1 && b->pos < b->size) {
		char c = b->data[b->pos++];

		s[count++] = c;
		if (c == '\n') break;
	}
	s[count] = '\0';
	return s;
}

int bufScanDouble(RHBuf *b, double *x)
{
	/* --- The token is copied: the bytes are not NUL terminated -- - */

	char   token[64], *end;
	size_t start, length;

	while (b->pos < b->size && isspace((unsigned char) b->data[b->pos])) b->pos++;
	start = b->pos;
	for (length = 0; start + length < b->size && length < sizeof(token) - 1 && !isspace((unsigned char) b->data[start + length]); length++)
		token[length] = b->data[start + length];
	token[length] = '\0';
	if (length == 0) return 0;
	*x = strtod(token, &end);
	if (end == token) return 0;
	b->pos = start + (size_t) (end - token);
	return 1;
}
/* ------- end ---------------------------- bufGets.c --------------- */

/* ------- begin -------------------------- bufGetLineOrEOF.c ------- */

/* --- The number of the line that starts at byte offset of the buffer,
	   counted from 1 -- -------------------------------------------- */

static long lineNumberAt(const RHBuf *b, size_t offset)
{
	long   number = 1;
	size_t k;

	for (k = 0; k < offset && k < b->size; k++)
		if (b->data[k] == '\n') number++;
	return number;
}

#define WHITE " \t\n\v\f\r"

rh_status bufGetLineOrEOF(RHState *rh, RHBuf *b, const char *file, const char *commentChar, char *line, int *length)
{
	/* --- As getLineOrEOF of readlines.c (which says what a line is),
		   on a buffer -- ------------------------------------------- */

	size_t n, count;
	int    c;

	if (length != NULL) *length = EOF;
	for (;;) {
		size_t start = b->pos;

		count = 0;
		while (count < MAX_LINE_SIZE - 1 && (c = bufGetc(b)) != EOF) {
			line[count++] = (char) c;
			if (c == '\n') break;
		}
		line[count] = '\0';
		if (count == 0) return RH_OK;
		n = strlen(line);

		if (line[count - 1] != '\n' && count == MAX_LINE_SIZE - 1) {
			c = bufGetc(b);
			if (c != '\n' && c != EOF) {
				int blank = (*line != *commentChar) && strspn(line, WHITE) == n && n == count &&
							c != '\0' && strchr(WHITE, c) != NULL;

				if (*line == *commentChar || blank) {
					/* a comment or a blank line of any length: skip the rest */

					while (blank && (c = bufGetc(b)) != '\n' && c != EOF)
						if (c == '\0' || strchr(WHITE, c) == NULL) blank = 0;
					if (*line == *commentChar)
						while (c != '\n' && c != EOF) c = bufGetc(b);
					if (*line == *commentChar || blank) continue;
				}
				return Fail(rh, RH_E_DATA, "getLine", "%s, line %ld: the line is longer than the %d characters that are read",
							file, lineNumberAt(b, start), MAX_LINE_SIZE - 1);
			}
		}
		if (*line != *commentChar && strspn(line, WHITE) < n) {
			if (length != NULL) *length = (int) n;
			return RH_OK;
		}
	}
}

rh_status bufGetLine(RHState *rh, RHBuf *b, const char *file, const char *commentChar, char *line)
{
	int       length;
	rh_status status = bufGetLineOrEOF(rh, b, file, commentChar, line, &length);

	if (status != RH_OK) return status;
	if (length == EOF) return Fail(rh, RH_E_DATA, "getLine", "Reached end of input file %s before all data was read", file);
	return RH_OK;
}
/* ------- end ---------------------------- bufGetLineOrEOF.c ------- */
