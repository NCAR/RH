/* ------- file: -------------------------- xdrdecode.c -------------

	   The XDR decoder of the model inputs (xdrdecode.h, Q-147). No
	   library: the encoding is big endian, four bytes per int, eight per
	   double (IEEE 754, the byte order of the number reversed), strings
	   padded with zeros to a multiple of four bytes.
	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "xdrdecode.h"

void rhXdrInit(RHXdr *x, const void *data, size_t size)
{
	x->data = (const unsigned char *) data;
	x->size = size;
	x->pos  = 0;
}

size_t rhXdrPos(const RHXdr *x)
{
	return x->pos;
}

static uint32_t be32(const unsigned char *p)
{
	return ((uint32_t) p[0] << 24) | ((uint32_t) p[1] << 16) | ((uint32_t) p[2] << 8) | (uint32_t) p[3];
}

bool_t rhXdrInt(RHXdr *x, int *v)
{
	uint32_t u;

	if (x->size - x->pos < 4) return FALSE;
	u = be32(x->data + x->pos);
	x->pos += 4;
	*v = (int) (int32_t) u; /* two's complement */
	return TRUE;
}

bool_t rhXdrDouble(RHXdr *x, double *v)
{
	uint64_t u;

	if (x->size - x->pos < 8) return FALSE;
	u = ((uint64_t) be32(x->data + x->pos) << 32) | (uint64_t) be32(x->data + x->pos + 4);
	x->pos += 8;
	memcpy(v, &u, sizeof(*v)); /* IEEE double, as the machine has it */
	return TRUE;
}

bool_t rhXdrDoubles(RHXdr *x, double *v, size_t n)
{
	size_t k;

	if (n > (x->size - x->pos) / 8) return FALSE; /* the bytes first: nothing is half read */
	for (k = 0; k < n; k++) (void) rhXdrDouble(x, &v[k]);
	return TRUE;
}

bool_t rhXdrCountedString(RHXdr *x, char **s, size_t *length)
{
	/* --- The writer (xdr_counted_string of xdrutil.c): the length as an XDR
		   short (4 bytes), then, if it is not 0, an XDR string with that as
		   its largest length: a 4-byte count, the characters, zeros up to a
		   multiple of 4. The count may not be larger than the length. -- */

	int    shortLength, count;
	size_t padded;
	RHXdr  save = *x;
	char  *text;

	*s = NULL;
	if (length != NULL) *length = 0;
	if (!rhXdrInt(x, &shortLength) || shortLength < 0 || shortLength > 32767) goto fail;
	count = 0;
	if (shortLength > 0) {
		if (!rhXdrInt(x, &count) || count < 0 || count > shortLength) goto fail;
		padded = ((size_t) count + 3) & ~(size_t) 3;
		if (x->size - x->pos < padded) goto fail;
	} else
		padded = 0;
	text = (char *) malloc((size_t) shortLength + 1);
	if (text == NULL) goto fail;
	memcpy(text, x->data + x->pos, (size_t) count);
	memset(text + count, 0, (size_t) shortLength + 1 - (size_t) count);
	x->pos += padded;
	*s = text;
	if (length != NULL) *length = (size_t) count;
	return TRUE;

fail:
	*x = save;
	return FALSE;
}
