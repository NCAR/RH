/* ------- file: -------------------------- collision_file.h --------

	   The collision section of a model atom file for the unit tests
	   of the collision rates (Q-74 b): the program parses it
	   (parseCollisionData, rh_io), the core makes the atom's records
	   from the parsed ones (buildCollisionData). This is what
	   readCollisionData did in one call.

	   --------------------------                      ----------RH-- */

#ifndef RH_TEST_COLLISION_FILE_H
#define RH_TEST_COLLISION_FILE_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "species.h"

static rh_status readCollisionData(RHState *rh, Atom *atom, FILE *fp)
{
	ParsedCollision pc;
	rh_status       status;
	RHBuf           buf;
	char           *bytes = (char *) malloc(1);
	size_t          size  = 0, n;
	char            chunk[4096];

	/* --- The parser reads a buffer (Q-146): the rest of the stream -- */

	while ((n = fread(chunk, 1, sizeof chunk, fp)) > 0) {
		bytes = (char *) realloc(bytes, size + n);
		memcpy(bytes + size, chunk, n);
		size += n;
	}
	memset(&buf, 0, sizeof(buf));
	buf.data = bytes;
	buf.size = size;
	memset(&pc, 0, sizeof(pc));
	status = parseCollisionData(rh, atom->ID, "the collision data", &buf, &pc);
	free(bytes);
	if (status == RH_OK) status = buildCollisionData(rh, atom, &pc);
	freeParsedCollision(rh, &pc);
	return status;
}

#endif /* RH_TEST_COLLISION_FILE_H */
