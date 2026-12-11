/* ------- file: -------------------------- collision_file.h --------

	   The collision section of a model atom file for the unit tests
	   of the collision rates (Q-74 b): the program parses it
	   (parseCollisionData, rh_io), the core makes the atom's records
	   from the parsed ones (buildCollisionData). This is what
	   readCollisionData did in one call.

	   --------------------------                      ----------RH-- */

#ifndef __COLLISION_FILE_H__
#define __COLLISION_FILE_H__

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "species.h"

static rh_status readCollisionData(RHState *rh, Atom *atom, FILE *fp)
{
	ParsedCollision pc;
	rh_status       status;

	memset(&pc, 0, sizeof(pc));
	status = parseCollisionData(rh, atom->ID, "the collision data", fp, &pc);
	if (status == RH_OK) status = buildCollisionData(rh, atom, &pc);
	freeParsedCollision(rh, &pc);
	return status;
}

#endif /* !__COLLISION_FILE_H__ */
