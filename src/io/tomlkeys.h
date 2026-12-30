/* ------- file: -------------------------- tomlkeys.h --------------

	   The keys of the TOML configuration (docs/CONFIG.md, Q-72 b2):
	   the table of keys of the schema that the reader
	   (readtoml.c) walks and --show-config (showconfig.c) prints,
	   written by hand from CONFIG.md section 3. A key that maps a
	   legacy keyword names it; the enumerations carry their legacy
	   value both ways, and the code of the target field, so that the
	   effective value can be turned back into the TOML string.

	   Library rh_io only: private to src/io.

	   --------------------------                      ----------RH-- */

#ifndef RH_TOMLKEYS_H
#define RH_TOMLKEYS_H

#include <stddef.h>

#include "rh.h"
#include "inputs.h"
#include "optionkeys.h"

typedef enum { K_BOOL,
			   K_INT,
			   K_FLOAT,
			   K_STRING,
			   K_ENUM,
			   K_STRLIST,
			   K_INTLIST } KType;

typedef struct {
	const char *toml;   /* the value in the file, lower case */
	const char *legacy; /* the value of the legacy keyword, NULL: none (a value of TOML only) */
	int         code;   /* the value of the target field */
} EnumVal;

/* --- The geometries a key or table exists in, and the solver methods
	   a table belongs to (0: every one) -- ------------------------- */

enum { G1   = 1,
	   G2   = 2,
	   G3   = 4,
	   GALL = 7 };
enum { MET_ANDERSON = 1,
	   MET_NG       = 2,
	   MET_FIXED    = 4,
	   MET_NEWTON   = 8 };

/* --- KF_ABSENT_NONE: the legacy value "none" is the key that is not
	   there (optional file names); KF_KMS: the effective value is
	   kept in m/s, the file's km/s is the value string; KF_SPECIAL:
	   the reader and --show-config treat the key in code, it has no
	   legacy keyword of its own (or more than one); KF_ABSENT_EMPTY:
	   the empty value is the key that is not there (none of the keys now;
	   was output.j_file, Q-78 c) -- ------------------------------------------------ */

enum { KF_ABSENT_NONE  = 1,
	   KF_KMS          = 2,
	   KF_SPECIAL      = 4,
	   KF_ABSENT_EMPTY = 8 };

/* --- A key and where its value goes (F-24, Q-162). A simple key has a
	   target in Options: offset and size of the field, whose type
	   follows from the key's: K_BOOL a bool_t, K_INT an int, K_FLOAT a
	   double, K_ENUM an enumeration (the field holds EnumVal.code; every
	   enumeration of a target is an int, tomlkeys.c asserts it),
	   K_STRING a char array of size bytes. The reader writes the value
	   of the document there, --show-config and --list-keys read it.
	   size 0: no target, the key is read and shown by code of its own
	   (a KF_SPECIAL key: the families of apply, readtoml.c) -- ------- */

typedef struct {
	const char    *key; /* the full name, solver.anderson.depth */
	KType          type;
	const char    *legacy; /* the keyword, NULL for a special key */
	const EnumVal *enums;  /* K_ENUM */
	unsigned       geom;   /* 0: every geometry */
	int            flags;
	size_t         offset, size; /* the target in Options; size 0: none */
} KeyDef;

#define TARGET(field) offsetof(Options, field), sizeof(((Options *) 0)->field)
#define NO_TARGET     0, 0

typedef struct {
	const char *name; /* the full name of the table, solver.ng.prd */
	unsigned    geom;
	int         methods; /* 0: with every solver method */
} TableDef;

typedef struct {
	const char *key; /* a key or table of a later step: not accepted yet */
	const char *step;
} LaterDef;

extern const KeyDef   tomlKeys[];
extern const int      tomlNkeys;
extern const TableDef tomlTables[];
extern const int      tomlNtables;
extern const LaterDef tomlLater[];

/* The target of a simple key in an options object (NULL for a key
   without one) */
void       *tomlKeyTarget(Options *o, const KeyDef *key);
const void *tomlKeyTargetConst(const Options *o, const KeyDef *key);

/* The index of a key in tomlKeys, -1 if there is none; the table
   definition of a name, NULL if it is no table */
int             tomlKeyIndex(const char *key);
const TableDef *tomlTable(const char *name);

/* The value of the TOML enumeration of key (a K_ENUM) that has this
   code, NULL if none */
const EnumVal *tomlEnumByCode(const KeyDef *key, int code);

#endif /* RH_TOMLKEYS_H */

/* ------- end ---------------------------- tomlkeys.h -------------- */
