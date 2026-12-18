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

#ifndef __TOMLKEYS_H__
#define __TOMLKEYS_H__

typedef enum { K_BOOL,
			   K_INT,
			   K_FLOAT,
			   K_STRING,
			   K_ENUM,
			   K_STRLIST,
			   K_INTLIST } KType;

typedef struct {
	const char *toml;   /* the value in the file, lower case */
	const char *legacy; /* the value of the legacy keyword */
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

typedef struct {
	const char    *key; /* the full name, solver.anderson.depth */
	KType          type;
	const char    *legacy; /* the keyword, NULL for a special key */
	const EnumVal *enums;  /* K_ENUM */
	unsigned       geom;   /* 0: every geometry */
	int            flags;
} KeyDef;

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

/* The index of a key in tomlKeys, -1 if there is none; the table
   definition of a name, NULL if it is no table */
int             tomlKeyIndex(const char *key);
const TableDef *tomlTable(const char *name);

/* The value of the TOML enumeration of key (a K_ENUM) that has this
   code, NULL if none; the code of a legacy default string (the first
   value for an unknown one, as the legacy PRD_ANGLE_DEP = FALSE) */
const EnumVal *tomlEnumByCode(const KeyDef *key, int code);
int            tomlEnumLegacyCode(const KeyDef *key, const char *legacy);

#endif /* !__TOMLKEYS_H__ */

/* ------- end ---------------------------- tomlkeys.h -------------- */
