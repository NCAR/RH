/* ------- file: -------------------------- tomlwrite.h --------------

	   Writing TOML (Q-72 b2, c): what --show-config (showconfig.c)
	   and --convert (convert.c) share, implemented in tomlwrite.c.

	   Library rh_io only: private to src/io.

	   --------------------------                      ----------RH-- */

#ifndef RH_TOMLWRITE_H
#define RH_TOMLWRITE_H

#include <stdio.h>

#include "tomlkeys.h"
#include "rh.h"
#include "atmos.h"
#include "inputs.h"

/* --- Whether a value was set in the input, is the default, or follows
	   from other keys or was synthesised by the reader -- ---------- */

enum marker { M_SET,
			  M_DEFAULT,
			  M_DERIVED };

typedef struct {
	bool_t      present; /* a value to print (not absent, applies) */
	bool_t      isList;  /* the Kurucz line lists: printed from the options, no text */
	bool_t      isWaves; /* ray.wavelengths: printed from the options, no text */
	char        text[MAX_LINE_SIZE];
	enum marker marker;
} Shown;

/* --- Values as TOML text: out of size bytes -- -------------------- */

void tomlFmtBool(char *out, size_t size, bool_t v);
void tomlFmtInt(char *out, size_t size, int v);
void tomlFmtFloat(char *out, size_t size, double v); /* shortest form that reads back */
void tomlFmtString(char *out, size_t size, const char *s);

/* --- The effective value of a key that maps one legacy keyword (the
	   field the keyword points to), dflt being an RHState after
	   optionsInit for the same geometry; the marker of a legacy
	   keyword -- ------------------------------------------------- */

void        tomlDescribeSimple(const RHState *rh, const RHState *dflt, const KeyDef *kd, Shown *s);
enum marker tomlMarkerOf(const RHState *rh, const char *legacy);
const char *tomlAngleName(const AngleSet *a);

/* --- The geometry and the solver method of the run, as the masks of
	   tomlkeys.h; the table of a full key name -- ------------------- */

int      tomlMethodMask(const RHState *rh);
unsigned tomlGeomMask(const RHState *rh);
void     tomlTableOfKey(const char *key, char *table, size_t size);

/* --- name = [ ... ] of [species], entries with only a file several to
	   a line; comment (NULL, or one per entry, each NULL or a text) is
	   put on a line of its own above its entry -- ------------------- */

void tomlPrintSpecies(FILE *out, const char *name, const SpeciesList *list,
					  const char *const *comment);

/* --- line_lists = [ "a", "b" ], one name to a line, each line commented
	   unless marker is M_SET -- ------------------------------------- */

void tomlPrintRays(FILE *out, const RayList *list, enum Topology topology);
void tomlPrintList(FILE *out, const char *name, const KuruczList *kl, enum marker marker);

#endif /* RH_TOMLWRITE_H */

/* ------- end ---------------------------- tomlwrite.h ------------- */
