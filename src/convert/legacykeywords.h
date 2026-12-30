/* ------- file: -------------------------- legacykeywords.h --------

	   The keyword table of the legacy front end (F-24, Q-163): rh-convert
	   reads a keyword file into the options object of the core through
	   it. The table, its setters (readvalue.c), the checks of the
	   keywords against each other (legacycheck.c) and --show-keywords
	   moved here from the core (src/model/options.c, src/io/readvalue.c),
	   which keeps no keyword table: rh reads TOML only, and the TOML
	   reader writes the fields itself. rh-convert makes one
	   LegacyKeywords and passes it to the reader (readInputKeywords)
	   and the conversion (convertConfig); nothing else reads it.

	   --------------------------                      ----------RH-- */

#ifndef RH_LEGACYKEYWORDS_H
#define RH_LEGACYKEYWORDS_H

#include <stddef.h>
#include <stdio.h>

#include "rh.h"
#include "inputs.h"

#define MAX_KEYWORD_LENGTH 32

enum keywordtype { KEYWORD_REQUIRED,
				   KEYWORD_DEFAULT,
				   KEYWORD_OPTIONAL };

typedef struct {
	char             keyword[MAX_KEYWORD_LENGTH], value[MAX_VALUE_LENGTH];
	bool_t           set;
	enum keywordtype type;
	size_t           offset; /* of the target in Options (offsetof): the table holds no address */
	rh_status (*setValue)(RHState *rh, char *value, void *pointer);
} Keyword;

/* --- The table: one entry per keyword, its value string as the file
	   gave it (or the default), and the target of its setter in the
	   options object of the state (rh->options) -- ------------------ */

#define RH_N_OPTIONS 96

typedef struct {
	Keyword keyword[RH_N_OPTIONS];
	int     Nkeyword;
} LegacyKeywords;

/* legacyKeywordsInit: the table with its defaults, all unset (the core's
	   optionsInit makes the values of the options; the two agree,
	   tests/unit/test_config.c)
   legacySet: record keyword = value (RH_E_INPUT if the value does not
	   fit in MAX_VALUE_LENGTH) and mark its keys given (Options.keySet,
	   through the keyword -> key table of legacykeywords.c); an unknown
	   keyword is a warning
   legacySetSynthesised: quiet, for a keyword the front end sets because
	   legacy requires it, not because the file names it: set, and its
	   keys marked derived
   legacyFind: the table entry of a keyword, NULL if there is none
   legacyFinish: the required keywords and the setters, the core's
	   optionsDerive, and the checks of the keywords against each other
	   (optionsCheckLegacy); runs once per options object
   legacyKeywordGiven: whether the keyword was given in the file (its
	   first key in keySet)
   legacyShow: the table to stderr (--show-keywords)
   legacyDataDefaults: the paths of the physics tables that a keyword
	   file may leave out, the files of ../../Atoms (Q-74), after
	   legacyKeywordsInit */
void                   legacyKeywordsInit(LegacyKeywords *lk);
RH_NODISCARD rh_status legacySet(RHState *rh, LegacyKeywords *lk, const char *keyword, const char *value);
RH_NODISCARD rh_status legacySetSynthesised(RHState *rh, LegacyKeywords *lk, const char *keyword, const char *value);
const Keyword         *legacyFind(const LegacyKeywords *lk, const char *keyword);
RH_NODISCARD rh_status legacyFinish(RHState *rh, LegacyKeywords *lk);
bool_t                 legacyKeywordGiven(const Options *options, const char *name);
void                   legacyShow(const LegacyKeywords *lk);
void                   legacyDataDefaults(RHState *rh, LegacyKeywords *lk);

/* The checks of a keyword file (legacycheck.c): refusals and warnings, no edits of the options; given holds what
   optionsDerive replaced. Nmessages counts the warnings */
RH_NODISCARD rh_status optionsCheckLegacy(RHState *rh, const LegacyKeywords *lk, const GivenValues *given, int *Nmessages);

/* The TOML document of the keyword file that was read (convert.c, CONFIG.md section 4), to out */
RH_NODISCARD rh_status convertConfig(RHState *rh, const LegacyKeywords *lk, FILE *out);

/* The address of the target of a keyword (and of its value) in an options object */

static inline void *keywordTarget(Options *o, const Keyword *kw)
{
	return (char *) o + kw->offset;
}

static inline const void *keywordTargetConst(const Options *o, const Keyword *kw)
{
	return (const char *) o + kw->offset;
}

/* --- The setters of the keywords (readvalue.c): the value string to the
	   type of the target (pointer), RH_E_INPUT for a value outside the
	   set -- -------------------------------------------------------- */

RH_NODISCARD rh_status setAngleSet(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setcharValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setboolValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setintValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setdoubleValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setstartValue(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setnesolution(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setsolver(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setStokesMode(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setPRDangle(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setThreadValue(RHState *rh, char *value, void *pointer);

RH_NODISCARD rh_status setSolverVariables(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setAndersonCoefficients(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setBgOperator(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setAndersonExtrapolate(RHState *rh, char *value, void *pointer);

RH_NODISCARD rh_status setInterpolate_2D(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status setInterpolate_3D(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status set_S_Interpolation(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status set_S_interpolation_longchar(RHState *rh, char *value, void *pointer);
RH_NODISCARD rh_status set_S_interpolation_stokes(RHState *rh, char *value, void *pointer);

#endif /* RH_LEGACYKEYWORDS_H */

/* ------- end ---------------------------- legacykeywords.h -------- */
