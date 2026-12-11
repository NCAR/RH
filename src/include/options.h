/* ------- file: -------------------------- options.h ---------------

	   The keyword schema as an options object (Q-71, phase 5 of the
	   library track): the functions of src/model/options.c on
	   rh->options (the type Options is in inputs.h; RHState holds a
	   pointer to it, Q-85). They read no file; readInput (src/io/readkeywords.c,
	   the library rh_io) reads the keyword file and calls them.

	   --------------------------                      ----------RH-- */

#ifndef __OPTIONS_H__
#define __OPTIONS_H__

#include "state.h"

/* optionsInit: the table of keywords with their defaults, all unset
   optionsSet: record keyword = value (RH_E_INPUT if the value does not
	   fit in MAX_VALUE_LENGTH); an unknown keyword is a warning
   optionsSetQuiet: as optionsSet without the "Overriding default value"
	   warning, for a front end that has no such warning (the TOML reader);
	   optionsSetSynthesised: also quiet, for a keyword the front end sets
	   because legacy requires it, not because the file names it: set,
	   and marked in options.synthesised
   optionsFind: the table entry of a keyword, NULL if there is none
   optionsFinish: required keywords, the setters, defaults that depend
	   on others, checks and unit conversions
   optionsShow: the table to stderr (--show-keywords)
   optionsCopy: dst is a deep copy of src (the table, the lists, the strings the
	   entries own, the rays); dst is empty or an object optionsFree can free
   keywordTarget: the address of the target of a keyword in an options object
   optionsApply: the derived values (Q-85, part 2) from the finished options
   optionsFree: the lists of the options (species and Kurucz line lists,
	   Q-72); optionsInit frees what an earlier read left, freeRun the
	   last ones */
void                   optionsInit(RHState *rh);
void                   optionsFree(Options *o);
void                   optionsApply(RHState *rh);
RH_NODISCARD rh_status optionsSet(RHState *rh, const char *keyword, const char *value);
RH_NODISCARD rh_status optionsSetQuiet(RHState *rh, const char *keyword, const char *value);
RH_NODISCARD rh_status optionsSetSynthesised(RHState *rh, const char *keyword, const char *value);
const Keyword         *optionsFind(const RHState *rh, const char *keyword);
RH_NODISCARD rh_status optionsFinish(RHState *rh);
void                   optionsCopy(Options *dst, const Options *src);
void                   optionsShow(const RHState *rh);

/* The address of the target of a keyword (and of its value) in an options object */

static inline void *keywordTarget(Options *o, const Keyword *kw)
{
	return (char *) o + kw->offset;
}

static inline const void *keywordTargetConst(const Options *o, const Keyword *kw)
{
	return (const char *) o + kw->offset;
}

#endif /* !__OPTIONS_H__ */

/* ------- end ---------------------------- options.h ---------------- */
