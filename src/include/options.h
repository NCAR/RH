/* ------- file: -------------------------- options.h ---------------

	   The keyword schema as an options object (Q-71, phase 5 of the
	   library track): the functions of src/model/options.c on
	   rh->options (the type Options is in inputs.h; RHState holds a
	   pointer to it, Q-85). They read no file; readInput (src/io/readkeywords.c,
	   the library rh_io) reads the keyword file and calls them.

	   --------------------------                      ----------RH-- */

#ifndef RH_OPTIONS_H
#define RH_OPTIONS_H

#include "state.h"

/* optionsInit: the table of keywords with their defaults, all unset, and
	   the values at their defaults (as code: the TOML reader runs no
	   setter, F-24 Q-162); keySet all KEY_UNSET
   optionsSet: record keyword = value (RH_E_INPUT if the value does not
	   fit in MAX_VALUE_LENGTH) and mark its keys given (keySet); an
	   unknown keyword is a warning
   optionsSetSynthesised: quiet, for a keyword the front end sets
	   because legacy requires it, not because the file names it: set,
	   and its keys marked derived
   optionsFind: the table entry of a keyword, NULL if there is none
   optionsFinish: for a keyword file the required keywords and the
	   setters; for every run optionsDerive; and for a keyword file the
	   checks of the keywords against each other (optionsCheckLegacy,
	   in options.c; the TOML reader makes them itself, so a TOML run
	   skips them unless RH_CHECK_TOML_LEGACY=1, when a message of them is
	   an error). The TOML reader has written the values: for it this
	   is optionsDerive
   optionsDerive: the part of optionsFinish that is the same for every
	   front end: the defaults that depend on other values (the solver
	   limits, PRD_DAMPING, PRD_ITER_LIMIT, BACKGROUND_DOUBLE, the rays of
	   a 1-D vertical or Eddington set), the values the checks need as
	   they were given (Options.given) and the unit conversion; reads
	   keySet (what was given) and marks what it derives. topology:
	   that of the model
   optionsShow: the table to stderr (--show-keywords)
   optionsCopy: dst is a deep copy of src (the table, the lists, the strings the
	   entries own, the rays); dst is empty or an object optionsFree can free.
	   RH_E_NOMEM (recorded in rh) leaves dst partly built, and freeable
   keywordTarget: the address of the target of a keyword in an options object
   optionsApply: the derived values (Q-85, part 2) from the finished options
   optionsApplyState: those of them that belong to the state (a state made
	   on an existing model sets only these, Q-85 a4)
   optionsFree: the lists of the options (species and Kurucz line lists,
	   Q-72); optionsInit frees what an earlier read left
   optionsRetain, optionsRelease (Q-85 a4): the options are shared by the
	   states of a model and by the model, and reference counted: Retain
	   adds a reference and returns the object, Release drops one
	   (NULL-safe) and the last frees the lists (optionsFree) and the
	   block. The counts are plain integers, not thread-safe until the
	   states of one model run in threads of their own (Q-88/Q-89) */
void                   optionsInit(RHState *rh);
void                   optionsFree(Options *o);
Options               *optionsRetain(Options *o);
void                   optionsRelease(Options *o);
RH_NODISCARD rh_status optionsApply(RHState *rh);
RH_NODISCARD rh_status optionsApplyState(RHState *rh);
RH_NODISCARD rh_status optionsSet(RHState *rh, const char *keyword, const char *value);
RH_NODISCARD rh_status optionsSetSynthesised(RHState *rh, const char *keyword, const char *value);
const Keyword         *optionsFind(const RHState *rh, const char *keyword);
RH_NODISCARD rh_status optionsFinish(RHState *rh);
RH_NODISCARD rh_status optionsDerive(Options *options, enum Topology topology);
RH_NODISCARD rh_status optionsCopy(RHState *rh, Options *dst, const Options *src);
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

#endif /* RH_OPTIONS_H */

/* ------- end ---------------------------- options.h ---------------- */
