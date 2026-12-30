/* ------- file: -------------------------- options.h ---------------

	   The options object (Q-71, phase 5 of the library track): the
	   functions of src/model/options.c on rh->options (the type Options
	   is in inputs.h; RHState holds a pointer to it, Q-85). They read no
	   file; the TOML reader (readtoml.c) writes the values. The keyword
	   table of the legacy front end, its setters and checks are
	   rh-convert's (src/convert/legacykeywords.h, F-24 Q-163).

	   --------------------------                      ----------RH-- */

#ifndef RH_OPTIONS_H
#define RH_OPTIONS_H

#include "state.h"

/* optionsInit: the values at their defaults (as code: the TOML reader
	   runs no setter, F-24 Q-162); keySet all KEY_UNSET
   optionsFinish: optionsDerive, once per options object (RH_E_STATE
	   for a second call); the TOML reader calls it after it wrote the
	   values and made its checks
   optionsDerive: the part of optionsFinish that is the same for every
	   front end: the defaults that depend on other values (the solver
	   limits, PRD_DAMPING, PRD_ITER_LIMIT, BACKGROUND_DOUBLE, the rays of
	   a 1-D vertical or Eddington set, formal_solution.source in 2-D and
	   3-D), the values the checks need as
	   they were given (Options.given) and the unit conversion; reads
	   keySet (what was given) and marks what it derives (rh-convert calls
	   it too). topology: that of the model
   optionsCopy: dst is a deep copy of src (the values, the lists, the strings the
	   entries own, the rays); dst is empty or an object optionsFree can free.
	   RH_E_NOMEM (recorded in rh) leaves dst partly built, and freeable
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
RH_NODISCARD rh_status optionsFinish(RHState *rh);
RH_NODISCARD rh_status optionsDerive(Options *options, enum Topology topology);
RH_NODISCARD rh_status optionsCopy(RHState *rh, Options *dst, const Options *src);

#endif /* RH_OPTIONS_H */

/* ------- end ---------------------------- options.h ---------------- */
