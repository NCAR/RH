/* ------- file: -------------------------- tostate.h ------------------

	   rh --convert --to-state[=FILE] (rh_io, Q-107): the files of a
	   keyword run that a restart reads (J.dat, J20.out, Jgas.dat, the
	   populations and radiative rates files, molecules.out) are read as a
	   legacy restart reads them and written to a state.h5 that a TOML
	   restart (restart.state_file = FILE, restart.j) takes the place of the
	   legacy restart with. The legacy front end builds the model and the
	   atmosphere from the inputs of the run; the mode stops where a
	   restart would start to iterate: after the restart records are read,
	   initSolution (which adopts J and the populations) and the radiative
	   rates restored, before initScatter (which iterates the background
	   scattering and rewrites J).

	   The hashes in the file describe the inputs as they are at conversion
	   time, which may differ from those of the old run: the file says so
	   (/provenance@inputs_vouched = 0, /provenance/converted), and
	   rhToStateCheck compares what the old run wrote (spectrum.out,
	   atmos.out, input.out) with what is built now.

	   --------------------------                      ----------RH-- */

#ifndef __TOSTATE_H__
#define __TOSTATE_H__

#include "rh.h"
#include "h5writers.h"

typedef struct ToState {
	bool_t forced; /* a check failed and --force went on */
	bool_t swap;   /* the J files are in the other byte order than this machine's */

	/* --- input.out, as read (haveInput: it could be) -- */

	bool_t haveInput;
	bool_t haveResults; /* the files of the results are all there: result.h5 is written */
	int    mo, prd, xrd, startJ, stokes, bpol;
	double metallicity;
} ToState;

/* The checks that come before the restart files are read, once the model and the atmosphere are built: no angle-dependent
   PRD (the Imu of a keyword run is not in state.h5, F-17), the sizes of the J files, the byte order of J (input.out), the
   wavelength grid against spectrum.out, the temperature, microturbulence (and electron density where it is not iterated)
   against atmos.out. A failure is an error unless --force, which records it. */
RH_NODISCARD rh_status rhToStateCheck(RHState *rh, ToState *ts);

/* After rhReadRestart and rhReadRadrateRestart: the provenance (the files read, their hashes), initSolution, the radiative
   rates, state.h5 written and published */
RH_NODISCARD rh_status rhToStateFinish(RHState *rh, ToState *ts);

/* The results (tostateresult.c): input.out against the inputs, spectrum.out into the intensity arrays, the checks of the
   geometry and the flux against geometry.out and flux.out, and result.h5 written from the arrays with atmos.out and
   geometry.out put in. Those that check may be forced like the checks above. */
RH_NODISCARD rh_status rhToResultCheckInput(RHState *rh, ToState *ts);
RH_NODISCARD rh_status rhToResultSpectrum(RHState *rh, ToState *ts);
RH_NODISCARD rh_status rhToResultCheckGeometry(RHState *rh, ToState *ts);
RH_NODISCARD rh_status rhToResultCheckFlux(RHState *rh, ToState *ts);
RH_NODISCARD rh_status rhToResultWrite(RHState *rh, ToState *ts, H5Pending *h5set);

#endif /* !__TOSTATE_H__ */

/* ------- end ---------------------------- tostate.h ----------------- */
