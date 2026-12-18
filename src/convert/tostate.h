/* ------- file: -------------------------- tostate.h ------------------

	   rh-convert --to-state[=FILE] (rh_convert, Q-107, Q-120; rh --convert --to-state is the same code): the files of a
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
#include "geometryprogram.h"

#define RAY_FILE_NAME_SIZE 256 /* the name of a ray file of ray mode, spectrum_<mu...> (Q-110) */

typedef struct ToState {
	bool_t forced; /* a check failed and --force went on */
	bool_t swap;   /* the J files are in the other byte order than this machine's */

	/* --- input.out, as read (haveInput: it could be) -- */

	bool_t haveInput;
	bool_t haveResults; /* the files of the results are all there: result.h5 is written */
	int    mo, prd, xrd, startJ, stokes, bpol;
	double metallicity;

	/* --- the ray files of ray mode that are converted (tostateray.c, Q-110): their names, in the order they are written */

	int Nrays;
	char (*rayName)[RAY_FILE_NAME_SIZE];
} ToState;

/* The whole of --to-state (tostaterun.c, Q-120): the model and the atmosphere of the keyword run built as a run builds them
   (rhProgramBuild), the checks below, the restart files, and state.h5, result.h5 and the ray files written. The state is that
   of a program for the geometry gp with the keyword file read (readInput); rh-convert and rh --convert --to-state call it */
RH_NODISCARD rh_status rhConvertToState(RHState *rh, const GeometryProgram *gp);

/* The checks that come before the restart files are read, once the model and the atmosphere are built: no angle-dependent
   PRD (the Imu of a keyword run is not in state.h5, F-17), the sizes of the J files, the byte order of J (input.out), the
   wavelength grid against spectrum.out, the temperature, microturbulence (and electron density where it is not iterated)
   against atmos.out. A failure is an error unless --force, which records it. */
RH_NODISCARD rh_status rhToStateCheck(RHState *rh, ToState *ts);

/* After rhReadRestart and rhReadRadrateRestart: the provenance (the files read, their hashes), initSolution, the radiative
   rates, state.h5 written and published */
RH_NODISCARD rh_status rhToStateFinish(RHState *rh, const GeometryProgram *gp, ToState *ts);

/* The results (tostateresult.c): input.out against the inputs, spectrum.out into the intensity arrays, the checks of the
   geometry and the flux against geometry.out and flux.out, and result.h5 written from the arrays with atmos.out and
   geometry.out put in. Those that check may be forced like the checks above. */
RH_NODISCARD rh_status rhToResultCheckInput(RHState *rh, ToState *ts);
RH_NODISCARD rh_status rhToResultSpectrum(RHState *rh, ToState *ts);
RH_NODISCARD rh_status rhToResultCheckGeometry(RHState *rh, ToState *ts);
RH_NODISCARD rh_status rhToResultCheckFlux(RHState *rh, ToState *ts);
RH_NODISCARD rh_status rhToResultWrite(RHState *rh, ToState *ts, H5Pending *h5set);

/* A check that failed: an error, or with --force a warning that goes on and records the failure in the provenance of the
   files (check_<check>) and forced. The detail is the message */
RH_NODISCARD rh_status rhToFailed(RHState *rh, ToState *ts, const char *check, const char *detail);

/* The ray files of ray mode (tostateray.c, Q-110): spectrum_* of the working directory (not the ASCII tables) are checked
   against the model (the exact size: wavelengths, columns, depth points, Stokes parameters; the direction in the head, the
   name, the wavelength indices) before anything is written; rhToRaysWrite reads them again and adds a group to each to
   the file converted_rays.h5 (in the directory of the state file), which is published with the others. A file that cannot
   be a ray file of this model is an error --force does not go on after. rhToRaysFree at the end */
RH_NODISCARD rh_status rhToRaysCheck(RHState *rh, const GeometryProgram *gp, ToState *ts);
RH_NODISCARD rh_status rhToRaysWrite(RHState *rh, const GeometryProgram *gp, ToState *ts, H5Pending *h5set);
void                   rhToRaysFree(ToState *ts);

#endif /* !__TOSTATE_H__ */

/* ------- end ---------------------------- tostate.h ----------------- */
