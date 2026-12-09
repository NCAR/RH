/* ------- file: -------------------------- initial_xdr.c -----------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Sep 22 15:54:37 2025 --

	   --------------------------                      ----------RH-- */

/* --- Reads and/or computes the initial solution (populations and/or
	   mean intensity J).

	   XDR (external data representation) version.

	   Possible options:

		 LTE_POPULATIONS    -- Assume LTE populations initially.
		 ZERO_RADIATION     -- Solve statistical equilibrium with
							   zero radiation field
		 OLD_POPULATIONS    -- Read old populations from file
		 OLD_POPS_AND_J     -- Read both old populations and J from file
		 ESCAPE_PROBABILITY -- Not yet implemented
		 OLD_J              -- Use mean intensities from previous solution
							   (Only implemented for wavelength_table).

	   --                                              -------------- */

#include <fcntl.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "accelerate.h"
#include "constant.h"
#include "statistics.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "prdh.h"
#include "geometryops.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- threadSlots.c ----------- */

void threadSlots(RHState *rh)
{
	register int n;

	Atom     *atom;
	Molecule *molecule;

	/* --- The per-thread buffers of the active atoms and molecules
		   for the thread count of this solve (Q-67) --  -------------- */

	for (n = 0; n < rh->model.Nactiveatom; n++) {
		atom = rh->model.activeatoms[n];
		if (atomState(rh, atom)->Nrhth == rh->model.input.Nthreads) continue;
		freeThreadBuffers(rh, atomState(rh, atom)->rhth, atomState(rh, atom)->Nrhth, atom->Nlevel);
		free(atomState(rh, atom)->rhth);
		atomState(rh, atom)->rhth  = (rhthread *) callocOrAbort(rh->model.input.Nthreads, sizeof(rhthread));
		atomState(rh, atom)->Nrhth = rh->model.input.Nthreads;
	}
	for (n = 0; n < rh->model.Nactivemol; n++) {
		molecule = rh->model.activemols[n];
		if (moleculeState(rh, molecule)->Nrhth == rh->model.input.Nthreads) continue;
		freeThreadBuffers(rh, moleculeState(rh, molecule)->rhth, moleculeState(rh, molecule)->Nrhth, 0);
		free(moleculeState(rh, molecule)->rhth);
		moleculeState(rh, molecule)->rhth  = (rhthread *) callocOrAbort(rh->model.input.Nthreads, sizeof(rhthread));
		moleculeState(rh, molecule)->Nrhth = rh->model.input.Nthreads;
	}
}
/* ------- end ---------------------------- threadSlots.c ----------- */

/* ------- begin -------------------------- freshSolve.c ------------ */

static void freeSolveArrays(RHState *rh)
{
	/* --- The arrays initSolution makes for a solve, freed when the
		   next solve makes them again (Q-68), whether or not that one
		   starts from scratch: they are made new below either way -- */

	freeMatrixClear(rh, (void ***) &rh->solver.radiation.J);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.J20);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.Jgas);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.v_los);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.I);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.Stokes_Q);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.Stokes_U);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.Stokes_V);
	freeJgasLocks(rh);
}

static rh_status freshSolve(RHState *rh)
{
	register int kr, la, k, nact;

	int              Nlamu;
	Atom            *atom;
	AtomicLine      *line;
	TransitionState *ls;

	/* --- A solve starts from scratch (Q-67): what an earlier solve on
		   this instance left is set back to what a new process has.
		   With rh->solver.warmStart (a client's choice) the state is
		   kept; the buffers sized by the thread count and the
		   atmosphere and the configured Stokes mode are not state and
		   are made again anyway --                      -------------- */

	RH_TRY(restoreStokesMode(rh));
	freeOpacityPool(rh);
	threadSlots(rh);
	if (rh->solver.outer.warmStart) return RH_OK;

	/* --- Counters and notes of the run --          -------------- */

	rh->solver.outer.Gcount = 0;
	resetWork(rh);
	rh->error.exitFlags                  = 0;
	rh->solver.chemequil.chemLastChange  = 0.0;
	rh->solver.redistribute.dampingNoted = FALSE;

	/* --- The background scattering's memory per wavelength (made
		   again by bgScatterSetup in initScatter) --    -------------- */

	free(rh->solver.bgscatter.pending);
	free(rh->solver.bgscatter.linear);
	free(rh->solver.bgscatter.kappa);
	rh->solver.bgscatter.pending = NULL;
	rh->solver.bgscatter.linear  = NULL;
	rh->solver.bgscatter.kappa   = NULL;
	rh->solver.bgscatter.Nlinear = 0;
	memset(&rh->solver.bgscatter.stats, 0, sizeof(rh->solver.bgscatter.stats));

	/* --- PRD: rho back to 1 (CRD), as Profile() starts it, and no Ng
		   history; the weights stay with the atmosphere -- ------- */

	for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
		atom = rh->model.activeatoms[nact];
		for (kr = 0; kr < atom->Nline; kr++) {
			line = &atom->line[kr];
			if (!line->PRD) continue;
			ls = lineState(rh, line);
			if (ls->rho_prd != NULL) {
				Nlamu = (rh->model.input.PRD_angle_dep == PRD_ANGLE_DEP)
							? 2 * rh->model.rays.Nrays * line->Nlambda
							: line->Nlambda;
				for (la = 0; la < Nlamu; la++)
					for (k = 0; k < rh->atmos.Nspace; k++) ls->rho_prd[la][k] = 1.0;
			}
			if (ls->Ng_prd != NULL) {
				NgFree(rh, ls->Ng_prd);
				ls->Ng_prd = NULL;
			}
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- freshSolve.c ------------ */

/* ------- begin -------------------------- imuRestartFills.c ------- */

bool_t imuRestartFills(RHState *rh)
{
	/* --- Whether the Imu of a restart reaches the store through the
		   program (rhReadRestart) instead of the store opening the file
		   of the earlier run: a memory store always; the file store only
		   when the run writes another Imu.dat than the file it restarts
		   from (that file stays untouched), and not in ray mode, which
		   writes no Imu and reads the restart file in place -- ------- */

	if (rh->model.input.startJ != OLD_J) return FALSE;
	if (rh->model.input.imu_store == IMU_STORE_MEMORY) return TRUE;
	return rh->solver.radiation.updateJ && strcmp(rh->model.input.ImuRestartFile, IMU_FILENAME) != 0;
}
/* ------- end ---------------------------- imuRestartFills.c ------- */

/* ------- begin -------------------------- imuRowCount.c ----------- */

long imuRowCount(RHState *rh)
{
	/* --- The rows of the Imu store: 2 Nrays per PRD wavelength --- */

	long Nrows = 0;
	int  nspect;

	for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
		if (containsPRDline(rh, &rh->model.spectrum.as[nspect])) Nrows += 2L * rh->model.rays.Nrays;
	return Nrows;
}
/* ------- end ---------------------------- imuRowCount.c ----------- */

/* ------- begin -------------------------- initSolution.c ---------- */

rh_status initSolution(RHState *rh)
{
	const char   routineName[] = "initSolution";
	register int k, i, ij, nspect, n, nact, mu;

	char             permission[3];
	int              la, j, Nsr, Nplane, index;
	double           gijk, wla, twohnu3_c2, hc_k, twoc, fourPI;
	Atom            *atom;
	Molecule        *molecule;
	ActiveSet       *as;
	AtomicLine      *line;
	AtomicContinuum *continuum;
	rh_status        status = RH_OK;

	getCPU(rh, 2, TIME_START, NULL);

	RH_TRY(freshSolve(rh));
	freeSolveArrays(rh);

	/* --- Space for angle-averaged mean intensity, and for the
		   anisotropy if we do background polarization. A restart
		   (STARTING_J = OLD_J) takes the matrices the program read
		   from the files of the earlier run (rhReadRestart, Q-77 b):
		   adopted, not copied -- ------------------------------------- */

	if (rh->model.input.startJ == OLD_J) {
		if (rh->solver.radiation.J_restart == NULL || (rh->model.input.backgr_pol && rh->solver.radiation.J20_restart == NULL))
			return Fail(rh, RH_E_STATE, routineName,
						"The mean intensity of an earlier run (STARTING_J = OLD_J) was not read: the program reads"
						" it before initSolution (rhReadRestart)");
		rh->solver.radiation.J         = rh->solver.radiation.J_restart;
		rh->solver.radiation.J_restart = NULL;
		if (rh->model.input.backgr_pol) {
			rh->solver.radiation.J20         = rh->solver.radiation.J20_restart;
			rh->solver.radiation.J20_restart = NULL;
		}
	} else {
		RH_TRY(allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->atmos.Nspace, &rh->solver.radiation.J));
		if (rh->model.input.backgr_pol)
			RH_TRY(allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->atmos.Nspace, &rh->solver.radiation.J20));
	}

	/* --- For the PRD angle approximation we need to store J in
		   the gas frame --                              -------------- */

	if (rh->model.input.PRD_angle_dep == PRD_ANGLE_APPROX &&
		rh->model.NPRDactive > 0) {

		RH_TRY(allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->atmos.Nspace, &rh->solver.radiation.Jgas));
		RH_TRY(initJgasLocks(rh));
		RH_TRY(allocMatrixDouble(rh, rh->model.rays.Nrays, rh->atmos.Nspace, &rh->solver.radiation.v_los));

		/* --- Calculate line of sight velocity --         -------------- */

		for (mu = 0; mu < rh->model.rays.Nrays; mu++) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				rh->solver.radiation.v_los[mu][k] = rh->ops->vproject(rh, k, mu); // / vbroad[k];
			}
		}

		/* --- Interpolation weights of rho and Jgas, unless they are
			   computed when needed (PRDH_LIMIT_MEM) --  -------------- */

		RH_TRY(initPRDhTables(rh));
	}

	/* --- Allocate space for the emergent intensity --  -------------- */

	switch (rh->model.topology) {
	case ONE_D_PLANE:
		RH_TRY(allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->model.rays.Nrays, &rh->solver.radiation.I));
		if (rh->atmos.Stokes || rh->model.input.backgr_pol) {
			RH_TRY(allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->model.rays.Nrays, &rh->solver.radiation.Stokes_Q));
			RH_TRY(allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->model.rays.Nrays, &rh->solver.radiation.Stokes_U));
			RH_TRY(allocMatrixDouble(rh, rh->model.spectrum.Nspect, rh->model.rays.Nrays, &rh->solver.radiation.Stokes_V));
		}
		break;
	case TWO_D_PLANE:
		Nsr = rh->model.spectrum.Nspect * rh->model.rays.Nrays;
		RH_TRY(allocMatrixDouble(rh, Nsr, rh->atmos.N[0], &rh->solver.radiation.I));
		if (rh->atmos.Stokes || rh->model.input.backgr_pol) {
			RH_TRY(allocMatrixDouble(rh, Nsr, rh->atmos.N[0], &rh->solver.radiation.Stokes_Q));
			RH_TRY(allocMatrixDouble(rh, Nsr, rh->atmos.N[0], &rh->solver.radiation.Stokes_U));
			RH_TRY(allocMatrixDouble(rh, Nsr, rh->atmos.N[0], &rh->solver.radiation.Stokes_V));
		}
		break;
	case THREE_D_PLANE:
		Nsr    = rh->model.spectrum.Nspect * rh->model.rays.Nrays;
		Nplane = rh->atmos.N[0] * rh->atmos.N[1];
		RH_TRY(allocMatrixDouble(rh, Nsr, Nplane, &rh->solver.radiation.I));
		if (rh->atmos.Stokes || rh->model.input.backgr_pol) {
			RH_TRY(allocMatrixDouble(rh, Nsr, Nplane, &rh->solver.radiation.Stokes_Q));
			RH_TRY(allocMatrixDouble(rh, Nsr, Nplane, &rh->solver.radiation.Stokes_U));
			RH_TRY(allocMatrixDouble(rh, Nsr, Nplane, &rh->solver.radiation.Stokes_V));
		}
		break;
	default:
		RH_ASSERT(rh, FALSE, routineName, "Unknown topology (%d)", rh->model.topology);
	}
	/* --- The descriptors of the files of J and J20 (writeSpectrum
		   opens them to write) -- --------------------------------- */

	rh->solver.radiation.fd_J   = -1;
	rh->solver.radiation.fd_J20 = -1;

	/* --- Look for Jgas and read, otherwise use spectrum.J --- ------- */

	if (rh->model.NPRDactive > 0 &&
		rh->model.input.PRD_angle_dep == PRD_ANGLE_APPROX) {

		if (rh->solver.radiation.Jgas_restart != NULL) {

			/* --- The program read Jgas.dat (jgasReadRestart, Q-76 d) -- */

			memcpy(&(rh->solver.radiation.Jgas[0][0]), &(rh->solver.radiation.Jgas_restart[0][0]),
				   (size_t) rh->model.spectrum.Nspect * rh->atmos.Nspace * sizeof(double));
			freeMatrixClear(rh, (void ***) &rh->solver.radiation.Jgas_restart);
			Message(rh, "Read spectrum.Jgas from file.");
		} else {

			/* --- No file --                                 -------------- */

			if (rh->commandline.restartJgas)
				Warning(rh, routineName, "Jgas.dat does not exist,setting spectrum.Jgas spectrum.J.");

			for (k = 0; k < rh->atmos.Nspace; k++) {
				for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
					rh->solver.radiation.Jgas[nspect][k] = rh->solver.radiation.J[nspect][k];
				}
			}
		}
	}

	/* --- Need storage for angle-dependent specific intensities for
		   angle-dependent PRD --                        -------------- */

	if (rh->model.NPRDactive > 0 &&
		rh->model.input.PRD_angle_dep == PRD_ANGLE_DEP) {

		RHImuStore *ist;
		const char *imuFile;
		int         mode = IMU_OPEN_NEW;
		long        Nrows;

		/* --- The store: the memory one is the core's, the file one the
			   program's (rhAttachStores); one made by an earlier solve is
			   released and opened again (Q-76 c). A restart in memory is
			   the program's: it made the store and filled it from the
			   file of the earlier run (rhReadRestart, Q-77 b) -- ------ */

		if (rh->solver.radiation.imu_store == NULL) {
			if (rh->model.input.imu_store == IMU_STORE_MEMORY)
				rh->solver.radiation.imu_store = memoryImuStoreCreate();
			else if (rh->solver.factories.imu != NULL)
				rh->solver.radiation.imu_store = rh->solver.factories.imu();
			else {
				status = Fail(rh, RH_E_STATE, routineName,
							  "The Imu has no file store: the program makes it (rhAttachStores)");
				goto failed;
			}
		}
		ist   = rh->solver.radiation.imu_store;
		Nrows = imuRowCount(rh);
		if (imuRestartFills(rh)) {
			if (!rh->solver.radiation.imu_restored) {
				status = Fail(rh, RH_E_STATE, routineName,
							  "The Imu of an earlier run (STARTING_J = OLD_J) was not read into the store: the program"
							  " fills it before initSolution (rhReadRestart)");
				goto failed;
			}
			rh->solver.radiation.imu_restored = FALSE;
		} else {
			ist->ops->reset(ist);
			if (rh->model.input.startJ == OLD_J) {
				if (rh->solver.radiation.updateJ) {
					strcpy(permission, "r+");
					mode = IMU_OPEN_UPDATE;
				} else {
					strcpy(permission, "r");
					mode = IMU_OPEN_INPUT;
				}
			} else {
				strcpy(permission, "w+");
			}

			/* --- The rows: 2 Nrays per PRD wavelength. A restart opens the
				   file of the earlier run (restart.imu_file), a new run its own -- */

			imuFile = (mode == IMU_OPEN_NEW) ? IMU_FILENAME : rh->model.input.ImuRestartFile;
			if (imuFile[0] == '\0') {
				status = Fail(rh, RH_E_STATE, routineName,
							  "The Imu of an earlier run (STARTING_J = OLD_J) has no file name: the front end sets it"
							  " (restart.imu_file)");
				goto failed;
			}
			if (!ist->ops->open(rh, ist, imuFile, mode, Nrows, rh->atmos.Nspace)) {
				status = Fail(rh, RH_E_DATA, routineName, "Unable to open %s file %s with permission %s",
							  (rh->solver.radiation.updateJ) ? "update" : "input", imuFile, permission);
				goto failed;
			}
		}
		/* --- Fill the index list that keeps track of the location
			   of intensity Imu in file spectrum.fd_Imu at wavelength
			   corresponding to nspect. --                 -------------- */

		free(rh->solver.radiation.PRDindex); /* an earlier solve's (Q-68) */
		rh->solver.radiation.PRDindex = (int *) mallocOrAbort(rh->model.spectrum.Nspect * sizeof(int));
		index                         = 0;
		for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
			if (containsPRDline(rh, &rh->model.spectrum.as[nspect])) {
				rh->solver.radiation.PRDindex[nspect] = index;
				index++;
			}
		}
	}
	if (rh->model.input.PRD_angle_dep == PRD_ANGLE_APPROX && rh->model.NPRDactive > 0) {

		/* --- Which wavelengths the PRD sub-iterations re-solve, and the
			   rows of Jgas_fixed (N-27) --                  -------------- */

		char *isPRD = (char *) mallocOrAbort(rh->model.spectrum.Nspect);

		for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++)
			isPRD[nspect] = containsPRDline(rh, &rh->model.spectrum.as[nspect]);
		status = initJgasRows(rh, isPRD);
		free(isPRD);
		if (status != RH_OK) goto failed;
	}
	for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
		atom = rh->model.activeatoms[nact];

		/* --- Allocate memory for the rate equation matrix -- ---------- */

		RH_TRY_GOTO(status, failed,
					allocMatrixDouble(rh, SQ(atom->Nlevel), rh->atmos.Nspace, &atomState(rh, atom)->Gamma));

		switch (atom->initial_solution) {
		case LTE_POPULATIONS:
			for (i = 0; i < atom->Nlevel; i++) {
				for (k = 0; k < rh->atmos.Nspace; k++)
					atomState(rh, atom)->n[i][k] = atomState(rh, atom)->nstar[i][k];
			}
			break;

		case ZERO_RADIATION:
			hc_k   = (HPLANCK * CLIGHT) / (KBOLTZMANN * NM_TO_M);
			twoc   = 2.0 * CLIGHT / CUBE(NM_TO_M);
			fourPI = 4.0 * PI;

			initGammaAtom(rh, atom, 1);

			/* --- Then add radiative contributions of active transitions --  */

			for (nspect = 0; nspect < rh->model.spectrum.Nspect; nspect++) {
				as = rh->model.spectrum.as + nspect;

				for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
					switch (as->art[nact][n].type) {
					case ATOMIC_LINE:
						line = as->art[nact][n].ptype.line;
						la   = nspect - line->Nblue;
						i    = line->i;
						j    = line->j;
						ij   = i * atom->Nlevel + j;

						if (la == 0) {
							for (k = 0; k < rh->atmos.Nspace; k++)
								atomState(rh, atom)->Gamma[ij][k] += line->Aji;
						}
						break;

					case ATOMIC_CONTINUUM:
						continuum = as->art[nact][n].ptype.continuum;
						la        = nspect - continuum->Nblue;
						i         = continuum->i;
						j         = continuum->j;
						ij        = i * atom->Nlevel + j;

						wla = fourPI * getwlambda_cont(continuum, la) /
							  continuum->lambda[la];
						twohnu3_c2 = twoc / CUBE(continuum->lambda[la]);
						for (k = 0; k < rh->atmos.Nspace; k++) {
							gijk = atomState(rh, atom)->nstar[i][k] / atomState(rh, atom)->nstar[j][k] *
								   exp(-hc_k / (continuum->lambda[la] * rh->atmos.T[k]));
							atomState(rh, atom)->Gamma[ij][k] += gijk * twohnu3_c2 *
																 continuum->alpha[la] * wla;
						}
						break;
					default:
						break;
					}
				}
			}
			/* --- Solve statistical equilibrium equations --  ------------ */

			RH_TRY_GOTO(status, failed,
						statEquil(rh, atom, (rh->model.input.isum == -1) ? 0 : rh->model.input.isum));
			break;

		case OLD_POPULATIONS:
			RH_TRY_GOTO(status, failed, restorePopulations(rh, atom));
			break;

		default:;
			break;
		}
		/* --- From here on the populations are the starting solution;
			   ChemicalEquilibrium() takes its neutral fraction from them
			   (N-36) --                                   -------------- */

		atomState(rh, atom)->popsInit = TRUE;
	}
	/* --- Now the molecules that are active --          -------------- */

	for (nact = 0; nact < rh->model.Nactivemol; nact++) {
		molecule = rh->model.activemols[nact];

		/* --- Calculate the LTE vibration level populations here. They
			   cannot be calculated yet in readMolecule since chemical
			   equilibrium has to be established first --  -------------- */

		for (i = 0; i < molecule->Nv; i++) {
			for (k = 0; k < rh->atmos.Nspace; k++)
				moleculeState(rh, molecule)->nvstar[i][k] = moleculeState(rh, molecule)->n[k] *
															moleculeState(rh, molecule)->pfv[i][k] / moleculeState(rh, molecule)->pf[k];
		}
		/* --- Allocate memory for the rate equation matrix -- ---------- */

		RH_TRY_GOTO(status, failed,
					allocMatrixDouble(rh, SQ(molecule->Nv), rh->atmos.Nspace, &moleculeState(rh, molecule)->Gamma));

		switch (molecule->initial_solution) {

		case LTE_POPULATIONS:
			for (i = 0; i < molecule->Nv; i++) {
				for (k = 0; k < rh->atmos.Nspace; k++)
					moleculeState(rh, molecule)->nv[i][k] = moleculeState(rh, molecule)->nvstar[i][k];
			}
			break;

		case OLD_POPULATIONS:
			RH_TRY_GOTO(status, failed, restoreMolPops(rh, molecule));
			break;

		default:;
		}

		/* --- Calculate collisions for molecule (must be done here because
			   rotation-vibration transitions are dominated by hydrogen and
			   H2 collisions for which chemical equilibrium needs to be
			   established first --                        -------------- */

		COcollisions(rh, molecule); /* only CO can be active (readMolecule, B-69) */
	}
	return RH_OK;

failed:
	/* --- The files opened here are closed; the arrays made here
		   belong to the run (phase 4) --                -------------- */

	freeMatrixClear(rh, (void ***) &rh->solver.radiation.Jgas_restart);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.J_restart);
	freeMatrixClear(rh, (void ***) &rh->solver.radiation.J20_restart);
	rh->solver.radiation.imu_restored = FALSE;
	if (rh->solver.radiation.imu_store != NULL) rh->solver.radiation.imu_store->ops->reset(rh->solver.radiation.imu_store);
	return status;
}
/* ------- end ---------------------------- initSolution.c ---------- */
