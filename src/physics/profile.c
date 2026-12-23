/* ------- file: -------------------------- profile.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 27 15:44:31 2024 --

	   --------------------------                      ----------RH-- */

/* --- Absorption profile for bound-bound transitions.

 Note: Since the transfer code in general allows overlapping
	   transitions we cannot use the symmetry property of the Gauss and
	   Voigt functions in the case of Zeeman shifts. This is
	   because the frequency points are not in general symmetrically
	   arranged around zero when lines overlap with other lines or
	   continua. Instead we have to store the line profile for both the
	   up- and down directions along a ray mu.

	   Naming convention for the profile functions (see for instance
	   J. Stenflo 1994, in "Solar Magnetic Fields", p. 108 & 115):

		 - phi & psi_pi refer to the unshifted \pi component.

		- {phi,psi}_sp refer to the \sigma^+ redshifted component
		   that is right-handed circularly polarized (i.e., the
		   rotation of the electric vector is clockwise in a fixed
		   plane, as seen by the observer).

		 - {phi,psi}_sm refer to the sigma^- blueshifted component
		   that is left-handed circularly polarized.

	   --                                              -------------- */

#include <fcntl.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "inputs.h"
#include "constant.h"
#include "statistics.h"
#include "error.h"
#include "parallel.h"
#include "geometryops.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- profileWorker.c -------- */

/* --- The absorption profile at one grid point depends only on that
	   point's own data, and its normalization wphi[k] (the line's record) is a sum
	   over wavelength, ray and direction at that same k. Workers
	   therefore get a contiguous range of grid points and run the
	   whole loop nest on it, which keeps every wphi[k] summed in the
	   same order as in a serial run. In the conservative-memory mode
	   one row of the profile is shared and written to file after each
	   (wavelength, ray, direction), so that mode only ever uses a
	   single worker.

	   The profiles are stored in single precision (M-1). Each value
	   is summed over components in double and rounded once when it is
	   stored, and wphi is summed from the stored (rounded) values, so
	   that the profile the rest of the code sees is normalized to
	   double precision. --                            -------------- */

typedef struct {
	AtomicLine *line;
	double     *adamp, *vbroad, **v_los, *vB, *sv;
	bool_t      polarized;
} ProfileJob;

static void profileWorker(RHState *rh, int kbeg, int kend, int nt, void *arg)
{
	ProfileJob      *job   = (ProfileJob *) arg;
	AtomicLine      *line  = job->line;
	TransitionState *lst   = lineState(rh, line); /* looked up once (Q-66) */
	Atom            *atom  = line->atom;
	AtomState       *ast   = atomState(rh, atom); /* looked up once (Q-66) */
	double          *adamp = job->adamp, *vbroad = job->vbroad, **v_los = job->v_los,
		   *vB = job->vB, *sv = job->sv, *v;
	float *phi = NULL, *phi_Q = NULL, *phi_U = NULL, *phi_V = NULL, *psi_Q = NULL, *psi_U = NULL,
		  *psi_V = NULL;
	register int la, k, mu, n, to_obs, nz;
	int          lamu;
	double       H, F, wlamu, vk, phi_pi, phi_sm, phi_sp, phi_delta, phi_sigma,
		psi_pi, psi_sm, psi_sp, psi_delta, psi_sigma, sign, sin2_gamma, p, pQ,
		pU, pV, sQ, sU, sV;

	(void) nt;

	if (rh->atmos->moving || job->polarized) {

		/* --- Angle-dependent case, with a ray (mu) and direction
			   (to_obs) dependent profile --               -------------- */

		if (RH_MALLOC(rh, v, (size_t) (kend - kbeg) * line->Ncomponent) != RH_OK)
			return; /* recorded by RH_MALLOC; parallelFor returns it */
		for (la = 0; la < line->Nlambda; la++) {
			for (n = 0; n < line->Ncomponent; n++) {
				for (k = kbeg; k < kend; k++) {
					v[(k - kbeg) * line->Ncomponent + n] =
						(line->lambda[la] - line->lambda0 - line->c_shift[n]) *
						CLIGHT / (vbroad[k] * line->lambda0);
				}
			}
			for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
				wlamu = getwlambda_line(line, la) * 0.5 * rh->model->rays.wmu[mu];
				for (to_obs = 0; to_obs <= 1; to_obs++) {
					sign = (to_obs) ? 1.0 : -1.0;
					lamu = 2 * (rh->model->rays.Nrays * la + mu) + to_obs;

					/* --- Assign pointers to the proper phi and psi arrays -- */

					phi = lst->phi[lamu];
					if (job->polarized) {
						phi_Q = lst->phi_Q[lamu];
						phi_U = lst->phi_U[lamu];
						phi_V = lst->phi_V[lamu];
						if (rh->options->input.magneto_optical) {
							psi_Q = lst->psi_Q[lamu];
							psi_U = lst->psi_U[lamu];
							psi_V = lst->psi_V[lamu];
						}
					}
					if (job->polarized) {
						for (k = kbeg; k < kend; k++) {
							sin2_gamma = 1.0 - SQ(rh->solver->cos_gamma[mu][k]);

							/* --- For the sign conventions to the phi and psi
						   contributions depending on the direction along the ray
						   See:
						   -- A. van Ballegooijen: "Radiation in Strong Magnetic
							  Fields", in Numerical Radiative Transfer, W. Kalkofen
							  1987, p. 285 --                    -------------- */

							/* --- Sum over isotopes --              -------------- */

							p = pQ = pU = pV = sQ = sU = sV = 0.0;
							for (n = 0; n < line->Ncomponent; n++) {
								vk = v[(k - kbeg) * line->Ncomponent + n];
								if (rh->atmos->moving) vk += sign * v_los[mu][k];
								phi_sm = phi_pi = phi_sp = 0.0;
								psi_sm = psi_pi = psi_sp = 0.0;

								/* --- Sum over Zeeman sub-levels --   -------------- */

								for (nz = 0; nz < line->zm->Ncomponent; nz++) {
									H = Voigt(adamp[k], vk - line->zm->shift[nz] * vB[k],
											  &F);
									switch (line->zm->q[nz]) {
									case -1:
										phi_sm += line->zm->strength[nz] * H;
										psi_sm += line->zm->strength[nz] * F;
										break;
									case 0:
										phi_pi += line->zm->strength[nz] * H;
										psi_pi += line->zm->strength[nz] * F;
										break;
									case 1:
										phi_sp += line->zm->strength[nz] * H;
										psi_sp += line->zm->strength[nz] * F;
									}
								}
								phi_sigma = (phi_sp + phi_sm) * line->c_fraction[n];
								phi_delta = 0.5 * phi_pi * line->c_fraction[n] - 0.25 * phi_sigma;

								p += (phi_delta * sin2_gamma + 0.5 * phi_sigma) * sv[k];
								pQ += sign *
									  phi_delta * sin2_gamma * rh->solver->cos_2chi[mu][k] * sv[k];
								pU += phi_delta * sin2_gamma * rh->solver->sin_2chi[mu][k] * sv[k];
								pV += sign * line->c_fraction[n] *
									  0.5 * (phi_sp - phi_sm) * rh->solver->cos_gamma[mu][k] * sv[k];

								if (rh->options->input.magneto_optical) {
									psi_sigma = (psi_sp + psi_sm) * line->c_fraction[n];
									psi_delta = 0.5 * psi_pi * line->c_fraction[n] -
												0.25 * psi_sigma;

									sQ += sign *
										  psi_delta * sin2_gamma * rh->solver->cos_2chi[mu][k] * sv[k];
									sU += psi_delta * sin2_gamma * rh->solver->sin_2chi[mu][k] * sv[k];
									sV += sign * line->c_fraction[n] *
										  0.5 * (psi_sp - psi_sm) * rh->solver->cos_gamma[mu][k] * sv[k];
								}
							}
							phi[k]   = (float) p;
							phi_Q[k] = (float) pQ;
							phi_U[k] = (float) pU;
							phi_V[k] = (float) pV;
							if (rh->options->input.magneto_optical) {
								psi_Q[k] = (float) sQ;
								psi_U[k] = (float) sU;
								psi_V[k] = (float) sV;
							}
							/* --- Ensure proper normalization of the profile -- -- */

							lst->wphi[k] += wlamu * phi[k];
						}
					} else {

						/* --- Field-free case --                  -------------- */

						for (k = kbeg; k < kend; k++) {
							p = 0.0;
							for (n = 0; n < line->Ncomponent; n++) {
								vk = v[(k - kbeg) * line->Ncomponent + n] + sign * v_los[mu][k];
								p += Voigt(adamp[k], vk, NULL) *
									 line->c_fraction[n] / (SQRTPI * ast->vbroad[k]);
							}
							phi[k] = (float) p;
							lst->wphi[k] += phi[k] * wlamu;
						}
					}
				}
			}
		}
		free(v);
	} else {

		/* --- Angle-independent case --                   -------------- */

		for (la = 0; la < line->Nlambda; la++) {
			wlamu = getwlambda_line(line, la);
			phi   = lst->phi[la];

			for (k = kbeg; k < kend; k++) {
				p = 0.0;
				for (n = 0; n < line->Ncomponent; n++) {
					vk = (line->lambda[la] - line->lambda0 - line->c_shift[n]) *
						 CLIGHT / (line->lambda0 * ast->vbroad[k]);
					p += Voigt(adamp[k], vk, NULL) *
						 line->c_fraction[n] / (SQRTPI * ast->vbroad[k]);
				}
				phi[k] = (float) p;
				lst->wphi[k] += phi[k] * wlamu;
			}
		}
	}
}
/* ------- end ---------------------------- profileWorker.c -------- */

/* ------- begin -------------------------- Profile.c --------------- */

/* --- A profile matrix is allocated once: a second call of Profile (a
	   refresh of the line's profile, B-155) writes into it. The sizes
	   cannot change during a run, apart from the change of the Stokes
	   mode, which frees the matrices first (zeeman.c) --  ---------- */

static rh_status profileMatrix(RHState *rh, int Nlamu, float ***phi)
{
	if (*phi != NULL) return RH_OK;
	return allocMatrixFloat(rh, Nlamu, rh->atmos->Nspace, phi);
}

rh_status Profile(RHState *rh, AtomicLine *line)
{
	register int la, k, mu;

	char    label[MAX_MESSAGE_LENGTH];
	int     Nlamu;
	double *adamp = NULL, **v_los = NULL, *vB = NULL, *sv = NULL, *vbroad,
		   Larmor = 0.0;

	Atom      *atom      = line->atom;
	bool_t     polarized = (line->polarizable &&
                        stokesMode(rh) == FULL_STOKES);
	bool_t     first     = (lineState(rh, line)->phi == NULL); /* no profile yet: not a refresh (B-155) */
	ProfileJob job;
	rh_status  result = RH_OK;

	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	/* --- Initialize the ratio of PRD to CRD profiles to 1.0, and
		   allocate memory for the elastic collisions in Qelast. This
		   array is filled in Damping.

		   If Profile() is called from adjustStokes() then the PRD
		   profile ratio rho should be kept, and should not be
		   reinitialized. --                             -------------- */

	if (line->PRD && lineState(rh, line)->rho_prd == NULL) {
		if (rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
			Nlamu = 2 * rh->model->rays.Nrays * line->Nlambda;
		else
			Nlamu = line->Nlambda;

		RH_TRY(allocMatrixDouble(rh, Nlamu, rh->atmos->Nspace, &lineState(rh, line)->rho_prd));
		for (la = 0; la < Nlamu; la++) {
			for (k = 0; k < rh->atmos->Nspace; k++)
				lineState(rh, line)->rho_prd[la][k] = 1.0;
		}
		RH_TRY(RH_MALLOC(rh, lineState(rh, line)->Qelast, rh->atmos->Nspace));
	}

	vbroad = atomState(rh, atom)->vbroad;
	RH_TRY(RH_CALLOC(rh, adamp, rh->atmos->Nspace));
	if (line->Voigt) RH_TRY_GOTO(result, cleanup, Damping(rh, line, adamp));

	/* --- wphi is summed by the workers and inverted below: it starts at
		   zero in every call, and a second call (refreshProfiles, B-155)
		   reuses the array, as it does the profiles --   -------------- */

	if (lineState(rh, line)->wphi == NULL)
		RH_TRY_GOTO(result, cleanup, RH_CALLOC(rh, lineState(rh, line)->wphi, rh->atmos->Nspace));
	else
		memset(lineState(rh, line)->wphi, 0, (size_t) rh->atmos->Nspace * sizeof(double));

	if (line->polarizable && (stokesMode(rh) > FIELD_FREE)) {
		Larmor = (Q_ELECTRON / (4.0 * PI * M_ELECTRON)) * (line->lambda0 * NM_TO_M);

		if (line->zm == NULL) {
			result = Fail(rh, RH_E_STATE, "Profile",
						  "Atom %s, line %d -> %d: no Zeeman multiplet; the model build makes it (atomZeeman,"
						  " in the Stokes mode of the solver at that time)",
						  atom->ID, line->j, line->i);
			goto cleanup;
		}
		if (first)
			Message(rh, " -- Atom %2s, line %3d -> %3d has %2d Zeeman components\n",
					atom->ID, line->j, line->i, line->zm->Ncomponent);
	}

	/* --- Initialize permanent storage for line profiles -- ---------- */

	if (rh->atmos->moving ||
		(line->polarizable && (stokesMode(rh) == FULL_STOKES))) {
		Nlamu = 2 * rh->model->rays.Nrays * line->Nlambda;
		RH_TRY_GOTO(result, cleanup, profileMatrix(rh, Nlamu, &lineState(rh, line)->phi));

		if (line->polarizable && (stokesMode(rh) == FULL_STOKES)) {
			RH_TRY_GOTO(result, cleanup, profileMatrix(rh, Nlamu, &lineState(rh, line)->phi_Q));
			RH_TRY_GOTO(result, cleanup, profileMatrix(rh, Nlamu, &lineState(rh, line)->phi_U));
			RH_TRY_GOTO(result, cleanup, profileMatrix(rh, Nlamu, &lineState(rh, line)->phi_V));

			if (rh->options->input.magneto_optical) {
				RH_TRY_GOTO(result, cleanup, profileMatrix(rh, Nlamu, &lineState(rh, line)->psi_Q));
				RH_TRY_GOTO(result, cleanup, profileMatrix(rh, Nlamu, &lineState(rh, line)->psi_U));
				RH_TRY_GOTO(result, cleanup, profileMatrix(rh, Nlamu, &lineState(rh, line)->psi_V));
			}
		}
	} else
		RH_TRY_GOTO(result, cleanup, profileMatrix(rh, line->Nlambda, &lineState(rh, line)->phi));

	if (line->polarizable && (stokesMode(rh) == FULL_STOKES)) {

		/* --- Temporary storage for inner loop variables, vB is the
			   Zeeman splitting due to the local magnetic field -- ------ */

		RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, vB, rh->atmos->Nspace));
		RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, sv, rh->atmos->Nspace));

		for (k = 0; k < rh->atmos->Nspace; k++) {
			vB[k] = Larmor * rh->atmos->B[k] / vbroad[k];
			sv[k] = 1.0 / (SQRTPI * vbroad[k]);
		}
	}

	/* --- Calculate the absorption profile and store for each line.
		   The loop over grid points is split between the threads. -- --- */

	if (rh->atmos->moving) {
		RH_TRY_GOTO(result, cleanup, allocMatrixDouble(rh, rh->model->rays.Nrays, rh->atmos->Nspace, &v_los));
		for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				v_los[mu][k] = rh->ops->vproject(rh, k, mu) / vbroad[k];
			}
		}
	}
	job.line      = line;
	job.adamp     = adamp;
	job.vbroad    = vbroad;
	job.v_los     = (rh->atmos->moving) ? v_los : NULL;
	job.vB        = (polarized) ? vB : NULL;
	job.sv        = (polarized) ? sv : NULL;
	job.polarized = polarized;

	RH_TRY_GOTO(result, cleanup,
				parallelFor(rh, rh->atmos->Nspace, rh->run.Nthreads, profileWorker, &job));

	/* --- Store the inverse of the profile normalization -- ---------- */

	for (k = 0; k < rh->atmos->Nspace; k++) lineState(rh, line)->wphi[k] = 1.0 / lineState(rh, line)->wphi[k];

	if (line->polarizable && (stokesMode(rh) == FULL_STOKES))
		snprintf(label, sizeof(label), "Stokes prof %7.1f", line->lambda0);
	else
		snprintf(label, sizeof(label), "Profile %7.1f", line->lambda0);
	RH_TRY_GOTO(result, cleanup, stageTimer(rh, 3, STAGE_POLL, label));

	/* --- Clean up, also after a failure (v_los only in a moving
		   atmosphere, vB and sv only with full Stokes; NULL
		   otherwise) --                               ------------ */

cleanup:
	free(adamp);
	if (v_los != NULL) freeMatrix(rh, (void **) v_los);
	free(vB);
	free(sv);
	return result;
}
/* ------- end ---------------------------- Profile.c --------------- */

/* ------- begin -------------------------- MolecularProfile.c ------ */

rh_status MolecularProfile(RHState *rh, MolecularLine *mrt)
{
	register int la, k, mu;

	char      label[MAX_MESSAGE_LENGTH];
	double   *adamp = NULL, *v = NULL, vk, **v_los = NULL, wlamu, *sv = NULL, wlambda;
	float    *phi_down, *phi_up;
	Molecule *molecule = mrt->molecule;
	rh_status status   = RH_OK;

	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	RH_TRY(RH_CALLOC(rh, molLineState(rh, mrt)->wphi, rh->atmos->Nspace));
	RH_TRY(RH_CALLOC(rh, adamp, rh->atmos->Nspace));
	if (mrt->Voigt) MolecularDamping(rh, mrt, adamp);

	if (rh->atmos->moving) {
		RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, v, rh->atmos->Nspace));

		/* --- Store line-of-sight velocity in Doppler units to avoid
			   having to recompute it for every wavelength -- ----------- */

		RH_TRY_GOTO(status, cleanup, allocMatrixDouble(rh, rh->model->rays.Nrays, rh->atmos->Nspace, &v_los));
		for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
			for (k = 0; k < rh->atmos->Nspace; k++)
				v_los[mu][k] = rh->ops->vproject(rh, k, mu) / moleculeState(rh, molecule)->vbroad[k];
		}
		/* --- Initialize permanent storage for line profiles -- -------- */

		RH_TRY_GOTO(status, cleanup, allocMatrixFloat(rh, 2 * rh->model->rays.Nrays * mrt->Nlambda, rh->atmos->Nspace, &molLineState(rh, mrt)->phi));
	} else
		RH_TRY_GOTO(status, cleanup, allocMatrixFloat(rh, mrt->Nlambda, rh->atmos->Nspace, &molLineState(rh, mrt)->phi));

	/* --- Temporary storage for Doppler width scaling -- ------------- */

	RH_TRY_GOTO(status, cleanup, RH_MALLOC(rh, sv, rh->atmos->Nspace));
	for (k = 0; k < rh->atmos->Nspace; k++)
		sv[k] = 1.0 / (SQRTPI * moleculeState(rh, molecule)->vbroad[k]);

	/* --- Calculate the absorption profile and store for each line - - */

	if (rh->atmos->moving) {
		for (la = 0; la < mrt->Nlambda; la++) {
			for (k = 0; k < rh->atmos->Nspace; k++)
				v[k] = (mrt->lambda[la] - mrt->lambda0) * CLIGHT /
					   (moleculeState(rh, molecule)->vbroad[k] * mrt->lambda0);

			for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
				wlamu = getwlambda_mrt(mrt, la) * 0.5 * rh->model->rays.wmu[mu];

				/* --- First the downward, then the upward direction -- ----- */

				phi_down = molLineState(rh, mrt)->phi[2 * (rh->model->rays.Nrays * la + mu)];
				phi_up   = molLineState(rh, mrt)->phi[2 * (rh->model->rays.Nrays * la + mu) + 1];

				for (k = 0; k < rh->atmos->Nspace; k++) {
					phi_down[k] = (float) (Voigt(adamp[k], v[k] - v_los[mu][k],
												 NULL) *
										   sv[k]);
					phi_up[k]   = (float) (Voigt(adamp[k], v[k] + v_los[mu][k],
												 NULL) *
                                         sv[k]);
					molLineState(rh, mrt)->wphi[k] += ((double) phi_down[k] + phi_up[k]) * wlamu;
				}
			}
		}
	} else {

		/* --- Stationary case --                          -------------- */

		for (la = 0; la < mrt->Nlambda; la++) {
			wlambda = getwlambda_mrt(mrt, la);

			for (k = 0; k < rh->atmos->Nspace; k++) {
				vk = (mrt->lambda[la] - mrt->lambda0) * CLIGHT /
					 (mrt->lambda0 * moleculeState(rh, molecule)->vbroad[k]);
				molLineState(rh, mrt)->phi[la][k] = (float) (Voigt(adamp[k], vk, NULL) * sv[k]);
				molLineState(rh, mrt)->wphi[k] += molLineState(rh, mrt)->phi[la][k] * wlambda;
			}
		}
	}
	for (k = 0; k < rh->atmos->Nspace; k++) molLineState(rh, mrt)->wphi[k] = 1.0 / molLineState(rh, mrt)->wphi[k];

	snprintf(label, sizeof(label), "Profile %7.1f", mrt->lambda0);
	RH_TRY_GOTO(status, cleanup, stageTimer(rh, 3, STAGE_POLL, label));

	/* --- Clean up, also after a failure (Q-103) --       ------------ */

cleanup:
	free(v);
	if (v_los != NULL) freeMatrix(rh, (void **) v_los);
	free(adamp);
	free(sv);
	return status;
}
/* ------- end ---------------------------- MolecularProfile.c ------ */

/* ------- begin -------------------------- getProfiles.c ----------- */

rh_status getProfiles(RHState *rh)
{
	register int nact, kr;

	Atom          *atom;
	Molecule      *molecule;
	AtomicLine    *line;
	MolecularLine *mrt;

	/* --- Calculate profiles for Non-LTE after all necessary ingredients
		   like Hydrogen poulation fro broadening are available -- ---- */

	RH_TRY(stageTimer(rh, 2, STAGE_START, NULL));

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		for (kr = 0; kr < atom->Nline; kr++) {
			line = &atom->line[kr];
			RH_TRY(Profile(rh, line));
		}
	}

	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];
		for (kr = 0; kr < molecule->Nrt; kr++) {
			mrt = &molecule->mrt[kr];
			RH_TRY(MolecularProfile(rh, mrt));
		}
	}

	RH_TRY(stageTimer(rh, 2, STAGE_POLL, "Profiles"));
	return RH_OK;
}
/* ------- end ---------------------------- getProfiles.c ----------- */

/* ------- begin -------------------------- refreshProfiles.c ------- */

/* --- Whether the damping of a line can have changed since its profile
	   was made (B-155). Damping reads the hydrogen ground level
	   population (van der Waals broadening by hydrogen, which changes
	   with the populations when hydrogen is active, and with n_e when it
	   is not and n_e is solved) and n_e (Stark broadening, linear for
	   hydrogen lines). n_e changes with SOLVE_NE = ITERATION and in a
	   hydrostatic run. A line whose inputs do not change keeps its
	   profile, so that a run without such a line is unchanged -- ---- */

static bool_t dampingChanges(RHState *rh, const AtomicLine *line)
{
	bool_t neChanges = (rh->options->input.solve_ne == ITERATION || rh->model->hydrostatic);
	bool_t vdW       = (line->cvdWaals[0] > 0.0 || line->cvdWaals[2] > 0.0);
	bool_t stark     = (line->cStark != 0.0 || strstr(line->atom->ID, "H ") != NULL);

	if (!line->Voigt) return FALSE;
	if (vdW && (rh->model->H->active || neChanges)) return TRUE;
	return stark && neChanges;
}

/* --- Whether the weights of a PRD line are kept at a refresh instead
	   of dropped (F-31). Only the weights of prd.angle_dependence =
	   "full" (a build costs seconds to minutes per line; the others
	   are cheap, and a G that does not depend on x alone is accepted
	   only here). The measure D is the largest relative change over
	   depth of the damping and of the Doppler width since the weights
	   were built; they are kept when D <= PRD_REBUILD_FACTOR times
	   the change measure of the latest iteration (prdKeepWeights).
	   Profile() has made the line's new Qelast -- ----------------- */

bool_t prdKeepWeights(double D, double c, double r, bool_t rValid)
{
	return (rValid && c > 0.0 && D <= c * r);
}

static rh_status keepPRDWeights(RHState *rh, AtomicLine *line, bool_t *keep)
{
	TransitionState *ls = lineState(rh, line);
	const double    *vb = atomState(rh, line->atom)->vbroad;
	double          *a = NULL, D = 0.0;
	long             k;

	*keep = FALSE;
	if (rh->options->input.PRD_angle_dep != PRD_ANGLE_DEP || ls->prd_block == NULL || ls->prd_damp_b == NULL) return RH_OK;
	if (!rh->solver->outer.rValid || rh->options->input.PRD_rebuild_factor <= 0.0) return RH_OK;
	RH_TRY(RH_MALLOC(rh, a, rh->atmos->Nspace));
	PRDDampingOf(rh, line, a);
	for (k = 0; k < rh->atmos->Nspace; k++) {
		D = MAX(D, fabs(a[k] - ls->prd_damp_b[k]) / a[k]);
		D = MAX(D, fabs(vb[k] - ls->prd_vbroad_b[k]) / vb[k]);
	}
	free(a);
	*keep = prdKeepWeights(D, rh->options->input.PRD_rebuild_factor, rh->solver->outer.rLast, rh->solver->outer.rValid);
	return RH_OK;
}

rh_status refreshProfiles(RHState *rh)
{
	register int nact, kr;

	AtomicLine *line;
	double      t_start    = wallClock();
	int         Nrefreshed = 0;

	/* --- The profiles of the active atoms' lines follow the populations
		   and n_e of the solution (B-155): before, they were made once
		   at the setup, from the hydrogen populations of the atmosphere
		   file and its n_e, and kept. Profile() recomputes the damping
		   (and Qelast of a PRD line) and the profile and its
		   normalization in place. The redistribution weights of a PRD
		   line are built from Qelast and the profile, so they are
		   dropped here and the next PRDScatter builds them again from the new
		   ones; rho_prd is the ratio of the PRD to the CRD profile and
		   stays, as the starting point of that. (With
		   prd.angle_dependence = "full" the weights may be kept, see
		   keepPRDWeights.) No level-2 stage timer:
		   it would restart the clock of the iteration --  ----------- */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		for (kr = 0; kr < rh->model->activeatoms[nact]->Nline; kr++) {
			line = &rh->model->activeatoms[nact]->line[kr];
			if (!dampingChanges(rh, line)) continue;
			RH_TRY(Profile(rh, line));
			if (line->PRD) {
				bool_t keep;

				RH_TRY(keepPRDWeights(rh, line, &keep));
				if (keep)
					rh->solver->work.prd_kept++;
				else
					PRDWeightsDrop(rh, line);
			}
			Nrefreshed++;
		}
	}
	if (Nrefreshed > 0) workAdd(rh, WORK_PROFILES, wallClock() - t_start);
	return RH_OK;
}
/* ------- end ---------------------------- refreshProfiles.c ------- */
