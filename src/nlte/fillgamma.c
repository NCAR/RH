/* ------- file: -------------------------- fillgamma.c -------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu May 21 17:09:54 2020 --

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "rh.h"
#include "simd.h"
#include "error.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "atom.h"
#include "inputs.h"
#include "constant.h"
#include "state.h"

/* --- Routines for wavelength- and angle-integrated contributions to
	   the crosscoupling, Gamma matrix, and radiative rates.

	   Convention: \Gamma_ij = Gamma[i][j] represents the
				   transition j --> i, so that \Gamma_ij * n_j
		   is the rate per sec out of level j to level i.
	   --                                              -------------- */

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- initGammaAtom.c --------- */

void initGammaAtom(RHState *rh, Atom *atom, int niter)
{
	register int ij, k;

	double CR_factor;

	/* --- Add the fixed rates into Gamma --             -------------- */

	for (ij = 0; ij < SQ(atom->Nlevel); ij++) {
		for (k = 0; k < rh->atmos.Nspace; k++)
			atomState(rh, atom)->Gamma[ij][k] = atomState(rh, atom)->C[ij][k];
	}
	/* --- Apply Collisional Relaxation (CR) factor --   -------------- */

	if (rh->model.input.CR_Nstep > 0 && niter <= rh->model.input.CR_Nstep) {
		CR_factor = pow(rh->model.input.CR_factor,
						(1.0 - (double) rh->model.input.CR_Nstep / niter));

		for (ij = 0; ij < SQ(atom->Nlevel); ij++) {
			for (k = 0; k < rh->atmos.Nspace; k++)
				atomState(rh, atom)->Gamma[ij][k] *= CR_factor;
		}
	}
}
/* ------- end ---------------------------- initGammaAtom.c --------- */

/* ------- begin -------------------------- initGammaMolecule.c ----- */

void initGammaMolecule(RHState *rh, Molecule *molecule)
{
	register int ij, ji, k, vi, vj;

	/* --- Start from zero: the radiative rates of every line are added
		   to Gamma with += each iteration, and lines with Delta v > 1
		   (overtone bands) have no collisional seed that would
		   overwrite their entries (B-38) --             -------------- */

	for (ij = 0; ij < SQ(molecule->Nv); ij++) {
		for (k = 0; k < rh->atmos.Nspace; k++) moleculeState(rh, molecule)->Gamma[ij][k] = 0.0;
	}
	/* --- Add the fixed rates into Gamma --             -------------- */

	for (vi = 0; vi < molecule->Nv - 1; vi++) {
		vj = vi + 1;
		ij = vi * molecule->Nv + vj;
		ji = vj * molecule->Nv + vi;
		for (k = 0; k < rh->atmos.Nspace; k++) {
			if (moleculeState(rh, molecule)->n[k]) {
				moleculeState(rh, molecule)->Gamma[ij][k] = moleculeState(rh, molecule)->C_ul[k];
				moleculeState(rh, molecule)->Gamma[ji][k] = moleculeState(rh, molecule)->C_ul[k] *
															moleculeState(rh, molecule)->nvstar[vj][k] / moleculeState(rh, molecule)->nvstar[vi][k];
			}
		}
	}
}
/* ------- end ---------------------------- initGammaMolecule.c ----- */

/* ------- begin -------------------------- zeroGammaThreads.c ------ */

/* --- Zero every thread's private Gamma accumulator at the start of
	   an iteration. On the first iteration a thread's rhth[nt].Gamma
	   may not be allocated yet (lazily allocated in alloc_as() on
	   first use for this atom) -- skip it; a freshly calloc'd buffer
	   already starts at zero, so there is nothing to clear. -- ---- */

void zeroGammaThreads(RHState *rh, Atom *atom)
{
	register int nt, ij, k;

	if (rh->model.input.Nthreads <= 1) return; /* one thread uses atom->Gamma */

	for (nt = 0; nt < rh->model.input.Nthreads; nt++) {
		if (atomState(rh, atom)->rhth[nt].Gamma == NULL) continue;
		for (ij = 0; ij < SQ(atom->Nlevel); ij++) {
			for (k = 0; k < rh->atmos.Nspace; k++)
				atomState(rh, atom)->rhth[nt].Gamma[ij][k] = 0.0;
		}
	}
}
/* ------- end ---------------------------- zeroGammaThreads.c ------ */

/* ------- begin -------------------------- zeroGammaThreadsMolecule.c */

void zeroGammaThreadsMolecule(RHState *rh, Molecule *molecule)
{
	register int nt, ij, k;

	if (rh->model.input.Nthreads <= 1) return;

	for (nt = 0; nt < rh->model.input.Nthreads; nt++) {
		if (moleculeState(rh, molecule)->rhth[nt].Gamma == NULL) continue;
		for (ij = 0; ij < SQ(molecule->Nv); ij++) {
			for (k = 0; k < rh->atmos.Nspace; k++)
				moleculeState(rh, molecule)->rhth[nt].Gamma[ij][k] = 0.0;
		}
	}
}
/* ------- end ---------------------------- zeroGammaThreadsMolecule.c */

/* ------- begin -------------------------- mergeGammaThreads.c ----- */

/* --- Merge every thread's private Gamma contributions (accumulated
	   by addtoGamma() during the wavelength sweep, with no locking,
	   since each thread only ever touches its own rhth[nt].Gamma)
	   into the shared atom->Gamma, which initGammaAtom() has already
	   seeded with the collisional rates for this iteration. Call
	   after solveSpectrum()'s eval_operator pass completes, before
	   the result is used to update populations. --      -------------- */

void mergeGammaThreads(RHState *rh, Atom *atom)
{
	register int nt, ij, k;

	if (rh->model.input.Nthreads <= 1) return; /* already accumulated in place */

	for (nt = 0; nt < rh->model.input.Nthreads; nt++) {
		if (atomState(rh, atom)->rhth[nt].Gamma == NULL) continue;
		for (ij = 0; ij < SQ(atom->Nlevel); ij++) {
			for (k = 0; k < rh->atmos.Nspace; k++)
				atomState(rh, atom)->Gamma[ij][k] += atomState(rh, atom)->rhth[nt].Gamma[ij][k];
		}
	}
}
/* ------- end ---------------------------- mergeGammaThreads.c ----- */

/* ------- begin -------------------------- mergeGammaThreadsMolecule.c */

void mergeGammaThreadsMolecule(RHState *rh, Molecule *molecule)
{
	register int nt, ij, k;

	if (rh->model.input.Nthreads <= 1) return;

	for (nt = 0; nt < rh->model.input.Nthreads; nt++) {
		if (moleculeState(rh, molecule)->rhth[nt].Gamma == NULL) continue;
		for (ij = 0; ij < SQ(molecule->Nv); ij++) {
			for (k = 0; k < rh->atmos.Nspace; k++)
				moleculeState(rh, molecule)->Gamma[ij][k] += moleculeState(rh, molecule)->rhth[nt].Gamma[ij][k];
		}
	}
}
/* ------- end ---------------------------- mergeGammaThreadsMolecule.c */

/* ------- begin -------------------------- addPreconditionedRates.c */

void addPreconditionedRates(int Nlevel, int i, int j, double twohnu3_c2,
							const double *restrict Vij, const double *restrict wla,
							const double *restrict gij, const double *restrict n_i,
							const double *restrict n_j, const double *restrict U_i,
							const double *restrict U_j, const double *restrict I,
							const double *restrict Psi, double wmu, int Nspace,
							double **Gam)
{
	register int k;

	int ij = i * Nlevel + j, ji = j * Nlevel + i;
	double *restrict Gji = Gam[ji], *restrict Gij = Gam[ij];

	/* --- Radiative rates of transition i -> j (i lower) with the
		   preconditioning of Rybicki & Hummer (1992, A&A 262, 209),
		   for angle weight wmu, restricted to the two levels of the transition (their sect.
		   2.4, extended to overlapping transitions).

		   U_a is the emission coefficient summed over the active
		   transitions with upper level a (Uji_down), n_i, n_j the
		   populations of the current (old) iteration, chi the old
		   opacity of this transition. Writing

			 I = Ieff + Psi (n_j U_j + n_i U_i),
			 Ieff = I - Psi (n_j U_j + n_i U_i)   (old populations),

		   and keeping the populations in the bracket as unknowns adds
		   to the net rate from i to j the term chi Psi (n_j U_j + n_i U_i):
		   -chi Psi U_j to Gamma[i][j] (j -> i) and +chi Psi U_i to
		   Gamma[j][i] (i -> j). Emission from other levels stays in Ieff.

		   At convergence Ieff + Psi (n_j U_j + n_i U_i) = I exactly, so
		   the populations solve statistical equilibrium. Before (B-6)
		   Ieff subtracted the emission of all active transitions while
		   Gamma represented only part of it, which moved the converged
		   populations, by up to 30 % in Mg II. Coupling every pair of
		   levels instead (full preconditioning, their eq. 2.19) is also
		   exact but puts negative rates between levels that no transition
		   connects, and diverges for multi-ion atoms.

		   The arrays do not overlap (restrict: the two rows of Gam are
		   different rows, i != j), so the loop over depth vectorizes
		   (P-7). --                                       -------------- */

#define PRECONDITIONED_RATES(W)                                             \
	RH_SIMD                                                                 \
	for (k = 0; k < Nspace; k++) {                                          \
		double Ieff  = I[k] - Psi[k] * (n_j[k] * U_j[k] + n_i[k] * U_i[k]); \
		double vw    = Vij[k] * wla[k];                                     \
		double chi   = vw * (n_i[k] - gij[k] * n_j[k]);                     \
		double w     = (W);                                                 \
		double wlamu = vw * w;                                              \
                                                                            \
		Gji[k] += Ieff * wlamu + chi * Psi[k] * U_i[k] * w;                 \
		Gij[k] += (twohnu3_c2 + Ieff) * gij[k] * wlamu -                    \
				  chi * Psi[k] * U_j[k] * w;                                \
	}

	PRECONDITIONED_RATES(wmu)
#undef PRECONDITIONED_RATES
}
/* ------- end ---------------------------- addPreconditionedRates.c */

/* ------- begin -------------------------- addtoGamma.c ------------ */

void addtoGamma(RHState *rh, int nspect, double wmu, double *I, double *Psi)
{
	const char   routineName[] = "addtoGamma";
	register int nact, n, k;

	int    i, j, ij, ji, nt;
	double twohnu3_c2, twohc, wlamu, **Gam;

	Atom            *atom;
	AtomicLine      *line;
	AtomicContinuum *continuum;
	Molecule        *molecule;
	MolecularLine   *mrt;
	ActiveSet       *as;

	twohc = 2.0 * HPLANCK * CLIGHT / CUBE(NM_TO_M);

	as = &rh->model.spectrum.as[nspect];
	nt = nspect % rh->model.input.Nthreads;

	/* --- Contributions from the active transitions in atoms -- ------ */

	for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
		atom           = rh->model.activeatoms[nact];
		AtomState *ast = atomState(rh, atom); /* looked up once (Q-66) */

		/* --- With a single thread, accumulate straight into the shared
			   Gamma, as a serial run always did. With more threads each
			   thread has its own copy (no lock needed), merged into the
			   shared one after the sweep. --              -------------- */

		Gam = (rh->model.input.Nthreads > 1) ? ast->rhth[nt].Gamma : ast->Gamma;

		for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
			switch (as->art[nact][n].type) {
			case ATOMIC_LINE:
				line       = as->art[nact][n].ptype.line;
				i          = line->i;
				j          = line->j;
				twohnu3_c2 = line->Aji / line->Bji;
				break;

			case ATOMIC_CONTINUUM:
				continuum  = as->art[nact][n].ptype.continuum;
				i          = continuum->i;
				j          = continuum->j;
				twohnu3_c2 = twohc / CUBE(rh->model.spectrum.lambda[nspect]);
				break;

			default:
				RH_ASSERT(rh, FALSE, routineName, "Invalid transition type");
				twohnu3_c2 = 0.0;
			}

			/* --- Gam is either the shared Gamma (one thread) or this
				   thread's own copy rhth[nt].Gamma, which only thread nt
				   touches and which is merged into atom->Gamma once the
				   sweep is done (see iterate.c). --         -------------- */

			/* --- Rates with the cross-coupling terms, currently only
				   for Stokes_I --                            -------------- */

			addPreconditionedRates(atom->Nlevel, i, j, twohnu3_c2,
								   ast->rhth[nt].Vij[n], ast->rhth[nt].wla[n],
								   ast->rhth[nt].gij[n], ast->n[i], ast->n[j],
								   ast->rhth[nt].Uji_down[i],
								   ast->rhth[nt].Uji_down[j], I, Psi, wmu,
								   rh->atmos.Nspace, Gam);
		}
	}
	/* --- Add the active molecular contributions --     -------------- */

	for (nact = 0; nact < rh->model.Nactivemol; nact++) {
		molecule = rh->model.activemols[nact];
		Gam      = (rh->model.input.Nthreads > 1) ? moleculeState(rh, molecule)->rhth[nt].Gamma : moleculeState(rh, molecule)->Gamma;

		for (n = 0; n < as->Nactivemolrt[nact]; n++) {
			switch (as->mrt[nact][n].type) {

			case VIBRATION_ROTATION:
				mrt        = as->mrt[nact][n].ptype.vrline;
				i          = mrt->vi;
				j          = mrt->vj;
				twohnu3_c2 = mrt->Aji / mrt->Bji;
				break;

			default:
				RH_ASSERT(rh, FALSE, routineName, "Invalid transition type");
				twohnu3_c2 = 0.0;
			}

			/* --- In case of molecular vibration-rotation transitions -- - */

			ij = i * molecule->Nv + j;
			ji = j * molecule->Nv + i;

			for (k = 0; k < rh->atmos.Nspace; k++) {
				if (moleculeState(rh, molecule)->n[k]) {
					wlamu = moleculeState(rh, molecule)->rhth[nt].Vij[n][k] *
							moleculeState(rh, molecule)->rhth[nt].wla[n][k] * wmu;
					Gam[ji][k] += I[k] * wlamu;
					Gam[ij][k] += moleculeState(rh, molecule)->rhth[nt].gij[n][k] *
								  (twohnu3_c2 + I[k]) * wlamu;
				}
			}
		}
	}
}
/* ------- end ---------------------------- addtoGamma.c ------------ */

/* ------- begin -------------------------- addtoCoupling.c --------- */

void addtoCoupling(RHState *rh, int nspect)
{
	const char   routineName[] = "addtoCoupling";
	register int nact, n, k;

	int              i, j, nt;
	double           twohnu3_c2, twohc;
	Atom            *atom;
	AtomicLine      *line;
	AtomicContinuum *continuum;
	ActiveSet       *as;

	twohc = 2.0 * HPLANCK * CLIGHT / CUBE(NM_TO_M);

	as = &rh->model.spectrum.as[nspect];
	nt = nspect % rh->model.input.Nthreads;

	/* --- Emission coefficient Uji_down[a] summed over the active
		   transitions with upper level a, for the preconditioning in
		   addPreconditionedRates. It is zero for levels that are only
		   lower levels at this wavelength --             -------------- */

	for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
		atom = rh->model.activeatoms[nact];

		for (n = 0; n < as->Nlower[nact]; n++) {
			i = as->lower_levels[nact][n];
			for (k = 0; k < rh->atmos.Nspace; k++)
				atomState(rh, atom)->rhth[nt].Uji_down[i][k] = 0.0;
		}
		for (n = 0; n < as->Nupper[nact]; n++) {
			j = as->upper_levels[nact][n];
			for (k = 0; k < rh->atmos.Nspace; k++)
				atomState(rh, atom)->rhth[nt].Uji_down[j][k] = 0.0;
		}
	}
	for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
		atom = rh->model.activeatoms[nact];

		for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
			switch (as->art[nact][n].type) {
			case ATOMIC_LINE:
				line       = as->art[nact][n].ptype.line;
				j          = line->j;
				twohnu3_c2 = line->Aji / line->Bji;
				break;

			case ATOMIC_CONTINUUM:
				continuum  = as->art[nact][n].ptype.continuum;
				j          = continuum->j;
				twohnu3_c2 = twohc / CUBE(rh->model.spectrum.lambda[nspect]);
				break;

			default:
				RH_ASSERT(rh, FALSE, routineName, "Invalid transition type");
				twohnu3_c2 = 0.0;
			}
			if (twohnu3_c2) {
				for (k = 0; k < rh->atmos.Nspace; k++) {
					atomState(rh, atom)->rhth[nt].Uji_down[j][k] +=
						twohnu3_c2 * atomState(rh, atom)->rhth[nt].gij[n][k] * atomState(rh, atom)->rhth[nt].Vij[n][k];
				}
			}
		}
	}
}
/* ------- end ---------------------------- addtoCoupling.c --------- */

/* ------- begin -------------------------- zeroRates.c ------------- */

void zeroRates(RHState *rh, bool_t redistribute)
{
	register int kr, k, n, nt;

	Atom *atom;

	/* --- Zero the shared line/continuum Rij/Rji, as always, and also
		   every thread's private accumulator (written by addtoRates()
		   with no locking, one slot per thread) ahead of a wavelength
		   sweep. The shared arrays have to be zeroed here because
		   mergeRates() only adds to them (and with one thread
		   addtoRates() writes them directly).

		   When redistribute == TRUE only the rates of PRD lines are
		   zeroed, matching the set of lines addtoRates() actually
		   updates during a PRD sub-iteration.          -------------- */

	for (n = 0; n < rh->model.Natom; n++) {
		atom = &rh->model.atoms[n];
		if (atom->active) {
			for (kr = 0; kr < atom->Nline; kr++) {
				if (!redistribute || (redistribute && atom->line[kr].PRD)) {
					for (k = 0; k < rh->atmos.Nspace; k++) {
						lineState(rh, &atom->line[kr])->Rij[k] = 0.0;
						lineState(rh, &atom->line[kr])->Rji[k] = 0.0;
					}
					for (nt = 0; rh->model.input.Nthreads > 1 && nt < rh->model.input.Nthreads; nt++) {
						for (k = 0; k < rh->atmos.Nspace; k++) {
							lineState(rh, &atom->line[kr])->Rij_thread[nt][k] = 0.0;
							lineState(rh, &atom->line[kr])->Rji_thread[nt][k] = 0.0;
						}
					}
				}
			}
			if (!redistribute) {
				for (kr = 0; kr < atom->Ncont; kr++) {
					for (k = 0; k < rh->atmos.Nspace; k++) {
						continuumState(rh, &atom->continuum[kr])->Rij[k] = 0.0;
						continuumState(rh, &atom->continuum[kr])->Rji[k] = 0.0;
					}
					for (nt = 0; rh->model.input.Nthreads > 1 && nt < rh->model.input.Nthreads; nt++) {
						for (k = 0; k < rh->atmos.Nspace; k++) {
							continuumState(rh, &atom->continuum[kr])->Rij_thread[nt][k] = 0.0;
							continuumState(rh, &atom->continuum[kr])->Rji_thread[nt][k] = 0.0;
						}
					}
				}
			}
		}
	}
}
/* ------- end ---------------------------- zeroRates.c ------------- */

/* ------- begin -------------------------- mergeRates.c ------------ */

/* --- Add every thread's private Rij/Rji contributions to the shared
	   line->Rij/Rji, which zeroRates() zeroed at the start of the
	   sweep. Call after a
	   wavelength sweep completes, with the same redistribute flag
	   passed to zeroRates() for that sweep, before anything
	   (PRDScatter, RADRATE_OUTPUT, ...) reads the result.
	   --                                               -------------- */

void mergeRates(RHState *rh, bool_t redistribute)
{
	register int kr, k, n, nt;

	Atom *atom;

	if (rh->model.input.Nthreads <= 1) return; /* rates were accumulated in place */

	for (n = 0; n < rh->model.Natom; n++) {
		atom = &rh->model.atoms[n];
		if (atom->active) {
			for (kr = 0; kr < atom->Nline; kr++) {
				if (!redistribute || (redistribute && atom->line[kr].PRD)) {
					for (nt = 0; nt < rh->model.input.Nthreads; nt++) {
						for (k = 0; k < rh->atmos.Nspace; k++) {
							lineState(rh, &atom->line[kr])->Rij[k] += lineState(rh, &atom->line[kr])->Rij_thread[nt][k];
							lineState(rh, &atom->line[kr])->Rji[k] += lineState(rh, &atom->line[kr])->Rji_thread[nt][k];
						}
					}
				}
			}
			if (!redistribute) {
				for (kr = 0; kr < atom->Ncont; kr++) {
					for (nt = 0; nt < rh->model.input.Nthreads; nt++) {
						for (k = 0; k < rh->atmos.Nspace; k++) {
							continuumState(rh, &atom->continuum[kr])->Rij[k] +=
								continuumState(rh, &atom->continuum[kr])->Rij_thread[nt][k];
							continuumState(rh, &atom->continuum[kr])->Rji[k] +=
								continuumState(rh, &atom->continuum[kr])->Rji_thread[nt][k];
						}
					}
				}
			}
		}
	}
}
/* ------- end ---------------------------- mergeRates.c ------------ */

/* ------- begin -------------------------- addtoRates.c ------------ */

/* --- Rij += I wlamu, Rji += gij (2 h nu^3 / c^2 + I) wlamu over depth,
	   wlamu = Vij wla wmu. The arrays do not overlap (restrict), so the
	   loop vectorizes (P-7) --                         -------------- */

static void addRates(int Nspace, double wmu, double twohnu3_c2,
					 const double *restrict Vij, const double *restrict wla,
					 const double *restrict gij, const double *restrict I,
					 double *restrict Rij, double *restrict Rji)
{
	int k;

	RH_SIMD
	for (k = 0; k < Nspace; k++) {
		double wlamu = Vij[k] * wla[k] * wmu;

		Rij[k] += I[k] * wlamu;
		Rji[k] += gij[k] * (twohnu3_c2 + I[k]) * wlamu;
	}
}

void addtoRates(RHState *rh, int nspect, int mu, bool_t to_obs, double wmu,
				double *I, bool_t redistribute)
{
	register int nact, n;

	int    nt;
	double twohnu3_c2, twohc, *Rij, *Rji;

	ActiveSet       *as;
	Atom            *atom;
	AtomicLine      *line;
	AtomicContinuum *continuum;

	(void) mu;
	(void) to_obs;

	/* --- Calculate the radiative rates for atomic transitions.

		   When redistribute == TRUE only radiative rates of PRD lines
		   are evaluated. These are needed in the iterative update of the
		   emission profile ratio \rho.
		   --                                            -------------- */

	twohc = 2.0 * HPLANCK * CLIGHT / CUBE(NM_TO_M);

	as = &rh->model.spectrum.as[nspect];
	nt = nspect % rh->model.input.Nthreads;

	for (nact = 0; nact < rh->model.Nactiveatom; nact++) {
		atom = rh->model.activeatoms[nact];

		for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
			switch (as->art[nact][n].type) {
			case ATOMIC_LINE:
				line = as->art[nact][n].ptype.line;
				if (redistribute && !line->PRD)
					Rij = NULL;
				else {
					Rij        = (rh->model.input.Nthreads > 1) ? lineState(rh, line)->Rij_thread[nt] : lineState(rh, line)->Rij;
					Rji        = (rh->model.input.Nthreads > 1) ? lineState(rh, line)->Rji_thread[nt] : lineState(rh, line)->Rji;
					twohnu3_c2 = line->Aji / line->Bji;
				}
				break;

			case ATOMIC_CONTINUUM:
				if (redistribute)
					Rij = NULL;
				else {
					continuum  = as->art[nact][n].ptype.continuum;
					Rij        = (rh->model.input.Nthreads > 1) ? continuumState(rh, continuum)->Rij_thread[nt] : continuumState(rh, continuum)->Rij;
					Rji        = (rh->model.input.Nthreads > 1) ? continuumState(rh, continuum)->Rji_thread[nt] : continuumState(rh, continuum)->Rji;
					twohnu3_c2 = twohc / CUBE(rh->model.spectrum.lambda[nspect]);
				}
				break;

			default:
				Rij = NULL;
			}
			/* --- Convention: Rij is the rate for transition i -> j.
				   With one thread this is the shared Rij/Rji. With more, it
				   is this thread's own copy, which only thread nt touches,
				   merged into the shared arrays once per sweep by
				   mergeRates() after all threads have been joined -- ----- */

			if (Rij != NULL) {
				addRates(rh->atmos.Nspace, wmu, twohnu3_c2, atomState(rh, atom)->rhth[nt].Vij[n],
						 atomState(rh, atom)->rhth[nt].wla[n], atomState(rh, atom)->rhth[nt].gij[n], I, Rij, Rji);
			}
		}
	}
}
/* ------- end ---------------------------- addtoRates.c ------------ */
