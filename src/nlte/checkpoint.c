/* ------- file: -------------------------- checkpoint.c -----------

	   Save and restore of the iteration state of a solve that stopped
	   (Q-93, Q-112; design: docs/changes/Q-112.md): rh_solver_save and
	   rh_solver_restore of the API are these, on the RHState.

	   The state is SolverIter (solver.h): the point x of the loop of
	   ANDERSON, NEWTON_KRYLOV or FIXED_POINT, what the loop carries
	   (gacc, the Anderson ring, gx, the Ng histories, the counters,
	   the error test) and what G reads that is not in x (the
	   background-scattering memory). A stop now has gone back to the
	   last iteration boundary before the state is saved, so a checkpoint
	   is the same after either stop (solver.c, snapshotRollback). A restore
	   makes the solver what rhInit makes it without the scatter iterations
	   (RH_INIT_RESTORE), then loads the state; the solve that follows
	   goes on from it, bit for bit as the solve that saved it would
	   have, at the same thread count on the same platform.

	   The blob (native byte order and sizeof(double), checked):

		 "RHCK", version, byte order mark, sizeof(double), level (20 bytes);
		 the integers and doubles of the header (what the solver and its
		 options are, the sizes), the blocks of x (kind, N), the digests of
		 the wavelength grid, the atmosphere as read, and its velocities
		 and field; the table of the sections (tag, bytes) and the
		 sections: ITER (the scalars), X, GACC (ANDERSON, after the first
		 accepted point), GX (NEWTON_KRYLOV), VSCL (RELATIVE variables),
		 RING (ANDERSON: the pairs of the history, slot for slot), NGS
		 (FIXED_POINT: the Ng histories), BGSC (the background scattering).
		 and, last, the FNV-1a checksum (64 bits) of every byte before it.
		 Every length is checked before it is used and the checksum after the
		 sections: a restore of a damaged blob returns RH_E_DATA.
	   --                                              -------------- */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "accelerate.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "setatmos.h"
#include "bgscatter.h"
#include "background.h"
#include "solver.h"
#include "checkpoint.h"

#define CK_VERSION       1u
#define CK_LEVEL_EXACT   ((uint32_t) RH_CHECKPOINT_EXACT)
#define CK_LEVEL_COMPACT ((uint32_t) RH_CHECKPOINT_COMPACT)
#define CK_ENDIAN        0x01020304u
#define CK_MAXSECT       16

/* --- The integers and doubles of the header: what must be the same
	   for a restore (except HI_THREADS, which warns) -- ----------- */

enum { HI_KIND,
	   HI_THREADS,
	   HI_NSTATE,
	   HI_NPACKED,
	   HI_NBLOCKS,
	   HI_DEPTH,
	   HI_DELAY,
	   HI_WINDOW,
	   HI_VARKIND,
	   HI_EXTRAPOLATE,
	   HI_COEFFICIENTS,
	   HI_SOLVE_NE,
	   HI_NSPECT,
	   HI_NSPACE,
	   HI_NRAYS,
	   HI_NPRD,
	   HI_NACTATOM,
	   HI_NACTMOL,
	   HI_KRYLOV,
	   HI_NG_ORDER,
	   HI_NG_DELAY,
	   HI_NG_PERIOD,
	   HI_ACCEL_MOLS,
	   NHI };
enum { HD_ERRLIMIT,
	   HD_CONDMAX,
	   HD_SAFEGUARD,
	   HD_NOISE,
	   HD_ETAMAX,
	   NHD };

static const char *const hiName[NHI] = {"solver", "threads", "unknowns", "packed unknowns", "blocks", "solver.anderson.depth", "solver.anderson.delay",
										"solver.anderson.safeguard_window", "the variables (log or relative)", "solver.anderson.extrapolate",
										"solver.anderson.coefficients", "chemistry.solve_ne", "wavelengths", "depth points", "rays", "active PRD lines' atoms",
										"active atoms", "active molecules", "solver.newton.krylov_max", "solver.ng.order", "solver.ng.delay", "solver.ng.period", "solver.ng.molecules"};
static const char *const hdName[NHD] = {"solver.error_limit", "solver.anderson.cond_max", "solver.anderson.safeguard", "solver.newton.noise", "solver.newton.eta_max"};

/* --- The three modes of one walk over the blob: counting the bytes of a
	   section, writing it, reading it -- --------------------------- */

typedef enum { CK_COUNT,
			   CK_WRITE,
			   CK_READ } CkMode;

typedef struct {
	RHState    *rh;
	CkMode      mode;
	rh_write_fn write;
	rh_read_fn  read;
	void       *user;
	rh_status   status;
	size_t      bytes;
	uint64_t    hash; /* FNV-1a of the bytes so far: the trailer of the blob */
	double     *buf;  /* a restore of the compact level reads the populations, rho and ne here before it applies them */
} CkIO;

#define CK_FNV_BASIS 14695981039346656037ull

static void ckHash(CkIO *io, const void *buf, size_t n)
{
	const unsigned char *c = (const unsigned char *) buf;
	size_t               i;

	for (i = 0; i < n; i++) io->hash = (io->hash ^ c[i]) * 1099511628211ull;
}

static void ckBytes(CkIO *io, void *buf, size_t n)
{
	if (io->status != RH_OK || n == 0) return;
	io->bytes += n;
	if (io->mode == CK_WRITE) {
		ckHash(io, buf, n);
		if (io->write(io->user, buf, n) != 0) io->status = Fail(io->rh, RH_E_DATA, "rhSolverSave", "The write callback failed (%zu bytes)", n);
	} else if (io->mode == CK_READ) {
		if (io->read(io->user, buf, n) != 0)
			io->status = Fail(io->rh, RH_E_DATA, "rhSolverRestore", "The checkpoint is truncated or cannot be read: the read callback did not deliver %zu bytes", n);
		else
			ckHash(io, buf, n);
	}
}

static void ckI64(CkIO *io, int64_t *v)
{
	ckBytes(io, v, sizeof *v);
}

static void ckInt(CkIO *io, int *v)
{
	int64_t t = *v;

	ckI64(io, &t);
	if (io->mode == CK_READ && io->status == RH_OK) {
		if (t < INT32_MIN || t > INT32_MAX) {
			io->status = Fail(io->rh, RH_E_DATA, "rhSolverRestore", "The checkpoint holds a value out of range (%lld)", (long long) t);
			return;
		}
		*v = (int) t;
	}
}

static void ckLong(CkIO *io, long *v)
{
	int64_t t = *v;

	ckI64(io, &t);
	if (io->mode == CK_READ && io->status == RH_OK) *v = (long) t;
}

static void ckBool(CkIO *io, bool_t *v)
{
	int t = (*v != 0);

	ckInt(io, &t);
	if (io->mode == CK_READ && io->status == RH_OK) *v = (t != 0);
}

static void ckF64(CkIO *io, double *v)
{
	ckBytes(io, v, sizeof *v);
}

static void ckDoubles(CkIO *io, double *v, long n)
{
	ckBytes(io, v, (size_t) n * sizeof(double));
}

/* --- The sections -- ------------------------------------------- */

enum { S_ITER,
	   S_X,
	   S_GACC,
	   S_GX,
	   S_VSCL,
	   S_RING,
	   S_NGS,
	   S_BGSC,
	   S_COMPACT,
	   NSECT };
static const char secTag[NSECT][5] = {"ITER", "X   ", "GACC", "GX  ", "VSCL", "RING", "NGS ", "BGSC", "COMP"};

static bool_t relative(const RHState *rh)
{
	return rh->solver->outer.varKind == VARIABLES_RELATIVE;
}

static void secIter(CkIO *io, RHState *rh)
{
	register int n;

	SolverState      *os = &rh->solver->outer;
	SolverIter       *it = &os->iter;
	AndersonCounters *ac = &it->anderson.c;
	NewtonScalars    *ns = &it->newton.s;

	ckInt(io, &it->niter);
	ckInt(io, &it->measured);
	ckF64(io, &it->dpopsmax);
	ckF64(io, &it->lastChange);
	ckF64(io, &it->et.limit);
	ckF64(io, &it->et.target);
	ckF64(io, &it->et.residual);
	ckF64(io, &it->et.estimate);
	ckInt(io, &it->et.Nestimate);
	ckLong(io, &it->et.Geval);
	ckLong(io, &os->Gcount);
	ckF64(io, &os->neChange);
	ckF64(io, &os->chemChange);
	ckInt(io, &os->NresHist);
	for (n = 0; n < RES_HIST_MAX; n++) ckF64(io, &os->resHist[n]);
	ckBool(io, &it->anderson.haveGacc);
	ckLong(io, &ac->Ndamped);
	ckLong(io, &ac->Nguardplain);
	ckLong(io, &ac->Ncarried);
	ckLong(io, &ac->Ncarried_ok);
	ckLong(io, &ac->Nbadtrial);
	ckBool(io, &ns->headDone);
	ckLong(io, &ns->Neval);
	ckLong(io, &ns->Nbase);
	ckLong(io, &ns->Nkrylov);
	ckLong(io, &ns->Nline);
	ckLong(io, &ns->Nplain);
	ckLong(io, &ns->Nguard);
	ckLong(io, &ns->Nsteps);
	ckLong(io, &ns->Nlost);
	ckLong(io, &ns->Nrestore);
	ckLong(io, &ns->Ninvalid);
	ckLong(io, &ns->NbadProbe);
	ckF64(io, &ns->rnorm_prev);
	ckF64(io, &ns->eta);
	if (io->mode == CK_READ && io->status == RH_OK && (it->niter < 0 || os->NresHist < 0 || os->NresHist > RES_HIST_MAX))
		io->status = Fail(io->rh, RH_E_DATA, "rhSolverRestore", "The checkpoint holds an iteration state that cannot be (iteration %d, %d residuals)", it->niter, os->NresHist);
}

static void secRing(CkIO *io, RHState *rh)
{
	register int k;

	Anderson *a = rh->solver->outer.iter.anderson.a;
	int       slot, m = a->m;

	ckInt(io, &a->Npairs);
	ckInt(io, &a->newest);
	ckInt(io, &a->trial);
	ckF64(io, &a->fnorm_acc);
	ckF64(io, &a->fnorm_ref);
	ckLong(io, &a->Naccepted);
	ckLong(io, &a->Nextrapolated);
	ckLong(io, &a->Nrejected);
	ckLong(io, &a->Nplain);
	ckLong(io, &a->Ndropped);
	ckDoubles(io, a->fnorm_win, ANDERSON_WINDOW_MAX);
	if (io->status != RH_OK) return;
	if (a->Npairs < 0 || a->Npairs > m + 1 || a->newest < 0 || a->newest > m) {
		io->status = Fail(io->rh, RH_E_DATA, "rhSolverRestore", "The checkpoint holds an Anderson history that cannot be (%d pairs, newest %d, depth %d)", a->Npairs, a->newest, m);
		return;
	}
	for (k = 0; k < a->Npairs; k++) {
		slot = (a->newest - k + 2 * (m + 1)) % (m + 1);
		{
			int s = slot;

			ckInt(io, &s);
			if (io->mode == CK_READ && io->status == RH_OK && s != slot) {
				io->status = Fail(io->rh, RH_E_DATA, "rhSolverRestore", "The checkpoint holds the Anderson history in another order (slot %d, wanted %d)", s, slot);
				return;
			}
		}
		ckDoubles(io, a->u[slot], a->N);
		ckDoubles(io, a->g[slot], a->N);
		ckBytes(io, a->valid[slot], (size_t) a->N);
	}
}

static void secNgs(CkIO *io, RHState *rh)
{
	register int n, r;

	for (n = 0; n < rh->model->Nactiveatom + rh->model->Nactivemol; n++) {
		struct Ng *g = (n < rh->model->Nactiveatom) ? atomState(rh, rh->model->activeatoms[n])->Ng_n
													: moleculeState(rh, rh->model->activemols[n - rh->model->Nactiveatom])->Ng_nv;
		int        N = g->N, Norder = g->Norder, rows;

		ckInt(io, &N);
		ckInt(io, &Norder);
		if (io->mode == CK_READ && io->status == RH_OK && (N != g->N || Norder != g->Norder)) {
			io->status = Fail(io->rh, RH_E_DATA, "rhSolverRestore", "The checkpoint holds Ng histories of another size (%d values, order %d; here %d, %d)", N, Norder, g->N, g->Norder);
			return;
		}
		ckInt(io, &g->count);
		ckLong(io, &g->rejected);
		ckBool(io, &g->singular_warned);
		if (io->status != RH_OK) return;
		if (g->count < 0) {
			io->status = Fail(io->rh, RH_E_DATA, "rhSolverRestore", "The checkpoint holds an Ng history that cannot be (count %d)", g->count);
			return;
		}
		rows = MIN(g->count, g->Norder + 2);
		for (r = 0; r < rows; r++) ckDoubles(io, g->previous[r], g->N);
	}
}

static void secBgsc(CkIO *io, RHState *rh)
{
	BgScatterState *bg = &rh->solver->bgscatter;
	int             N = (bg->pending != NULL && bg->kappa != NULL) ? rh->model->spectrum.Nspect : 0, Nb = N;
	bool_t          hl = (N > 0 && bg->linear != NULL), hb = hl;

	ckInt(io, &Nb);
	ckBool(io, &hb);
	if (io->mode == CK_READ && io->status == RH_OK && (Nb != N || hb != hl)) {
		io->status = Fail(io->rh, RH_E_DATA, "rhSolverRestore",
						  "The background-scattering memory of the checkpoint has %d wavelengths%s, here %d%s: the options or the model differ", Nb, hb ? " with linear flags" : "", N,
						  hl ? " with linear flags" : "");
		return;
	}
	if (N > 0) {
		ckBytes(io, bg->pending, (size_t) N);
		if (hl) ckBytes(io, bg->linear, (size_t) N);
		ckBytes(io, bg->kappa, (size_t) N * sizeof(float));
	}
	ckLong(io, &bg->Nlinear);
}

/* --- The compact level (Q-115): the populations of the active atoms and molecules, rho of the PRD lines and ne, the
	   blocks of x that are not J (J20 is of the backgound polarization and is made again with J), in the order of the
	   blocks. A save takes them from x of the iteration state; a restore reads them into io->buf, one block after the
	   other -- ----------------------------------------------------------------------------------------- */

static bool_t compactBlock(const RHState *rh, int n)
{
	enum BlockKind kind = rh->solver->outer.blocks[n].kind;

	return kind != BLOCK_J && kind != BLOCK_J20;
}

static long compactSize(const RHState *rh)
{
	register int n;

	long N = 0;

	for (n = 0; n < rh->solver->outer.Nblocks; n++)
		if (compactBlock(rh, n)) N += rh->solver->outer.blocks[n].N;
	return N;
}

static void secCompact(CkIO *io, RHState *rh)
{
	register int n;

	long off = 0;

	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		if (!compactBlock(rh, n)) continue;
		ckDoubles(io, (io->mode == CK_READ) ? io->buf + off : rh->solver->outer.iter.x + rh->solver->outer.blockStart[n], rh->solver->outer.blocks[n].N);
		off += rh->solver->outer.blocks[n].N;
	}
}

static void section(CkIO *io, RHState *rh, int id)
{
	SolverIter *it = &rh->solver->outer.iter;

	switch (id) {
	case S_ITER:
		secIter(io, rh);
		break;
	case S_X:
		ckDoubles(io, it->x, rh->solver->outer.Nstate);
		break;
	case S_GACC:
		ckDoubles(io, it->anderson.gacc, rh->solver->outer.Nstate);
		break;
	case S_GX:
		ckDoubles(io, it->newton.gx, rh->solver->outer.Nstate);
		break;
	case S_VSCL:
		ckDoubles(io, rh->solver->outer.varScale, rh->solver->outer.Npacked);
		break;
	case S_RING:
		secRing(io, rh);
		break;
	case S_NGS:
		secNgs(io, rh);
		break;
	case S_COMPACT:
		secCompact(io, rh);
		break;
	default:
		secBgsc(io, rh);
		break;
	}
}

/* --- The header of this solver -- ------------------------------ */

static void headerOf(RHState *rh, int64_t hi[NHI], double hd[NHD])
{
	const InputData *in = &rh->options->input;
	SolverState     *os = &rh->solver->outer;

	memset(hi, 0, NHI * sizeof(int64_t));
	memset(hd, 0, NHD * sizeof(double));
	hi[HI_KIND]         = in->solver;
	hi[HI_THREADS]      = rh->run.Nthreads;
	hi[HI_NSTATE]       = (os->iter.active) ? os->Nstate : -1;
	hi[HI_NPACKED]      = (os->iter.active) ? os->Npacked : -1;
	hi[HI_NBLOCKS]      = (os->iter.active) ? os->Nblocks : -1;
	hi[HI_DEPTH]        = in->Anderson_depth;
	hi[HI_DELAY]        = in->Anderson_delay;
	hi[HI_WINDOW]       = in->Anderson_safeguard_window;
	hi[HI_VARKIND]      = (in->solver == SOLVER_NEWTON_KRYLOV) ? in->Newton_variables : in->Anderson_variables;
	hi[HI_EXTRAPOLATE]  = in->Anderson_extrapolate;
	hi[HI_COEFFICIENTS] = in->Anderson_coefficients;
	hi[HI_SOLVE_NE]     = in->solve_ne;
	hi[HI_NSPECT]       = rh->model->spectrum.Nspect;
	hi[HI_NSPACE]       = rh->atmos->Nspace;
	hi[HI_NRAYS]        = rh->model->rays.Nrays;
	hi[HI_NPRD]         = rh->model->NPRDactive;
	hi[HI_NACTATOM]     = rh->model->Nactiveatom;
	hi[HI_NACTMOL]      = rh->model->Nactivemol;
	hi[HI_KRYLOV]       = in->Newton_krylov_max;
	hi[HI_NG_ORDER]     = in->Ngorder;
	hi[HI_NG_DELAY]     = in->Ngdelay;
	hi[HI_NG_PERIOD]    = in->Ngperiod;
	hi[HI_ACCEL_MOLS]   = (in->accelerate_mols != 0);
	hd[HD_ERRLIMIT]     = in->errorLimit;
	hd[HD_CONDMAX]      = in->Anderson_cond_max;
	hd[HD_SAFEGUARD]    = in->Anderson_safeguard;
	hd[HD_NOISE]        = in->Newton_noise;
	hd[HD_ETAMAX]       = in->Newton_eta_max;
}

/* --- What the library cannot save or restore: RH_E_INPUT, naming it -- */

static rh_status checkable(RHState *rh, const char *routineName)
{
	if (rh->options->input.solver == SOLVER_NG)
		return Fail(rh, RH_E_INPUT, routineName,
					"solver.method = \"ng\" cannot be checkpointed (its state is the live arrays, the hydrostatic equilibrium and the Ng histories of the PRD): use \"anderson\", \"newton_krylov\" or \"fixed_point\"");
	if (rh->model->NPRDactive > 0 && rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP)
		return Fail(rh, RH_E_INPUT, routineName, "prd.angle_dependence = \"full\" cannot be checkpointed: the angle-dependent PRD keeps the intensities of the lines (Imu)");
	if (rh->model->hydrostatic)
		return Fail(rh, RH_E_INPUT, routineName, "atmosphere.hydrostatic = true cannot be checkpointed: the hydrostatic equilibrium changes the atmosphere");
	return RH_OK;
}

static void identity(RHState *rh, unsigned char dig[3][32])
{
	rhGridSha256(rh, dig[0]);
	memcpy(dig[1], rh->atmos->asread_sha256, 32);
	rhAtmosFieldDigest(rh, dig[2]);
}

/* --- The sections of this solver, in order -- ------------------- */

static int sectionList(RHState *rh, int list[NSECT], uint32_t level)
{
	SolverIter *it = &rh->solver->outer.iter;
	int         n  = 0;

	if (level == CK_LEVEL_COMPACT) {
		list[n++] = S_COMPACT;
		return n;
	}

	list[n++] = S_ITER;
	list[n++] = S_X;
	if (it->kind == SOLVER_ANDERSON && it->anderson.haveGacc) list[n++] = S_GACC;
	if (it->kind == SOLVER_NEWTON_KRYLOV) list[n++] = S_GX;
	if (it->kind != SOLVER_FIXED_POINT && relative(rh)) list[n++] = S_VSCL;
	if (it->kind == SOLVER_ANDERSON) list[n++] = S_RING;
	if (it->kind == SOLVER_FIXED_POINT) list[n++] = S_NGS;
	list[n++] = S_BGSC;
	return n;
}

/* ------- begin -------------------------- rhSolverSave.c --------- */

rh_status rhSolverSave(RHState *rh, rh_checkpoint_level level, rh_write_fn write_fn, void *user)
{
	const char routineName[] = "rhSolverSave";

	register int n;

	CkIO          io = {rh, CK_WRITE, write_fn, NULL, user, RH_OK, 0, CK_FNV_BASIS, NULL};
	SolverIter   *it = &rh->solver->outer.iter;
	int64_t       hi[NHI];
	double        hd[NHD];
	unsigned char dig[3][32];
	uint32_t      head[5];
	uint64_t      len[NSECT];
	int           list[NSECT], Nsect;
	int64_t       blk[2];

	ClearError(rh);
	if (write_fn == NULL) return Fail(rh, RH_E_INPUT, routineName, "No write function (NULL)");
	if (level != RH_CHECKPOINT_EXACT && level != RH_CHECKPOINT_COMPACT) return Fail(rh, RH_E_INPUT, routineName, "Unknown checkpoint level %d", (int) level);
	if (!rh->solver->atmosReady) return Fail(rh, RH_E_STATE, routineName, "There is no atmosphere: nothing to checkpoint");
	RH_TRY(checkable(rh, routineName));
	if (!it->active || it->kind != (int) rh->options->input.solver)
		return Fail(rh, RH_E_STATE, routineName,
					"There is no solve that stopped to checkpoint (none was run, it converged, reached its limit or failed, or the solver was initialized again since)");

	headerOf(rh, hi, hd);
	identity(rh, dig);
	Nsect   = sectionList(rh, list, (uint32_t) level);
	io.mode = CK_COUNT;
	for (n = 0; n < Nsect; n++) {
		io.bytes = 0;
		section(&io, rh, list[n]);
		len[n] = io.bytes;
	}
	RH_TRY(io.status);

	io.mode = CK_WRITE;
	memcpy(head, "RHCK", 4);
	head[1] = CK_VERSION;
	head[2] = CK_ENDIAN;
	head[3] = (uint32_t) sizeof(double);
	head[4] = (uint32_t) level;
	ckBytes(&io, head, sizeof head);
	ckBytes(&io, hi, sizeof hi);
	ckBytes(&io, hd, sizeof hd);
	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		blk[0] = rh->solver->outer.blocks[n].kind;
		blk[1] = rh->solver->outer.blocks[n].N;
		ckBytes(&io, blk, sizeof blk);
	}
	ckBytes(&io, dig, sizeof dig);
	{
		uint32_t ns = (uint32_t) Nsect;

		ckBytes(&io, &ns, sizeof ns);
	}
	for (n = 0; n < Nsect; n++) {
		char tag[4];

		memcpy(tag, secTag[list[n]], 4);
		ckBytes(&io, tag, 4);
		ckBytes(&io, &len[n], sizeof len[n]);
	}
	for (n = 0; n < Nsect && io.status == RH_OK; n++) {
		io.bytes = 0;
		section(&io, rh, list[n]);
		if (io.status == RH_OK && io.bytes != len[n]) io.status = Fail(rh, RH_E_INTERNAL, routineName, "Section %s wrote %zu bytes, counted %llu", secTag[list[n]], io.bytes, (unsigned long long) len[n]);
	}
	{
		uint64_t h = io.hash;

		ckBytes(&io, &h, sizeof h);
	}
	return io.status;
}
/* ------- end ---------------------------- rhSolverSave.c --------- */

/* ------- begin -------------------------- rhSolverRestore.c ------ */

/* --- Compares the header read with that of this solver; the fields
	   that are not known yet (-1) are skipped -- ------------------- */

static rh_status headerDiffers(RHState *rh, const int64_t *hi, const double *hd, const int64_t *cur, const double *curd)
{
	register int n;

	for (n = 0; n < NHI; n++) {
		if (n == HI_THREADS || cur[n] < 0) continue;
		if (hi[n] != cur[n])
			return Fail(rh, RH_E_DATA, "rhSolverRestore", "The checkpoint is of another run: its %s is %lld, here %lld", hiName[n], (long long) hi[n], (long long) cur[n]);
	}
	for (n = 0; n < NHD; n++)
		if (hd[n] != curd[n])
			return Fail(rh, RH_E_DATA, "rhSolverRestore", "The checkpoint is of another run: its %s is %.17g, here %.17g", hdName[n], hd[n], curd[n]);
	return RH_OK;
}

static rh_status restoreFail(RHState *rh, rh_status status)
{
	/* --- A restore that fails leaves the solver not initialized -- - */

	solverIterRelease(rh);
	rh->solver->initDone  = FALSE;
	rh->solver->solveDone = FALSE;
	return status;
}

/* --- The compact level (Q-115): the solver starts as rhInit makes it without the scatter iterations (RH_INIT_RESTORE),
	   the populations of the active atoms and molecules, rho and ne are set from the blob, with ne the background
	   that depends on it is made again (BackgroundOfState, as the first step of G), and one formal solution with
	   those populations fixed gives J (the one scattering pass of initScatter, not iterated: J is not iterated
	   from the J of another state). The solve that follows (rh_solver_solve) is a fresh one: no iteration state, the
	   history of the solver starts afresh -- ---------------------------------------------------------------- */

static rh_status restoreCompact(RHState *rh, CkIO *io, const int64_t *hi, const double *hd, const int64_t *blk, long Nblocks, int Nsect, const char *tag, uint64_t bytes)
{
	const char routineName[] = "rhSolverRestore";

	register int n;

	int64_t   now[NHI];
	double    nowd[NHD], dJmax = 0.0;
	double   *buf = NULL;
	long      N, off = 0;
	rh_status status;

	if (Nsect != 1 || memcmp(tag, secTag[S_COMPACT], 4)) return Fail(rh, RH_E_DATA, routineName, "The compact checkpoint does not hold exactly the section COMP");
	if ((status = rhInit(rh, RH_INIT_RESTORE)) != RH_OK) return restoreFail(rh, status);
	if ((status = stateInit(rh, NULL)) != RH_OK) return restoreFail(rh, status);
	headerOf(rh, now, nowd);
	if ((status = headerDiffers(rh, hi, hd, now, nowd)) != RH_OK) return restoreFail(rh, status);
	if (Nblocks != rh->solver->outer.Nblocks) return restoreFail(rh, Fail(rh, RH_E_DATA, routineName, "The checkpoint is of another run: it has %ld blocks of x, here %d", Nblocks, rh->solver->outer.Nblocks));
	for (n = 0; n < Nblocks; n++)
		if (blk[2 * n] != rh->solver->outer.blocks[n].kind || blk[2 * n + 1] != rh->solver->outer.blocks[n].N)
			return restoreFail(rh, Fail(rh, RH_E_DATA, routineName, "The checkpoint is of another run: block %d of x (%s) has %lld values, here %ld", n, rh->solver->outer.blocks[n].name,
										(long long) blk[2 * n + 1], rh->solver->outer.blocks[n].N));
	N = compactSize(rh);
	if (bytes != (uint64_t) N * sizeof(double)) return restoreFail(rh, Fail(rh, RH_E_DATA, routineName, "Section COMP of the checkpoint has %llu bytes, %ld values were expected", (unsigned long long) bytes, N));
	if ((status = RH_MALLOC(rh, buf, N)) != RH_OK) return restoreFail(rh, status);
	io->buf   = buf;
	io->bytes = 0;
	section(io, rh, S_COMPACT);
	if (io->status == RH_OK) {
		uint64_t h = io->hash, t = 0;

		ckBytes(io, &t, sizeof t);
		if (io->status == RH_OK && t != h) io->status = Fail(rh, RH_E_DATA, routineName, "The checkpoint is damaged: its checksum does not match");
	}
	if (io->status != RH_OK) {
		free(buf);
		return restoreFail(rh, io->status);
	}
	for (n = 0; n < rh->solver->outer.Nblocks; n++) {
		if (!compactBlock(rh, n)) continue;
		memcpy(rh->solver->outer.blocks[n].data, buf + off, (size_t) rh->solver->outer.blocks[n].N * sizeof(double));
		off += rh->solver->outer.blocks[n].N;
	}
	free(buf);
	if (rh->options->input.solve_ne == ITERATION && (status = BackgroundOfState(rh, FALSE)) != RH_OK) return restoreFail(rh, status);
	if ((status = refreshProfiles(rh)) != RH_OK) return restoreFail(rh, status); /* B-155: the profiles of the restored state */
	if (rh->solver->radiation.updateJ && (status = solveSpectrum(rh, FALSE, FALSE, &dJmax)) != RH_OK) return restoreFail(rh, status);
	Message(rh, " -- Compact checkpoint: populations, rho and ne restored, one scattering pass (dJ = %.3E); the solve starts afresh\n", dJmax);
	rh->solver->initDone      = TRUE;
	rh->solver->solveDone     = FALSE;
	rh->solver->solutionValid = FALSE;
	return RH_OK;
}

rh_status rhSolverRestore(RHState *rh, rh_read_fn read_fn, void *user)
{
	const char routineName[] = "rhSolverRestore";

	register int n;

	CkIO          io = {rh, CK_READ, NULL, read_fn, user, RH_OK, 0, CK_FNV_BASIS, NULL};
	SolverIter   *it = &rh->solver->outer.iter;
	int64_t       hi[NHI], cur[NHI], *blk = NULL, b2[2];
	double        hd[NHD], curd[NHD];
	unsigned char dig[3][32], mine[3][32];
	uint32_t      head[5], Nsect = 0;
	struct {
		char     tag[4];
		uint64_t bytes;
	} entry[CK_MAXSECT];
	int       id[CK_MAXSECT], have = 0, list[NSECT], need;
	long      Nblocks;
	rh_status status;

	ClearError(rh);
	if (read_fn == NULL) return Fail(rh, RH_E_INPUT, routineName, "No read function (NULL)");
	if (!rh->solver->atmosReady) return Fail(rh, RH_E_STATE, routineName, "A restore needs an atmosphere: rh_solver_set_atmos first");
	RH_TRY(checkable(rh, routineName));

	/* --- The head, the header and the identity, before anything of the
		   solver is touched --                            -------------- */

	ckBytes(&io, head, sizeof head);
	RH_TRY(io.status);
	if (memcmp(head, "RHCK", 4)) return Fail(rh, RH_E_DATA, routineName, "This is not a checkpoint: the magic number is not RHCK");
	if (head[1] != CK_VERSION) return Fail(rh, RH_E_DATA, routineName, "The checkpoint is of version %u, this library reads %u", head[1], CK_VERSION);
	if (head[2] != CK_ENDIAN) return Fail(rh, RH_E_DATA, routineName, "The checkpoint was written with another byte order");
	if (head[3] != (uint32_t) sizeof(double)) return Fail(rh, RH_E_DATA, routineName, "The checkpoint was written with doubles of %u bytes", head[3]);
	if (head[4] != CK_LEVEL_EXACT && head[4] != CK_LEVEL_COMPACT) return Fail(rh, RH_E_DATA, routineName, "The checkpoint is of a level (%u) that this library does not restore", head[4]);
	ckBytes(&io, hi, sizeof hi);
	ckBytes(&io, hd, sizeof hd);
	RH_TRY(io.status);
	if (hi[HI_NBLOCKS] < 0 || hi[HI_NBLOCKS] > 100000) return Fail(rh, RH_E_DATA, routineName, "The checkpoint holds %lld blocks of x", (long long) hi[HI_NBLOCKS]);
	Nblocks = (long) hi[HI_NBLOCKS];
	if (Nblocks > 0) {
		RH_TRY(RH_MALLOC(rh, blk, 2 * Nblocks));
		for (n = 0; n < Nblocks && io.status == RH_OK; n++) {
			ckBytes(&io, b2, sizeof b2);
			blk[2 * n]     = b2[0];
			blk[2 * n + 1] = b2[1];
		}
	}
	ckBytes(&io, dig, sizeof dig);
	ckBytes(&io, &Nsect, sizeof Nsect);
	if (io.status == RH_OK && (Nsect < 1 || Nsect > CK_MAXSECT)) io.status = Fail(rh, RH_E_DATA, routineName, "The checkpoint holds %u sections", Nsect);
	for (n = 0; n < (int) Nsect && io.status == RH_OK; n++) {
		ckBytes(&io, entry[n].tag, 4);
		ckBytes(&io, &entry[n].bytes, sizeof entry[n].bytes);
	}
	if (io.status != RH_OK) {
		free(blk);
		return io.status;
	}

	headerOf(rh, cur, curd);
	if ((status = headerDiffers(rh, hi, hd, cur, curd)) != RH_OK) {
		free(blk);
		return status;
	}
	identity(rh, mine);
	{
		static const char *const what[3] = {"wavelength grid", "atmosphere", "velocities or magnetic field"};

		for (n = 0; n < 3; n++)
			if (memcmp(dig[n], mine[n], 32)) {
				free(blk);
				return Fail(rh, RH_E_DATA, routineName, "The checkpoint is of another run: its %s differs from this solver's", what[n]);
			}
	}
	if (hi[HI_THREADS] != cur[HI_THREADS])
		Warning(rh, routineName,
				"The checkpoint was saved with %lld threads, this solver has %lld: the continuation agrees with the solve that did not stop only to rounding, not bit for bit",
				(long long) hi[HI_THREADS], (long long) cur[HI_THREADS]);

	if (head[4] == CK_LEVEL_COMPACT) {
		status = restoreCompact(rh, &io, hi, hd, blk, Nblocks, (int) Nsect, entry[0].tag, entry[0].bytes);
		free(blk);
		return status;
	}

	/* --- The solver starts as rhInit makes it, without the scatter
		   iterations, and gets the state of a fresh solve to fill -- */

	if ((status = rhInit(rh, RH_INIT_RESTORE)) != RH_OK) {
		free(blk);
		return restoreFail(rh, status);
	}
	if ((status = solverIterPrepare(rh)) != RH_OK) {
		free(blk);
		return restoreFail(rh, status);
	}
	{
		int64_t now[NHI];
		double  nowd[NHD];

		it->active = TRUE; /* for the sizes of headerOf */
		headerOf(rh, now, nowd);
		it->active = FALSE;
		status     = headerDiffers(rh, hi, hd, now, nowd);
		if (status == RH_OK) {
			for (n = 0; n < Nblocks; n++)
				if (blk[2 * n] != rh->solver->outer.blocks[n].kind || blk[2 * n + 1] != rh->solver->outer.blocks[n].N) {
					status = Fail(rh, RH_E_DATA, routineName, "The checkpoint is of another run: block %d of x (%s) has %lld values, here %ld", n, rh->solver->outer.blocks[n].name,
								  (long long) blk[2 * n + 1], rh->solver->outer.blocks[n].N);
					break;
				}
		}
	}
	free(blk);
	if (status != RH_OK) return restoreFail(rh, status);

	/* --- The sections: the ones this solver needs, each of the length
		   its reader consumes -- ------------------------------------ */

	it->kind = (int) rh->options->input.solver;
	need     = sectionList(rh, list, CK_LEVEL_EXACT); /* the sections without GACC: the haveGacc of the blob is not read yet */
	for (n = 0; n < (int) Nsect; n++) {
		int s;

		for (s = 0; s < NSECT && memcmp(entry[n].tag, secTag[s], 4); s++);
		if (s == NSECT || (have & (1 << s))) {
			status = Fail(rh, RH_E_DATA, routineName, "The checkpoint holds a section that is unknown or twice (%.4s)", entry[n].tag);
			return restoreFail(rh, status);
		}
		id[n] = s;
		have |= 1 << s;
	}
	for (n = 0; n < need; n++)
		if (!(have & (1 << list[n])) && list[n] != S_GACC) {
			status = Fail(rh, RH_E_DATA, routineName, "The checkpoint lacks the section %s of this solver", secTag[list[n]]);
			return restoreFail(rh, status);
		}
	for (n = 0; n < (int) Nsect && io.status == RH_OK; n++) {
		io.bytes = 0;
		section(&io, rh, id[n]);
		if (io.status == RH_OK && io.bytes != entry[n].bytes)
			io.status = Fail(rh, RH_E_DATA, routineName, "Section %s of the checkpoint has %llu bytes, its reader took %zu", secTag[id[n]], (unsigned long long) entry[n].bytes, io.bytes);
		if (id[n] == S_ITER && io.status == RH_OK && it->kind == SOLVER_ANDERSON && it->anderson.haveGacc != ((have & (1 << S_GACC)) != 0))
			io.status = Fail(rh, RH_E_DATA, routineName, "The checkpoint's accepted point and its section GACC disagree");
		if (id[n] == S_ITER && io.status == RH_OK && it->kind != SOLVER_ANDERSON && (have & (1 << S_GACC)))
			io.status = Fail(rh, RH_E_DATA, routineName, "The checkpoint holds a section GACC that is not of this solver");
	}
	if (io.status == RH_OK) {
		uint64_t h = io.hash, t = 0;

		ckBytes(&io, &t, sizeof t);
		if (io.status == RH_OK && t != h) io.status = Fail(rh, RH_E_DATA, routineName, "The checkpoint is damaged: its checksum does not match");
	}
	if (io.status != RH_OK) return restoreFail(rh, io.status);

	it->active                = TRUE;
	rh->solver->initDone      = TRUE;
	rh->solver->solveDone     = FALSE;
	rh->solver->solutionValid = FALSE;
	solverIterSnapshot(rh);
	return RH_OK;
}
/* ------- end ---------------------------- rhSolverRestore.c ------ */

/* ------- end ---------------------------- checkpoint.c ------------ */
