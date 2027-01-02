/* ------- file: -------------------------- twosolves.c -------------

	   Test driver of two solves in one process (Q-62, phase 4 of the
	   library track, docs/LIBRARY.md 6.3; tests/e2e/two_solves.py).
	   Not installed.

	   --------------------------                      ----------RH-- */

/* --- The rhf1d sequence (rhf1d.c: the same calls in the same order,
	   the same output files) run twice in one process. The mode is
	   given by the environment variable RH_TWO_SOLVES:

	   fresh  two RHState instances: the whole sequence in each
	   solve  one instance: the whole sequence, then the solve again on
			  the same atmosphere (initSolution, initScatter, Iterate and
			  the final formal solution and output)
	   atmos  one instance: the whole sequence, then the atmosphere read
			  again and everything that depends on it (MULTIatmos ..
			  getProfiles), then the solve and the output
	   other  as atmos, with another atmosphere: RH_TWO_SOLVES_ATMOS
			  names its file and RH_TWO_SOLVES_STOKES its magnetic field
			  (or "none"), which replace ATMOS_FILE and STOKES_INPUT of
			  the keyword file for the second run (an inversion's next
			  column)
	   shared one model, two states (Q-85 a4): the whole sequence in the
			  first state; then a second state is made on its model
			  (rhStateCreateOn: it shares the model, the options and the
			  tables), reads the same atmosphere, makes its own records
			  and solves it again (the sequence of mode fresh without the
			  model build: no readInput, no rhReadTables, no
			  readAtomicModels, SortLambda, buildBackgroundLines). At the end the
			  first state is freed before the second: the model, the
			  options and the tables are freed by the last reference. The
			  outputs of both runs are those of rhf1d, and the checksums
			  of the options and of the model (RH_READONLY_CHECK) after
			  the build and after each solve are equal
	   lines  one instance, one run (Q-85 a4): the sequence without
			  buildBackgroundLines; the first Background() must stop with
			  RH_E_STATE and a message that names buildBackgroundLines;
			  after buildBackgroundLines, Background() must succeed. The
			  driver prints both results; no files are compared
			  (tests/e2e/two_solves.py)
	   background  one instance: the whole sequence, then Background()
			  once more on the same atmosphere and nothing else; its
			  files (background.dat, brs.out, metals.out, molecules.out)
			  are compared with rhf1d's. Before Q-64 the second
			  Background() used the passive atoms the first had freed;
			  since Q-64 all but molecules.out are identical, which differs
			  at rounding level (hydrogen's populations from the atmosphere
			  are scaled in place by the first chemical equilibrium; Q-65,
			  Q-67)

	   warm   (Q-86) as atmos or other, but run 2 starts warm: rhSetAtmos keeps
			  the departure coefficients of run 1 (keepForWarm) and rhInit(WARM)
			  makes the populations of the new atmosphere from them, keeping J.
			  The atmosphere of run 2 is RH_TWO_SOLVES_ATMOS and _STOKES, if
			  they are set, else that of run 1
	   warmcold  warm, and then a run 3 that sets the atmosphere of run 1
			  again and starts cold: it must be what run 1 was
	   warmrules  the rules of b: warm start refused with nothing kept, b kept over a
			  refused set, released by a set without keepForWarm, another Nspace moved by column mass (Q-173)
			  (RH_TWO_SOLVES_ATMOS/_STOKES: T x 1.01; _REFUSED*: the moving one;
			  _OTHER, _OTHER_STOKES: another number of depth points, a warm start that resamples)
	   refusethenother  as other, after an atmosphere that the model was
			  not built for (RH_TWO_SOLVES_REFUSED, _REFUSED_STOKES) was
			  refused by rhSetAtmos: rhInit says that the state has no
			  atmosphere (RH_E_STATE), then rhSetAtmos sets the good one
			  and run 2 is solved

	   The environment variable RH_TWO_SOLVES_ITOP_PAD makes the descriptor's boundary
	   radiation one ray too narrow: rhSetAtmos must refuse it (RH_E_INPUT, both sizes).

	   Every rhSetAtmos is checksummed on its descriptor: the caller's
	   arrays are never written ("descriptor unchanged by rhSetAtmos").

	   The environment variable RH_TWO_SOLVES_STORE=memory gives each
	   state the memory store of the background (Q-75 a2) and of the PRD
	   weights (Q-76 b) and of Imu (Q-76 c) instead of the file store: the keyword front end
	   has no way to ask for it.

	   The environment variable RH_TWO_SOLVES_OMIT (J, J20 or Imu) makes the
	   driver a client that attaches less than initSolution needs for a
	   restart: after rhReadRestart it drops the J, the J20 (BACKGROUND_
	   POLARIZATION) or the filled mark of the Imu in memory, and
	   initSolution must stop with RH_E_STATE (tests/e2e/restart_files.py).

	   In the modes solve, atmos and other the model is kept: the second
	   run does not read the atoms and molecules again or sort the
	   wavelengths (readAtomicModels, readMolecularModels, SortLambda),
	   on purpose. The driver leaves out rhf1d's timers (stageTimer,
	   run statistics), which change no compared file; it sets the
	   floating-point traps after setOptions in each run, as rhf1d does.

	   After run N (1, 2) every file in the working directory that the
	   run created or changed (size, modification or status-change time,
	   inode) is copied to runN/; the files stay where they are, so the
	   second run sees what the first left behind, as a client working
	   in one directory would. One exception: before run 2 the driver
	   removes the J file and J20, because writeJ opens them
	   without truncating, so a shorter or partial J of run 2 would keep
	   run 1's tail and still compare equal (B-97, #700).

	   The driver's lines go to stderr, as RH's log does, so they keep
	   their place in the log: "twosolves: run N: solve" before the
	   solve, and after the run's output and its work statistics
	   (printWork) "twosolves: run N: end, status S" with the run's exit
	   status (ExitStatus) and "twosolves: run N: heap in use B bytes":
	   in a build with AddressSanitizer the bytes its allocator counts as
	   held by the program, exact; elsewhere glibc's mallinfo2 or
	   mallinfo, which counts chunks, not the bytes asked for, and
	   differs by up to a few kB between two runs that hold the same
	   bytes by ASan's count; "unknown" without either. Before run 1 it
	   reports "twosolves: heap before run 1: B bytes (C)", C the counter
	   (asan, glibc), and at the end, after freeing everything (freeRun,
	   freeGeometry, freeGrid, freeTables, Q-68), "twosolves: heap after free: B
	   bytes (C)"; then it clears both
	   states, so that LeakSanitizer reports whatever the free path
	   missed. In mode fresh the first instance is freed before the
	   second runs, so that the second starts from the same heap. The command
	   line is that of rhf1d. Exit status: that of the second run, 70
	   through ExitOnError on an error, 64 on a usage error of the
	   command line or of RH_TWO_SOLVES.
	   --                                              -------------- */

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#if defined(__has_feature)
#if __has_feature(address_sanitizer)
#define TWOSOLVES_ASAN 1
#endif
#endif
#if defined(__SANITIZE_ADDRESS__)
#define TWOSOLVES_ASAN 1
#endif
#if defined(TWOSOLVES_ASAN)
size_t __sanitizer_get_current_allocated_bytes(void); /* <sanitizer/allocator_interface.h> */
#define HEAP_COUNTER "asan"
#elif defined(__GLIBC__)
#include <malloc.h>
#define HEAP_COUNTER "glibc"
#else
#define HEAP_COUNTER "none"
#endif

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "geometryprogram.h"
#include "spectrum.h"
#include "background.h"
#include "statistics.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "atmosio.h"
#include "geomwriters.h"
#include "outputpath.h"
#include "atmosread.h"
#include "species.h"
#include "solver.h"
#include "setatmos.h"
#include "atmosinput.h"
#include "options.h"
#include "fileloader.h"

/* --- Two instances, for the mode fresh --          -------------- */

static Grid                   grid_a, grid_b;
static Grid                   grid_c;
static Geometry               geometry_a, geometry_b, geometry_c;
static RHState               *state_a, *state_b; /* rhStateCreate, in main */
static RHState               *state_c;           /* mode shared: rhStateCreateOn the model of state_a */
static const GeometryProgram *gp;                /* of the topology of rh (rhSelectGeometry) */
static AtmosReader            reader;            /* the atmosphere file between the atmosphere and the boundary (Q-74 c) */

/* --- The files of the working directory before a run -- ---------- */

#define TS_MAX_FILES 512

typedef struct {
	char      name[256];
	off_t     size;
	ino_t     ino;
	long long mtime_ns, ctime_ns;
} FileStamp;

static FileStamp before[TS_MAX_FILES];
static int       Nbefore;

/* ------- begin -------------------------- stampOf.c --------------- */

static void stampOf(const char *name, const struct stat *st, FileStamp *fs)
{
	snprintf(fs->name, sizeof(fs->name), "%s", name);
	fs->size = st->st_size;
	fs->ino  = st->st_ino;
#if defined(__APPLE__)
	fs->mtime_ns = st->st_mtimespec.tv_sec * 1000000000LL + st->st_mtimespec.tv_nsec;
	fs->ctime_ns = st->st_ctimespec.tv_sec * 1000000000LL + st->st_ctimespec.tv_nsec;
#else
	fs->mtime_ns = st->st_mtim.tv_sec * 1000000000LL + st->st_mtim.tv_nsec;
	fs->ctime_ns = st->st_ctim.tv_sec * 1000000000LL + st->st_ctim.tv_nsec;
#endif
}
/* ------- end ---------------------------- stampOf.c --------------- */

/* ------- begin -------------------------- snapshot.c -------------- */

static void snapshot(void)
{
	DIR           *dir = opendir(".");
	struct dirent *e;
	struct stat    st;

	Nbefore = 0;
	if (dir == NULL) {
		perror("twosolves: opendir");
		exit(EXIT_FAILURE);
	}
	while ((e = readdir(dir)) != NULL) {
		if (stat(e->d_name, &st) != 0 || !S_ISREG(st.st_mode)) continue;
		if (Nbefore == TS_MAX_FILES) {
			fprintf(stderr, "twosolves: more than %d files in the directory\n", TS_MAX_FILES);
			exit(EXIT_FAILURE);
		}
		stampOf(e->d_name, &st, &before[Nbefore++]);
	}
	closedir(dir);
}
/* ------- end ---------------------------- snapshot.c -------------- */

/* ------- begin -------------------------- copyFile.c -------------- */

static void copyFile(const char *from, const char *to)
{
	FILE  *in = fopen(from, "rb"), *out = fopen(to, "wb");
	char   buffer[65536];
	size_t n;

	if (in == NULL || out == NULL) {
		fprintf(stderr, "twosolves: cannot copy %s to %s: %s\n", from, to, RH_STRERROR(errno));
		exit(EXIT_FAILURE);
	}
	while ((n = fread(buffer, 1, sizeof(buffer), in)) > 0) {
		if (fwrite(buffer, 1, n, out) != n) {
			fprintf(stderr, "twosolves: write error on %s\n", to);
			exit(EXIT_FAILURE);
		}
	}
	if (ferror(in) || fclose(out) != 0) {
		fprintf(stderr, "twosolves: cannot copy %s to %s\n", from, to);
		exit(EXIT_FAILURE);
	}
	fclose(in);
}
/* ------- end ---------------------------- copyFile.c -------------- */

/* ------- begin -------------------------- keepOutput.c ------------ */

static void keepOutput(int run)
{
	/* --- Copy the files the run created or changed to run<run>/ -- */

	char           dirname[16], to[512];
	DIR           *dir;
	struct dirent *e;
	struct stat    st;
	FileStamp      now;
	int            n, changed, Ncopied = 0;

	snprintf(dirname, sizeof(dirname), "run%d", run);
	if (mkdir(dirname, 0755) != 0 && errno != EEXIST) {
		perror("twosolves: mkdir");
		exit(EXIT_FAILURE);
	}
	if ((dir = opendir(".")) == NULL) {
		perror("twosolves: opendir");
		exit(EXIT_FAILURE);
	}
	while ((e = readdir(dir)) != NULL) {
		if (stat(e->d_name, &st) != 0 || !S_ISREG(st.st_mode)) continue;
		stampOf(e->d_name, &st, &now);
		changed = TRUE;
		for (n = 0; n < Nbefore; n++) {
			if (!strcmp(before[n].name, now.name)) {
				changed = before[n].size != now.size || before[n].ino != now.ino ||
						  before[n].mtime_ns != now.mtime_ns ||
						  before[n].ctime_ns != now.ctime_ns;
				break;
			}
		}
		if (!changed) continue;
		snprintf(to, sizeof(to), "%s/%s", dirname, e->d_name);
		copyFile(e->d_name, to);
		Ncopied++;
	}
	closedir(dir);
	fprintf(stderr, "twosolves: run %d: %d files written, copied to %s/\n", run, Ncopied,
			dirname);
}
/* ------- end ---------------------------- keepOutput.c ------------ */

/* ------- begin -------------------------- reportHeap.c ------------ */

static long heapInUse(void)
{
	/* --- Under ASan its allocator counts the bytes the program holds
		   (mallinfo reads 0 there); otherwise glibc's, which also
		   holds libc's own per-thread caches --         -------------- */

#if defined(TWOSOLVES_ASAN)
	return (long) __sanitizer_get_current_allocated_bytes();
#elif defined(__GLIBC__) && (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 33))
	struct mallinfo2 mi = mallinfo2();

	return (long) (mi.uordblks + mi.hblkhd);
#elif defined(__GLIBC__)
	struct mallinfo mi = mallinfo();

	return (long) ((size_t) (unsigned int) mi.uordblks + (size_t) (unsigned int) mi.hblkhd);
#else
	return -1;
#endif
}

static void reportHeap(int run)
{
	long heap = heapInUse();

	if (heap < 0)
		fprintf(stderr, "twosolves: run %d: heap in use unknown\n", run);
	else
		fprintf(stderr, "twosolves: run %d: heap in use %ld bytes\n", run, heap);
}

static void reportHeapAt(const char *when)
{
	long heap = heapInUse();

	if (heap >= 0) fprintf(stderr, "twosolves: heap %s: %ld bytes (%s)\n", when, heap, HEAP_COUNTER);
}

static void freeAll(RHState *rh)
{
	if (rh == NULL) return;
	atmosReaderClose(&reader);
	gp->free_geometry(rh, rh->solver->geometry);
	gp->free_grid(rh);
	freeRun(rh);
}
/* ------- end ---------------------------- reportHeap.c ------------ */

/* ------- begin -------------------------- readAtmosphere.c -------- */

static void readAtmosphere(RHState *rh)
{
	ExitOnError(rh, rhReadAtmosphere(rh, gp, &reader)); /* parsed, built, NON_ICE decoded (Q-74 b, c) */
	if (rh->atmos->Stokes) ExitOnError(rh, gp->Bproject(rh));
}
/* ------- end ---------------------------- readAtmosphere.c -------- */

/* ------- begin -------------------------- setAtmosphere.c --------- */

/* --- The atmosphere as the program of run.c sets it (Q-86): parsed
	   into a descriptor (the model's grid flags from it, before the
	   model is built), then, once the model is built, the boundary
	   radiation and rhSetAtmos. The descriptor is checksummed before and
	   after rhSetAtmos: the caller's arrays are never written. RH_KEEP
	   in the environment variable RH_TWO_SOLVES_KEEP: rhSetAtmos keeps
	   the departure coefficients (modes with a warm start) -- ------- */

static RHAtmosInput input;
static bool_t       keepForWarm = FALSE;
#define MAX_ACTIVE_ATOMS_SNAP 8

static unsigned long long fnv(unsigned long long h, const void *p, size_t n)
{
	const unsigned char *c = (const unsigned char *) p;
	size_t               i;

	for (i = 0; i < n; i++) h = (h ^ c[i]) * 1099511628211ULL;
	return h;
}

static unsigned long long descriptorChecksum(const RHAtmosInput *in)
{
	unsigned long long h = 14695981039346656037ULL;
	const Atmos1DData *d = &in->atmos;
	size_t             N = (size_t) d->Ndep;
	int                n;

	h = fnv(h, d->ID, sizeof(d->ID));
	h = fnv(h, d->scaleStr, sizeof(d->scaleStr));
	h = fnv(h, &d->gravity, sizeof(d->gravity));
	h = fnv(h, &d->Ndep, sizeof(d->Ndep));
	h = fnv(h, &d->NnH, sizeof(d->NnH));
	h = fnv(h, d->dscale, N * sizeof(double));
	h = fnv(h, d->T, N * sizeof(double));
	h = fnv(h, d->ne, N * sizeof(double));
	h = fnv(h, d->vel, N * sizeof(double));
	h = fnv(h, d->vturb, N * sizeof(double));
	if (d->nH != NULL) h = fnv(h, d->nH[0], N_HYDROGEN_MULTI * N * sizeof(double));
	if (in->field.present) {
		h = fnv(h, in->field.B, N * sizeof(double));
		h = fnv(h, in->field.gamma_B, N * sizeof(double));
		h = fnv(h, in->field.chi_B, N * sizeof(double));
	}
	if (in->Itop != NULL) h = fnv(h, in->Itop[0], (size_t) in->NspectItop * (size_t) in->NraysItop * sizeof(double));
	(void) n;
	return h;
}

static void parseAtmosphere(RHState *rh)
{
	/* --- Before the model is built: the atmosphere file and the field,
		   and the grid flags of the model from them -- --------------- */

	rhFreeAtmosInput(rh, &input);
	ExitOnError(rh, rhParseAtmosInput(rh, &reader, &input));
	rhSetModelGridFlags(rh, &input);
}

/* --- A TOML restart (restart.state_file): the populations of the file, once the atmosphere is built, as rh reads them
	   (build.c) -- ---------------------------------------------------- */

static rh_status readStatePopsHook(RHState *rh, void *user)
{
	(void) user;
	return rhReadStatePopsRestart(rh);
}

static rh_status setAtmosphereStatus(RHState *rh)
{
	/* --- After the model is built: the boundary radiation, and the set (what
		   rhf1d does after the models and the wavelengths: the atmosphere and
		   what depends on it). Returns the status of rhSetAtmos -- ------- */

	RHSetAtmosParams   params = {.analyze = TRUE, .keepForWarm = keepForWarm, .beforeArrays = readStatePopsHook, .afterBuild = parseNonIceHook};
	unsigned long long before, after;
	rh_status          status;

	status = rhParseBoundaryInput(rh, &input);
	if (status != RH_OK) return status;
	if (getenv("RH_TWO_SOLVES_ITOP_PAD") != NULL && input.Itop != NULL) input.NraysItop--; /* a boundary of the wrong size (tests/e2e/two_solves.py, mode itop) */
	before = descriptorChecksum(&input);
	status = rhSetAtmos(rh, &input, &params);
	after  = descriptorChecksum(&input);
	if (before != after) {
		fprintf(stderr, "twosolves: rhSetAtmos changed the descriptor of the caller (checksum %016llx, then %016llx)\n", before, after);
		exit(EXIT_FAILURE);
	}
	fprintf(stderr, "twosolves: descriptor unchanged by rhSetAtmos (checksum %016llx)\n", after);
	rhFreeAtmosInput(rh, &input);
	return status;
}

static void setAtmosphere(RHState *rh)
{
	ExitOnError(rh, setAtmosphereStatus(rh));
}
/* ------- end ---------------------------- setAtmosphere.c --------- */

/* ------- begin -------------------------- omitRestart.c ----------- */

static void omitRestart(RHState *rh)
{
	/* --- A client that forgot to attach what a restart needs (Q-77 b
		   review): what rhReadRestart attached is dropped -- -------- */

	const char *what = getenv("RH_TWO_SOLVES_OMIT");

	if (what == NULL) return;
	if (!strcmp(what, "J"))
		freeMatrixClear(rh, (void ***) &rh->solver->radiation.J_restart);
	else if (!strcmp(what, "J20"))
		freeMatrixClear(rh, (void ***) &rh->solver->radiation.J20_restart);
	else if (!strcmp(what, "Imu"))
		rh->solver->radiation.imu_restored = FALSE;
	else {
		fprintf(stderr, "twosolves: RH_TWO_SOLVES_OMIT must be J, J20 or Imu\n");
		exit(RH_EXIT_USAGE);
	}
}
/* ------- end ---------------------------- omitRestart.c ----------- */

/* ------- begin -------------------------- writersWanted.c -------- */

static bool_t writersWanted(void)
{
	/* --- RH_TWO_SOLVES_WRITERS=none: a library client that attaches no
		   writer and writes no file itself (Q-78 a, tests/e2e/
		   output_writers.py) -- --------------------------------- */

	const char *what = getenv("RH_TWO_SOLVES_WRITERS");

	return what == NULL || strcmp(what, "none") != 0;
}
/* ------- end ---------------------------- writersWanted.c -------- */

/* ------- begin -------------------------- warmCheck.c ------------- */

/* --- The departure coefficients of the last solve, taken here from its
	   populations (n/nstar of the active atoms, 1 where nstar is not
	   positive), independently of the library's capture; and the check
	   that rhInit(RH_INIT_WARM) made n = b nstar(new) renormalised at each
	   depth to the total (tests/e2e/two_solves.py, mode warm*): the
	   deviation from that, and from the same with b = 1, which must be
	   large for the check to tell a lost b from a kept one -- ------- */

static double *bSnap[MAX_ACTIVE_ATOMS_SNAP];

static void snapshotB(RHState *rh)
{
	register int nact, i, k;

	for (nact = 0; nact < rh->model->Nactiveatom && nact < MAX_ACTIVE_ATOMS_SNAP; nact++) {
		const Atom *atom = rh->model->activeatoms[nact];
		AtomState  *ast  = atomState(rh, atom);
		int         Ns   = rh->atmos->Nspace;

		free(bSnap[nact]);
		bSnap[nact] = (double *) malloc((size_t) atom->Nlevel * (size_t) Ns * sizeof(double));
		for (i = 0; i < atom->Nlevel; i++)
			for (k = 0; k < Ns; k++) bSnap[nact][i * Ns + k] = (ast->nstar[i][k] > 0.0) ? ast->n[i][k] / ast->nstar[i][k] : 1.0;
	}
}

static void checkWarmPops(RHState *rh)
{
	register int nact, i, k;

	double devB = 0.0, devLTE = 0.0, maxB1 = 0.0;

	for (nact = 0; nact < rh->model->Nactiveatom && nact < MAX_ACTIVE_ATOMS_SNAP; nact++) {
		const Atom *atom = rh->model->activeatoms[nact];
		AtomState  *ast  = atomState(rh, atom);
		int         Ns   = rh->atmos->Nspace;

		for (k = 0; k < Ns; k++) {
			double sumB = 0.0, sumL = 0.0, sumstar = 0.0, scaleB, scaleL, tot;

			for (i = 0; i < atom->Nlevel; i++) {
				sumB += bSnap[nact][i * Ns + k] * ast->nstar[i][k];
				sumL += ast->nstar[i][k];
				sumstar += ast->nstar[i][k];
			}
			tot    = (ast->ntotal != NULL) ? ast->ntotal[k] : sumstar;
			scaleB = tot / sumB;
			scaleL = tot / sumL;
			for (i = 0; i < atom->Nlevel; i++) {
				double expB = bSnap[nact][i * Ns + k] * ast->nstar[i][k] * scaleB;
				double expL = ast->nstar[i][k] * scaleL;
				double d1   = fabs(ast->n[i][k] - expB) / expB;
				double d2   = fabs(ast->n[i][k] - expL) / expL;

				if (d1 > devB) devB = d1;
				if (d2 > devLTE) devLTE = d2;
				if (fabs(bSnap[nact][i * Ns + k] - 1.0) > maxB1) maxB1 = fabs(bSnap[nact][i * Ns + k] - 1.0);
			}
		}
	}
	fprintf(stderr, "twosolves: warm start populations: deviation from b nstar(new) renormalised %.3e, from nstar(new) renormalised (b = 1) %.3e, max |b - 1| %.3e\n",
			devB, devLTE, maxB1);
}
/* ------- end ---------------------------- warmCheck.c ------------- */

/* ------- begin -------------------------- solveAndWrite.c --------- */

static void solveAndWrite(RHState *rh, int run, enum RHInitMode initMode)
{
	/* --- rhf1d from initSolution to the end: the solve, the final
		   formal solution(s) and every output file, in rhf1d's order -- */

	RHSolveParams  solve = {.NmaxIter = rh->options->input.NmaxIter, .iterLimit = rh->options->input.iterLimit};
	RHSynthRequest synth = {.stokes_full = TRUE};

	fprintf(stderr, "twosolves: run %d: solve\n", run);
	if (initMode == RH_INIT_COLD) {
		ExitOnError(rh, rhReadRestart(rh));
		omitRestart(rh);
		ExitOnError(rh, rhReadRadrateRestart(rh));
	} else {
		fprintf(stderr, "twosolves: run %d: warm start\n", run);
	}
	ExitOnError(rh, rhInit(rh, initMode));
	if (initMode == RH_INIT_WARM) checkWarmPops(rh);
	ExitOnError(rh, rhSolve(rh, &solve));
	{
		/* --- How the solve ended (Q-87 a), for the test to read against the log -- */

		static const char *const outcome[] = {"NOT_RUN", "CONVERGED", "LIMIT", "STOPPED", "FAILED"};
		const SolveInfo         *info      = &rh->solver->outer.info;

		fprintf(stderr, "twosolves: run %d: solve info: outcome=%s converged=%d niter=%d change=%.4E seconds=%.3E\n", run,
				outcome[info->outcome], (int) info->converged, info->niter, info->lastChange, info->seconds);
	}
	ExitOnError(rh, rhSynthesize(rh, &synth));
	if (writersWanted()) ExitOnError(rh, rhWriteOutputsH5(rh)); /* result.h5, state.h5, diagnostics.h5, as rh writes them (Q-122) */
	printWork(rh);
	rhReadOnlyReport(rh, "solved");
}
/* ------- end ---------------------------- solveAndWrite.c --------- */

/* ------- begin -------------------------- wholeRun.c -------------- */

static void wholeRun(RHState *rh, int argc, char *argv[], int run)
{
	/* --- The rhf1d sequence from the command line to the output -- - */

	ExitOnError(rh, setOptions(rh, argc, argv, STATUS_RUN));
	SetFPEtraps(rh);
	ExitOnError(rh, readInput(rh)); /* -i run.toml (Q-122: the drivers read TOML) */
	rh->solver->radiation.updateJ = TRUE;
	if (getenv("RH_TWO_SOLVES_STORE") != NULL && !strcmp(getenv("RH_TWO_SOLVES_STORE"), "memory")) {
		rh->options->input.background_store = BG_STORE_MEMORY; /* the TOML front end's default */
		rh->options->input.prd_store        = PRD_STORE_MEMORY;
		rh->options->input.imu_store        = IMU_STORE_MEMORY;
		rh->options->input.outputBRS        = FALSE; /* no index copy either (the TOML default, Q-78 c) */
	}

	ExitOnError(rh, rhReadData(rh));
	ExitOnError(rh, rhAttachStores(rh));
	if (writersWanted()) ExitOnError(rh, rhAttachAnalysisWriter(rh));
	ExitOnError(rh, gp->init_rays(rh));
	ExitOnError(rh, readAbundance(rh));
	parseAtmosphere(rh); /* the model is built for this atmosphere (its grid flags) */
	ExitOnError(rh, rhReadPopsRestart(rh));
	ExitOnError(rh, readAtomicModels(rh));
	ExitOnError(rh, readMolecularModels(rh));
	ExitOnError(rh, SortLambda(rh));
	ExitOnError(rh, buildBackgroundLines(rh));
	rh->model->built = TRUE; /* the sequence of rhModelBuildEnd, with the parser and the restart reader between the steps */
	rhReadOnlyReport(rh, "built");
	setAtmosphere(rh); /* the boundary, the atmosphere, the records and arrays of the species (Q-85 a4), the background, the profiles */
	solveAndWrite(rh, run, RH_INIT_COLD);
	atmosReaderClose(&reader);
}
/* ------- end ---------------------------- wholeRun.c -------------- */

/* ------- begin -------------------------- linesRun.c --------------- */

static void linesRun(RHState *rh, int argc, char *argv[])
{
	/* --- The rhf1d sequence up to the first Background(), without
		   buildBackgroundLines (mode lines): the model is built but for
		   the lines of the background, and Background() says so
		   instead of failing in a worker thread -- ------------------ */

	bool_t    analyze, equilibria_only;
	rh_status status;

	ExitOnError(rh, setOptions(rh, argc, argv, STATUS_RUN));
	SetFPEtraps(rh);
	ExitOnError(rh, readInput(rh));
	rh->solver->radiation.updateJ = TRUE;
	ExitOnError(rh, rhReadData(rh));
	ExitOnError(rh, rhAttachStores(rh));
	ExitOnError(rh, rhAttachAnalysisWriter(rh));
	ExitOnError(rh, gp->init_rays(rh));
	ExitOnError(rh, readAbundance(rh));
	readAtmosphere(rh);
	ExitOnError(rh, rhReadPopsRestart(rh));
	ExitOnError(rh, readAtomicModels(rh));
	ExitOnError(rh, readMolecularModels(rh));
	ExitOnError(rh, SortLambda(rh));
	ExitOnError(rh, solverSetup(rh));
	ExitOnError(rh, atmosArrays(rh));
	ExitOnError(rh, rhReadBoundary(rh, gp, &reader));

	status = Background(rh, analyze = TRUE, equilibria_only = FALSE);
	fprintf(stderr, "twosolves: lines: Background() before buildBackgroundLines: %s: %s\n",
			(status == RH_OK) ? "RH_OK" : (rh->error.code == RH_E_STATE) ? "RH_E_STATE"
																		 : "another error",
			(status == RH_OK) ? "" : rh->error.message);
	if (status != RH_OK) ClearError(rh);

	ExitOnError(rh, buildBackgroundLines(rh));
	status = Background(rh, analyze = TRUE, equilibria_only = FALSE);
	fprintf(stderr, "twosolves: lines: Background() after buildBackgroundLines: %s\n", (status == RH_OK) ? "RH_OK" : "failed");
	ExitOnError(rh, status);
	atmosReaderClose(&reader);
}
/* ------- end ---------------------------- linesRun.c --------------- */

/* ------- begin -------------------------- sharedRun.c -------------- */

static void sharedRun(RHState *rh, int run)
{
	/* --- A second state on the model of the first (mode shared): its
		   own atmosphere and solver, the options, the tables and the
		   model the first state's. What it does of the rhf1d sequence is
		   what depends on its atmosphere: the model is built and
		   read-only. The command line is the first state's, by value
		   (the log file is shared), the state's own values derived
		   from the options are set (optionsApplyState) -- ------------- */

	if (rhStateCreateOn(rh->model, &state_c) != RH_OK) {
		fprintf(stderr, "twosolves: no memory for the state\n");
		exit(RH_EXIT_FATAL);
	}
	state_c->atmos->grid      = &grid_c;
	state_c->solver->geometry = &geometry_c;
	ExitOnError(state_c, rhSelectGeometry(state_c, &gp));
	gp->link_geometry(state_c);
	state_c->commandline = rh->commandline;
	ExitOnError(state_c, optionsApplyState(state_c));
	SetFPEtraps(state_c);
	state_c->solver->radiation.updateJ = TRUE;
	rh                                 = state_c;

	ExitOnError(rh, rhAttachStores(rh));
	if (writersWanted()) ExitOnError(rh, rhAttachAnalysisWriter(rh));
	ExitOnError(rh, gp->init_rays(rh)); /* the rays are the model's: made, returns at once */
	parseAtmosphere(rh);
	ExitOnError(rh, rhReadPopsRestart(rh)); /* the file of OLD_POPULATIONS, as it is now (as mode fresh) */
	setAtmosphere(rh);
	solveAndWrite(rh, run, RH_INIT_COLD);
	atmosReaderClose(&reader);
}
/* ------- end ---------------------------- sharedRun.c -------------- */

/* ------- begin -------------------------- removeJ.c --------------- */

static void removeJ(RHState *rh)
{
	/* --- Before run 2: J and J20 are opened without O_TRUNC by
		   writeJ (B-97, #700), so run 1's files would hide a
		   shorter or partial J of run 2 -- ------------------------ */

	char pathJ[OUTPUT_PATH_LENGTH], pathJ20[OUTPUT_PATH_LENGTH], pathJgas[OUTPUT_PATH_LENGTH];

	ExitOnError(rh, rhOutputPath(rh, "removeJ", rh->options->input.JFile, pathJ, sizeof(pathJ)));
	ExitOnError(rh, rhJ20Path(rh, "removeJ", pathJ, pathJ20, sizeof(pathJ20)));
	ExitOnError(rh, rhOutputPath(rh, "removeJ", rh->options->input.JgasFile, pathJgas, sizeof(pathJgas)));
	if (rh->options->input.JFile[0] != '\0' && remove(pathJ) != 0 && errno != ENOENT) {
		fprintf(stderr, "twosolves: cannot remove %s: %s\n", pathJ, RH_STRERROR(errno));
		exit(EXIT_FAILURE);
	}
	if (remove(pathJ20) != 0 && errno != ENOENT) {
		fprintf(stderr, "twosolves: cannot remove %s: %s\n", pathJ20, RH_STRERROR(errno));
		exit(EXIT_FAILURE);
	}

	/* --- And the Jgas.dat run 1 wrote (PRD_ANGLE_APPROX), which run
		   2 would read as rhf1d does in a directory that has one
		   (restartJgas, Q-67), and Imu.dat (PRD_ANGLE_DEP), opened
		   without O_TRUNC as well (B-99, #712) -- --------------- */

	if (rh->options->input.JgasFile[0] != '\0' && remove(pathJgas) != 0 && errno != ENOENT) {
		fprintf(stderr, "twosolves: cannot remove %s: %s\n", pathJgas, RH_STRERROR(errno));
		exit(EXIT_FAILURE);
	}
	if (remove(IMU_FILENAME) != 0 && errno != ENOENT) {
		fprintf(stderr, "twosolves: cannot remove %s: %s\n", IMU_FILENAME, RH_STRERROR(errno));
		exit(EXIT_FAILURE);
	}
}
/* ------- end ---------------------------- removeJ.c --------------- */

/* ------- begin -------------------------- warmRules.c ------------- */

static void expectStatus(RHState *rh, const char *label, rh_status status, rh_status want, const char *fragment)
{
	/* --- One line per step of mode warmrules, for the test to read -- */

	const char *name = (status == RH_OK) ? "RH_OK" : (status == RH_E_STATE) ? "RH_E_STATE"
												 : (status == RH_E_DATA)    ? "RH_E_DATA"
												 : (status == RH_E_INPUT)   ? "RH_E_INPUT"
																			: "another error";

	fprintf(stderr, "twosolves: warmrule: %s: %s: %s\n", label, name, (status == RH_OK) ? "" : rh->error.message);
	if (status != want || (fragment != NULL && status != RH_OK && strstr(rh->error.message, fragment) == NULL)) {
		fprintf(stderr, "twosolves: warmrule: %s: not as expected\n", label);
		exit(EXIT_FAILURE);
	}
	if (status != RH_OK) ClearError(rh);
}

static rh_status setWith(RHState *rh, const char *atmos, const char *stokes, bool_t keep)
{
	keepForWarm = keep;
	strcpy(rh->options->input.atmos_input, atmos);
	strcpy(rh->options->input.Stokes_input, stokes);
	parseAtmosphere(rh);
	return setAtmosphereStatus(rh);
}

static void coldSolve(RHState *rh)
{
	RHSolveParams solve = {.NmaxIter = rh->options->input.NmaxIter, .iterLimit = rh->options->input.iterLimit};

	ExitOnError(rh, rhInit(rh, RH_INIT_COLD));
	ExitOnError(rh, rhSolve(rh, &solve));
}

static void warmRules(RHState *rh)
{
	/* --- The rules of the departure coefficients b (rhSetAtmos, rhInit):
		   b is from the last completed solve. Run 1 is solved; then (1) a set
		   without keepForWarm and a warm start: nothing was kept, refused;
		   (2) a cold solve, and a set with keepForWarm on T x 1.01 keeps b;
		   (3) a refused set with keepForWarm and a good one after it keep the
		   b that exists, and the warm start works (its populations are b
		   nstar(new), checked); (4) a set without keepForWarm after a
		   completed solve releases it: refused; (5) a set with keepForWarm
		   on an atmosphere of 80 depth points, after a solve of the
		   82: refused with both sizes -- -------------------------- */

	char          atmos1[MAX_VALUE_LENGTH], stokes1[MAX_VALUE_LENGTH];
	RHSolveParams solve;

	ExitOnError(rh, rhStateOwnOptions(rh));
	strcpy(atmos1, rh->options->input.atmos_input);
	strcpy(stokes1, rh->options->input.Stokes_input);
	solve.NmaxIter  = rh->options->input.NmaxIter;
	solve.iterLimit = rh->options->input.iterLimit;

	ExitOnError(rh, setWith(rh, atmos1, stokes1, FALSE));
	expectStatus(rh, "nothing captured", rhInit(rh, RH_INIT_WARM), RH_E_STATE, "none was kept");

	/* --- The order of the calls (Q-87 a): the refused warm start left no
		   initialization, so rhSolve and rhSynthesize are refused; after
		   a solve, a second rhSolve is refused until the next rhInit -- */

	{
		RHSynthRequest synth = {.stokes_full = FALSE};

		expectStatus(rh, "solve without init", rhSolve(rh, &solve), RH_E_STATE, "rhInit");
		expectStatus(rh, "synthesize without init", rhSynthesize(rh, &synth), RH_E_STATE, "rhInit");
	}

	coldSolve(rh);
	expectStatus(rh, "second solve", rhSolve(rh, &solve), RH_E_STATE, "second rhSolve");
	snapshotB(rh);
	ExitOnError(rh, setWith(rh, getenv("RH_TWO_SOLVES_ATMOS"), getenv("RH_TWO_SOLVES_STOKES"), TRUE));
	expectStatus(rh, "refused set with keepForWarm", setWith(rh, getenv("RH_TWO_SOLVES_REFUSED"), getenv("RH_TWO_SOLVES_REFUSED_STOKES"), TRUE),
				 RH_E_DATA, NULL);
	ExitOnError(rh, setWith(rh, getenv("RH_TWO_SOLVES_ATMOS"), getenv("RH_TWO_SOLVES_STOKES"), TRUE));
	expectStatus(rh, "warm after a refused set and a retry", rhInit(rh, RH_INIT_WARM), RH_OK, NULL);
	checkWarmPops(rh);
	ExitOnError(rh, rhSolve(rh, &solve));

	/* --- A refused call leaves the solved state as it was (Q-87 a
		   review): an unknown init mode, a refused descriptor (the one
		   the model was not built for), a warm start that cannot be had;
		   the solve is not redone, and the synthesis, which may be
		   repeated, works -- -------------------------------------- */

	{
		RHSynthRequest synth = {.stokes_full = FALSE};

		expectStatus(rh, "unknown init mode", rhInit(rh, (enum RHInitMode) 7), RH_E_INPUT, "Unknown initialization mode");
		expectStatus(rh, "refused set keeps the solved state",
					 setWith(rh, getenv("RH_TWO_SOLVES_REFUSED"), getenv("RH_TWO_SOLVES_REFUSED_STOKES"), FALSE), RH_E_DATA, NULL);
		expectStatus(rh, "solve after the refusals", rhSolve(rh, &solve), RH_E_STATE, "second rhSolve");
		expectStatus(rh, "synthesize after the refusals", rhSynthesize(rh, &synth), RH_OK, NULL);
		expectStatus(rh, "synthesize repeated", rhSynthesize(rh, &synth), RH_OK, NULL);
	}

	ExitOnError(rh, setWith(rh, getenv("RH_TWO_SOLVES_ATMOS"), getenv("RH_TWO_SOLVES_STOKES"), FALSE));
	expectStatus(rh, "after a set without keepForWarm", rhInit(rh, RH_INIT_WARM), RH_E_STATE, "none was kept");

	coldSolve(rh);
	ExitOnError(rh, setWith(rh, getenv("RH_TWO_SOLVES_OTHER"), getenv("RH_TWO_SOLVES_OTHER_STOKES"), TRUE));
	/* --- Another number of depth points (Q-173): the kept solution is moved onto the column mass of the new atmosphere,
		   and the solve goes on from it -- -------------------------------------------------------------------------- */

	expectStatus(rh, "other number of depth points", rhInit(rh, RH_INIT_WARM), RH_OK, NULL);
	expectStatus(rh, "solve on another number of depth points", rhSolve(rh, &solve), RH_OK, NULL);
}
/* ------- end ---------------------------- warmRules.c ------------- */

/* ------- begin -------------------------- endRun.c ---------------- */

static bool_t fd0_at_start = FALSE;

static void endRun(RHState *rh, int run)
{
	int fd = (rh->solver->background.store != NULL && !strcmp(rh->solver->background.store->ops->name, "file"))
				 ? fileStoreFd(rh->solver->background.store)
				 : -1;

	keepOutput(run);

	/* --- The descriptors of the process stay its own (B-110, Q-75): the
		   background file of this state is on a descriptor above 2, and
		   standard input, if it was open at the start, still is. A state
		   that closed another one's descriptor 0 shows here -- ------ */

	fprintf(stderr, "twosolves: run %d: descriptor 0 %s, background file on descriptor %d\n", run,
			(fcntl(0, F_GETFD) != -1) ? "open" : "closed", fd);
	fprintf(stderr, "twosolves: run %d: end, status %d\n", run, ExitStatus(rh));
	reportHeap(run);
}
/* ------- end ---------------------------- endRun.c ---------------- */

/* ------- begin -------------------------- setFile.c --------------- */

static void setFile(char *field, const char *variable)
{
	const char *value = getenv(variable);

	if (value == NULL || strlen(value) >= MAX_VALUE_LENGTH) {
		fprintf(stderr, "twosolves: mode other needs %s (a file name shorter than %d)\n",
				variable, MAX_VALUE_LENGTH);
		exit(RH_EXIT_USAGE);
	}
	strcpy(field, value);
}
/* ------- end ---------------------------- setFile.c --------------- */

/* ------- begin -------------------------- twosolves.c ------------- */

int main(int argc, char *argv[])
{
	const char *mode = getenv("RH_TWO_SOLVES");
	RHState    *rh;

	if (mode == NULL || (strcmp(mode, "fresh") && strcmp(mode, "solve") &&
						 strcmp(mode, "atmos") && strcmp(mode, "other") &&
						 strcmp(mode, "shared") && strcmp(mode, "lines") && strcmp(mode, "background") &&
						 strcmp(mode, "warm") && strcmp(mode, "warmcold") && strcmp(mode, "warmrules") && strcmp(mode, "refusethenother"))) {
		fprintf(stderr, "twosolves: RH_TWO_SOLVES must be fresh, solve, atmos, other, shared, lines,"
						" background, warm, warmcold, warmrules or refusethenother\n");
		return RH_EXIT_USAGE;
	}
	fprintf(stderr, "twosolves: mode %s\n", mode);
	fd0_at_start = (fcntl(0, F_GETFD) != -1);
	fprintf(stderr, "twosolves: descriptor 0 %s at the start\n", fd0_at_start ? "open" : "closed");
	reportHeapAt("before run 1");
	if (rhStateCreate(ONE_D_PLANE, &grid_a, &geometry_a, &state_a) != RH_OK ||
		rhStateCreate(ONE_D_PLANE, &grid_b, &geometry_b, &state_b) != RH_OK) {
		fprintf(stderr, "twosolves: no memory for the states\n");
		return RH_EXIT_FATAL;
	}
	rhIoWriteInstallHooks(state_a);
	rhIoWriteInstallHooks(state_b);
	rhUseFileLoader(state_a);
	rhUseFileLoader(state_b);
	rh = state_a;
	ExitOnError(state_a, rhSelectGeometry(state_a, &gp));
	ExitOnError(state_b, rhSelectGeometry(state_b, &gp));
	gp->link_geometry(state_a);
	gp->link_geometry(state_b);
	atmosReaderInit(&reader);

	if (!strcmp(mode, "lines")) { /* one run, no files compared */
		linesRun(rh, argc, argv);
		goto done;
	}

	/* --- Run 1: rhf1d --                               -------------- */

	snapshot();
	wholeRun(rh, argc, argv, 1);
	endRun(rh, 1);

	/* --- Run 2 --                                      -------------- */

	removeJ(rh);
	snapshot();
	if (!strcmp(mode, "fresh")) {
		freeAll(state_a); /* the second instance starts from the same heap */

		/* --- freeRun dropped the state's references, and the last of each of
			   its options, tables and model freed their blocks (Q-85 a4): the
			   heap of run 2 is that of run 1 less these, which two_solves.py
			   takes into account -- ------------------------------------- */

		fprintf(stderr, "twosolves: freed with the first state: %lu bytes of its options, tables and model blocks\n",
				(unsigned long) (sizeof(Options) + sizeof(RHTables) + sizeof(RHModel)));
		rh = state_b;
		wholeRun(rh, argc, argv, 2);
	} else if (!strcmp(mode, "shared")) {
		sharedRun(rh, 2);
		rh = state_c;
	} else if (!strcmp(mode, "solve")) {
		solveAndWrite(rh, 2, RH_INIT_COLD);
	} else if (!strcmp(mode, "background")) {
		bool_t analyze, equilibria_only;

		ExitOnError(rh, Background(rh, analyze = TRUE, equilibria_only = FALSE));
	} else if (!strcmp(mode, "warm") || !strcmp(mode, "warmcold")) {
		/* --- Run 2 starts warm from the departure coefficients of run 1:
			   on the atmosphere of RH_TWO_SOLVES_ATMOS and _STOKES if they
			   are set, else on the same one. warmcold: and a run 3 that
			   starts cold on the atmosphere of run 1 again, which must be
			   run 1 --------------------------------------------------- */

		char atmos1[MAX_VALUE_LENGTH], stokes1[MAX_VALUE_LENGTH];

		snapshotB(rh);
		ExitOnError(rh, rhStateOwnOptions(rh));
		strcpy(atmos1, rh->options->input.atmos_input);
		strcpy(stokes1, rh->options->input.Stokes_input);
		if (getenv("RH_TWO_SOLVES_ATMOS") != NULL) setFile(rh->options->input.atmos_input, "RH_TWO_SOLVES_ATMOS");
		if (getenv("RH_TWO_SOLVES_STOKES") != NULL) setFile(rh->options->input.Stokes_input, "RH_TWO_SOLVES_STOKES");
		parseAtmosphere(rh);
		keepForWarm = TRUE;
		setAtmosphere(rh);
		solveAndWrite(rh, 2, RH_INIT_WARM);
		if (!strcmp(mode, "warmcold")) {
			endRun(rh, 2);
			removeJ(rh);
			snapshot();
			strcpy(rh->options->input.atmos_input, atmos1);
			strcpy(rh->options->input.Stokes_input, stokes1);
			parseAtmosphere(rh);
			keepForWarm = FALSE;
			setAtmosphere(rh);
			solveAndWrite(rh, 3, RH_INIT_COLD);
			endRun(rh, 3);
			goto done;
		}
	} else if (!strcmp(mode, "warmrules")) {
		warmRules(rh);
	} else if (!strcmp(mode, "refusethenother")) {
		/* --- An atmosphere the model was not built for is refused, the
			   state keeps its atmosphere and solve (the refusal is before
			   anything is cleared), and another one is set and
			   solved as in mode other -- ------------------------------ */

		rh_status status;

		ExitOnError(rh, rhStateOwnOptions(rh));
		setFile(rh->options->input.atmos_input, "RH_TWO_SOLVES_REFUSED");
		setFile(rh->options->input.Stokes_input, "RH_TWO_SOLVES_REFUSED_STOKES");
		parseAtmosphere(rh);
		status = setAtmosphereStatus(rh);
		fprintf(stderr, "twosolves: refused: %s: %s\n", (status == RH_OK) ? "RH_OK" : (rh->error.code == RH_E_DATA) ? "RH_E_DATA"
																													: "another error",
				(status == RH_OK) ? "" : rh->error.message);
		if (status == RH_OK) exit(EXIT_FAILURE);
		ClearError(rh);
		fprintf(stderr, "twosolves: after the refusal: %s, initDone %d, solveDone %d\n", rh->solver->atmosReady ? "atmosphere kept" : "no atmosphere",
				(int) rh->solver->initDone, (int) rh->solver->solveDone);
		if (!rh->solver->atmosReady || !rh->solver->initDone || !rh->solver->solveDone) exit(EXIT_FAILURE);
		setFile(rh->options->input.atmos_input, "RH_TWO_SOLVES_ATMOS");
		setFile(rh->options->input.Stokes_input, "RH_TWO_SOLVES_STOKES");
		parseAtmosphere(rh);
		setAtmosphere(rh);
		solveAndWrite(rh, 2, RH_INIT_COLD);
	} else {
		if (!strcmp(mode, "other")) {
			ExitOnError(rh, rhStateOwnOptions(rh)); /* the options are the model's too: the state edits a copy of its own (Q-85 a4) */
			setFile(rh->options->input.atmos_input, "RH_TWO_SOLVES_ATMOS");
			setFile(rh->options->input.Stokes_input, "RH_TWO_SOLVES_STOKES");
		}
		parseAtmosphere(rh);
		setAtmosphere(rh);
		solveAndWrite(rh, 2, RH_INIT_COLD);
	}
	endRun(rh, 2);

done:
	/* --- Everything freed, as a client would at the end (Q-68), and
		   the states cleared, so that LeakSanitizer sees what the free
		   path missed --                                -------------- */

	{
		int status = ExitStatus(rh);

		if (getenv("RH_TWO_SOLVES_FREE") != NULL && !strcmp(getenv("RH_TWO_SOLVES_FREE"), "reverse")) {
			/* the other order (Q-85 a4): the second state is freed first, and the state
			   that built the model holds the last reference to it, its options and its tables */

			freeAll(state_c);
			freeAll(state_b);
			freeAll(state_a);
		} else {
			freeAll(state_a); /* in mode shared the model lives on in state_c, which frees it */
			freeAll(state_b);
			freeAll(state_c);
		}
		rhStateDestroy(state_a);
		rhStateDestroy(state_b);
		rhStateDestroy(state_c);
		freeTables();
		rhReleaseH5();
		reportHeapAt("after free");
		memset(&geometry_a, 0, sizeof(geometry_a));
		memset(&geometry_b, 0, sizeof(geometry_b));
		memset(&geometry_c, 0, sizeof(geometry_c));
		memset(&grid_a, 0, sizeof(grid_a));
		memset(&grid_b, 0, sizeof(grid_b));
		memset(&grid_c, 0, sizeof(grid_c));
		return status;
	}
}
/* ------- end ---------------------------- twosolves.c ------------- */
