/* ------- file: -------------------------- checkpoint.c --------------

	   The checkpoints of the program (Q-113, layer 3 of Q-93): periodic
	   checkpoints of a run and rh --restart.

	   The core saves and restores the state of a solve that stopped as an
	   opaque blob through callbacks (rhSolverSave, rhSolverRestore, Q-112);
	   the program makes the file around it, checkpoint.h5:

		 /checkpoint/blob           the blob (u1)
		 /checkpoint@iteration      the iterations completed
		 /checkpoint@reason         why it was written ("periodic"; the
									stop requests of layer 4 add "stop")
		 /provenance                that of the run (Q-99), with the segments
									of the run so far (h5provenance.c)

	   written as <file>.tmp, flushed to disk and renamed, so that a kill
	   during the write leaves the checkpoint before it.

	   A periodic checkpoint is taken from the poll of the program (stop.c)
	   at the iteration boundary: when every_iterations iterations have
	   been completed since the last one the poll answers "stop at the
	   boundary" (and sets rh->stop.checkpoint, so that the solver
	   says "Checkpoint after N iterations" and not "Stopped on request",
	   and sets no exit flag), the solve returns, the state is saved and
	   written, and the solve goes on in the same process from the state it
	   kept (rhSolveContinue): the run is bit for bit the run without
	   checkpoints (the solver went back to the boundary, Q-112, which is
	   what the restore of a file does too, so a restart equals it).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <pthread.h>
#include <signal.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "solver.h"
#include "statistics.h"
#include "checkpoint.h"
#include "setatmos.h"
#include "program.h"
#include "h5out.h"
#include "h5writers.h"
#include "outputpath.h"
#include "alloc.h"

#define CK rhCheckpointRun /* the program has one run (program.h, stop.c) */

/* ------- begin -------------------------- memory blob ------------- */

typedef struct {
	unsigned char *p;
	size_t         n, cap, pos;
} Blob;

static int blobWrite(void *user, const void *buf, size_t n)
{
	Blob *b = (Blob *) user;

	if (b->n + n > b->cap) {
		b->cap = (b->n + n) * 2;
		b->p   = (unsigned char *) reallocOrAbort(b->p, b->cap);
	}
	memcpy(b->p + b->n, buf, n);
	b->n += n;
	return 0;
}

static int blobRead(void *user, void *buf, size_t n)
{
	Blob *b = (Blob *) user;

	if (b->pos + n > b->n) return 1;
	memcpy(buf, b->p + b->pos, n);
	b->pos += n;
	return 0;
}
/* ------- end ---------------------------- memory blob ------------- */

static const char *topologyText(const RHState *rh)
{
	return (rh->model->topology == TWO_D_PLANE) ? "plane_2d" : (rh->model->topology == THREE_D_PLANE) ? "plane_3d"
																									  : "plane_1d";
}

/* the file reaches the disk before it is renamed: a node that fails leaves the checkpoint before, not a name for
   a file that is not complete */
static void syncFile(const char *path)
{
	int fd = open(path, O_RDONLY);

	if (fd >= 0) {
		(void) fsync(fd);
		close(fd);
	}
}

/* ------- begin -------------------------- writeCheckpoint --------- */

static rh_status writeCheckpoint(RHState *rh, const char *reason, int level)
{
	const char routineName[] = "writeCheckpoint";
	Blob       blob;
	char       path[OUTPUT_PATH_LENGTH], tmp[OUTPUT_PATH_LENGTH + 8];
	H5Out     *out;
	rh_status  status;
	int        iteration = rhCompletedIterations(rh); /* (the boundary the solver went back to) */

	memset(&blob, 0, sizeof blob);
	RH_TRY_GOTO(status, done, rhSolverSave(rh, (rh_checkpoint_level) level, blobWrite, &blob));
	RH_TRY_GOTO(status, done, rhOutputPath(rh, routineName, rh->options->checkpoint.file, path, sizeof path));
	snprintf(tmp, sizeof tmp, "%s.tmp", path);
	h5SegmentsEnd(rh, iteration);
	RH_TRY_GOTO(status, done, h5outOpen(rh, routineName, path, "checkpoint", topologyText(rh), &out));
	h5outGroup(out, "checkpoint");
	h5outDim(out, "blob", blob.n);
	h5outU8(out, "checkpoint/blob", "blob", blob.p, "", "the state of the solve at an iteration boundary (opaque: only rh reads it)");
	h5outAttrI32(out, "checkpoint", "iteration", iteration);
	h5outAttrString(out, "checkpoint", "reason", reason);
	h5outAttrString(out, "checkpoint", "level", level == RH_CHECKPOINT_COMPACT ? "compact" : "exact");
	h5WriteProvenance(rh, out);
	RH_TRY_GOTO(status, done, h5outClose(rh, routineName, out));
	syncFile(tmp);
	RH_TRY_GOTO(status, done, h5outPublish(rh, routineName, path));
	CK.last = iteration;
	CK.Nwrite++;
	Message(rh, " -- Checkpoint %s: iteration %d, %zu bytes (%s level)\n", path, iteration, blob.n, level == RH_CHECKPOINT_COMPACT ? "compact" : "exact");
	status = RH_OK;
done:
	free(blob.p);
	return status;
}
/* ------- end ---------------------------- writeCheckpoint --------- */

/* ------- begin -------------------------- rhSolveProgram ---------- */

/* --- The solve of the program: rhSolve, and with a [checkpoint] every_iterations the checkpoint at each of its
	   boundaries, after which the solve goes on (rhSolveContinue; the other way to continue would be the restore of
	   the blob into the same solver: it reads the whole state back, the continuation does not need to). A checkpoint
	   that cannot be written is a warning, and the run goes on with the one before it.

	   A stop request (signal, stop file) in a run with a [checkpoint] table (Q-114): the poll stops the solve now (the
	   library goes back to the last boundary), the checkpoint is written with reason "stop", and the run ends here:
	   no final solution, no output file, status 75 (stopped and restartable; CheckpointRun.stopped). The signals are
	   blocked while it is written, so that a second one (a scheduler that sends SIGTERM twice) is held until the file is
	   there, and then lost with the process. If the checkpoint cannot be written nothing is restartable: a warning, and
	   the run ends as a stop does without a checkpoint, with the final solution of the last boundary, the outputs and
	   status 1 (not converged) -- ------------------------------------------------------------------------- */

static bool_t stopRequested(RHState *rh)
{
	return rhStopSignal != 0 || rh->stop.reason != NULL;
}

/* the stop of a run with [checkpoint]: TRUE when the checkpoint is written and the run is to end with status 75 */
static bool_t checkpointOnStop(RHState *rh, rh_status status)
{
	const char  routineName[] = "rhSolveProgram";
	sigset_t    block, old;
	rh_status   w;
	const char *why = rh->stop.reason != NULL ? rh->stop.reason : "a stop request";
	char        reason[128];

	snprintf(reason, sizeof reason, "%s", why);
	if (status == RH_E_STOPPED) ClearError(rh); /* (the poll's own record of the stop now) */
	sigemptyset(&block);
	sigaddset(&block, SIGINT);
	sigaddset(&block, SIGTERM);
	sigaddset(&block, SIGUSR1);
	pthread_sigmask(SIG_BLOCK, &block, &old);
	CK.writing = TRUE;
	w          = writeCheckpoint(rh, "stop", rh->options->checkpoint.levelOnStop);
	CK.writing = FALSE;
	pthread_sigmask(SIG_SETMASK, &old, NULL);
	if (w != RH_OK) {
		Warning(rh, routineName, "Stopped on request (%s), but the checkpoint %s cannot be written: %s\n Nothing is restartable: the run ends as a stop without a checkpoint does (final solution, outputs, status 1)",
				reason, rh->options->checkpoint.file, rh->error.message != NULL ? rh->error.message : "unknown reason");
		ClearError(rh);
		SetExitFlag(rh, RH_EXIT_NOT_CONVERGED);
		return FALSE;
	}
	Message(rh, "\n -- Stopped on request (%s) after %d iterations: checkpoint %s written; no final solution and no output files;\n    continue with rh --restart (exit status %d)\n",
			reason, rhCompletedIterations(rh), rh->options->checkpoint.file, RH_EXIT_TEMPFAIL);
	CK.stopped = TRUE;
	return TRUE;
}

rh_status rhSolveProgram(RHState *rh, const RHSolveParams *solve)
{
	const char routineName[] = "rhSolveProgram";
	rh_status  status;
	bool_t     table = rh->options->checkpoint.present;

	status = rhSolve(rh, solve);
	for (;;) {
		bool_t stopNow = (status == RH_E_STOPPED), stopBoundary = (status == RH_OK && rh->solver->outer.info.outcome == SOLVE_STOPPED);

		if (table && (stopNow || (stopBoundary && !rh->stop.checkpoint)) && stopRequested(rh)) {
			if (checkpointOnStop(rh, status)) return RH_OK;
			if (stopNow) {
				/* --- The state is that of the last boundary: the final solution of it, as a stop at a boundary has -- */

				status = RH_OK;
			}
			break;
		}
		if (status != RH_OK) return status;
		if (!(rh->stop.checkpoint && stopBoundary)) break;
		{
			double t0 = wallClock();

			rh->stop.checkpoint = FALSE;
			rh->stop.reason     = NULL;
			if ((status = writeCheckpoint(rh, "periodic", rh->options->checkpoint.level)) != RH_OK) {
				Warning(rh, routineName, "Not writing the checkpoint %s: %s\n The run goes on, with the checkpoint before it (if there is one)",
						rh->options->checkpoint.file, rh->error.message != NULL ? rh->error.message : "unknown reason");
				ClearError(rh);
				CK.last = rhCompletedIterations(rh); /* (not again at this boundary) */
			}
			CK.seconds += wallClock() - t0;
		}
		status = rhSolveContinue(rh, solve);
	}
	if (CK.active) h5SegmentsEnd(rh, rh->solver->outer.info.niter);
	if (CK.Nwrite > 0) Message(rh, " -- Checkpoints: %d written in %.3f s\n", CK.Nwrite, CK.seconds);

	/* --- A solve that converged after stops of its own is converged: the exit flag is the solver's, which sets
		   none at a checkpoint (and a signal that stopped it ends it with its flag) -- ------------------- */

	if (rh->solver->outer.info.outcome == SOLVE_CONVERGED) rh->error.exitFlags &= ~RH_EXIT_NOT_CONVERGED;
	return RH_OK;
}
/* ------- end ---------------------------- rhSolveProgram ---------- */

/* ------- begin -------------------------- rhCheckpointBegin ------- */

/* --- Before the solve (after the model is set): the run of a [checkpoint] table has its segment, fresh, unless it
	   restarts (rhCheckpointRestore adds its own). Not a run without the table: its files stay as they were -- */

void rhCheckpointBegin(RHState *rh)
{
	memset(&CK, 0, sizeof CK);
	CK.active = rh->options->checkpoint.present || rh->commandline.restart;
}

void rhCheckpointFresh(RHState *rh)
{
	if (CK.active) h5SegmentsBegin(rh, "fresh", 1);
}
/* ------- end ---------------------------- rhCheckpointBegin ------- */

/* ------- begin -------------------------- rhCheckpointRestore ----- */

/* --- rh --restart[=FILE]: the checkpoint is opened and compared with this run (the same inputs, configuration and
	   build: another is refused; another thread count or platform is told and the restart goes on, not bit for bit),
	   and the state is restored in place of rhInit. The configuration is compared as --show-config prints it without
	   [checkpoint], the total solver.n_max_iter, the stop file and the thread count -- ------------------- */

rh_status rhCheckpointRestore(RHState *rh)
{
	const char               routineName[] = "rhCheckpointRestore";
	static const char *const ignore[]      = {"checkpoint.", "solver.n_max_iter", "run.stop_file", "run.threads", NULL};
	char                     path[OUTPUT_PATH_LENGTH], detail[1024];
	H5Out                   *in = NULL;
	Blob                     blob;
	char                    *kind, *level;
	bool_t                   compact;
	int                      iteration;
	rh_status                status;
	long                     n;

	memset(&blob, 0, sizeof blob);
	if (rh->commandline.restartFile[0] != '\0')
		snprintf(path, sizeof path, "%s", rh->commandline.restartFile);
	else
		RH_TRY(rhOutputPath(rh, routineName, rh->options->checkpoint.file, path, sizeof path));
	if (access(path, F_OK) != 0)
		return Fail(rh, RH_E_DATA, routineName, "There is no checkpoint %s to restart from (--restart takes [checkpoint] file of output.dir, or --restart=FILE)", path);
	RH_TRY(h5outOpenRead(rh, routineName, path, &in));

	kind = h5outReadAttrString(in, "", "rh_file");
	if (kind == NULL || strcmp(kind, "checkpoint") != 0) {
		free(kind);
		status = Fail(rh, RH_E_DATA, routineName, "%s is not a checkpoint of rh (it has no rh_file = \"checkpoint\")", path);
		goto done;
	}
	free(kind);
	n = h5outCount(in, "checkpoint/blob");
	if (n <= 0 || !h5outReadAttrI32(in, "checkpoint", "iteration", &iteration) || !h5outExists(in, "provenance")) {
		status = Fail(rh, RH_E_DATA, routineName, "The checkpoint %s is damaged: it lacks the state, the iteration or the provenance", path);
		goto done;
	}

	level   = h5outReadAttrString(in, "checkpoint", "level");
	compact = (level != NULL && !strcmp(level, "compact"));
	if (level != NULL && !compact && strcmp(level, "exact") != 0) {
		status = Fail(rh, RH_E_DATA, routineName, "The checkpoint %s is of an unknown level \"%s\"", path, level);
		free(level);
		goto done;
	}
	free(level);

	/* --- The same run: inputs, configuration, build -- -------------- */

	if (h5ProvenanceDiffers(rh, in, ignore, H5PROV_REST, detail, sizeof detail)) {
		status = Fail(rh, RH_E_INPUT, routineName, "The checkpoint %s is not of this run: %s", path, detail);
		goto done;
	}
	if (h5ProvenanceBuildDiffers(rh, in, detail, sizeof detail)) {
		status = Fail(rh, RH_E_INPUT, routineName, "The checkpoint %s was written by another build of rh: %s", path, detail);
		goto done;
	}
	if (h5ProvenancePlatformDiffers(rh, in, detail, sizeof detail))
		Warning(rh, routineName, "The checkpoint %s was written on another platform (%s):\n the run goes on, and agrees with the one that was not stopped to rounding, not bit for bit", path, detail);

	/* --- The state, and the segments of the run so far -- ----------- */

	blob.n = blob.cap = (size_t) n;
	blob.p            = (unsigned char *) mallocOrAbort(blob.cap);
	if (!h5outReadU8(in, "checkpoint/blob", blob.p, blob.n)) {
		status = Fail(rh, RH_E_DATA, routineName, "The checkpoint %s is damaged: its state cannot be read", path);
		goto done;
	}
	if (!h5SegmentsCarry(rh, in)) {
		status = Fail(rh, RH_E_DATA, routineName, "The checkpoint %s is damaged: its table of segments (/provenance/segments) is missing or unreadable", path);
		goto done;
	}
	h5RestartSourceCarry(rh, in);
	h5outCloseRead(in);
	in = NULL;

	RH_TRY_GOTO(status, done, rhSolverRestore(rh, blobRead, &blob));
	if (compact) {
		/* --- A fresh solve: its iterations are counted from 1 (n_max_iter is its budget), the segment says so -- */

		h5SegmentsBegin(rh, "compact", 1);
		CK.last = 0;
		Message(rh, "\n -- Restart from the compact checkpoint %s (of iteration %d): a fresh solve, its iterations counted from 1 (n_max_iter = %d is its budget)\n", path, iteration,
				rh->options->input.NmaxIter);
	} else {
		h5SegmentsBegin(rh, "exact", iteration + 1);
		CK.last = iteration;
		Message(rh, "\n -- Restart from checkpoint %s: iteration %d (n_max_iter = %d is the total)\n", path, iteration, rh->options->input.NmaxIter);
	}
	status = RH_OK;
done:
	if (in != NULL) h5outCloseRead(in);
	free(blob.p);
	return status;
}
/* ------- end ---------------------------- rhCheckpointRestore ----- */

/* ------- end ---------------------------- checkpoint.c ------------ */
