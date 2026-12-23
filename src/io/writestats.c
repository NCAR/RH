/* ------- file: -------------------------- writestats.c ------------

	   The run statistics of a program: the Time line and stats.toml
	   (statsio.h, rh_io, Q-79).

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <stdio.h>
#include <string.h>
#include <sys/resource.h>

#include "rh.h"
#include "constant.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "statsio.h"
#include "tomlwrite.h"

typedef struct {
	double wall, cpu, user, system;
} RunTimes;

/* ------- begin -------------------------- runTimes.c -------------- */

static void runTimes(const RHState *rh, RunTimes *t)
{
	struct rusage ru;

	/* --- startWall is 0 when no program set it: no wall time -- ---- */

	t->wall = (rh->stats.startWall > 0.0) ? wallClock() - rh->stats.startWall : 0.0;
	t->cpu  = cpuClock();
	if (getrusage(RUSAGE_SELF, &ru) == 0) {
		t->user   = ru.ru_utime.tv_sec + 1.0E-6 * ru.ru_utime.tv_usec;
		t->system = ru.ru_stime.tv_sec + 1.0E-6 * ru.ru_stime.tv_usec;
	} else
		t->user = t->system = 0.0;
}
/* ------- end ---------------------------- runTimes.c -------------- */

/* ------- begin -------------------------- rhPrintTime.c ----------- */

void rhPrintTime(RHState *rh)
{
	RunTimes t;
	double   total;

	runTimes(rh, &t);

	/* --- The percentages are of user + system, which is zero for a
		   run shorter than the resolution of the system (0/0 would trap
		   with the floating-point exceptions enabled, B-33) -- ------ */

	total = t.user + t.system;
	Message(rh, "    Time: wall %.3f s, CPU %.3f s (user %.1f%%, system %.1f%%)\n", t.wall, t.cpu,
			(total > 0.0) ? 100.0 * t.user / total : 0.0, (total > 0.0) ? 100.0 * t.system / total : 0.0);
}
/* ------- end ---------------------------- rhPrintTime.c ----------- */

/* ------- begin -------------------------- rhWriteStats.c ---------- */

static void writeLongs(FILE *fp, const char *name, const char *comment, const long *v, int n)
{
	int k;

	fprintf(fp, "%s = [", name);
	for (k = 0; k < n; k++) fprintf(fp, "%s%ld", (k > 0) ? ", " : "", v[k]);
	fprintf(fp, "]%s%s\n", (comment[0]) ? "  # " : "", comment);
}

static void writeGrid(FILE *fp, const char *name, const char *comment, const long (*v)[WORK_NKIND])
{
	int phase, kind;

	fprintf(fp, "%s = [", name);
	for (phase = 0; phase < WORK_NPHASE; phase++) {
		fprintf(fp, "%s[", (phase > 0) ? ", " : "");
		for (kind = 0; kind < WORK_NKIND; kind++) fprintf(fp, "%s%ld", (kind > 0) ? ", " : "", v[phase][kind]);
		fprintf(fp, "]");
	}
	fprintf(fp, "]  # %s\n", comment);
}

void rhWriteStats(RHState *rh, const char *path)
{
	const WorkCounters *w = &rh->solver->work;
	FILE               *fp;
	RunTimes            t;
	char                text[STAGE_LABEL_LENGTH * 6 + 8];
	int                 n;
	bool_t              ok;

	if ((fp = fopen(path, "w")) == NULL) {
		Warning(rh, "rhWriteStats", "Unable to open %s: %s", path, RH_STRERROR(errno));
		return;
	}
	runTimes(rh, &t);

	fprintf(fp, "# RH run statistics (stats.toml); times in seconds\n");
	fprintf(fp, "[total]\n");
	fprintf(fp, "wall = %.6f    # from the start of the program\n", t.wall);
	fprintf(fp, "cpu = %.6f     # CPU time of the process, summed over the threads\n", t.cpu);
	fprintf(fp, "user = %.6f\n", t.user);
	fprintf(fp, "system = %.6f\n", t.system);
	fprintf(fp, "threads = %d\n", rh->run.Nthreads);

	fprintf(fp, "\n[work]  # the counters of printWork; phase: initial, iterate, final; kind: operator, plain, PRD\n");
	writeGrid(fp, "sweeps", "[phase][kind]", w->sweeps);
	writeGrid(fp, "lambda", "wavelength solves, [phase][kind]", w->lambda);
	/* --- The three timers of the format (B-155: the profile refresh and the PRD weights are in the work message only) -- */
	writeLongs(fp, "calls", "Background, Hydrostatic, Iterate", w->calls, WORK_ITERATION + 1);
	fprintf(fp, "seconds = [");
	for (n = 0; n < WORK_ITERATION + 1; n++) fprintf(fp, "%s%.6f", (n > 0) ? ", " : "", w->seconds[n]);
	fprintf(fp, "]  # wall time: Background, Hydrostatic, Iterate\n");
	fprintf(fp, "Nrates = %ld\n", w->Nrates);
	fprintf(fp, "Nrates_lu = %ld\n", w->Nrates_lu);
	writeLongs(fp, "bg_lambda", "[phase]", w->bg_lambda, WORK_NPHASE);
	fprintf(fp, "prd_weight_builds = %ld    # builds of the PRD redistribution weights (B-155, F-31)\n", w->calls[WORK_PRDWEIGHTS]);
	fprintf(fp, "prd_weight_seconds = %.6f\n", w->seconds[WORK_PRDWEIGHTS]);
	fprintf(fp, "prd_angle_weight_builds = %ld    # of them, builds of the angle-dependent weights (prd.angle_dependence = \"full\"; the angle-averaged ones are cheap) (F-33)\n", w->prd_angle_builds);
	fprintf(fp, "prd_full_from = %d    # the iteration the angle-dependent PRD began at: 1 from the start (prd.angle_switch = 0), 0 not a run with angle-dependent PRD (F-33)\n", rh->solver->outer.prdFullFrom);
	fprintf(fp, "prd_weights_kept = %ld    # profile refreshes that kept the angle-dependent weights (prd.rebuild_factor)\n", w->prd_kept);

	for (n = 0; n < rh->stats.Nstage; n++) {
		const StageEntry *e = &rh->stats.stage[n];

		tomlFmtString(text, sizeof(text), e->label);
		fprintf(fp, "\n[[stage]]\nlabel = %s\nlevel = %d\ncount = %ld\nwall = %.6f\ncpu = %.6f\n", text, e->level, e->count,
				e->wall, e->cpu);
	}
	ok = (ferror(fp) == 0);
	if (fclose(fp) != 0) ok = FALSE;
	if (!ok) Warning(rh, "rhWriteStats", "Error writing %s", path);
}
/* ------- end ---------------------------- rhWriteStats.c ---------- */
