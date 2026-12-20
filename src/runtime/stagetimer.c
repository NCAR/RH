/* ------- file: -------------------------- stagetimer.c ------------

	   Stage times of a run, in memory (Q-79; getcpu.c wrote the file
	   time.out).

	   --------------------------                      ----------RH-- */

/* --- stageTimer(rh, level, STAGE_START, ...) starts the clock of a
	   level, stageTimer(rh, level, STAGE_POLL, label) adds the wall
	   and CPU time since that start to the entry {level, label} of
	   rh->stats.stage (statistics.h), which it creates at the first
	   poll. Labels must not carry a counter (an iteration, a solve):
	   the number of entries is that of the distinct labels. Main thread only, as getCPU was: the entries and
	   the level starts are not locked. Borrowed heavily from MULTI's
	   ctime(). --                                      -------------- */

#include <string.h>
#include <time.h>

#include "rh.h"
#include "alloc.h"
#include "statistics.h"
#include "error.h"
#include "state.h"

/* ------- begin -------------------------- cpuClock.c -------------- */

double cpuClock(void)
{
	struct timespec ts;

	if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts) != 0) return 0.0;
	return ts.tv_sec + 1.0E-9 * ts.tv_nsec;
}
/* ------- end ---------------------------- cpuClock.c -------------- */

/* ------- begin -------------------------- stageTimer.c ------------ */

RH_NODISCARD rh_status stageTimer(RHState *rh, int level, enum StageAction action, const char *label)
{
	ProgramStats *stats = &rh->stats;
	StageEntry   *entry = NULL;
	char          text[STAGE_LABEL_LENGTH];
	double        wall = wallClock(), cpu = cpuClock();
	int           n;

	RH_ASSERT(rh, level >= 0 && level < N_TIME_LEVELS, "stageTimer", "level %d of %d", level,
			  N_TIME_LEVELS);

	if (action == STAGE_START) {
		stats->levelWall[level] = wall;
		stats->levelCPU[level]  = cpu;
		return RH_OK;
	}

	/* --- The entry of this level and label, in first-seen order (a
		   few hundred at most: a linear search) -- ------------------ */

	snprintf(text, sizeof(text), "%s", (label != NULL) ? label : "");
	for (n = 0; n < stats->Nstage; n++) {
		if (stats->stage[n].level == level && strcmp(stats->stage[n].label, text) == 0) {
			entry = &stats->stage[n];
			break;
		}
	}
	if (entry == NULL) {
		if (stats->Nstage == stats->capacity) {
			int newCapacity = (stats->capacity == 0) ? 256 : 2 * stats->capacity;

			RH_TRY(RH_REALLOC(rh, stats->stage, newCapacity));
			stats->capacity = newCapacity;
		}
		entry = &stats->stage[stats->Nstage++];
		memset(entry, 0, sizeof(StageEntry));
		memcpy(entry->label, text, sizeof(text));
		entry->level = level;
	}
	entry->count++;
	entry->wall += wall - stats->levelWall[level];
	entry->cpu += cpu - stats->levelCPU[level];
	return RH_OK;
}
/* ------- end ---------------------------- stageTimer.c ------------ */
