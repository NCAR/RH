/* ------- file: -------------------------- statsio.h ---------------

	   The run statistics of a program (rh_io, Q-79): the summary line
	   and the file stats.toml, from what the core kept in memory
	   (rh->stats, rh->solver->work; statistics.h). The core touches no
	   file: the timers of the stages are in memory (stageTimer), and
	   the program writes them when a run ends.

	   --------------------------                      ----------RH-- */

#ifndef __STATSIO_H__
#define __STATSIO_H__

#include "rh.h"

/* The message "    Time: wall %.3f s, CPU %.3f s (user %.1f%%, system
   %.1f%%)": wall time from the start of the program (rh->stats.startWall),
   CPU time of the process, summed over the threads, and its split into
   user and system time (getrusage). The percentages are of user + system. */
void rhPrintTime(RHState *rh);

/* Writes the statistics to the TOML file path (stats.toml, the format
   of docs/changes/Q-79-1.md): [total], [work] and one [[stage]] per
   recorded stage in call order. A file that cannot be written is a
   warning, not an error: the results of the run are written. */
void rhWriteStats(RHState *rh, const char *path);

#endif /* !__STATSIO_H__ */

/* ------- end ---------------------------- statsio.h ---------------- */
