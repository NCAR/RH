/* ------- file: -------------------------- test_stop.c -------------

	   The stop hook (src/runtime/stop.c, Q-52) and the programs' stop
	   request, the file STOP_RH (src/program/stopfile.c):

	   -- without a poll nothing stops;
	   -- StopAtBoundary asks the poll at a boundary and stops on
		  RH_STOP_AT_BOUNDARY and RH_STOP_NOW;
	   -- StopPoll asks only while armed, stops only on RH_STOP_NOW, and
		  then returns RH_E_STOPPED recorded with the routine and a
		  message that says where;
	   -- the file STOP_RH stops at a boundary when it is present and
		  never in a sweep or between evaluations of G (where it is not
		  even looked for).
	   Whole solves that stop are tests/e2e/stop_path.py.
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "state.h"
#include "check.h"

typedef struct {
	rh_stop_request answer;
	int             calls;
	rh_stop_point   last;
} Poll;

static rh_stop_request poll(void *data, rh_stop_point where)
{
	Poll *p = (Poll *) data;

	p->calls++;
	p->last = where;
	return p->answer;
}

int main(void)
{
	static const rh_stop_point points[] = {RH_STOP_BETWEEN_G, RH_STOP_IN_SWEEP};
	Poll                       p        = {RH_RUN, 0, RH_STOP_BOUNDARY};
	char                       dir[]    = "test_stop.XXXXXX", here[4096];
	FILE                      *fp;

	/* --- No poll: nothing stops --                   -------------- */

	CHECK(!StopAtBoundary(rh), "no poll: stop at a boundary");
	rh->stop.armed = TRUE;
	CHECK(StopPoll(rh, RH_STOP_IN_SWEEP, "t") == RH_OK && !Failed(rh), "no poll: stop in a sweep");
	rh->stop.armed = FALSE;

	/* --- At a boundary --                             -------------- */

	SetStopPoll(rh, poll, &p);
	p.answer = RH_RUN;
	CHECK(!StopAtBoundary(rh) && p.calls == 1 && p.last == RH_STOP_BOUNDARY,
		  "RH_RUN at a boundary: calls %d", p.calls);
	p.answer = RH_STOP_AT_BOUNDARY;
	CHECK(StopAtBoundary(rh), "RH_STOP_AT_BOUNDARY at a boundary");
	p.answer = RH_STOP_NOW;
	CHECK(StopAtBoundary(rh), "RH_STOP_NOW at a boundary");

	/* --- In a sweep and between G evaluations --     -------------- */

	for (int k = 0; k < 2; k++) {
		rh_stop_point where = points[k];

		p.calls        = 0;
		rh->stop.armed = FALSE;
		CHECK(StopPoll(rh, where, "t") == RH_OK && p.calls == 0 && !Failed(rh),
			  "point %d, not armed: the poll is not asked (calls %d)", k, p.calls);
		rh->stop.armed = TRUE;
		p.answer       = RH_RUN;
		CHECK(StopPoll(rh, where, "t") == RH_OK && p.calls == 1 && p.last == where,
			  "point %d, RH_RUN", k);
		p.answer = RH_STOP_AT_BOUNDARY;
		CHECK(StopPoll(rh, where, "t") == RH_OK && !Failed(rh),
			  "point %d, RH_STOP_AT_BOUNDARY does not stop there", k);
		p.answer = RH_STOP_NOW;
		CHECK(StopPoll(rh, where, "testRoutine") == RH_E_STOPPED && Failed(rh) &&
				  rh->error.code == RH_E_STOPPED && !strcmp(rh->error.routine, "testRoutine") &&
				  strstr(rh->error.message, (where == RH_STOP_IN_SWEEP)
												? "Stopped on request in the formal solution"
												: "Stopped on request between evaluations of G"),
			  "point %d, RH_STOP_NOW: recorded \"%s\"", k,
			  rh->error.message ? rh->error.message : "(none)");
		ClearError(rh);
		rh->stop.armed = FALSE;
	}

	/* --- The programs' stop file, in a directory of its own -- ---- */

	CHECK(getcwd(here, sizeof(here)) != NULL, "getcwd");
	CHECK(mkdtemp(dir) != NULL && chdir(dir) == 0, "a directory for STOP_RH");
	installStopFile(rh);
	CHECK(!StopAtBoundary(rh), "no STOP_RH: no stop at a boundary");
	fp = fopen("STOP_RH", "w");
	CHECK(fp != NULL, "create STOP_RH");
	if (fp) fclose(fp);
	CHECK(StopAtBoundary(rh), "STOP_RH: stop at a boundary");
	rh->stop.armed = TRUE;
	CHECK(StopPoll(rh, RH_STOP_IN_SWEEP, "t") == RH_OK &&
			  StopPoll(rh, RH_STOP_BETWEEN_G, "t") == RH_OK && !Failed(rh),
		  "STOP_RH: no stop in a sweep or between evaluations of G");
	rh->stop.armed = FALSE;
	unlink("STOP_RH");
	CHECK(chdir(here) == 0 && rmdir(dir) == 0, "remove the directory");

	return check_summary("test_stop");
}
/* ------- end ---------------------------- test_stop.c ------------- */
