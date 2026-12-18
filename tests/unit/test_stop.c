/* ------- file: -------------------------- test_stop.c -------------

	   The stop hook (src/runtime/stop.c, Q-52) and the programs' stop
	   request, a signal or the stop file (src/program/stop.c and
	   signals.c, Q-79 b):

	   -- without a poll nothing stops;
	   -- StopAtBoundary asks the poll at a boundary and stops on
		  RH_STOP_AT_BOUNDARY and RH_STOP_NOW;
	   -- StopPoll asks only while armed, stops only on RH_STOP_NOW, and
		  then returns RH_E_STOPPED recorded with the routine and a
		  message that says where;
	   -- the stop file (rh->options->stopFile) stops at a boundary when it
		  is present and never in a sweep or between evaluations of G
		  (where it is not even looked for); none named: no file is looked
		  for; the poll says why in rh->stop.reason, and StopReasonText
		  makes " (STOP_RH)" of it, or nothing;
	   -- a signal (SIGUSR1, with the handlers of installSignals) stops at
		  a boundary, with the reason SIGUSR1, and the handler put the
		  default action back.
	   Whole solves that stop are tests/e2e/stop_path.py.
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <signal.h>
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

	/* --- The env's atomic request (Q-88) is read first: set, it stops
		   at a boundary without asking the poll; the strongest wins in a
		   sweep; cleared, the poll decides again -- ------------------ */

	{
		atomic_int req = RH_RUN;

		SetStopRequest(rh, &req);
		p.answer = RH_RUN;
		p.calls  = 0;
		CHECK(!StopAtBoundary(rh) && p.calls == 1, "request RH_RUN: the poll is asked at a boundary");
		atomic_store(&req, RH_STOP_AT_BOUNDARY);
		p.calls = 0;
		CHECK(StopAtBoundary(rh) && p.calls == 0, "request at boundary: stop, the poll is not asked (calls %d)", p.calls);
		rh->stop.armed = TRUE;
		CHECK(StopPoll(rh, RH_STOP_IN_SWEEP, "t") == RH_OK && !Failed(rh), "request at boundary does not stop a sweep");
		p.answer = RH_STOP_NOW;
		CHECK(StopPoll(rh, RH_STOP_IN_SWEEP, "t") == RH_E_STOPPED, "the poll's NOW wins over the request at boundary");
		ClearError(rh);
		atomic_store(&req, RH_STOP_NOW);
		p.answer = RH_RUN;
		p.calls  = 0;
		CHECK(StopPoll(rh, RH_STOP_BETWEEN_G, "t") == RH_E_STOPPED && p.calls == 0, "request NOW stops a sweep without the poll");
		ClearError(rh);
		rh->stop.armed = FALSE;
		atomic_store(&req, RH_RUN);
		CHECK(!StopAtBoundary(rh), "request cleared: no stop");
		SetStopRequest(rh, NULL);
	}

	/* --- The programs' stop file, in a directory of its own -- ---- */

	CHECK(getcwd(here, sizeof(here)) != NULL, "getcwd");
	CHECK(mkdtemp(dir) != NULL && chdir(dir) == 0, "a directory for STOP_RH");
	installStop(rh);
	snprintf(rh->options->stopFile, sizeof(rh->options->stopFile), "STOP_RH");
	CHECK(!StopAtBoundary(rh), "no STOP_RH: no stop at a boundary");
	fp = fopen("STOP_RH", "w");
	CHECK(fp != NULL, "create STOP_RH");
	if (fp) fclose(fp);
	rh->stop.reason = NULL;
	CHECK(StopAtBoundary(rh), "STOP_RH: stop at a boundary");
	CHECK(rh->stop.reason != NULL && !strcmp(rh->stop.reason, "STOP_RH") &&
			  !strcmp(StopReasonText(rh), " (STOP_RH)"),
		  "STOP_RH: the reason is STOP_RH, the text %s", StopReasonText(rh));
	rh->options->stopFile[0] = '\0';
	CHECK(!StopAtBoundary(rh), "no stop file named: STOP_RH is not looked for");
	snprintf(rh->options->stopFile, sizeof(rh->options->stopFile), "other_stop");
	CHECK(!StopAtBoundary(rh), "another name: STOP_RH is not looked for");
	snprintf(rh->options->stopFile, sizeof(rh->options->stopFile), "STOP_RH");
	rh->stop.reason = NULL;
	CHECK(!strcmp(StopReasonText(rh), ""), "no reason: the text is empty");

	/* --- A long name is cut, the closing parenthesis stays -- ------- */

	{
		char        longName[201];
		const char *text;

		memset(longName, 'x', sizeof(longName) - 1);
		longName[sizeof(longName) - 1] = '\0';
		rh->stop.reason                = longName;
		text                           = StopReasonText(rh);
		CHECK(strlen(text) == sizeof(rh->stop.reasonText) - 1 && !strncmp(text, " (xxx", 5) &&
				  text[strlen(text) - 1] == ')' && text[strlen(text) - 2] == 'x',
			  "a 200-character reason is cut and the text still ends in a parenthesis (%zu characters)",
			  strlen(text));
		rh->stop.reason = NULL;
	}
	rh->stop.armed = TRUE;
	CHECK(StopPoll(rh, RH_STOP_IN_SWEEP, "t") == RH_OK &&
			  StopPoll(rh, RH_STOP_BETWEEN_G, "t") == RH_OK && !Failed(rh),
		  "STOP_RH: no stop in a sweep or between evaluations of G");
	rh->stop.armed = FALSE;
	unlink("STOP_RH");
	CHECK(chdir(here) == 0 && rmdir(dir) == 0, "remove the directory");

	/* --- A signal, then (the handler is for one) the default action
		   is back --                                   -------------- */

	{
		struct sigaction now;

		CHECK(rhStopSignal == 0, "no signal yet");
		installSignals();
		CHECK(!StopAtBoundary(rh), "signals installed, none received: no stop");
		raise(SIGUSR1);
		rh->stop.reason = NULL;
		CHECK(StopAtBoundary(rh) && rh->stop.reason != NULL && !strcmp(rh->stop.reason, "SIGUSR1"),
			  "SIGUSR1: stop at a boundary, reason SIGUSR1");
		rh->stop.armed = TRUE;
		CHECK(StopPoll(rh, RH_STOP_IN_SWEEP, "t") == RH_OK && !Failed(rh), "SIGUSR1: no stop in a sweep");
		rh->stop.armed = FALSE;
		CHECK(sigaction(SIGUSR1, NULL, &now) == 0 && now.sa_handler == SIG_DFL,
			  "the default action of SIGUSR1 is back after the first");
		CHECK(sigaction(SIGTERM, NULL, &now) == 0 && now.sa_handler == SIG_DFL &&
				  sigaction(SIGINT, NULL, &now) == 0 && now.sa_handler == SIG_DFL,
			  "SIGTERM and SIGINT too: the default action is back for all three after the first");
	}

	return check_summary("test_stop");
}
/* ------- end ---------------------------- test_stop.c ------------- */
