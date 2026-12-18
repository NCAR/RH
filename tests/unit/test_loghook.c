/* ------- file: -------------------------- test_loghook.c ----------

	   The log hook (error.h, Q-87 a): Log hands its text to rh->logHook
	   when one is set, and writes the log file as before when not.

	   -- no hook: a message is written to the log file as formatted, a
		  warning with its header; the hook is not involved;
	   -- a hook: a message arrives as a fragment (level MESSAGE, tag
		  NULL, no header, the newline only where the format has one), a
		  warning with the routine as tag and the text without a header;
		  nothing is written to the log file;
	   -- a quiet state: no message, to the file or to the hook, but a
		  warning is still given;
	   -- the fragments of one line given by several calls arrive
		  separately, as they are printed (the "delta" fragments of
		  MaxChange and Redistribute, which were fprintf to the file);
	   -- a fragment longer than the buffer of Log arrives whole.
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "check.h"

typedef struct {
	int  n;
	int  level[8];
	char tag[8][32];
	char text[8][4096];
	int  hasTag[8];
} Seen;

static void hook(void *data, int level, const char *tag, const char *fragment)
{
	Seen *s = (Seen *) data;

	if (s->n >= 8) return;
	s->level[s->n]  = level;
	s->hasTag[s->n] = (tag != NULL);
	snprintf(s->tag[s->n], sizeof(s->tag[0]), "%s", tag ? tag : "");
	snprintf(s->text[s->n], sizeof(s->text[0]), "%s", fragment);
	s->n++;
}

static void slurp(FILE *f, char *buf, size_t size)
{
	size_t n;

	fflush(f);
	rewind(f);
	n      = fread(buf, 1, size - 1, f);
	buf[n] = '\0';
}

int main(void)
{
	static char file[4096];
	Seen        seen;
	FILE       *log = tmpfile();
	char        longText[3000];

	CHECK(log != NULL, "a temporary log file");
	rh->commandline.logfile = log;
	rh->commandline.quiet   = FALSE;

	/* --- No hook -- ------------------------------------------------ */

	Message(rh, "%s delta = %6.4E", " label,", 1.5e-3);
	Message(rh, " more\n");
	Warning(rh, "routine1", "a %s", "warning");
	slurp(log, file, sizeof(file));
	CHECK(!strcmp(file, " label, delta = 1.5000E-03 more\n\n-WARNING in routine routine1\n a warning\n"), "no hook: the file as before: [%s]", file);

	/* --- A hook -- ------------------------------------------------- */

	rewind(log);
	CHECK(ftruncate(fileno(log), 0) == 0, "truncate the log");
	memset(&seen, 0, sizeof(seen));
	rh->logHook.fn   = hook;
	rh->logHook.data = &seen;
	Message(rh, "%s delta = %6.4E", " label,", 1.5e-3);
	Message(rh, " more\n");
	Warning(rh, "routine1", "a %s", "warning");
	CHECK(seen.n == 3, "three calls reached the hook: %d", seen.n);
	CHECK(seen.level[0] == MESSAGE && !seen.hasTag[0] && !strcmp(seen.text[0], " label, delta = 1.5000E-03"), "fragment 1: [%s]", seen.text[0]);
	CHECK(seen.level[1] == MESSAGE && !strcmp(seen.text[1], " more\n"), "fragment 2: [%s]", seen.text[1]);
	CHECK(seen.level[2] == WARNING && seen.hasTag[2] && !strcmp(seen.tag[2], "routine1") && !strcmp(seen.text[2], "a warning"),
		  "the warning: tag [%s] text [%s]", seen.tag[2], seen.text[2]);
	slurp(log, file, sizeof(file));
	CHECK(file[0] == '\0', "with a hook nothing is written to the log file: [%s]", file);

	/* --- Quiet: no messages, a warning still -- -------------------- */

	rh->commandline.quiet = TRUE;
	memset(&seen, 0, sizeof(seen));
	Message(rh, "silent");
	Warning(rh, "r2", "loud");
	CHECK(seen.n == 1 && seen.level[0] == WARNING, "quiet: only the warning reached the hook (%d calls)", seen.n);
	rh->logHook.fn = NULL;
	Message(rh, "silent");
	slurp(log, file, sizeof(file));
	CHECK(file[0] == '\0', "quiet, no hook: no message in the file: [%s]", file);
	rh->commandline.quiet = FALSE;

	/* --- A long fragment -- ---------------------------------------- */

	memset(longText, 'x', sizeof(longText) - 1);
	longText[sizeof(longText) - 1] = '\0';
	memset(&seen, 0, sizeof(seen));
	rh->logHook.fn   = hook;
	rh->logHook.data = &seen;
	Message(rh, "%s", longText);
	CHECK(seen.n == 1 && strlen(seen.text[0]) == sizeof(longText) - 1, "a long fragment arrives whole (%zu)", strlen(seen.text[0]));

	rh->logHook.fn          = NULL;
	rh->commandline.logfile = NULL;
	fclose(log);
	return check_summary("test_loghook");
}
/* ------- end ---------------------------- test_loghook.c ---------- */
