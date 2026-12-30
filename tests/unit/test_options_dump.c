/* ------- file: -------------------------- test_options_dump.c -----

	   The dumper of the options (src/io/optionsdump.c, rh --dump-options,
	   F-24 Q-161) lists every field of the structures of Options in
	   tables. Two checks that a field added to a structure is not left
	   out:

	   -- the tables cover every byte of each structure but its padding
		  (optionsDumpUncovered): the counts below are the padding of the
		  layout (LP64: Linux and macOS, 4-byte int, 8-byte double and
		  pointer). A new field makes the count smaller, a new padding
		  (a changed order) larger: the test then asks for the dumper
		  table to be looked at, and the number to be set. The
		  _Static_asserts on sizeof of optionsdump.c fire first;
	   -- the dump of an options object is as long as its tables say,
		  each name is once in it, and a second dump is the same.
	   --                                              -------------- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "inputs.h"
#include "options.h"
#include "state.h"
#include "check.h"

static const struct {
	const char *name;
	long        padding;
} layout[] = {{"Options", 12}, {"InputData", 12}, {"DataOptions", 0}, {"ColumnsOptions", 8}, {"CheckpointOptions", 0}, {"RayOptions", 12}, {"GivenValues", 0}};

static char *dumpText(const Options *o)
{
	char  *buf  = NULL;
	size_t size = 0;
	FILE  *fp   = open_memstream(&buf, &size);

	if (fp == NULL) return NULL;
	optionsDump(o, fp);
	fclose(fp);
	return buf;
}

int main(void)
{
	size_t n;
	char  *a, *b;
	int    lines = 0, duplicates = 0;

	for (n = 0; n < sizeof(layout) / sizeof(layout[0]); n++) {
		long u = optionsDumpUncovered(layout[n].name);

		CHECK(u == layout[n].padding,
			  "%s: %ld bytes are in no entry of the dumper table (padding: %ld): a field was added or moved; "
			  "add it to the table in src/io/optionsdump.c",
			  layout[n].name, u, layout[n].padding);
	}
	CHECK(optionsDumpUncovered("nothing") == -1, "an unknown structure name is -1");

	optionsInit(rh);
	a = dumpText(rh->options);
	b = dumpText(rh->options);
	CHECK(a != NULL && b != NULL && !strcmp(a, b), "two dumps of one object differ");
	if (a != NULL) {
		const char *p, *q;

		for (p = a; *p != '\0'; p = q + 1) {
			const char *eq = strstr(p, " = ");
			size_t      len;

			q = strchr(p, '\n');
			if (q == NULL || eq == NULL || eq > q) {
				CHECK(0, "a line of the dump is not name = value: %.40s", p);
				break;
			}
			len = (size_t) (eq - p);
			lines++;
			/* the names are distinct: a name is not in the text before it */
			{
				char name[200];
				char probe[210];

				snprintf(name, sizeof(name), "%.*s", (int) (len < 199 ? len : 199), p);
				snprintf(probe, sizeof(probe), "\n%s = ", name);
				if (p > a && strstr(a, probe) != NULL && strstr(a, probe) < p - 1) duplicates++;
			}
		}
		CHECK(lines > 300, "the dump has %d lines, expected more than 300", lines);
		CHECK(duplicates == 0, "%d names in the dump more than once", duplicates);
		CHECK(strstr(a, "\ninput.iterLimit_set = 0\n") != NULL, "input.iterLimit_set is not in the dump");
		CHECK(strstr(a, "\nkeySet.solver.iter_limit = 0\n") != NULL, "keySet.solver.iter_limit is not in the dump");
	}
	free(a);
	free(b);
	return check_summary("test_options_dump");
}
