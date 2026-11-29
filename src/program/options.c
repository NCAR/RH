/* ------- file: -------------------------- options.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Mar 25 14:46:56 2009 --

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"
#include "program.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- setOptions.c ------------ */

rh_status setOptions(RHState *rh, int argc, char *argv[])
{
	const char routineName[]              = "setOptions";
	char       logfileName[MAX_LINE_SIZE] = "";

	int Noption;

	Option theOptions[] = {
		{"help", 1, FALSE, "", NULL, NULL, "Prints this message"},
		{"input", 1, TRUE, "keyword.input",
		 rh->commandline.keyword_input,
		 setcharValue, "File name for input keywords"},
		{"logfile", 1, TRUE, "",
		 logfileName,
		 setcharValue, "File name log file"},
		{"quiet", 1, FALSE, "FALSE", &rh->commandline.quiet, setboolValue,
		 "Turns off warning messages"},
		{"showkeywords", 1, FALSE, "FALSE", &rh->commandline.showkeywords,
		 setboolValue,
		 "Show keyword values with current keyword input file"}};
	Noption = sizeof(theOptions) / sizeof(Option);

	RH_TRY(parse(rh, argc, argv, Noption, theOptions));

	if (strlen(logfileName) > 0) {
		if ((rh->commandline.logfile = fopen(logfileName, "w")) == NULL) {
			return Fail(rh, RH_E_DATA, routineName, "Unable to open log file %s", logfileName);
		}
		setvbuf(rh->commandline.logfile, NULL, _IOLBF, BUFSIZ);
	} else
		rh->commandline.logfile = stderr;
	return RH_OK;
}
/* ------- end ---------------------------- setOptions.c ------------ */
