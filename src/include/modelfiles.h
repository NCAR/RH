/* ------- file: -------------------------- modelfiles.h ------------

	   The model files of a run that are not atoms, molecules or the
	   atmosphere (Q-74 a, layer 2): the abundance file, the wavelength
	   table, the opacity fudge file and the Kurucz line lists, read by
	   the program (src/io/readmodelfiles.c) into rh->model->files and
	   used by the core from there; the core opens none of them. They
	   are parsed as they are in the file; what the core does with the
	   entries (the DEX rule, the metallicity, the physics of a Kurucz
	   line) it still does, where it did.

	   As for the tables (tables.h, rule R): a file that is named and
	   cannot be opened is recorded as absent, and the core fails where
	   it first needs the data, with the old message; a file that opens
	   and does not parse is an error of the reader. A file that is not
	   named has an empty path (the keywords say "none"). The data are
	   the model's: freeModel frees them.

	   --------------------------                      ----------RH-- */

#ifndef __MODELFILES_H__
#define __MODELFILES_H__

#include "rh.h"
#include "atom.h"
#include "inputs.h"
#include "tables.h"
#include "species.h"

/* --- The abundance file: the entries in file order, the element
	   symbol upper-cased and padded to two characters as the matching
	   wants it, and the value as written -- ------------------------ */

#define ABUND_ID_LENGTH 64

typedef struct {
	char   ID[ABUND_ID_LENGTH];
	double value;
} AbundEntry;

typedef struct {
	TableFile   file;
	int         N;
	AbundEntry *entry;
} AbundTable;

/* --- The wavelength table [nm], as the file has it -- ------------ */

typedef struct {
	TableFile file;
	int       N;
	double   *lambda;
} WaveTable;

/* --- The opacity fudge table: lambda [nm] and the factors for the
	   H-minus opacity, the scattering and the metals, as the
	   background uses them (the file gives the factors minus 1; the
	   reader added the 1), fudge[3][N] -- ------------------------- */

typedef struct {
	TableFile file;
	int       N;
	double   *lambda, **fudge;
} FudgeTable;

/* --- One record of a Kurucz line list as the fixed columns give it
	   (the first 160 characters of a line of the file). The energies
	   are the absolute values [cm^-1], the levels not yet ordered, the
	   labels the ten characters of the lower and upper level as
	   written; the logarithmic Gvalues, isotope and hyperfine
	   fractions are as written -- ---------------------------------- */

#define KURUCZ_RECORD_LABEL  10
#define KURUCZ_RECORD_LENGTH 160 /* characters of a record, as fgets reads it */

typedef struct {
	double lambda_air, gf, Ei, Ej, Ji, Jj, Grad, GStark, GvdWaals, isotope_frac, hyperfine_frac;
	int    pt_index, stage, isotope, hfs_i, hfs_j, gL_i, gL_j;
	char   labeli[KURUCZ_RECORD_LABEL + 1], labelj[KURUCZ_RECORD_LABEL + 1];
} KuruczRecord;

typedef struct {
	char         *path; /* the file name as the list gave it */
	bool_t        present;
	int           err;
	int           N; /* the records */
	KuruczRecord *record;
} KuruczFile;

typedef struct {
	int         Nfile; /* the list of the options, one per file */
	KuruczFile *file;
} KuruczRaw;

typedef struct {
	AbundTable abund;
	WaveTable  wave;
	FudgeTable fudge;
	KuruczRaw  kurucz;

	/* --- The atoms, molecules and the NON_ICE file (species.h, Q-74 b) -- */

	ParsedSpecies species;
} ModelFiles;

/* --- Core side (model/modelfiles.c) -- ----------------------------- */

void freeModelFiles(RHState *rh);
void freeKuruczRaw(RHState *rh);

/* --- rh_io side (src/io/readmodelfiles.c): rhReadModelFiles reads the
	   files the options name into rh->model->files (those of an earlier
	   read are freed first); rhReadData calls it after the tables. The
	   parsers of the single files are exported for the unit tests: each
	   fills its argument and leaves a file that cannot be opened as
	   absent (RH_OK) -- ------------------------------------------- */

RH_NODISCARD rh_status rhReadModelFiles(RHState *rh);
RH_NODISCARD rh_status readAbundTable(RHState *rh, const char *filename, AbundTable *table);
RH_NODISCARD rh_status readWaveTable(RHState *rh, const char *filename, WaveTable *table);
RH_NODISCARD rh_status readFudgeTable(RHState *rh, const char *filename, FudgeTable *table);
RH_NODISCARD rh_status readKuruczFile(RHState *rh, const char *filename, char *buffer, KuruczFile *file);

#endif /* !__MODELFILES_H__ */

/* ------- end ---------------------------- modelfiles.h ------------ */
