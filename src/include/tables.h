/* ------- file: -------------------------- tables.h ----------------

	   The physics tables of a run (Q-74 a, phase 5 of the library
	   track): the data files the program reads before the model is
	   built and hands to the core in memory. RHTables is the fourth
	   part of RHState (state.h), next to the model, the atmosphere and
	   the solver; phase 6 makes it the shared, reference-counted
	   rh_tables of docs/LIBRARY.md 3.1. The parsers are in rh_io
	   (src/io/readtables.c), the core only reads the tables.

	   A table that the configuration names but that could not be
	   opened is recorded as absent (TableFile: the path and errno),
	   not as an error: the core fails where it first needs the data,
	   with the message the reader gave before this step (rule R of
	   Q-74). A table that is not named has an empty path. A file that
	   opens and does not parse is an error of the reader.

	   --------------------------                      ----------RH-- */

#ifndef __TABLES_H__
#define __TABLES_H__

#include <stdatomic.h>

#include "rh.h"
#include "atom.h"
#include "inputs.h"
#include "loader.h"

/* --- Barklem, Anstee, O'Mara tables: the sizes and the first
	   effective principal quantum numbers of each table, and the step
	   of both grids; the parser and getBarklemcross use them -- --- */

#define BARKLEM_SP_NS      21
#define BARKLEM_SP_NP      18
#define BARKLEM_SP_NEFF1   1.0
#define BARKLEM_SP_NEFF2   1.3
#define BARKLEM_PD_NP      18
#define BARKLEM_PD_ND      18
#define BARKLEM_PD_NEFF1   1.3
#define BARKLEM_PD_NEFF2   2.3
#define BARKLEM_DF_ND      18
#define BARKLEM_DF_NF      18
#define BARKLEM_DF_NEFF1   2.3
#define BARKLEM_DF_NEFF2   3.3
#define BARKLEM_DELTA_NEFF 0.1

/* --- The H-minus bound-free table covers 85-120 nm, where neither
	   fit holds, below the threshold (hydrogen.c, hydrogenPrepare:
	   the join check) -- --------------------------------------- */

#define HMBF_LAMBDA0   1643.907988 /* threshold [nm], E0 = 0.754204 eV */
#define HMBF_SHORT_MAX 85.0        /* short-wavelength fit holds below */
#define HMBF_LONG_MIN  120.0       /* long-wavelength fit holds above */
#define HMBF_JOIN_WARN 0.02        /* warn when a join steps more */
#define HMBF_MAX_LINE  4096

/* --- The thermally averaged Gaunt factors of van Hoof et al. (2014) */

#define GFF_MAGIC    20140210
#define GFF_MAX_LINE 4096

/* --- One data file of the tables: path as named ("" if the
	   configuration names none), present when it was opened and
	   parsed, err the errno of the failed open -- --------------- */

typedef struct {
	char   path[MAX_VALUE_LENGTH];
	bool_t present;
	int    err;
	bool_t derived; /* the path was made from [data] dir, not named (the message says so) */
} TableFile;

typedef struct {
	TableFile     file;
	Barklemstruct bs; /* arrays NULL when absent */
} BarklemTable;

typedef struct {
	TableFile file;
	int       N;
	double   *lambda, *sigma; /* nm, Mbarn */
} HminusBfTable;

typedef struct {
	TableFile file;
	int       Ng, Nu;
	double    lg0, lu0, step, *lng; /* ln g [u][g] */
} GauntFfTable;

/* --- The Kurucz partition functions as the file has them: the
	   temperature grid, and per element of the periodic table
	   (atomweights.h) the number of stages, pf[Nstage][Npf] and the
	   ionisation potentials [cm^-1]. readAbundance copies what it
	   uses and scales the copies: the table stays as read -- ------ */

typedef struct {
	TableFile file;
	int       Npf, Nelem;
	double   *Tpf;
	int      *Nstage;
	double ***pf;     /* pf[n]: matrix_double(Nstage[n], Npf) */
	double  **ionpot; /* ionpot[n][Nstage[n]] */
} PartitionTable;

typedef struct {
	/* --- Reference count (Q-85 a4): every state that uses the tables
		   and every model built with them holds one (tablesRetain,
		   tablesRelease). Atomic (Q-88), for states of one model in
		   threads of their own. freeTablesData keeps
		   it -- ----------------------------------------------------- */

	atomic_int refs;
	bool_t     read; /* rhReadTables has filled them: another state may share them */

	BarklemTable   barklem[3]; /* indexed by enum Barklemtype: SP, PD, DF */
	HminusBfTable  hminus_bf;
	GauntFfTable   gaunt_ff;
	PartitionTable pf;
} RHTables;

/* --- Core side (model/tables.c): the failure of a table that is
	   absent where it is needed (not named, or it could not be
	   opened: prefix, the path and suffix are the text of the
	   reader of old), and freeing the tables. The tables are shared
	   and reference counted (Q-85 a4): tablesRetain adds a reference
	   and returns the tables, tablesRelease drops one (NULL-safe) and
	   the last frees the data and the block (rh is for the assertion
	   of the matrix free only). freeTablesData frees the data of the
	   state's tables and keeps the object -- ---------------- */

RH_NODISCARD rh_status tableAbsent(RHState *rh, const char *routineName, const TableFile *file,
								   const char *what, const char *key, const char *unableText,
								   const char *unableSuffix);
void                   freeTablesData(RHState *rh);
RHTables              *tablesRetain(RHTables *tables);
void                   tablesRelease(RHState *rh, RHTables *tables);

/* --- rh_io side (src/io/readtables.c): rhReadTables reads the tables
	   the configuration names into rh->tables (the tables of an earlier
	   read are freed first; RH_E_STATE if another state or model shares
	   them) and sets rh->tables->read. rhReadData (Q-85 a4: a wrapper)
	   is rhReadTables, rhReadModelFiles (modelfiles.h: the abundance,
	   wavelength, fudge and Kurucz files) and rhReadSpecies (species.h:
	   atoms, molecules, NON_ICE), called by the program once the options
	   are final, before anything uses the data. A state that shares the
	   tables of another (rhStateUseTables) calls the last two only. The parsers
	   (also for the unit tests) leave a file that cannot be opened as
	   absent: the Gaunt and H-minus parsers return 0 (table filled), 1
	   (cannot be opened, errno in table->file.err, the old reader's
	   message in errmsg) or -1 (does not parse, message in errmsg);
	   the others return a status, RH_OK also for a file that cannot be
	   opened -- --------------------------------------------------- */

RH_NODISCARD rh_status rhReadTables(RHState *rh);
RH_NODISCARD rh_status rhReadData(RHState *rh);
RH_NODISCARD rh_status readBarklemTable(RHState *rh, enum Barklemtype type, const char *filename,
										BarklemTable *table);
RH_NODISCARD rh_status readPartitionTable(RHState *rh, const char *filename, PartitionTable *table);
RH_NODISCARD rh_status Gaunt_ff_readTable(const RHLoader *loader, const char *fileName, GauntFfTable *table, char *errmsg, size_t len, int *outcome);
RH_NODISCARD rh_status Hminus_bf_readTable(const RHLoader *loader, const char *fileName, HminusBfTable *table, char *errmsg, size_t len, int *outcome);

/* --- Barklem tables for the core: the table of the type, or the
	   failure (barklem.c) -- ------------------------------------ */

RH_NODISCARD rh_status getBarklemTable(RHState *rh, enum Barklemtype type, const char *routineName,
									   const Barklemstruct **bs);

#endif /* !__TABLES_H__ */

/* ------- end ---------------------------- tables.h ---------------- */
