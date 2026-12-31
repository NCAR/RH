/* ------- file: -------------------------- species.h ---------------

	   The atoms, molecules and the NON_ICE file of a run, as the
	   program reads them (Q-74 b, phase 5 of the library track): the
	   parsers are in rh_io (src/io/readspecies.c) and fill the plain
	   structures below with everything the files say, before the
	   model is built (rhReadData); the builders in the core
	   (readatom.c, readmolecule.c, collision.c, background.c) make the
	   model from them where the model was built before, and open no
	   file. The parsed data are the model's (rh->model->files): each
	   atom and molecule is freed as soon as it is built, the rest by
	   freeModel.

	   Rule R, as for the tables (tables.h): a file that is named and
	   cannot be opened is recorded as absent (path, errno), and the
	   core fails where it first needs it, with the message the
	   reader gave before; a file that opens and does not parse is an
	   error of the parser. What depends on the options or on the
	   model (the element lookup, the polarization flags, the SI
	   units of an atom, the wavelength grids) is the builder's.

	   --------------------------                      ----------RH-- */

#ifndef RH_SPECIES_H
#define RH_SPECIES_H

#include "rh.h"
#include "atom.h"
#include "inputs.h"
#include "loader.h"

/* --- A file that is named: its path as the list gave it, present
	   when it was opened and parsed, err the errno of the open that
	   failed -- ----------------------------------------------------- */

typedef struct {
	char  *path;
	bool_t present;
	int    err;
} SpeciesFile;

/* --- One atom file, as it is written. Energies are in cm^-1, the
	   transitions as the file gives them (level indices in either
	   order), strings as read -- ------------------------------------ */

#define PARSED_STRING_SIZE 20 /* the string fields below (and the type of a molecular line list), NUL included */

typedef struct {
	int     j, i, Nlambda, Ncomponent;
	double  f, qcore, qwing, cvdWaals[4], Grad, cStark, g_Lande_eff;
	char    shape[PARSED_STRING_SIZE], symm[PARSED_STRING_SIZE], vdW[PARSED_STRING_SIZE];
	bool_t  composite;
	double *c_shift, *c_fraction; /* Ncomponent of a composite line */
} ParsedLine;

typedef struct {
	int     j, i, Nlambda, Ndup;
	double  alpha0, lambdamin;
	char    nuDep[PARSED_STRING_SIZE];
	bool_t  hydrogenic;
	double *lambda, *alpha; /* Nlambda long (an explicit table: as read, repeated rows dropped, Ndup of them) */
} ParsedContinuum;

typedef struct {
	int    j, i;
	double strength, Trad;
	char   option[PARSED_STRING_SIZE];
} ParsedFixed;

/* --- One record of the collision section (MULTI's GENCOL format) as
	   the file gives it: the keyword, the levels as written, the
	   coefficients (Nitem; a table's values), the temperature grid in
	   force for a table (copy), the rows of BADNELL (Nrow x Ncoef) and
	   AR85-CDI (Nrow x 5), and the SUMMERS factor in force -- ------- */

typedef struct {
	char    keyword[16];
	bool_t  table;
	int     i1, i2, Nitem, Nrow, Ncoef;
	double *coeff, *T, **rows, sumscl;
} ParsedCollRecord;

typedef struct {
	int               N;
	ParsedCollRecord *rec;
} ParsedCollision;

typedef struct {
	SpeciesFile      file;
	bool_t           active;                /* the collision section is parsed for an active atom only */
	char             ID[ATOM_ID_WIDTH + 1]; /* upper case, two characters wide */
	int              Nlevel, Nline, Ncont, Nfixed;
	double          *E, *g; /* E in cm^-1 */
	int             *stage;
	char           **label;
	ParsedLine      *line;
	ParsedContinuum *cont;
	ParsedFixed     *fixed;
	ParsedCollision  coll;
} ParsedAtom;

/* --- One molecule file with its line lists. The molecule's own fields
	   are those of the file in the units of the model (Ediss in J);
	   mol.pt_index, the weight, the lines' molecule pointers and the
	   active-molecule grids are made by the builder. element[n] is the
	   upper-case symbol of constituent n (padded to two characters),
	   mol.pt_count[n] its count. Each line list is parsed into
	   MolecularLine records (polarizable is TRUE when the record has
	   Zeeman data: the builder lets grid_polarized decide) -- ------- */

#define PARSED_ELEMENT_ID  16
#define PARSED_TYPE_SIZE   25 /* the type of a line list (VIBRATION_ROTATION), NUL included */
#define PARSED_FORMAT_SIZE 15 /* its format (GOORVITCH94), NUL included */

typedef struct {
	SpeciesFile    file;
	int            N; /* lines */
	char           type[PARSED_TYPE_SIZE];
	MolecularLine *mrt;
	unsigned char  sha256[32]; /* of the bytes of the list, as loaded: the key of a scratch file (rhReadSpecies) */
} ParsedMolLines;

typedef struct {
	SpeciesFile file;
	Molecule    mol;
	char (*element)[PARSED_ELEMENT_ID];
	int             Nlist;
	ParsedMolLines *list;
} ParsedMolecule;

/* --- The NON_ICE file (molecules.out, B-105): the bytes the program
	   read (absent if it cannot be opened, in the model's files), and
	   what parseNonIce decoded from them for an atmosphere of Nspace
	   points (rh->solver->nonIce, Q-85 a3: the solver's, per
	   atmosphere; applyNonIce reads it): per
	   molecule Nv, NJ, Ediss, Tmin, Tmax and the populations n, and
	   nHmin. The identifiers and energy tables of the file are
	   dropped, as they always were -- ------------------------------- */

typedef struct {
	SpeciesFile    file;
	unsigned char *bytes;
	size_t         size;

	/* --- From a state.h5 (a TOML run, Q-100): the bytes are made from
		   /molecules in the layout of molecules.out; Nspace is that of the
		   file's concentrations, and the atmosphere they are for, checked
		   when an atmosphere is read (rhCheckNonIceState) -- ---------- */

	bool_t from_h5;
	int    Nspace;
	char   atmosphere_sha256[65], atmosphere_id[201];
} NonIceFile;

typedef struct {
	int    Nv, NJ;
	double Ediss, Tmin, Tmax, *n;
} NonIceMolecule;

typedef struct {
	bool_t          parsed;
	int             Nspace, Nmolecule;
	NonIceMolecule *mol;
	double         *nHmin;
} NonIce;

typedef struct {
	int             Natom, Nmolecule; /* the lists of the options when read (-1: not read) */
	ParsedAtom     *atom;
	ParsedMolecule *molecule;
	NonIceFile      nonIceFile;
	unsigned char   lists_sha256[32]; /* SHA-256 over the bytes of the molecule line lists, made when they were parsed: the
										 parsed lists are freed when the molecules are built (Q-98, the key of the background file) */
} ParsedSpecies;

/* --- Core side (model/modelfiles.c, readatom.c, readmolecule.c,
	   collision.c, background.c) -- ---------------------------------- */

void                   freeParsedAtom(RHState *rh, ParsedAtom *pa);
void                   freeParsedMolecule(ParsedMolecule *pm);
void                   freeParsedCollision(RHState *rh, ParsedCollision *pc);
void                   freeParsedSpecies(RHState *rh);
void                   freeNonIce(NonIce *ni);
RH_NODISCARD rh_status buildAtom(RHState *rh, Atom *atom, ParsedAtom *pa);
RH_NODISCARD rh_status buildMolecule(RHState *rh, Molecule *molecule, ParsedMolecule *pm, bool_t active);
RH_NODISCARD rh_status buildCollisionData(RHState *rh, Atom *atom, ParsedCollision *pc);
RH_NODISCARD rh_status applyNonIce(RHState *rh);

/* --- rh_io side (src/io/readspecies.c): rhReadSpecies reads the atom
	   and molecule files of the lists of the options and the bytes of
	   the NON_ICE file into rh->model->files.species (rhReadData calls
	   it after the model files); parseNonIce decodes the bytes for the
	   atmosphere just read and is called by the program after every
	   atmosphere read. The parsers of the single files are exported
	   for the unit tests: each fills its argument and leaves a file
	   that cannot be opened as absent (RH_OK) -- ------------------- */

RH_NODISCARD rh_status rhReadSpecies(RHState *rh);
RH_NODISCARD rh_status parseNonIce(RHState *rh);
RH_NODISCARD rh_status parseNonIceHook(RHState *rh, void *user); /* parseNonIce as an RHSetAtmosParams hook */

/* --- NON_ICE from a state.h5 (a TOML run, Q-100, staterestart.c): the bytes of molecules.out
	   made from /molecules of the file (rhReadNonIceState, as rhReadSpecies reads the file), and
	   the check of its concentrations against the atmosphere, after it is read -- ---------- */

RH_NODISCARD rh_status rhReadNonIceState(RHState *rh, NonIceFile *nf);
RH_NODISCARD rh_status rhCheckNonIceState(RHState *rh, const NonIceFile *nf);

/* --- rh_io_read does not link the HDF5 reader above (Q-87 c): rhReadSpecies and parseNonIce call
	   it through rh->readHooks, which a program sets with rhIoWriteInstallHooks (rh_io_write,
	   staterestart.c) after rhStateCreate. Zero (no hook, the state of the shared library) makes a
	   configured state.h5 an error RH_E_INPUT -- ------------------------------------------- */

typedef struct RHReadHooks {
	rh_status (*readNonIceState)(RHState *rh, NonIceFile *nf);
	rh_status (*checkNonIceState)(RHState *rh, const NonIceFile *nf);

	/* --- The readers of the files of an earlier keyword run (Q-120): the populations, J and J20, Jgas.dat,
		   radrate.XX.out. rhReadPopsRestart, rhReadRestart, jgasReadRestart and rhReadRadrateRestart call
		   them when they are installed, and read the state.h5 of restart.state_file otherwise. They are
		   set by rh-convert (src/convert/legacyrestart.c, rhLegacyInstallHooks) and by no other program -- --- */

	rh_status (*legacyPops)(RHState *rh);
	rh_status (*legacyJ)(RHState *rh);
	rh_status (*legacyJgas)(RHState *rh);
	rh_status (*legacyRadrate)(RHState *rh);

	/* --- The NON_ICE file of a keyword run, molecules.out, read through the loader into nf (rhReadSpecies has
		   set nf->file; a file that cannot be opened is recorded in nf->file.err and is not an error).
		   Installed only by rh-convert, tested before readNonIceState, which every program installs -- --- */

	rh_status (*legacyNonIce)(RHState *rh, NonIceFile *nf);
} RHReadHooks;

void                   rhIoWriteInstallHooks(RHState *rh);
RH_NODISCARD rh_status parseAtomFile(RHState *rh, const char *path, bool_t active, ParsedAtom *pa);
RH_NODISCARD rh_status parseCollisionData(RHState *rh, const char *atomID, const char *file, RHBuf *fp,
										  ParsedCollision *pc);
RH_NODISCARD rh_status parseMoleculeFile(RHState *rh, const char *path, ParsedMolecule *pm);
RH_NODISCARD rh_status parseMolecularLines(RHState *rh, const char *path, ParsedMolLines *list);
RH_NODISCARD rh_status parseNonIceBytes(RHState *rh, const unsigned char *bytes, size_t size, const char *path,
										int Nspace, NonIce *ni);

#endif /* RH_SPECIES_H */
