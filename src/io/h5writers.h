/* ------- file: -------------------------- h5writers.h ---------------

	   The HDF5 files of a TOML run (rh_io, Q-99; the layout is
	   docs/OUTPUT.md). Written after the solve, on the calling thread,
	   from the state of the run: the XDR files of today stay (the TOML
	   restarts read them until Q-100). A keyword file run writes none of
	   these.

	   The parts that depend on the geometry (the rays, the coordinates
	   and velocities, the flux) are written by the geometry's own writer
	   (h5result.c of src/geometry/<geometry>, in rh_io_geom1d, 2d, 3d,
	   which use the types of their geometry.h), called through
	   rhResultGeometryH5 and rhResultFluxH5 (geomwriters.c) by topology.

	   --------------------------                      ----------RH-- */

#ifndef RH_H5WRITERS_H
#define RH_H5WRITERS_H

#include "rh.h"
#include "h5out.h"
#include "outputpath.h"
#include "atom.h"

/* The files of a run that are written to <path>.tmp and renamed when complete
   (state.h5, result.h5, diagnostics.h5): each writer adds the path it wrote,
   rhPublishH5 renames what is in the set, and when a writer fails, rhDiscardH5
   removes the .tmp of the set. rhWriteOutputsH5 uses a set per file, so a
   file is published as soon as it is complete (B-159); the conversions fill
   one set with the files of the conversion and publish them together. */
typedef struct {
	int  N;
	char path[4][OUTPUT_PATH_LENGTH]; /* (result, state, diagnostics; the rays of a conversion, Q-110) */
} H5Pending;

void                   h5PendingAdd(H5Pending *p, const char *path);
RH_NODISCARD rh_status rhPublishH5(RHState *rh, H5Pending *p);
void                   rhDiscardH5(H5Pending *p);

/* The name of the file of the results, in [output] dir (Q-99 stage 1: fixed) */
#define RESULT_DOT_H5 "result.h5"

/* result.h5: the spectrum, the flux, the geometry, the atmosphere and the
   run as the XDR files input.out, atmos.out, geometry.out, spectrum.out
   and flux.out hold them, and /provenance. */
RH_NODISCARD rh_status rhWriteResultH5(RHState *rh, H5Pending *pending);

/* /provenance of a file (h5provenance.c): what the run was made from, the
   build, the platform, the run; no time and no host name, so the same
   run writes the same bytes. */
void h5WriteProvenance(RHState *rh, H5Out *out);

/* A file made by rh --convert --to-state (Q-107): the legacy files it was made from (role: the attribute name; the path as
   given, its size and SHA-256 under /provenance/converted), the checks made against the inputs and what they found
   (check_<name>), and, at the end, the root marks converted_from = "keyword run", inputs_vouched = 0 and
   /provenance/converted@forced. Call before the file is written; the items go into every file written after. */
void h5ProvenanceConvertedFile(RHState *rh, const char *role, const char *path);
void h5ProvenanceConvertedCheck(RHState *rh, const char *name, const char *outcome);
void h5ProvenanceConverted(RHState *rh, bool_t forced);

/* Whether the provenance of a file opened by h5outAppend (the columns file of a re-run, Q-89 part 4) differs from this run's;
   TRUE with the first difference in detail. H5PROV_ATMOSPHERE: the atmosphere (path and hash) only. H5PROV_REST: the other
   input files, the wavelength grid, and the configuration without the keys of `ignore` (a NULL-terminated list; an entry that ends in
   a dot is a prefix). */
#define H5PROV_ATMOSPHERE 0
#define H5PROV_REST       1
bool_t h5ProvenanceDiffers(RHState *rh, H5Out *file, const char *const *ignore, int stage, char *detail, size_t size);

/* --- The segments of a checkpointed run (Q-113, h5provenance.c): one row for each process that worked on the solution,
	   carried from checkpoint to checkpoint. h5SegmentsCarry: the rows of a checkpoint opened by h5outOpenRead (FALSE: none,
	   or unreadable); h5SegmentsBegin: the row of this process, started as start ("fresh", "exact") at iteration first;
	   h5SegmentsEnd: its last iteration so far (set before every file is written). The files written after get
	   /provenance/segments (@count, @table) and /provenance/run@exact (h5SegmentsExact: no segment changed the threads
	   or the platform, or started from a compact checkpoint). Every file has the table: a run with none of its own gets one
	   row, fresh, from the iterations it did (h5SegmentsWrite: into a file that has a /provenance already). Call after rhSetAtmos (the record of the run is made at the first call). The build and the platform of a
	   checkpoint against this run's: TRUE with the first difference in detail -- ---------------- */

typedef struct {
	int  first, last, threads;
	char build[160], cpu[160], libc[48], start[16];
} H5Segment;

bool_t h5SegmentsCarry(RHState *rh, H5Out *file);

/* --- The identity of the run that made the restart files (Q-117): /provenance/restart_source has, for the state file
	   (no prefix) and for the Jgas and Imu files when they are other files (prefixes jgas_, imu_), the path, the hash,
	   identity ("rh" or "none": no /provenance, an older binary file) and for "rh" the config_sha256, git_describe,
	   segments_count, segments_table and exact of that file. h5RestartSourceCarry: what a checkpoint opened by
	   h5outOpenRead has of it, for what this run cannot read itself (the restart file is gone) -- ----------------- */
void   h5RestartSourceCarry(RHState *rh, H5Out *file);
void   h5SegmentsBegin(RHState *rh, const char *start, int first);
void   h5SegmentsEnd(RHState *rh, int last);
void   h5SegmentsWrite(RHState *rh, H5Out *out);
bool_t h5SegmentsExact(RHState *rh);
int    h5SegmentsCount(RHState *rh);
bool_t h5ProvenanceBuildDiffers(RHState *rh, H5Out *file, char *detail, size_t size);
bool_t h5ProvenancePlatformDiffers(RHState *rh, H5Out *file, char *detail, size_t size);

/* The hash of the wavelength grid (in vacuum) that /provenance/grid_sha256 has, and the hex text of a hash
   (64 characters and the terminator): what a restart compares (Q-100) */
void h5GridSha256(RHState *rh, unsigned char d[32]);
void h5HashHex(const unsigned char d[32], char text[65]);

/* The geometry's part of result.h5 (geomwriters.c, by topology): the
   dimensions ray and the space, /rays, the coordinates and velocities
   of /atmosphere; and /spectrum/flux. */
void rhResultGeometryH5(RHState *rh, H5Out *out);

/* The coordinates every file with a quantity in space declares first: the
   dimension scales of the space (depth; x, z; x, y, z) with their values
   (rhCoordinatesH5, by topology) and the wavelengths in vacuum (lambda,
   h5Lambda). */
void rhCoordinatesH5(RHState *rh, H5Out *out);
void h5Lambda(RHState *rh, H5Out *out);

/* The names of the dimensions of the space, "depth", "z,x" or "z,y,x" (static string) */
const char *h5SpaceDims(RHState *rh);
void        rhResultFluxH5(RHState *rh, H5Out *out);

/* What state.h5 holds of the geometry besides the coordinates (geomwriters.c, by topology): the column mass of a
   hydrostatic 1-D run, /atmosphere/cmass, the depth scale that the hydrostatic equilibrium leaves and a ray run
   from the state takes (B-112). The other topologies write nothing. */
void rhStateGeometryH5(RHState *rh, H5Out *out);

/* --- state.h5 and diagnostics.h5 (h5state.c, h5diag.c) -------------- */

/* state.h5: the active atoms (structure, populations, rates), the
   molecules, J, J20 and Jgas, ne, and /provenance; names and switches of
   rh->options->input. */
RH_NODISCARD rh_status rhWriteStateH5(RHState *rh, H5Pending *pending);

/* Called by the analysis hook (writeanalysis.c) when the run writes
   state.h5: keeps the densities of the molecules and of H- as molecules.out
   has them, for state.h5 (the background frees those of the passive
   molecules). Freed with the solver. */
void h5SnapshotMolecules(RHState *rh);

/* The densities kept by the snapshot, or the fallback when there is none (h5snapshot.c) */
const double *h5SnapshotDensity(const RHState *rh, int k, const double *fallback);
const double *h5SnapshotNHmin(const RHState *rh, const double *fallback);

/* diagnostics.h5: the opacity records, the collision rates, the damping
   of the active atoms, the passive atoms, the background records; what
   the switches of [output] ask for (opacity, collrate, damping, metals,
   background). Not written when none is on. */
RH_NODISCARD rh_status rhWriteDiagnosticsH5(RHState *rh, H5Pending *pending);

/* The name of the geometry as the root attribute has it ("plane_1d", ...) */
const char *h5GeometryName(RHState *rh);

/* An ID without the blanks around it */
void h5Trim(const char *ID, char *out, size_t size);

/* The structure of an atom (the content of atom.<ID>.out and metals.out)
   in the group (no leading slash): abundance, weight, active, the levels,
   lines, continua and fixed transitions, with their dimensions
   level_<ID>, line_<ID>, continuum_<ID>, fixed_<ID>,
   continuum_point_<ID>, continuum_table_<ID>. */
void h5WriteAtomStructure(RHState *rh, H5Out *out, const char *group, const char *ID, const struct Atom *atom);

/* The records of chi and eta of the active transitions that opacity.out
   holds (writeopac_xdr.c). rhOpacityCount: the number of records Nrec and
   the length Nrecord of the table of their numbers, with nothing computed.
   rhOpacityStream calls sink with each record (chi and eta, Nspace
   values each) in the order of the file, as writeOpacity writes it, and
   fills record[Nrecord] with the number of the record of each wavelength
   (-1: none) and, when the opacity depends on the ray, of each ray;
   sink returns whether it worked. */
typedef bool_t (*OpacitySink)(void *ctx, const double *chi, const double *eta);

RH_NODISCARD rh_status rhOpacityCount(RHState *rh, int *Nrecord, int *Nrec);
RH_NODISCARD rh_status rhOpacityStream(RHState *rh, OpacitySink sink, void *ctx, int *record);
/* whether the record numbers depend on the ray (as asrs.out) */
bool_t rhOpacityPerRay(RHState *rh);

/* --- rays.h5 (h5rays.c): the rays of ray mode and [[output.rays]], one
	   group each. Begin before the first ray (makes rays.h5.tmp), a ray
	   adds its group (rhRaysH5Add, from writeRay), End publishes the
	   file (ok) or removes it. All do nothing when the run writes no
	   rays.h5 (input.raysFile empty) -- --------------------------- */

RH_NODISCARD rh_status rhRaysH5Begin(RHState *main);
RH_NODISCARD rh_status rhRaysH5Add(RHState *ray, const char *name, int Nwave, const int *wave_index, const double *chi,
								   const double *S);
RH_NODISCARD rh_status rhRaysH5End(RHState *main, bool_t ok);

/* A ray from its data, not from the state's arrays (rhRaysH5Add is this with the state's): the direction cosines, the
   intensities (and Q, U, V when Q is not NULL: all three), [lambda, <columns>] each, and the wavelengths of chi and S as in
   rhRaysH5Add. For a program that reads the rays of an earlier run (rh --convert --to-state, Q-110); the file is the
   one Begin made, and not published by this */
RH_NODISCARD rh_status rhRaysH5AddData(RHState *ray, const char *name, const double mu[3], const double *I, const double *Q,
									   const double *U, const double *V, int Nwave, const int *wave_index, const double *chi,
									   const double *S);

#endif /* RH_H5WRITERS_H */

/* ------- end ---------------------------- h5writers.h --------------- */
