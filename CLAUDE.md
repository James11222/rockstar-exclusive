# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Rockstar phase-space (6D FOF) halo finder by Peter Behroozi (C99, GPLv3; paper: arXiv:1110.4372), version in `version.h`. This checkout is a fork of upstream Rockstar (`0.99.9-RC3+`, with `halfmass_radius`). The `excl_work` branch adds exclusive halo properties and FOF group ids (see below). `README.md` is the full user manual (config options, output columns, parallel setup); `SOURCE_LAYOUT` gives a one-line description of every source file.

## Build

There is no configure step, no test suite, and no linter. The Makefile compiles every source file in one `cc` invocation (no object files, so every build is a full rebuild).

- `make` — optimized build (`-O3 -g`), produces `./rockstar`. The Makefile adds libtirpc flags from `pkg-config libtirpc`, because `io/io_tipsy.c` needs `rpc/types.h`, which glibc on RHEL 8+ no longer ships. Without libtirpc the build fails with `rpc/types.h: No such file or directory`. On stellarai, libtirpc is in `/scratch/gpfs/TEYSSIER/js7501/conda/tirpc`: build with `PKG_CONFIG_PATH=/scratch/gpfs/TEYSSIER/js7501/conda/tirpc/lib/pkgconfig LD_RUN_PATH=/scratch/gpfs/TEYSSIER/js7501/conda/tirpc/lib make`.
- `make debug` — `-O0 -g`
- `make with_hdf5` / `make with_hdf5_debug` — enables `-DENABLE_HDF5` (needed for `FILE_FORMAT = "AREPO"`, which also covers GADGET HDF5). `HDF5_FLAGS` hardcodes `/opt/local`; on this cluster `module load hdf5/...` and override, e.g. `make with_hdf5 HDF5_FLAGS="-DH5_USE_16_API -lhdf5 -DENABLE_HDF5 -I$HDF5_DIR/include -L$HDF5_DIR/lib"`.
- `make lib` — `librockstar.so`
- `make bgc2`, `make parents`, `make substats` — build tools in `util/` (`finish_bgc2`, `bgc2_to_ascii`, `find_parents`, `subhalo_stats`)
- `examples/Makefile` builds readers for BGC2 / full-particle outputs (its file lists are partly stale).

The `_BSD_SOURCE`/`_SVID_SOURCE` deprecation warnings are expected. There is no `.gitignore`, so built binaries show up as untracked files.

When adding a new `.c` file, add it to `CFILES` in the Makefile (and to the `dist` target's globs if relevant).

## Running

- Single CPU, single snapshot (non-periodic): `./rockstar -c quickstart.cfg <particle file>`
- Multi-file / multi-snapshot / multi-CPU requires `PARALLEL_IO = 1`: start the server with `./rockstar -c server.cfg`; it writes `OUTBASE/auto-rockstar.cfg`; then start readers/writers with `./rockstar -c OUTBASE/auto-rockstar.cfg` (see `parallel.cfg`, `scripts/*.cfg`, `scripts/*.pbs`, `scripts/stampede.sbatch`). Parallelism is TCP sockets (`inet/`), not MPI. `NUM_WRITERS` must be 1 or a multiple of 8; periodic BCs are only assumed with multiple writers.
- Internal units: comoving Mpc/h positions, physical (peculiar) km/s velocities, Msun/h masses. Input readers must convert to these.

To sanity-check a change, run the quickstart mode on a small snapshot and diff the `halos_*.ascii` / `out_*.list` / `halos_*.particles` outputs against a build of `main`.

## Configuration system

`config.template.h` is an X-macro list (`string/real/integer/real3(NAME, default)`). It is `#include`d three times with different macro definitions:
- `config_vars.c` / `config_vars.h` — defines/declares each option as a global variable of the same name (e.g. `FORCE_RES`, `BOUND_PROPS`)
- `config.c:do_config()` — reads each from the `.cfg` file
- `config.c:output_config()` — writes `rockstar.cfg` to `OUTBASE`

Add an option by adding one line to `config.template.h`; derived defaults/validation go in `config.c:setup_config()`. Note `setup_config()` silently forces `PERIODIC = 0` and `TEMPORAL_HALO_FINDING = 0` unless `PARALLEL_IO` is set.

## Halo-finding pipeline

1. `main.c` — parses args, then either reads particles directly (`io/meta_io.c:read_particles()`, dispatching on `FILE_FORMAT` to `io/io_*.c`) or enters `server()` / `client()` for parallel mode.
2. Parallel mode: `server.c` (master) drives a state machine of 4-char text commands (`"read"`, `"writ"`, `"rock"`, `"xfrb"`, `"lnkb"`, `"bgc2"`, ...) sent to `client.c` processes. Readers load blocks and send particles to writers by spatial bounds; writers analyze. `load_balance.c` splits work; `interleaving.c` stitches FOF groups across writer boundaries using boundary particles (`struct bparticle`).
3. `rockstar.c:rockstar()` — builds 3D FOF groups with a `fast3tree` (`fast3tree.c` is a template `#include`d with macros), then calls `find_subs()` on each FOF.
4. `groupies.c:_find_subs()` — the core algorithm. Recursively builds phase-space sub-FOFs (adaptive linking length keeping `FOF_FRACTION` of particles) down to `MIN_HALO_PARTICLES`; deepest levels become seed halos. Then, level by level:
   - each particle is assigned to exactly one halo via `particle_halos[]`, using the phase-space metric in `subhalo_metric.c` (`find_best_halo`, `calc_particle_dist`);
   - Poisson/force-resolution noise seeds are merged into their parent (`could_be_poisson_or_force_res`);
   - host/sub links come from `find_best_parent` / `_fix_parents` (`extra_info[].sub_of`, `.child`, `.next_cochild` form the hierarchy);
   - `reassign_halo_particles()` reorders the particle copies so each halo owns a contiguous range `[p_start, p_start + num_p)`.
   - with `TEMPORAL_HALO_FINDING` (parallel mode only), previous-snapshot progenitor info from `fun_times.c` (`extra_info[].ph`) influences host selection (`_find_biggest_parent`) and merges subhalos that share the host's progenitor.
5. `properties.c` — `calc_basic_halo_props()` and `calc_additional_halo_props()` / `_calc_additional_halo_props()` compute SO masses, vmax, spin, shapes, etc. `calc_particle_radii()` (groupies.c) collects the halo's own particles **plus all child subhalo particles** into the `po` array (`struct potential`), `compute_potential()` (`potential.c`, tree-based) does unbinding, and properties are computed twice (all / bound only, controlled by `BOUND_PROPS`, `UNBOUND_THRESHOLD`). The `analyze_halo_generic` function pointer is a hook for extra per-halo analysis.
6. Output: `io/meta_io.c` (`output_halos`, `output_ascii`, `output_full_particles`, `gen_merger_catalog` for `out_*.list`) and `io/io_internal.c:output_binary()` (`halos_*.bin`, which also stores particle IDs). `io/io_bgc2.c` writes BGC2.

### Membership vs. mass semantics (important for this fork)

- `halo.num_p` / `p_start`: particles **exclusively** assigned to that halo (no substructure).
- `halo.num_child_particles`: `num_p` plus all descendants' particles (`properties.c:_calc_num_child_particles`).
- SO masses (`m`, `alt_m[]`, `mgrav`) and most properties include substructure particles. With `STRICT_SO_MASSES`, masses are recomputed in `io/io_bgc2.c` from all particles within the SO radius, members or not (gathered via the BGC2 sphere-request path in `client.c`).
- In `*.particles` output (`FULL_PARTICLE_CHUNKS > 0`), `print_child_particles()` prints a halo's particles recursively including children; the `assigned_internal_haloid` column is the exclusive owner, so `internal_haloid == assigned_internal_haloid` selects the exclusive members.
- Binary/output structs are read by downstream tools (consistent-trees, `examples/`, `util/`). Changing `struct halo` (`halo.h`) changes the binary format; bump `HALO_FORMAT_REVISION` and update `gen_merger_catalog()` and ASCII headers together.

## Exclusive (`_excl`) properties and `fof_id` (branch `excl_work`)

Ported from `../../rockstar` (yt-project lineage, branch `exclusive`, commit b07846a), which follows "ROCKSTAR (Exc.)" (arXiv:2502.06932). The version string is `0.99.9-RC3+-excl-noradcut-fofid`. The `.bin` header keeps only the first 11 characters of it (`VERSION_MAX_SIZE`), which causes the `-Wformat-truncation` warning in `io/io_internal.c`.

- Mechanism: `_reset_potentials` (`groupies.c`, unchanged upstream code) sets `po[].flags == 1` only for the analysed halo's own particles. The exclusive accumulators in `_calc_additional_halo_props` (`properties.c`) and the `excl` argument of `calc_scale_radius` (`nfw.c`) filter on that flag. The potential, unbinding and centres are the same as for the inclusive properties.
- `mbound_tot` / `mbound_tot_excl`: bound mass summed over all bound particles with no radial cut, for comparison with Subfind or VELOCIraptor.
- `fof_id`: the 3D FOF group a halo was found in. Analysis selects exactly one central per FOF group from it, to match how other halo finders (e.g. PHEW+, Subfind) define centrals. Rockstar's own host/sub links (`i_so`, and `find_parents` PIDs) can give several hosts in one group.
  - `struct fof` has an `id`, set only on the top-level 3D groups. In serial mode, `rockstar()` sets it to the group's index. In parallel mode, `convert_bgroups_to_metafofs()` sets it to `our_chunk*FOF_ID_CHUNK_STRIDE + index`, with a stride of 1e12.
  - `find_subs()` copies the id to every halo it creates. `add_new_halo()` sets it to -1 first.
- New fields go at the end of `struct halo`. `HALO_FORMAT_REVISION` is 7, which differs from upstream (1, 2) and from the yt-lineage exclusive builds (5, 6; those have no `halfmass_radius`). `load_binary_header` and `load_binary_halos` reject `.bin` files with any other revision.
- Columns are only appended, so existing column indices do not change: 15 in `halos_*.ascii` (ending in `fof_id`) and 12 in `out_*.list` (ending in `FOF_ID`).
- `scripts/gen_merger_cfg.pl` writes `EXTRA_PARAMS = 35` with matching labels, descriptions and interpolations (each `_excl` column uses its inclusive twin's method) for consistent-trees, which needs `MAX_EXTRA_PARAMS >= 35` and a config-line buffer above 1024 chars (see `../consistent-trees/CLAUDE.md`). If `out_*.list` columns change, update all four lines there. Do not drop `FOF_ID` by lowering `EXTRA_PARAMS`: consistent-trees would read it as the `Phantom` column.
- Invariants to preserve:
  - Pre-existing columns stay byte-identical to an unmodified build. Check with a serial run. A parallel run with `NUM_WRITERS = 1` and several readers is not reproducible run to run (particle arrival order at the writer varies; two identical L250 runs gave 171443 and 171458 halos), so it only works for byte comparisons with a single reader.
  - Halos without children (`num_cp == num_p`) have each `_excl` column exactly equal to its inclusive twin. The exclusive Welford loop copies the inclusive arithmetic to guarantee this.
  - Subhalos have the same `fof_id` as their parent, and no halo has `fof_id < 0`.
- Multi-writer runs can split or merge a few FOF groups compared with a serial run, because Rockstar's FOF approximation depends on particle order and domain: when a particle has more than `FOF_SKIP_THRESH` (16) neighbours, `rockstar()` links every group within twice the linking length. The yt-lineage build shows the same behaviour.

## RAMSES2 reader (`FILE_FORMAT = "RAMSES2"`)

`io/io_ramses2.c` reads RAMSES2 / mini-ramses `output_NNNNN/part.NNNNN` files directly; it replaces the old `old/convert_to_ascii.py` → ASCII route. It is for RAMSES2 only: classic RAMSES writes Fortran-record `part_NNNNN.outXXXXX` files with a different layout, and `FILE_FORMAT = "RAMSES"` is rejected as unknown.

- File layout: int32 ndim, int32 npart, then one contiguous array per field component, in the order `part_header.txt` lists them (`pos f4 3`, `vel f4 3`, `mass f4 1`, `level i4 1`, `birth_id i4 1`). The reader computes column offsets from that list and checks the file size against it.
- `FILENAME` names the output folder (`output_<snap>`). The particles of all its part files form one list in file order, and block `b` of `NUM_BLOCKS` reads `particle_range(total, b, NUM_BLOCKS)` of that list, with a seek per column. So several readers can share one part file, and `NUM_BLOCKS` is independent of `nfile`. A path to a single part file reads that whole file and ignores the block.
- Because the loader needs the block number, callers that read a block use `read_particles_block(filename, block, num_blocks)` (`io/meta_io.c`); `read_particles(filename)` reads everything.
- `FORCE_RES` is derived per snapshot as `BOX_SIZE / 2^level` (comoving finest cell size), replacing the cfg value. `level` is `levelmax` from `info.txt` (the namelist cap), lowered when `namelist.txt` sets `aexp_lock_refine > 0`, using the formula of RAMSES2's `core_top_level()` (`../ramses2/core/core_sf_support.f90`). A `FORCE_RES_PHYS_MAX` equal to the old `FORCE_RES` (defaulted by `setup_config()`) follows the new value; otherwise `rockstar.c` would clamp `FORCE_RES` to the cfg default 0.003/a. `send_config`/`recv_config` (`client.c`) carry `FORCE_RES` and `FORCE_RES_PHYS_MAX`, because in parallel mode readers derive them but writers use them.
- Units follow `old/convert_to_ascii.py`: `pos * unit_l/Mpc * h / aexp`, `vel * unit_l/unit_t / 1e5`, `PARTICLE_MASS = mass * unit_d * unit_l^3 / Msun * h`, with astropy's Mpc and Msun values. `SCALE_NOW`, `h0`, `Om`, `Ol`, `BOX_SIZE`, `TOTAL_PARTICLES`, `PARTICLE_MASS` and `AVG_PARTICLE_SPACING` come from the files, so cfg values for them are overwritten.
- Particle IDs are `birth_id`, which is stable across snapshots; `TEMPORAL_HALO_FINDING` matches halos across snapshots by particle ID, and RAMSES reorders particles at every output, so file-index IDs would not work.
- `omega_m + omega_l - 1` is about -8e-5 in the L250_N512 run: the reader warns above 1e-5 and aborts above 1e-3. It also aborts on unequal particle masses.
- Without `SNAPSHOT_NAMES`, `<snap>` is formatted `%05d`. With a names file of `00046`-style lines, outputs are `halos_00046.*`.

## Conventions

- Use the wrappers in `check_syscalls.h` (`check_fopen`, `check_realloc`, `check_realloc_s`, `check_fread`, ...) for IO and allocation; they abort with a message on failure.
- Heavy use of file-scope globals (`p`, `num_p`, `halos`, `num_halos`, `extra_info`, `copies`, `particle_halos`, `po`); globals shared across files must be declared `extern` in headers and defined once (gcc ≥ 10 defaults to `-fno-common`; see commit 36ce9ee).
- `CHANGELOG` records upstream Rockstar changes. `origin` is the user's GitHub fork; `main` matches upstream, and fork work goes on feature branches such as `excl_work`.
