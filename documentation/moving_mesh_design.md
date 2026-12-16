Moving-mesh hydrodynamics in GADGET-4: design
=============================================

Status: **reviewed by the user on 2026-11-10 (milestone M1)**; decisions are listed in section 17.
The skeleton of milestone M2 exists (section 19): the switch, the cell structure, the solver class,
the options and parameters. Milestone M3 (section 20) ported the finite-volume solver and the 1D mesh,
milestones M4 and M5 (section 21) the 2D/3D mesh and its hydrodynamics with local timesteps, M6 (section 22) the
coupling to gravity, M7 (section 23) refinement and derefinement, M8 (section 24) comoving integration, and M9
(section 25) the interface for baryon models: passive scalars, GADGET-4's cooling and star formation for cells,
solver-neutral accessors and a generic neighbour search. M10 (section 26) made FoF, SUBFIND, merger trees and light-cones
work with cells, M11 (section 27) ported `ONEDIMS_SPHERICAL`, `OPTIMIZE_MEMORY_USAGE` and `REFINEMENT_HIGH_RES_GAS`, and
M11b (section 28) AREPO's ideal MHD. M12 (section 29) measured time, scaling and memory against AREPO.

Reference codes: GADGET-4 `f761d8e` (upstream `c64a4a2`), AREPO public version `351aa81`.
File and line references to AREPO are relative to `arepo/src/`, those to GADGET-4 to `src/`.


1. Summary
==========

AREPO and GADGET-4 share an ancestor, and much of what the mesh needs already exists in GADGET-4 in
nearly the same form:

| Needed by the mesh                         | GADGET-4 already has it?                                   |
|--------------------------------------------|------------------------------------------------------------|
| KDK main loop with sync points             | yes, same order of operations as AREPO (section 4)          |
| separate hydro and gravity time bins       | yes (`TimeBinsHydro`, `TimeBinsGravity`)                    |
| gravity half-kicks, hierarchical gravity   | yes, as `do_gravity_hydro.c`, but see 16, items 27 and 28   |
| drift factors and cosmological factors     | yes (`Driftfac`, `All.cf_*`)                                |
| neighbour tree with velocity bounds        | yes (`ngbtree`: `vmin/vmax`, `MaxCsnd`, node drift)         |
| tree-based timestep criterion              | yes, same algorithm, but written against SPH fields         |
| export/import tree walks                   | yes (`generic_comm`, used by FoF and SUBFIND)               |
| particle creation with new IDs             | yes (star formation, `All.MaxID`)                           |
| Voronoi/Delaunay mesh, exact predicates    | **no**                                                      |
| finite-volume solver, Riemann solvers      | **no**                                                      |
| gradients, mesh motion, (de)refinement     | **no**                                                      |
| ghost-cell halo exchange                   | **no**                                                      |
| reflective and inflow/outflow boundaries   | **no**, and not added (user decision, section 11)           |
| conserved-variable cell state              | **no** (`SphP` is entropy-based)                            |

The design therefore keeps GADGET-4's main loop, time bins, gravity, domain decomposition, I/O and
restart, and adds the mesh and the finite-volume solver as a new solver class that takes the place
of the `sph` class when the master switch is on.

This answers the "only implement if different" items of decision D2:

| D2 item                  | Different? | What is reused                         | What is new                                              |
|--------------------------|------------|----------------------------------------|----------------------------------------------------------|
| time integration         | partly     | sync-point loop, time bins, gravity KDK | two flux half-steps per step (Heun scheme, section 4)     |
| `TREE_BASED_TIMESTEPS`   | no         | GADGET-4's tree walk (section 9)        | cell size and fluid velocity fed into it                  |
| local time bins          | no         | `TimeBinsHydro`                         | partial mesh of active cells (ported with the mesh)       |
| periodic box             | partly     | integer positions wrap for storage      | explicit periodic image points in the ghost search        |
| self-gravity             | partly     | whole gravity solver                    | momentum/energy update in kicks, cell softening           |
| comoving integration     | partly     | `Driftfac`, `All.cf_*`                  | AREPO's scale-factor terms inside the flux code           |
| refinement/derefinement  | yes        | particle spawning pattern, `All.MaxID`  | everything else                                           |


2. Corrections to the plan found during M0/M1
=============================================

- **The mesh is built once per sync point, not twice.** `TODO_proposed.md` section 3 said AREPO builds
  the mesh twice per step. That was wrong. Each mesh is *used* twice: for the second flux half-step
  that closes the previous step and for the first flux half-step that opens the next one
  (`main/run.c`). The flux is applied with weight 1/2 each time (`fac *= 0.5` in
  `hydro/finite_volume_solver.c`).
- **The mesh only contains active cells and their neighbours** (`voronoi_get_local_particles`,
  `create_mesh` in `mesh/voronoi/voronoi.c`). This is what makes local time-stepping cheap.
- **AREPO keeps a persistent connectivity list `DC`** between meshes (`voronoi_dynamic_update.c`,
  1037 lines, always on). Gradients, refinement and the first pass of `create_mesh` use it, and
  `domain/domain_DC_update.c` (699 lines) repairs it after particles change task. See section 6.3.
- **`utils/predicates.c` (4292 lines)** and `utils/mpz_extension.c` belong to the port as well. The
  total to port is about 26k lines, not 22k. **Correction (M4):** `predicates.c` (Shewchuk's adaptive
  predicates) is compiled by AREPO but none of its functions is called; the mesh code has its own exact
  predicates on GMP integers (`Orient3d_Exact`, `InSphere_Exact`, ... in `voronoi_3d.c` and
  `voronoi_2d.c`). It is not ported; only `mpz_extension.c` is.
- **AREPO's 1D and 2D codes are separate files** with their own gradient routine
  (`voronoi_gradients_onedims.c`), so 1D tests validate the solver and the loop, not the 3D mesh.
- **The checkers' plots need LaTeX**, which is not installed. Pass/fail is therefore taken with
  plots off, as in AREPO's own `test.sh` default.


3. Code layout
==============

3.1 Master switch
-----------------

**DECISION 1.** The compile-time option is called `VORONOI`.

With `VORONOI` on, compile-time consistency checks (`#error` in `data/constants.h`, next to the existing
ones) stop the build unless:

- `PERIODIC` is set. The integer-position box then *is* the mesh box, as in AREPO where `BoxSize`
  always bounds the mesh. Open or reflecting hydro boundaries are not provided (section 11).
- `DOUBLEPRECISION=1` is set (64-bit integer positions).
- no SPH option is set: `PRESSURE_ENTROPY_SPH`, `IMPROVED_VELOCITY_GRADIENTS`,
  `REUSE_HYDRO_ACCELERATIONS_FROM_PREVIOUS_STEP`, `VISCOSITY_LIMITER_FOR_LARGE_TIMESTEPS`, the kernel
  options (`CUBIC_SPLINE_KERNEL`, `WENDLAND_C2/C4/C6_KERNEL`, `WENDLAND_BIAS_CORRECTION`), the
  viscosity options (`TIMEDEP_ART_VISC`, `HIGH_ART_VISC_START`, `NO_SHEAR_VISCOSITY_LIMITER`),
  `INITIAL_CONDITIONS_CONTAIN_ENTROPY` and the SPH-only outputs (`OUTPUT_ENTROPY`,
  `OUTPUT_CHANGEOFENTROPY`, `OUTPUT_VISCOSITY_PARAMETER`).
- `LEAN` is not set.
- `RANDOMIZE_DOMAINCENTER` was not allowed at first. It shifts all integer positions by a random vector at every
  domain decomposition. Since 2026-12-03 (decision 36) it is allowed with cells, so that `PLACEHIGHRESREGION` can be used:
  the mesh code takes positions without the shift (`intpos_to_pos()`), the connectivity list is dropped at every domain
  decomposition anyway, and the two tree walks of the mesh that use node boxes (ghost search, tree-based timesteps) take
  the node centres without the shift as well. Not in 1D and not with `GRAVITY_NOT_PERIODIC`.

**`VORONOI` and SPH exclude each other (user requirement).** A binary contains exactly one hydro
method. With `VORONOI` on, the SPH density loop, the SPH force loop, the artificial viscosity and the
entropy initialisation (`sph/density.cc`, `sph/hydra.cc`, `sph/artificial_viscosity.cc`,
`sph/init_entropy.cc`) are not compiled, and their member functions do not exist in the class, so no
code path can call them by accident. Gas particles (type 0) are always mesh cells.

With `VORONOI` off, no line of today's GADGET-4 changes behaviour. Every edit to an existing file
sits behind `#ifdef VORONOI`.

Further checks added in M2 (`data/constants.h`):

- A mesh option without `VORONOI` stops the build.
- A mesh option whose code is not ported yet stops the build. The list shrinks with every milestone;
  after M2 it held `RIEMANN_HLLC`, `REGULARIZE_MESH_CM_DRIFT`, `TREE_BASED_TIMESTEPS`,
  `JEANS_REFINEMENT`, `READ_MASS_AS_DENSITY_IN_INPUT`, `OUTPUT_CENTER_OF_MASS`, `OUTPUT_VOLUME`,
  `OUTPUT_PRESSURE_GRADIENT`, `OUTPUT_DENSITY_GRADIENT`, `OUTPUT_VERTEX_VELOCITY`, `OUTPUT_CSND`;
  after M3 it held `TREE_BASED_TIMESTEPS`, `JEANS_REFINEMENT`, `OUTPUT_SURFACE_AREA` and
  `OUTPUT_MESH_FACE_ANGLE`; after M5 it held `JEANS_REFINEMENT`; since M7 it is empty. Without this list such
  an option would be accepted and silently ignored. Since M7: refinement is not available in 1D (as in
  AREPO), and `JEANS_REFINEMENT` requires `SELFGRAVITY`.
- Parts that exist in the build but not yet for gas stop the run instead: with gas in the initial
  conditions, `mesh_init()` stopped the run in 2D and 3D until M4, with gravity until M6 and with comoving
  integration until M8; until M7 the placeholder of the refinement stopped it at the first refinement step.
  No such stop is left.
- Added in M3: `ONEDIMS` requires `FORCE_EQUAL_TIMESTEPS` (section 20); `ISOTHERM_EQS` and the stretched
  boxes (`LONG_X_BITS` etc.) are not available yet.
- Temporary checks for `LIGHTCONE` and `FOF`/`SUBFIND` (removed in M10), `COOLING`/`STARFORMATION` (M9)
  and `ADAPTIVE_HYDRO_SOFTENING` (M6) are gone. `GRAVITY_TALLBOX` is refused (M9, section 25.6).
- Added in M10: light-cones are not available with `ONEDIMS` (the 1D ordering of the domain decomposition exists for
  the simulation particles only), and `OUTPUT_NON_SYNCHRONIZED_ALLOWED` is refused (as AREPO, snapshots are written at
  synchronization points only, where the mesh exists).

3.2 New directories and files
-----------------------------

New code lives in `src/mesh/` and `src/hydro/`, mirroring AREPO so that each file can be diffed
against its origin. Each ported file keeps AREPO's GPLv3 header and names its AREPO source file and
commit.

| AREPO file (`src/`)                          | GADGET-4 file (`src/`)                    | Milestone |
|----------------------------------------------|-------------------------------------------|-----------|
| `mesh/mesh.h`, `mesh/voronoi/voronoi.h`      | `mesh/mesh.h`, `mesh/voronoi/voronoi.h`   | M2        |
| `main/allvars.h` (cell struct, `grad_data`)  | `data/cell_data.h`                        | M2        |
| `hydro/finite_volume_solver.c`               | `hydro/finite_volume_solver.cc`           | M3        |
| `hydro/riemann.c`, `riemann_hllc.c`          | `hydro/riemann.cc`, `riemann_hllc.cc`     | M3        |
| `hydro/gradients.c`                          | `hydro/gradients.cc`                      | M3        |
| `hydro/update_primitive_variables.c`         | `hydro/update_primitive_variables.cc`     | M3        |
| `mesh/voronoi/voronoi_1d.c`                  | `mesh/voronoi/voronoi_1d.cc`              | M3        |
| `mesh/voronoi/voronoi_gradients_onedims.c`   | `mesh/voronoi/voronoi_gradients_onedims.cc` | M3      |
| `mesh/set_vertex_velocities.c`               | `mesh/set_vertex_velocities.cc`           | M3        |
| `mesh/voronoi/voronoi.c`                     | `mesh/voronoi/voronoi.cc`                 | M3/M4     |
| `mesh/voronoi/voronoi_exchange.c`            | `mesh/voronoi/voronoi_exchange.cc`        | M3/M4     |
| `mesh/voronoi/voronoi_2d.c`, `voronoi_3d.c`  | `mesh/voronoi/voronoi_2d.cc`, `voronoi_3d.cc` | M4    |
| `utils/mpz_extension.c`                      | `mesh/voronoi/mpz_extension.cc`           | M4        |
| `utils/predicates.c`                         | not ported (unused by AREPO, section 2)   | -         |
| `domain/peano.c`: `peano_hilbert_order_DP()` | in `mesh/voronoi/voronoi_dynamic_update.cc` | M4      |
| `time_integration/timestep_treebased.c`      | `mesh/timestep_treebased.cc` (section 9)  | M5        |
| `mesh/voronoi/voronoi_ghost_search.c`        | `mesh/voronoi/voronoi_ghost_search.cc`    | M4        |
| `mesh/voronoi/voronoi_dynamic_update.c`      | `mesh/voronoi/voronoi_dynamic_update.cc`  | M4        |
| `mesh/voronoi/voronoi_check.c`               | `mesh/voronoi/voronoi_check.cc`           | M4        |
| `mesh/voronoi/voronoi_gradients_lsf.c`       | `mesh/voronoi/voronoi_gradients_lsf.cc`   | M4/M5     |
| `time_integration/timestep.c` (hydro part)   | hooks in `time_integration/timestep.cc`   | M3/M5     |
| `time_integration/do_gravity_hydro.c`        | hooks in `time_integration/kicks.cc`      | M6        |
| `mesh/refinement.c`, `criterion_*.c`         | `mesh/refinement.cc`, `criterion_*.cc`    | M7        |
| `mesh/voronoi/voronoi_refinement.c`, `voronoi_derefinement.c` | same names, `.cc`        | M7        |
| `domain/domain_DC_update.c`                  | `mesh/voronoi/voronoi_dc_update.cc`, option `VORONOI_REPAIR_CONNECTIVITY` (sections 6.3, 31) | M13 |
| `mesh/voronoi/voronoi_1d_spherical.c`        | not ported (D2: later)                    | M11       |
| `hydro/scalars.c`                            | `hydro/scalars.cc` (advected fields, section 13.1) | M9 |
| (none; GADGET-4's `cooling_sfr` is used)     | cell hooks in `mesh/mesh.cc`, `main/run.cc`, `data/simparticles.h` | M9 |
| (none)                                       | `hydro/gas_access.h`, `hydro/gas_ngb_search.h` (section 13.1, solver-neutral) | M9 |
| `hydro/mhd.c`, `riemann_hlld.c`              | not ported (D2: later)                    | M11       |
| `mesh/voronoi/voronoi_utils.c`               | not ported (slicing utilities, unused by the solver) | - |
| gravity, domain, io, fof, subfind, ngbtree, mpi_utils, init | not ported: GADGET-4's own modules are used | - |

3.3 The solver class
--------------------

GADGET-4's SPH solver is `class sph : public ngbtree`, instantiated in `main/simulation.h` as
`sph NgbTree;`. The mesh solver follows the same pattern:

    class voronoi : public sph      // src/mesh/mesh.h
    {
      tessellation Mesh, DeRefMesh;   // AREPO globals become members
      connection *DC; ...
      void create_mesh(void);         // AREPO function names are kept
      void compute_interface_fluxes(tessellation *T);
      ...
    };

and `simulation.h` gets

    #ifdef VORONOI
      voronoi NgbTree;
    #else
      sph NgbTree;
    #endif

Under `VORONOI` the base class `sph` shrinks to the tree infrastructure and the tree-based timestep
walk; all SPH physics is compiled out (section 3.1). (After M2 the class is empty under `VORONOI`:
the SPH timestep walk in `time_integration/timestep_treebased.cc` is not compiled either; cells have
their own walk, `mesh/timestep_treebased.cc`, section 9.) Deriving from it keeps
`NgbTree.tree_based_timesteps()`, `treebuild`, `update_velocities` and every existing call site in
`run.cc`, `init.cc`, `fof` and `subfind` unchanged. **DECISION 2:** keep the instance name `NgbTree`
(smallest diff), or rename it for mesh builds?

3.4 Globals
-----------

| AREPO global                         | GADGET-4 equivalent                                             |
|--------------------------------------|-----------------------------------------------------------------|
| `P[i]`, `SphP[i]`                    | `Tp->P[i]`, `Tp->SphP[i]` (`Tp` is the `simparticles` pointer of the tree) |
| `P[i].Pos[]` (double)                | `Tp->intpos_to_pos(P[i].IntPos, pos)`; see section 5            |
| `P[i].Mass`, `P[i].Type`             | `P[i].getMass()/setMass()`, `P[i].getType()`                    |
| `NumGas`, `NumPart`, `All.TotNumGas` | `Tp->NumGas`, `Tp->NumPart`, `Tp->TotNumGas`                    |
| `Mesh`, `DeRefMesh`, `DC`, `Nvc`, ...| members of `voronoi`                                            |
| `All.*` parameters                   | `All.*` (new mesh parameters are added to `global_data_all_processes`) |
| `All.cf_atime`, `cf_hubble_a`, ...   | `All.cf_atime`, `All.cf_hubble_a`, ... (same names exist)       |
| `ThisTask`, `NTask`                  | `D->ThisTask`, `D->NTask` (the domain's communicator)           |
| `MPI_COMM_WORLD`                     | `D->Communicator`                                               |
| `TimeBinsHydro`, `TimeBinSynchronized` | `Tp->TimeBinsHydro`, `Tp->TimeBinSynchronized`                |
| `Ngb_Nodes`, `Ngb_Marker`, `DomainTask` | `get_nodep()`, a marker array in `voronoi`, `D->TaskOfLeaf`  |
| `boxSize_X/Y/Z`                      | `All.BoxSize` (with `LONG_X_BITS` etc. taken into account)      |
| `mymalloc_movable`, `myrealloc_movable`, `myfree` | `Mem.mymalloc_movable`, `Mem.myrealloc_movable`, `Mem.myfree` |
| `terminate()`, `mpi_printf()`        | `Terminate()`, `D->mpi_printf()`                                |
| `TIMER_START(CPU_MESH)` ...          | `TIMER_START(CPU_MESH)` with new entries in `logs/timer.h`      |
| `get_drift_factor()` ...             | `Driftfac.get_drift_factor()` ...                               |
| `drift_particle(i, t)`               | `Tp->drift_particle(&P[i], &SphP[i], t)`                        |
| `generic_comm_helpers2.h` kernels    | subclasses of `generic_comm<>` (`mpi_utils/generic_comm.h`)     |
| `sumup_large_ints`, `MPI_Sendrecv`   | `sumup_large_ints(..., Communicator)`, `myMPI_Sendrecv`         |

Porting convention: at the top of each ported function, `particle_data *P = Tp->P;` and
`sph_particle_data *SphP = Tp->SphP;` are declared so that the body stays line-comparable with AREPO.


4. Main loop
============

AREPO's `run()` and GADGET-4's `sim::run()` perform the same sequence, only split at a different
point of the cycle. GADGET-4's two SPH slots map onto AREPO's two flux half-steps:

| Step in `sim::run()` (`main/run.cc`)            | SPH today                         | With `VORONOI` (AREPO function names)                      |
|--------------------------------------------------|-----------------------------------|------------------------------------------------------------|
| `find_next_sync_point`, `mark_active_timebins`, `make_list_of_active_particles` | unchanged | unchanged (active cells are drifted here)           |
| domain decomposition branch                      | tree free, drift all, decompose, tree build | same, plus reset of the connectivity `DC` (section 6.3) |
| `NgbTree.compute_densities()`, `update_maxhsml()`| density loop                      | `create_mesh()`, `mesh_setup_exchange()`                   |
| `do_hydro_step_second_half()`                    | SPH forces, half kick             | `exchange_primitive_variables_and_gradients()`, `compute_interface_fluxes()` (weight 1/2), `update_primitive_variables()` |
| `do_gravity_step_second_half()`                  | gravity half kick                 | unchanged, plus momentum/energy update for cells (section 10) |
| `calculate_non_standard_physics_end_of_step()`   | cooling, star formation           | same hooks, acting on cell energy (section 13)             |
| statistics, snapshot, end-of-run test            | unchanged                         | unchanged                                                  |
| `find_timesteps_and_do_gravity_step_first_half()`| gravity time bins, half kick      | unchanged, plus momentum/energy update for cells           |
| `find_hydro_timesteps()`                         | tree-based + Courant              | tree-based + AREPO's `get_timestep_hydro` (section 9)      |
| `do_hydro_step_first_half()`                     | SPH forces, half kick             | `exchange_primitive_variables()`, `calculate_gradients()`, `set_vertex_velocities()`, `exchange_primitive_variables_and_gradients()`, `compute_interface_fluxes()` (weight 1/2), `do_derefinements_and_refinements()`, `free_mesh()` |
| `NgbTree.update_velocities()`                    | node velocity bounds              | same, using vertex velocities. AREPO calls it right after `set_vertex_velocities()`; here it stays at GADGET-4's place after the first half-step and is called once (nothing in between uses the tree) |

Differences in order that need care:

- **Hydro timestep before or after the gravity kick.** AREPO finds hydro timesteps first
  (`find_timesteps_without_gravity`), then gravity timesteps, then limits the hydro bin by the
  gravity bin (`update_timesteps_from_gravity`). GADGET-4 does gravity first and limits the hydro bin
  inside `assign_hydro_timesteps`. The result (hydro bin ≤ gravity bin) is the same. AREPO
  additionally forces a cell's gravity bin down to its hydro bin, so both are equal; GADGET-4 does
  not. Decision 3 (section 17): this limit is added for cells under `VORONOI` without
  `HIERARCHICAL_GRAVITY`. Correction of 2026-12-12: AREPO does it with `HIERARCHICAL_GRAVITY` as well
  (its cascade test `test_if_grav_timestep_is_too_large()` in `timestep.c` takes the smaller of the
  gravity and hydro steps of a cell); the port does not (section 16, item 28).
- **Start-up.** AREPO's setup block before the loop (mesh, primitive variables, gradients, vertex
  velocities) is covered by GADGET-4's `init()` plus the first pass through the loop, because
  GADGET-4 starts its loop at the "second half" position. `init.cc` needs a mesh branch
  (section 12).
- **`VORONOI_STATIC_MESH`.** The mesh is built once and kept; `free_mesh()` and the per-step
  `create_mesh()` are skipped, as in AREPO. (M3: it is built by `create_static_mesh()` with all cells
  declared active, as AREPO's `run()` does after a restart, and built again after every domain
  decomposition, as AREPO does.)
- **Where the mesh lives in memory (M3).** The mesh exists from `create_mesh()` at a synchronization
  point to the end of the first half-step. Its arrays are movable blocks of `Mem` and can only be freed
  if no fixed block was allocated after them. Two places of GADGET-4 rebuild the neighbour tree (whose
  node arrays are fixed blocks) in this interval, and are changed under `VORONOI`: the extra domain
  decomposition at step 0 (`do_hydro_step_first_half()`; the mesh is freed before and built again after
  it, section 20) and the snapshot output, which frees and rebuilds the tree and the time-bin lists to
  make room (`create_snapshot_if_desired()`; under `VORONOI` they are kept, as in AREPO, which frees
  nothing there).


5. Coordinates
==============

GADGET-4 stores positions as integers (`IntPos`), AREPO as doubles in `[0, BoxSize)`.

**Rule.** The mesh code works in AREPO's double coordinates. Conversion happens at exactly two
places:

1. When a cell enters the tessellation (`voronoi_get_local_particles`,
   `voronoi_get_connected_particles`, ghost search): `x = intpos_to_pos(IntPos)`, plus the image
   shift (section 6.2). From there on, `point.x/y/z`, AREPO's mapping to `[1,2)`
   (`set_integers_for_point`, `USEDBITS 52`) and the exact GMP predicates are unchanged.
2. When positions are updated (drift, refinement, derefinement): displacements are converted with
   `pos_to_signedintpos` and added to `IntPos`.

With `RANDOMIZE_DOMAINCENTER` (allowed since decision 36), `IntPos` holds the positions shifted by the random vector of the
last domain decomposition, and `intpos_to_pos()` removes the shift, so that the mesh code sees the same coordinates at
every step. Differences of integer positions are unaffected. The two tree walks of the mesh that compare node boxes with
double positions (the ghost search and the tree-based timesteps) convert the node centres without the shift as well.

Consequences:

- `voronoi_3d.cc`, `voronoi_2d.cc` and `predicates.cc` are ported without algorithmic change.
- A 64-bit `IntPos` has more resolution than a double, so the conversion rounds. It is
  deterministic, and every task derives a cell's coordinates from the same `IntPos`, so all tasks
  see identical point coordinates. This is required for a consistent mesh across task boundaries.
- `SphP.Center` (centre of mass) stays a double triple as in AREPO.
- GMP is added to the build: `GMP_INCL`/`GMP_LIBS` in `Makefile` and `buildsystem/Makefile.path.*`,
  linked only when `VORONOI` is set and the run is not 1D. Done in M2: the `Makefile` adds `-lgmp`;
  `GMP_INCL`/`GMP_LIBS` for a non-standard location can be set in the path file of the system
  (so far only `Makefile.path.ubuntu` names them).


6. Communication
================

The mesh code does **not** use GADGET-4's shared-memory tree fetch (`tree_fetch_foreign_nodes`).
All mesh communication is explicit MPI between the compute ranks on the domain's communicator.
Listener ranks of multi-node runs are not part of that communicator and are not involved.

6.1 Halo exchange
-----------------

`mesh_setup_exchange`, `exchange_primitive_variables[_and_gradients]`, `apply_flux_list`,
`apply_area_list` and the refinement/derefinement lists are ported as they are: build send lists
per task, `MPI_Alltoall` the counts, then pairwise `MPI_Sendrecv`. GADGET-4's `myMPI_Alltoall` and
`myMPI_Sendrecv` replace the raw calls.

6.2 Ghost search
----------------

AREPO's `voronoi_ghost_search` is an export/import tree walk on the neighbour tree
(`generic_comm_helpers2.h`): for every Delaunay tetrahedron that is not yet known to be final, it looks for
the closest point inside the circumsphere that is not part of the mesh. Points found on other tasks are
collected in `DP_Buffer` and returned by a separate pairwise exchange
(`voronoi_pick_up_additional_DP_points`).

As implemented in M4 (`mesh/voronoi/voronoi_ghost_search.cc`):

- **The search is AREPO's** (`ngb_treefind_ghost_search`, the variant without `EXTENDED_GHOST_SEARCH`),
  including the bookkeeping that prevents inserting the same image twice (`ListExports`, `image_bits`).
- **Tree geometry.** The walk goes through GADGET-4's neighbour tree. The bounding box of a node is
  computed from the integer node centre and `center_offset_min/max`, and tested as AREPO tests its
  `range_min/range_max`. Top-level leaves of other tasks appear as pseudo particles or, if the task shares
  the memory of this one, as links into its memory; in both cases the search is exported. A top-level leaf
  without particles holds a pseudo particle also on its own task, so that an imported search may meet one
  (AREPO stops in this case; here nothing is done).
- **Periodic images.** AREPO's search (without `EXTENDED_GHOST_SEARCH`) already takes, for every candidate,
  the periodic image nearest to the reference point of the tetrahedron and sets `image_flags` from it. This
  code is kept; only the position comes from `intpos_to_pos(IntPos)`. The deviation announced in M1
  (images from nearest-image arithmetic) therefore does not exist.
- **Communication.** The plan was a `generic_comm` subclass. That is not possible: `generic_comm` holds
  fixed memory blocks while it works, but the search must enlarge the movable blocks of the mesh (`DP`,
  `ListExports`, `DP_Buffer`) that were allocated before, and `Mem` cannot grow a movable block in front
  of a fixed one. `voronoi_ghost_search()` does the same steps with movable blocks of its own: local
  search with a list of the nodes to be opened on other tasks, exchange of the requests, search on the
  other tasks, return of the result flags, collection of the points. Imported requests are processed in
  the order of the tasks they come from, so that `DP_Buffer` is ordered by task.
- **Reflective boundaries** are not ported (section 11), so the ghost search needs only periodic
  images.
- **Limit.** Taking the nearest image means that a cell cannot be the neighbour of two images of the same
  cell: the box must be a few cells wide in every dimension. AREPO's default search has the same limit
  (its `EXTENDED_GHOST_SEARCH` removes it and is not ported).

**Start-up.** The first search radius of a cell (`SphP.MaxDelaunayRadius`) is the radius expected to hold
`DesNumNgb` cells, from a tree of the cells (`sim::setup_smoothinglengths()` under `VORONOI`). AREPO then
makes the neighbour number exact with a density loop; this is left out, because the radius only determines
how many search iterations the first mesh needs.

6.3 Connectivity across domain decompositions
---------------------------------------------

AREPO's connection list `DC` stores, for each cell, its neighbours as `(task, index, ID)`. After a
domain decomposition these references are stale, and AREPO repairs them
(`domain_exchange_and_update_DC`). GADGET-4's domain decomposition also re-sorts particles locally,
and has no hook for this.

**DECISION 4 (proposed deviation).** At every domain decomposition the connectivity is dropped
(`Nvc = 0`, all `first_connection = −1`). The next `create_mesh()` then starts from the active cells
alone and finds all neighbours by ghost search. This is exactly AREPO's own path at start-up
(`voronoi_init_connectivity`, then `voronoi_get_local_particles`), and
`voronoi_get_connected_particles` already copes with cells that have no stored connections.

- The resulting mesh is identical; a Delaunay tessellation is unique.
- Cost: more ghost-search iterations on steps with a domain decomposition. These are the steps
  where most cells are active anyway.
- Between domain decompositions, particle indices are stable in GADGET-4, so the list stays valid.
- If M12 shows this to be expensive, `domain_DC_update.c` is ported then. M12 measured it (section 29.4): about as expensive
  as AREPO's repair, up to about 7 per cent of the run more in a cosmological box. **Deferred** by the user on 2026-12-03:
  the port of `domain_DC_update.c` is kept for later (section 29.9).

As implemented in M4 (`mesh/voronoi/voronoi_dynamic_update.cc`):

- `voronoi_free_connectivity()` (new) drops the list before every domain decomposition (it is stored
  behind the neighbour tree, which is freed there); `create_mesh()` sets it up again if there is none.
- **Image flags are not taken from the list.** AREPO stores, for each neighbour, which periodic image it
  was, and uses this for the next mesh. It can do so because it wraps positions into the box only at a
  domain decomposition, where it corrects the stored flags. GADGET-4's integer coordinates wrap whenever a
  point leaves the box, so a stored flag is wrong as soon as the cell or its neighbour has crossed a box
  face (found with the boosted runs of the Galilean test, section 21). `voronoi_get_connected_particles()`
  therefore determines the image anew from the present positions, with the rule of the ghost search
  (nearest image to the cell that owns the list entry). For a neighbour on another task, the request
  carries the position of the cell, and the other task determines the image and removes duplicates.
- **Restart files store the list** (`io/restart.cc`), as AREPO's do. Without it, the first mesh after a
  restart is built from scratch and its points are inserted in another order; the results then agree with
  an uninterrupted run to round-off only (measured: 4e-12 in `sedov_3d`). With it they are bitwise
  identical.
- AREPO sorts the Delaunay points along a Peano-Hilbert curve after it has collected them from the list
  (`peano_hilbert_order_DP()`); this is ported with GADGET-4's keys.

As implemented in M13 (option `VORONOI_REPAIR_CONNECTIVITY`, decisions 43 and 44, section 31): every STANDARD domain
decomposition of the simulation particles repairs the list as AREPO's `domain_DC_update.c` does, instead of dropping it
(`mesh/voronoi/voronoi_dc_update.cc`, hooks in `domain/domain.cc`). Without the option everything above holds unchanged. The
list is still dropped at FoF/SUBFIND outputs and for the group finding on the light-cone, after the neighbour tree has been
freed, and is built anew there by the next `create_mesh()`.


7. Cell state
=============

**Rule.** With `VORONOI`, `struct sph_particle_data` is replaced by a cell structure with AREPO's
fields. `data/sph_particle_data.h` becomes

    #ifdef VORONOI
    #include "../data/cell_data.h"
    #else
    ... today's content ...
    #endif

The type name stays `sph_particle_data`, so domain exchange, restart files, memory allocation,
sorting and `debug_md5`, which treat `SphP` as opaque bytes, need no change.

**Naming (user requirement: keep quantity names consistent with SPH).** A quantity that exists in
both methods has the same name, the same units and the same accessor in both builds, so that a
baryon model written against these names runs with either method (section 13.1). AREPO and
GADGET-4 share an ancestor, so this costs nothing: `Density`, `Pressure`, `Csnd`, `Sfr`,
`Metallicity`, `MassMetallicity`, `Ne`, `CoolHeat`, `P[i].Mass`, `P[i].Vel` already have the same
names in both codes. There are two real differences. The thermal variable: SPH evolves `Entropy`,
the mesh evolves `Energy` and keeps `Utherm`. And `Hsml`: the name exists in both codes, but for a
cell it is the ghost-search radius, not a size of the gas element (see below). Physics code must
use the accessors, never these fields.
AREPO's names are used only for quantities SPH does not have.

`cell_data.h` contains (names as in AREPO's `main/allvars.h`):

- conserved: `Energy`, `Momentum[3]`, `Volume`, `OldMass`; mass stays in `P[i].Mass`
- primitive: `Density`, `Pressure`, `Utherm`; fluid velocity stays in `P[i].Vel`
- mesh: `Center[3]`, `VelVertex[3]`, `MaxDelaunayRadius`, `Hsml` (ghost search radius),
  `SurfaceArea`, `ActiveArea`, `MaxFaceAngle`, `first_connection`, `last_connection`
- gradients: `struct grad_data Grad`
- time-stepping: `CurrentMaxTiStep`, `Csnd`, `TimeLastPrimUpdate`
- refinement: `MinimumEdgeDistance`, `SepVector[3]`, `MinNgbVolume`
- physics: `Ne`, `Sfr`, `Metallicity`, `MassMetallicity`, `CoolHeat` (as today)
- `FullGravAccel[3]` under `HIERARCHICAL_GRAVITY` (as today)
- added in later milestones: `PScalars`, `PConservedScalars` (`PASSIVE_SCALARS`, M9); `HighResMass`, `HighResDensity`,
  `AllowRefinement` (`REFINEMENT_HIGH_RES_GAS`, M11); `ShellHalfWidth` (`ONEDIMS_SPHERICAL`, M11, new in the port);
  `B[3]`, `BConserved[3]`, `DivB`, `CurlB[3]` and the gradient `dB` (`MHD`, M11b)

It also provides the small set of accessors that generic GADGET-4 code calls on `SphP`
(`get_sound_speed()`, `get_Hsml()`, `get_pressure()`, `set_thermodynamic_variables()`), with
cell semantics.

`sph_particle_data_hydrocore`, the part GADGET-4 ships to other tasks for tree walks, holds for
cells: `Hsml` (the ghost-search radius, see below), `VelPred[3]` (a copy of the fluid velocity) and
`Csnd`. These are what the tree-based timestep walk needs (section 9).

**The meaning of `Hsml` for cells (decided by the user on 2026-11-10).** `SphP.Hsml` keeps AREPO's
meaning: it is the search radius of the ghost search, which is enlarged until the mesh is complete
and is usually larger than the cell. It is not the cell radius. The cell radius `(3V/4π)^{1/3}`
(2D: `(V/π)^{1/2}`) is computed from `Volume` by an accessor (AREPO's `get_cell_radius`). The
tree-based timestep (section 9), the gravitational softening (section 10) and the interface for
baryon models (section 13.1, the "size" of a gas element) use this accessor and never read `Hsml`.
An earlier version of this section said that `Hsml` is set to the cell radius.

Details of the M2 implementation (`data/cell_data.h`):

- `CurrentMaxTiStep` and `Csnd` always exist. In AREPO they exist only with `TREE_BASED_TIMESTEPS`;
  GADGET-4's tree build reads `Csnd` in every configuration.
- Fields of AREPO options that are not ported are left out (`MHD`, `PASSIVE_SCALARS`,
  `REFINEMENT_HIGH_RES_GAS`, `ADDBACKGROUNDGRID`), as are the struct variants of
  `OPTIMIZE_MEMORY_USAGE`, `DOUBLE_STENCIL` and `TETRA_INDEX_IN_FACE` in `mesh/mesh.h` and
  `mesh/voronoi/voronoi.h`. They are added together with the option.
- `get_utherm_from_entropy()` returns `Utherm` for cells; `set_entropy_from_utherm()` has no cell
  version yet (it must also change the conserved `Energy`; M9). Snapshot I/O reads and writes
  `InternalEnergy` from and to `Utherm`.

Files outside `src/mesh` and `src/hydro` that touch SPH-specific fields and need an `#ifdef VORONOI`
branch:

| File                                   | What changes                                                        |
|----------------------------------------|---------------------------------------------------------------------|
| `data/sph_particle_data.h`             | include switch (above)                                              |
| `data/simparticles.h`                  | `get_utherm_from_entropy`, `set_entropy_from_utherm`, `get_Csnd`, `get_DtHsml` get cell versions |
| `time_integration/predict.cc`          | drift with `VelVertex`, no SPH prediction (section 8)               |
| `time_integration/kicks.cc`            | hydro half-steps call the mesh solver; gravity kicks update cells   |
| `time_integration/timestep.cc`         | `get_timestep_hydro` for cells                                      |
| `time_integration/timestep_treebased.cc` | minimum distance from cell radius (section 9)                     |
| `ngbtree/ngbtree_build.cc`             | node velocity bounds from `VelVertex`                               |
| `main/run.cc`, `main/init.cc`, `main/simulation.h`, `main/begrun.cc` | loop hooks, start-up, solver instance, parameters |
| `sph/sph.h`                            | SPH-only members compiled out                                       |
| `io/snap_io.cc`                        | cell fields in and out (section 12)                                 |
| `cooling_sfr/*.cc`                     | act on `Utherm`/`Energy` instead of entropy (section 13)            |
| `logs/logs.cc`                         | energy statistics from `Utherm`                                     |
| `fof/fof.cc`, `subfind/subfind*.cc`    | gas properties from cell fields (section 13)                        |
| `gravtree/gravtree_build.cc`           | adaptive softening from cell radius                                 |
| `data/lcparticles.h`, `lightcone/*`    | gas on light-cones (section 13)                                     |
| `data/allvars.h`, `data/allvars.cc`    | new parameters                                                      |
| `data/constants.h`, `data/dtypes.h`    | `NUMDIMS` for mesh builds, `MySingle` type                          |
| `Makefile`, `Template-Config.sh`, `defines_extra`, `documentation/04*`, `05*` | build and documentation checks      |


8. Drift and the neighbour tree
===============================

- `simparticles::drift_particle` for type 0 under `VORONOI`: `IntPos += VelVertex · dt_drift`; no
  velocity, entropy or smoothing-length prediction. The fluid velocity `P.Vel` changes only at sync
  points through the conserved variables, as in AREPO.
- `ngbtree` node bounds: `vmin/vmax` are built from `VelVertex` instead of `P.Vel`
  (`ngbtree_build.cc`, `update_velocities`), so node drift stays conservative. `MaxHsml` holds the
  ghost-search radius bound; `MaxDtHsml` is zero.
  **Correction (M2):** replacing the bounds is not enough. AREPO's tree nodes carry two sets of
  velocity bounds: `vertex_vmin/vertex_vmax` from `VelVertex`, used to drift the node extent, and
  `vmin/vmax` from the fluid velocity, used by the tree-based timestep (`ngbtree/ngbtree.c`,
  `timestep_treebased.c`). GADGET-4's `ngbnode` has one set, which serves both purposes in SPH
  because particles move with the fluid velocity. Under `VORONOI` the node needs both sets when
  `TREE_BASED_TIMESTEPS` is on. To be done with the ghost search (M4) and the timestep walk (M5);
  the M2 code does not touch the bounds.
  **Done in M4/M5** (`ngbtree/ngbtree.h`, `ngbtree/ngbtree_build.cc`, all behind `#ifdef VORONOI`): the
  existing members `vmin/vmax` hold the bounds of the vertex velocities, with which GADGET-4's
  `drift_node()` moves the node extent unchanged; new members `fluid_vmin/fluid_vmax` hold the bounds of
  the fluid velocities. Both, and `MaxCsnd`, are set when the tree is built, exchanged for the top-level
  leaves and updated by `update_velocities()`. Updating `MaxCsnd` is new: AREPO (and GADGET-4's SPH) set
  it only when the tree is built, which is not enough for the timestep walk (section 9).
- Light-cone crossing tests use the drift velocity, hence `VelVertex` for cells. Done in M10
  (section 26.3).


9. Timesteps
============

- `simparticles::get_timestep_hydro` gets a cell branch that is AREPO's `get_timestep_hydro`:
  `dt = CourantFac · R_cell / c_s` (with `|v|` added to `c_s` for a static mesh), limited by
  `CurrentMaxTiStep`, then the comoving and `MaxSizeTimestep` limits GADGET-4 already applies.
- **Tree-based criterion.** GADGET-4's `sph::tree_based_timesteps` and AREPO's
  `tree_based_timesteps` are the same idea: a tree walk that limits `CurrentMaxTiStep` by
  `distance / v_signal` to every other cell. The plan of M1 was to run GADGET-4's walk on cells (decision
  5 kept `TREE_BASED_TIMESTEPS` an option). **Changed in M5:** AREPO's file is ported instead
  (`mesh/timestep_treebased.cc`). GADGET-4's walk differs in the minimum distance (two smoothing lengths
  instead of one cell radius), in the cosmological factors and in the node-opening test, and it is tied to
  the SPH particle data and to the fetching of tree nodes through shared memory, which the mesh code does
  not use. With AREPO's criterion the cells get AREPO's timesteps, which is what makes the comparisons of
  section 21 agree to round-off. The communication uses GADGET-4's `generic_comm`.
  Two things differ from AREPO, both found with `sedov_3d` (section 21, deviation 13):
  - *The node-opening test is strictly conservative.* AREPO tests the three dimensions separately
    (`flag >= 3`), each with the velocity bound of that dimension only. A cell that approaches the target
    diagonally can have a larger signal speed than any of the three one-dimensional bounds allows for, and
    its node is then discarded although the cell would have set the timestep. Whether this happens depends
    on how the cells are grouped into nodes, hence on the domain decomposition and the number of MPI ranks.
    Here a node is discarded only if `d_box + R_cell >= dt_max (c + MaxCsnd + |dv|_max)`, where `d_box` is
    the distance of the target from the node's bounding box and `|dv|_max` the largest velocity difference
    to a cell of the node; then no cell of the node can lower the timestep. The result is the exact
    minimum over all cells (verified against a direct summation).
  - *The node bounds are current.* `update_velocities()` is called before the walk, so that the bounds
    include the cells that the hydro step has just updated. AREPO walks with the bounds of the last tree
    construction (in `sedov_3d`, which has no gravity, it happens to rebuild the tree at every step).
- `FORCE_EQUAL_TIMESTEPS` exists in GADGET-4 with the same meaning (`find_global_timesteps`).
- Face timestep: `face_timestep()` is ported unchanged; it only needs the two cells' time bins and
  `All.Ti_Current`.


10. Gravity coupling
====================

GADGET-4's gravity solver is used as it is; cells are ordinary particles of type 0 with mass
`P.Mass` at position `IntPos`.

- **Kicks.** In `kicks.cc`, every place that does `P.Vel += GravAccel · dt` (and the `GravPM`
  equivalents) calls a small `kick_particle()` under `VORONOI` that reproduces AREPO's: subtract the
  kinetic energy from `Energy`, kick `Vel`, add `Mass · dv` to `Momentum`, add the new kinetic
  energy. The SPH `VelPred` bookkeeping in those places is compiled out.
- **Softening.** `ADAPTIVE_HYDRO_SOFTENING` takes the cell radius `(3V/4π)^{1/3}` (2D:
  `(V/π)^{1/2}`) times `GasSoftFactor`, in place of the SPH smoothing length.
- **`HIERARCHICAL_GRAVITY`, FMM, `PMGRID`.** No change is expected: they only need mass, position
  and the kick hook. They are tested in M6, not assumed.
- **`CELL_CENTER_GRAVITY`** (AREPO: use the geometric centre for gravity) is not ported at first.
- **Open gravity in a periodic mesh box** (AREPO's `GRAVITY_NOT_PERIODIC`). GADGET-4 has no such
  mode: with `PERIODIC` its gravity is periodic, and its non-periodic mode relies on all particles
  lying within half the integer range so that nearest-image differences are true differences. A
  gas-filled periodic box violates that. The route first proposed here (give the mesh box half the
  integer range) was replaced in M9 by AREPO's own approach, which is far less invasive (section 25.6):
  positions stay periodic for storage, mesh and domain, and only the gravity code takes true
  differences of the stored positions (AREPO: `GRAVITY_NEAREST_X(x) = x`). This works because
  GADGET-4's tree is tied to the box: its root covers exactly the box and is always opened, so no
  node straddles a face of the box.


11. Boundaries, dimensions, vacuum
==================================

- **Periodic.** Default. Storage wraps through integer overflow; the mesh gets explicit images
  (section 6.2).
- **Reflective / inflow-outflow** (AREPO's `REFLECTIVE_X/Y/Z = 1 / 2`). **Not ported** (user decision,
  2026-11-10: GADGET-4 has no such boundaries, so the mesh does not add them). Mesh runs are always
  periodic. Consequence: five of AREPO's examples cannot be repeated with GADGET-4:
  `shocktube_1d`, `interacting_blastwaves_1d`, `mhd_shocktube_1d`, `noh_2d`, `noh_3d`. These are all
  of AREPO's shock tests and its only 3D test of pure hydrodynamics. Two periodic tests replace
  them (confirmed by the user; `TODO_proposed.md`, M3 and M5).
- **`TWODIMS`, `ONEDIMS`.** GADGET-4 defines `NUMDIMS` from these for the SPH kernels only. Under
  `VORONOI` they select `voronoi_2d.cc` / `voronoi_1d.cc`. Particles keep `z = 0` (and `y = 0`);
  the domain decomposition and tree work on such sets unchanged (confirmed in M1 with an SPH `ONEDIMS`
  run of AREPO's `wave_1d` initial conditions on one rank). Self-gravity in 2D and in the plain 1D
  mesh is not refused but untested and not compared with AREPO (decision 37): GADGET-4's gravity is
  three-dimensional, whereas AREPO uses a 2D PM solver in 2D; the spherical 1D mesh has its monopole
  gravity (section 27.1). `ONEDIMS` runs require a single MPI rank, as in AREPO.
- **Stretched boxes.** AREPO's `LONG_X/Y/Z` accept any factor; GADGET-4's `LONG_X_BITS` only powers
  of two. No AREPO example uses them. With `VORONOI`, stretched boxes are refused (`data/constants.h`) and are on the list of
  later work (decision 38); AREPO's `LONG_*` are not provided.
- **Vacuum.** Isolated systems need background cells. Initial conditions must provide them; an
  `ADDBACKGROUNDGRID` port is in the "later" list.


12. Start-up, I/O, restart
==========================

- **Start-up** (`init.cc` under `VORONOI`, following AREPO's `init/init.c`): read `InternalEnergy`
  into `Utherm`; initial search radius from the tree as today's `setup_smoothinglengths` does, but
  without the SPH density loop (`MaxDelaunayRadius = Hsml` guess); `create_mesh()`;
  `READ_MASS_AS_DENSITY_IN_INPUT` (`Mass *= Volume`); `MinimumDensityOnStartUp`; conserved
  variables from primitive ones (`Energy = m·a²·u + ½·m·v²`); `update_primitive_variables()`;
  `free_mesh()`.
- **Snapshots** (`snap_io.cc`). Existing fields keep their names. `InternalEnergy` maps to
  `Utherm`, `Density` to the cell density. `SmoothingLength`, `Entropy` and other SPH-only fields
  are not written. New fields with AREPO's dataset names and option names: `CenterOfMass`
  (`OUTPUT_CENTER_OF_MASS`), `Volume` (`OUTPUT_VOLUME`), `PressureGradient`, `DensityGradient`,
  `VelocityGradient`, `VertexVelocity`, `SurfaceArea`, `MaxFaceAngle`, `Pressure`, `SoundSpeed`,
  `TimebinHydro`, ... AREPO's checkers read `Coordinates`, `Velocities`, `Masses`, `Density`,
  `InternalEnergy`, `CenterOfMass`, `PressureGradient`, `Acceleration` and the header fields
  `NumPart_Total`, `BoxSize`, `Time`; all of these will be present.
- **Reading AREPO-style ICs.** AREPO's `create.py` scripts write HDF5 ICs with the classic header.
  GADGET-4's reader accepts HDF5 ICs with `NumPart_ThisFile`, `NumPart_Total`, `MassTable`, `Time`,
  `BoxSize`. Confirmed in M1 for `wave_1d` (GADGET-4 read AREPO's `IC.hdf5` unchanged); the other
  examples are verified as they come up, and any gap is closed in the translator, not in the
  checkers.
- **Restart.** `SphP` is dumped as bytes, so cell state is saved automatically. The mesh itself is
  not saved; after a restart it is rebuilt. The connectivity list is saved (since M5; section 6.3).
  The static-mesh case rebuilds the mesh once after restart, as AREPO does. AREPO does the same:
  its restart files hold the connectivity list but no tessellation (`io/restart.c`), and `run.c`
  calls `create_mesh()` after a restart.
  **Correction (M10):** `MinEgySpec` (GADGET-4's parameter, changeable on restart) of zero means, as in
  AREPO, that the minimum specific energy is derived from `MinGasTemp` (`voronoi::mesh_prepare()`).
  At a restart, GADGET-4 replaced the derived value with the zero of the parameter file after the
  restart files were read, so the resumed run had no floor (AREPO derives it in `begrun1()`, before
  its restart files are read, from where the derived value is copied). It is now derived again after
  the parameters are updated (`restart::load()`, `voronoi::set_minimum_specific_energy()`). Found in
  M10 with a restart of `cosmo_box_adiabatic_3d`, whose gas cools adiabatically below `MinGasTemp`;
  the earlier restart tests had no gas at the floor.
- **Tracking cells over time.** Not saving the mesh loses nothing for tracking. The mesh is derived
  data: it is fully determined by the positions of the mesh-generating points and is rebuilt at
  every sync point anyway. A cell's identity is the `ParticleID` of its generating point, which is
  in every snapshot and restart file. What does limit tracking is the method itself:
  - A cell is not a fixed parcel of gas. Mass flows through its faces, so following an ID follows
    the generating point, which follows the gas only approximately.
  - Refinement creates cells with new IDs and derefinement removes cells.
  Following the gas itself needs passive scalars (AREPO's `PASSIVE_SCALARS`, planned here as part of
  section 13.1) or tracer particles (not in AREPO's public version; a possible later addition).
- **IDs for new cells** come from `All.MaxID`, as GADGET-4's star formation does, and respect the
  configured ID width.


13. Other modules
=================

- **Cooling and star formation.** The user adds baryon models later and wants them to work the same
  way with SPH and with the mesh (2026-11-10). The tests of this port use adiabatic gas only. What
  this port provides is the interface of section 13.1. GADGET-4's existing `cooling_sfr` is the
  first client: it calls `get_utherm_from_entropy`, `set_entropy_from_utherm` and sets `DtEntropy`;
  through the interface these become: read `Utherm`; write `Utherm` and adjust `Energy` by
  `m·a²·Δu`, as AREPO's `cooling.c` does. Star formation converts or spawns star particles with
  GADGET-4's existing code; a cell that is converted is removed from the gas list, and its volume
  is taken over by neighbours at the next mesh build (AREPO's default without `SFR_KEEP_CELLS`).
  Done in M9 (section 25).
- **FoF / SUBFIND.** (Corrected in M10.) They read few gas data: the star formation rate, the
  specific internal energy (through `get_utherm_from_entropy()`, which returns `Utherm` for cells) and,
  as the start radius of FoF's search for the nearest dark-matter particle, `Hsml`, for which cells
  take the cell radius (section 7), as in AREPO. Their densities are their own dark-matter kernel
  estimates; they use neither the gas density nor the neighbour tree. The work for cells is the memory
  and the particle order at the output: FoF and SUBFIND move particles between tasks and reallocate
  them, so the mesh, its connectivity and the neighbour tree are freed before and built again after
  them (section 26). Done in M10.
- **Light-cones, merger trees.** (Corrected in M10.) Light-cones: see section 8 and section 26.
  Merger trees rely on stable IDs. GADGET-4's star formation converts particles without creating new
  IDs; refinement is the only process that creates IDs (from `All.MaxID`), and derefinement removes
  cells; a new cell inherits the merger-tree fields of its parent (decision 25). Done in M10.
- **`GENERATE_GAS_IN_ICS`.** Creates type-0 particles offset from the dark matter, as in SPH; the mesh is built from them at
  start-up. Under `VORONOI` the global numbers of gas cells and particles are counted anew after the generation, because
  upstream GADGET-4 counts the generated gas twice (sections 24.1 and 30.2).


14. Options and parameters
==========================

**Naming rule (D5).** Mesh-only options and parameters keep AREPO's names. Concepts GADGET-4
already has keep GADGET-4's name.

New compile-time options (all only meaningful with `VORONOI`):

| Option | From AREPO | Milestone |
|--------|-----------|-----------|
| `VORONOI` | new master switch | M2 |
| `RIEMANN_HLLC` | yes | M3 |
| `VORONOI_STATIC_MESH` | yes | M3 |
| `REGULARIZE_MESH_CM_DRIFT`, `REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED`, `REGULARIZE_MESH_FACE_ANGLE` | yes | M3/M5 |
| `TREE_BASED_TIMESTEPS` | yes (DECISION 5) | M5 |
| `READ_MASS_AS_DENSITY_IN_INPUT` | yes | M3 |
| `REFINEMENT_SPLIT_CELLS`, `REFINEMENT_MERGE_CELLS`, `REFINEMENT_VOLUME_LIMIT`, `JEANS_REFINEMENT=<n>` | yes | M7 |
| `PASSIVE_SCALARS=<n>` | yes | M9 |
| `OUTPUT_CENTER_OF_MASS`, `OUTPUT_VOLUME`, `OUTPUT_PRESSURE_GRADIENT`, `OUTPUT_DENSITY_GRADIENT`, `OUTPUT_VERTEX_VELOCITY`, `OUTPUT_SURFACE_AREA`, `OUTPUT_MESH_FACE_ANGLE`, `OUTPUT_CSND` | yes | as needed |
| `GRAVITY_NOT_PERIODIC` | yes (decision 21) | M9 |
| `ONEDIMS_SPHERICAL`, `OPTIMIZE_MEMORY_USAGE`, `REFINEMENT_HIGH_RES_GAS` | yes | M11 |
| `MHD`, `MHD_POWELL`, `MHD_POWELL_LIMIT_TIMESTEP`, `MHD_SEEDFIELD`, `RIEMANN_HLLD`, `OUTPUT_BFIELD_GRADIENT` | yes | M11b |
| `DOUBLE_STENCIL`, `EXTENDED_GHOST_SEARCH`, `TETRA_INDEX_IN_FACE`, `OPTIMIZE_MESH_MEMORY_FOR_REFINEMENT` | yes | not ported (not needed by any test) |

Options that exist in both codes and keep GADGET-4's implementation: `TWODIMS`, `ONEDIMS`, `GAMMA`,
`SELFGRAVITY`, `HIERARCHICAL_GRAVITY`, `FORCE_EQUAL_TIMESTEPS`,
`ADAPTIVE_HYDRO_SOFTENING`, `EVALPOTENTIAL`, `PMGRID`, `COOLING`, `OUTPUT_PRESSURE`,
`OUTPUT_DIVVEL`, `OUTPUT_CURLVEL`, `OUTPUT_VELOCITY_GRADIENT`, `GENERATE_GAS_IN_ICS`, `RANDOMIZE_DOMAINCENTER` (decision 36),
`PLACEHIGHRESREGION`. `ISOTHERM_EQS` and the stretched boxes are refused with cells (later work, decision 38).

AREPO → GADGET-4 name mapping used by the translator:

| AREPO | GADGET-4 |
|-------|----------|
| (mesh always on) | `VORONOI` |
| (periodic unless reflective) | `PERIODIC` (always set for mesh runs) |
| `NSOFTTYPES`, `NSOFTTYPES_HYDRO` | `NSOFTCLASSES`, `NSOFTCLASSES_HYDRO` |
| `USE_SFR` | `STARFORMATION` |
| `LONGIDS` | `IDS_64BIT` |
| `OUTPUTPOTENTIAL`, `OUTPUTACCELERATION`, `OUTPUTTIMESTEP` | `OUTPUT_POTENTIAL`, `OUTPUT_ACCELERATION`, `OUTPUT_TIMESTEP` |
| `HAVE_HDF5`, `INPUT_IN_DOUBLEPRECISION`, `DEBUG`, `NGB_TREE_DOUBLEPRECISION` | (dropped; GADGET-4 needs none) |
| `PROCESS_TIMES_OF_OUTPUTLIST` | (dropped; outputs are checked to land on the same times) |
| `Softening{ComovingType,MaxPhysType,TypeOfPartType}N` | `Softening{ComovingClass,MaxPhysClass,ClassOfPartType}N` |
| `CoolingOn`, `StarformationOn`, `PeriodicBoundariesOn` | compile-time `COOLING`, `STARFORMATION`, `PERIODIC` |
| `NumFilesWrittenInParallel` | `MaxFilesWithConcurrentIO` |
| `TypeOfTimestepCriterion`, `MultipleDomains`, `ResubmitOn`, `ResubmitCommand` | (dropped) |
| `MULTIPLE_NODE_SOFTENING`, `ENLARGEREGION` | (dropped; GADGET-4 has no such options) |
| `OUTPUT_COORDINATES_IN_DOUBLEPRECISION` | `OUTPUT_IN_DOUBLEPRECISION` |
| `GRIDBOOST` (default 2) with `PLACEHIGHRESREGION` | `HRPMGRID` = `GRIDBOOST` x `PMGRID` (the same number of cells; the regions covered, hence the cell sizes, differ) |
| `ALLOW_DIRECT_SUMMATION` without `DIRECT_SUMMATION_THRESHOLD` | the same, plus `DIRECT_SUMMATION_THRESHOLD=3000`, AREPO's default (GADGET-4's is 500) |
| `ICFormat` 1 or 2 | the same, plus `GADGET2_HEADER` (the files have GADGET-2's 256-byte header) |
| `PLACEHIGHRESREGION` | the same, plus `RANDOMIZE_DOMAINCENTER`, which GADGET-4 requires for it (decision 36) |
| `HIERARCHICAL_GRAVITY` with `PMGRID` | the same, plus `TREEPM_NOTIMESPLIT`, which GADGET-4 requires for it |
| (no parameter) | `ActivePartFracForPMinsteadOfEwald` 0.1 where GADGET-4 registers it |

New run-time parameters, AREPO names: `CellShapingSpeed`, `CellShapingFactor`,
`CellMaxAngleFactor`, `MinimumDensityOnStartUp`, `LimitUBelowThisDensity`,
`LimitUBelowCertainDensityToThisValue`, `MinGasTemp`, `ReferenceGasPartMass`, `TargetGasMassFactor`,
`RefinementCriterion`, `DerefinementCriterion`, `MaxVolume`, `MinVolume`, `MaxVolumeDiff`. Each is
registered only when its option is set and is documented in `documentation/05_parameterfile.md` in
the same commit (the build enforces this).

Registered in M2 (`data/allvars.cc`), with the conditions of AREPO's `io/parameters.c`:

| Parameter | Exists when | Changeable on restart |
|-----------|-------------|-----------------------|
| `MinGasTemp` | `VORONOI` | no |
| `MinimumDensityOnStartUp`, `LimitUBelowThisDensity`, `LimitUBelowCertainDensityToThisValue` | `VORONOI` | yes |
| `CellShapingSpeed` | not `VORONOI_STATIC_MESH` | yes |
| `CellShapingFactor` | not `VORONOI_STATIC_MESH`, not `REGULARIZE_MESH_FACE_ANGLE` | yes |
| `CellMaxAngleFactor` | not `VORONOI_STATIC_MESH`, with `REGULARIZE_MESH_FACE_ANGLE` | yes |
| `ReferenceGasPartMass`, `TargetGasMassFactor`, `RefinementCriterion`, `DerefinementCriterion` | `REFINEMENT_SPLIT_CELLS` or `REFINEMENT_MERGE_CELLS` | no |
| `MaxVolumeDiff`, `MinVolume`, `MaxVolume` | `REFINEMENT_VOLUME_LIMIT` | no |
| `CoreRadius`, `CoreMass` (M11) | `ONEDIMS_SPHERICAL` | no |
| `MHDSeedDir`, `MHDSeedValue` (M11b) | `MHD_SEEDFIELD` | yes |

"Changeable on restart" follows AREPO's `io/restart.c`. The SPH parameter `ArtBulkViscConst` is not
registered under `VORONOI` (AREPO has none). `JEANS_REFINEMENT` takes a value in AREPO's code (the
number of cells per Jeans length), although AREPO's `Template-Config.sh` lists it without one; the
GADGET-4 template gives `JEANS_REFINEMENT=4`.

Parameters shared by name whose meaning follows the method under `VORONOI`: `CourantFac` (cell
radius over signal speed), `DesNumNgb` and `MaxNumNgbDeviation` (only for the initial search-radius
guess), `GasSoftFactor` (times the cell radius).

13.1 Interface for baryon models
--------------------------------

Goal: a baryon model (cooling, star formation, feedback, black holes, chemistry) is written once
and runs with SPH and with the mesh. The rules below are what makes that possible. Confirmed as the scope of M9 with
decision 9 (section 17); implemented in M9 (section 25): items 1 and 2 in `hydro/gas_access.h`, item 3 in
`hydro/scalars.cc` (`PASSIVE_SCALARS`, and GADGET-4's metallicity), item 4 in `hydro/gas_ngb_search.h`.

1. **Solver-neutral accessors.** Models read and change gas only through a small set of functions
   that exist in both builds: specific internal energy (get, set, add), density, mass, velocity,
   sound speed, a size (smoothing length in SPH, cell radius on the mesh; an accessor, not the field
   `Hsml`, see section 7). In SPH they map to
   `Entropy`; on the mesh to `Utherm` plus the conserved `Energy`. Models never touch `Entropy`,
   `DtEntropy`, `Energy` or `Momentum` directly.
2. **Sources change conserved quantities through one place.** Adding energy, momentum or mass to a
   gas element goes through functions (`add energy`, `add momentum`, `add mass`) that keep conserved
   and primitive variables consistent on the mesh and do the equivalent update in SPH.
3. **Advected fields are registered, not hand-coded.** Metallicity, element abundances, dust and
   similar per-mass fields are registered once in a table (AREPO's `scalar_init` in
   `hydro/scalars.c`, part of the port). On the mesh the flux routine advects every registered field
   with the mass flux, and refinement and derefinement split and merge it. In SPH the field simply
   stays with the particle. Without this, metals would not move with the gas on the mesh.
4. **Neighbour operations use the neighbour tree, not SPH internals.** Feedback deposition and
   black-hole accretion need "the gas elements within radius r of this point, with weights". The
   tree exists in both builds; a generic search with kernel weights is provided, independent of the
   SPH density loop.
5. **Gas elements appear and disappear.** Star formation may convert or spawn; on the mesh, cells
   are also created and removed by refinement. Models must not keep indices or assume a fixed number
   of gas elements, and must not assume constant gas mass per element (cell masses change by the
   fluxes).
6. **Same output names.** Model fields are written with the same dataset names in both builds.

Differences between the methods that no interface can hide, to keep in mind when designing models:

- **Decoupled winds.** Many SPH models (Simba among them) switch hydrodynamic forces off for wind
  particles for a while. A mesh cell cannot be decoupled: it tiles space. On a mesh, winds must be a
  separate collisionless particle type that later deposits its mass, momentum, energy and metals
  into a cell (as in the Illustris model). A model that should run with both methods needs this
  written as two small back-ends behind one call.
- **Mass exchange.** Black-hole accretion and stellar mass loss can move arbitrary amounts of mass to
  and from cells. In SPH, particles are usually swallowed whole or masses changed with care for the
  kernel sums.
- **Kernel-based estimates.** Quantities that SPH models take from the kernel sum (smoothed
  densities of neighbours, velocity dispersion, shock or shear indicators from SPH gradients) need a
  mesh counterpart. The mesh has good gradients (`Grad`) for this.
- **Resolution.** Refinement gives control SPH lacks (target mass, Jeans criterion). Models that
  assume one fixed gas mass must use the local cell mass.


15. Memory
==========

The tessellation arrays (`DP`, `DT`, `DTC`, `DTF`, `VF`, `DC`) are allocated with
`Mem.mymalloc_movable` and grown with `Mem.myrealloc_movable`, using AREPO's growth factors
(`mesh_alloc_facs`). They exist only between `create_mesh()` and `free_mesh()`, except `DC`.

**Estimate per gas cell in 3D** (counted from AREPO's structs with about 6.8 tetrahedra, 7.8 faces
and 15.5 neighbours per cell; not measured yet):

| Array | Bytes per cell | Lifetime |
|-------|---------------|----------|
| points `DP` (96 B each, plus ghost points) | about 100 | during the sync point |
| tetrahedra `DT`, `DTC`, `DTF` (61 B each) | about 415 | during the sync point |
| faces `VF` (about 52 B each) | about 400 | during the sync point |
| connectivity `DC` (28 B per neighbour) | about 435 | permanent in AREPO |
| cell state `SphP` (with gradients) | about 500 | permanent |

So a moving-mesh cell needs roughly 2 kB at a sync point at which all cells are active, against
roughly 0.3 kB for a GADGET-4 SPH particle. The mesh is the price of the method; AREPO has the same
footprint. Measured in M12 (section 29.6): 2.1 kB per cell in 2D, 3.1 to 4.2 kB in 3D (AREPO 2.4 and 2.4 to 3.5 kB).

**Ways to use less** (ordered by how little they deviate from AREPO):

1. `OPTIMIZE_MEMORY_USAGE`, an option that exists in AREPO's source (65 places) though not in its
   `Template-Config.sh`: points drop the cached mapped coordinates (48 B), circumcentres and face
   data become `MyFloat`. With full double precision (`DOUBLEPRECISION=1`, required at first, D6)
   only the 48 B per point are saved, at some CPU cost; with a single-precision `MyFloat` it would
   be about 250 B per cell. It will be ported with the mesh (M4), because it is AREPO's own code.
2. The mesh is built only for active cells and their neighbours (already AREPO's design), so the
   peak occurs only at the sync points where everything is active.
3. Do not keep `DC` between sync points (about 435 B per cell, permanently). This port already drops
   it at each domain decomposition (section 6.3); dropping it always would trade memory for a slower
   mesh build on partially active steps. To be decided with measurements in M12.
4. Single precision for gradients and other secondary cell fields (AREPO's `MySingle`, about 100 B
   per cell).
5. Mixed precision (`DOUBLEPRECISION=2` with `POSITIONS_IN_64BIT`): halves most of the cell state and
   makes item 1 effective. Not allowed at first (D6); a candidate for M12 once the port is validated
   in double precision.
6. The mesh does not change the footprint of dark matter and stars. GADGET-4's savings for them
   (compact `particle_data` with integer positions, `IDS_32BIT`/`IDS_48BIT`) stay available.


16. Deviations from AREPO planned so far
========================================

| # | Deviation | Reason | Effect on results |
|---|-----------|--------|-------------------|
| 1 | Without `VORONOI_REPAIR_CONNECTIVITY` (the default), the connectivity is dropped at each domain decomposition (section 6.3). With the option (M13, section 31) it is repaired as by AREPO's `domain_DC_update.c`, with these differences: (a) old and new places of a cell are matched by the old index and task that the cell carries through GADGET-4's particle exchange in `SphP.first_connection`/`last_connection`, not by sorting IDs; `domain_mark_in_trans_table()` keeps AREPO's name but has another signature and leaves `DC` untouched; (b) the chains are relinked in arrival order, which keeps the order of each chain (AREPO: `qsort` by owner ID, not stable); (c) entries of cells that have gone are neither transcribed nor transported, nor entries that belong to no chain; (d) the last entry of a chain gets `next = -1`; (e) with `Nvc == MaxNvc` no entry is changed (AREPO sets `task = -1` of its last valid entry); (f) no image flags or wrap bits are transported or corrected (item 14); (g) if the list must grow while a non-movable block of the neighbour tree lies behind it, it is moved to a new block at the top of the memory stack (two helpers in `data/mymalloc.cc`); (h) the list is dropped at FoF/SUBFIND outputs and for the group finding on the light-cone (user decision 44; AREPO keeps it, item 23) | GADGET-4's domain exchange and memory manager; option and drops: user decisions 43 and 44 | without the option none (cost only); with it, the insertion order of the first mesh after a decomposition, hence results at round-off |
| 2 | (withdrawn in M4) Periodic images derived from nearest-image arithmetic instead of shifted search centres | AREPO's default ghost search already takes the nearest image; its code is kept (section 6.2) | none |
| 3 | Gravity, domain decomposition, time-bin assignment are GADGET-4's | scope | round-off to truncation-level differences where gravity is on |
| 4 | (withdrawn in M5) Tree-based timestep walk is GADGET-4's implementation | AREPO's walk is ported instead, because the two differ (section 9) | none; see item 13 |
| 5 | `LONG_X/Y/Z`, `CELL_CENTER_GRAVITY`, `GRAVITY_NOT_PERIODIC` not available at first. `GRAVITY_NOT_PERIODIC` was ported in M9 (section 25.6); stretched boxes are on the list of later work (decision 38); `CELL_CENTER_GRAVITY` is not ported | integer positions / gravity solver | affects only `galaxy_merger_star_formation_3d` (M9) |
| 6 | `REFLECTIVE_X/Y/Z` (reflective and inflow/outflow boundaries) not ported (section 11) | user decision: GADGET-4 has no such boundaries | `shocktube_1d`, `interacting_blastwaves_1d`, `mhd_shocktube_1d`, `noh_2d`, `noh_3d` cannot be repeated |
| 7 | Output times: GADGET-4 rounds a requested output time to the nearest multiple of the largest power-of-two step not larger than `MaxSizeTimestep`; AREPO writes at the first synchronization point after it (M3) | GADGET-4's output scheduling is kept | snapshots of the two codes are at different times unless the output times are on that grid; `tools/arepo_to_gadget4.py` warns |
| 8 | Extra domain decomposition at step 0 (GADGET-4 only): the mesh of that synchronization point is freed before it and built again after it (M3) | GADGET-4's loop; the decomposition reorders the cells | none (mesh of the same points; verified in M3: results equal to AREPO's to round-off) |
| 9 | The 1D mesh checks that it holds all cells in the order of their positions, and `ONEDIMS` requires `FORCE_EQUAL_TIMESTEPS` (M3) | AREPO assumes this silently; with local timesteps its 1D code would give wrong neighbours | none for AREPO's 1D examples, which all use `FORCE_EQUAL_TIMESTEPS` |
| 10 | `face_timestep()` returns 0 for a face whose smaller time bin is 0 (M3) | GADGET-4 enters its loop at the second half-step, before any timestep exists | none: the step of length zero changes nothing |
| 11 | `compute_divvel()` (1D, `OUTPUT_DIVVEL`) uses the two faces of the cell; AREPO's indices are shifted by one and leave the array for the first cell (M3) | out-of-bounds access in AREPO | none (all face areas are 1 in 1D); with `ONEDIMS_SPHERICAL` (M11), whose face areas differ, the diagnostic `DivVel` differs from AREPO's (AREPO's is wrong there) |
| 12 | The ghost search does its own MPI exchange with movable memory blocks instead of the generic communication pattern (section 6.2, M4) | `generic_comm` holds fixed blocks, in front of which the mesh arrays cannot grow | none (same search; points may be inserted in another order) |
| 13 | Tree walk of `TREE_BASED_TIMESTEPS`: strictly conservative node-opening test, and node bounds (`MaxCsnd`, fluid velocities) updated before the walk and kept current between tree constructions (section 9, M5) | AREPO's test can skip the cell that sets the timestep; its result then depends on the tree layout and the rank count | timesteps are the exact minimum of AREPO's criterion. Identical to AREPO where AREPO's walk finds the minimum (all tests but one); in `sedov_3d` with a static mesh AREPO's own 4- and 8-rank runs differ by 1e-3, GADGET-4's by 8e-14; with MHD (M11b, section 28.3), AREPO's walk misses cells also with a moving mesh |
| 14 | Periodic image of a neighbour from the connectivity list is determined from the present positions (section 6.3, M5) | GADGET-4's coordinates wrap at any time, AREPO's only at a domain decomposition | none |
| 15 | First search radius of a cell from a tree estimate, without AREPO's density loop (section 6.2, M4) | the loop only saves search iterations in the first mesh | none |
| 16 | `OUTPUT_CSND` works without `TREE_BASED_TIMESTEPS`; `OUTPUT_CURLVEL` takes the curl computed with the gradients (AREPO: when the snapshot is written); `voronoi_utils.c`, `write_voronoi_mesh()` and `utils/predicates.c` are not ported (M3 to M5) | not needed by the solver | none |
| 17 | Random displacement of the box: GADGET-4 does not shift the box unless `RANDOMIZE_DOMAINCENTER` is set (AREPO shifts all positions by a random vector at every domain decomposition when `SELFGRAVITY` is on in 3D, unless `DO_NOT_RANDOMIZE_DOMAINCENTER`). With cells, `RANDOMIZE_DOMAINCENTER` was refused at first and is allowed since decision 36 (2026-12-03; not in 1D, not with `GRAVITY_NOT_PERIODIC`); `CenterOfMass` is then written without the shift, unlike AREPO's (M6, M12) | the mesh code works in unshifted coordinates | without the option, gravity tree errors are not decorrelated between steps. For comparisons AREPO is run with `DO_NOT_RANDOMIZE_DOMAINCENTER` and GADGET-4 without the option (section 22); `PLACEHIGHRESREGION` needs it |
| 18 | Refinement: new cells are inserted into GADGET-4's neighbour tree, which is allocated for `MaxPartSph` cells; the particle storage is not enlarged during the refinement step (AREPO: `domain_resize_storage()`), but a domain decomposition is requested for the next step when less than 10 per cent of it is free; the scratch arrays `trilist` and `volume` of the derefinement are movable blocks (M7) | GADGET-4's tree numbers its nodes after the particles; the storage lies in front of the tree and the mesh in memory | none, unless the cells that want to be split in one step do not fit into the free storage: then as many as fit are split, the others at their next active step (M8) |
| 19 | Cooling and star formation are GADGET-4's (`cooling_sfr`), not AREPO's (`cooling/cooling.c`, `star_formation/`), also for cells; the hydrodynamical timestep is limited with the star formation rate stored by GADGET-4's model (AREPO recomputes it, `get_starformation_rate()`) (M9) | user decision of 2026-11-10 (section 17, decision 9) | the cooling functions are the same algorithm (Katz et al. 1996); the star-formation models differ: AREPO spawns stars of the target mass from cells above twice the target mass when refinement is on and uses its own density and temperature thresholds, GADGET-4's model converts whole cells. AREPO's `cosmo_box_star_formation_3d` and `galaxy_merger_star_formation_3d` cannot be reproduced |
| 20 | With `STARFORMATION`, the metallicity of GADGET-4's model is an advected scalar of the cells (M9) | public AREPO has no metals; without advection, metals would not move with the gas | none for AREPO's tests |
| 21 | `PassiveScalars` is read from the initial conditions if present and set to zero otherwise; AREPO requires the field (M9) | GADGET-4's I/O convention for optional fields | none if the field is given |
| 22 | Open gravity (`GRAVITY_NOT_PERIODIC`): every particle wraps at the faces of the box, also collisionless ones; AREPO lets collisionless particles leave the box (it wraps only gas cells) and enlarges its tree. Not available with `PMGRID`, FMM, comoving integration or a cosmological constant in physical coordinates (GADGET-4 stops for the last in every periodic run; AREPO adds the term with open gravity) (M9) | GADGET-4's integer positions cover exactly the box | particles that reach a face of the box jump to the opposite face, also gravitationally; none in the gate test. AREPO's `galaxy_merger_star_formation_3d` has about 10 per cent of its mass (mostly dark matter halo) outside the box by its end (t = 3), which then differs |
| 23 | Group finding at an output: no extra domain decomposition before FoF (AREPO's `fof_fof()` makes one); the mesh, the neighbour tree and the connectivity list are freed before FoF and SUBFIND and the mesh is built again after them, without the connectivity list (AREPO keeps the list through its domain decomposition) (M10, section 26.1) | GADGET-4's group finders move the particles between tasks and give them back in their order themselves; the connectivity is dropped at every domain decomposition anyway (item 1); with `VORONOI_REPAIR_CONNECTIVITY` it is dropped here as well, after the neighbour tree has been freed (user decision 44) | runs with and without FoF differ by amplified round-off, as AREPO's do (section 26.7) |
| 24 | `REFINEMENT_HIGH_RES_GAS`: AREPO's uses of the high-resolution gas mass in its own SUBFIND density estimate (low-resolution gas skipped) and in its star formation (stars of low-resolution gas get the softening type of particle type 3) are not ported (M11, section 27.3) | GADGET-4's SUBFIND and star formation are used (decision 9) | none for adiabatic runs; in zoom runs with GADGET-4's SUBFIND, low-resolution gas enters the density estimate |
| 25 | MHD (M11b, section 28): `RIEMANN_HLLD` without `MHD` is refused with an explicit message (AREPO's build fails there, because its HLLD solver reads the magnetic field of the states); AREPO's magnetic-field properties of subhaloes (`SubhaloBfldHalo`, `SubhaloBfldDisk`) and the sums of the Powell source terms that AREPO prints with `VERBOSE` are not ported; the offset of a new cell from its parent, along which a split extrapolates the magnetic field, is taken from GADGET-4's integer positions | a configuration AREPO cannot build; GADGET-4's SUBFIND is used (decision 9); integer positions | none for valid configurations; the offset differs from AREPO's at round-off level |
| 26 | Domain decomposition with `VORONOI` (decision 34, section 29.10): in the decomposition of the simulation (not those of SUBFIND or of the light-cone particles) the gas is balanced by the number of cells; GADGET-4's per-time-bin counts of active gas are not balanced, and without `SELFGRAVITY` neither are its per-time-bin gravity counts (which then only count active cells). AREPO balances one weighted sum of gravity work, particle number and per-time-bin hydro work | user decision: gas follows the dark matter, and the cells are the hydrodynamical load | results change at round-off level (other domains); hydrodynamics without gravity 9 to 14 per cent faster, the cosmological box unchanged within 1.5 per cent. With `HIERARCHICAL_GRAVITY`, the work of cells whose hydrodynamical time bin is below their gravity bin is in no per-bin cost |
| 27 | Push-down in the gravity time-bin cascade of `HIERARCHICAL_GRAVITY`: when more than 33 per cent of the active particles of a level need a smaller step than their bin allows, all of them move one bin down. GADGET-4 does this only when the level holds all particles (at a full step: the top level, or a lower one if all particles were pushed into it; upstream `time_integration/kicks.cc`); AREPO does it at every level of the cascade (`time_integration/do_gravity_hydro.c`). Found in the full zoom run (section 30.5) | GADGET-4's time integration of gravity is kept (item 3) | other time-bin occupancies when more than 33 per cent of the particles reaching a lower level need a smaller step: in the zoom run AREPO's bin 17 was empty while its top bin was 18 (0.61 <= a < 0.85 and 0.95 <= a <= 0.99; its particles were in bin 16); AREPO's rule only makes steps smaller than the criterion asks for; differences at the level of time-integration errors |
| 28 | With `HIERARCHICAL_GRAVITY`, AREPO's test in the cascade (`test_if_grav_timestep_is_too_large()`, `time_integration/timestep.c`) also moves a cell down to its hydrodynamical bin, so its cells have equal gravity and hydro bins; GADGET-4's test (`time_integration/timestep.cc`) uses the gravity step only, so a cell's hydro bin can be below its gravity bin (without `HIERARCHICAL_GRAVITY` the port forces the bins equal, decision 3). Found on 2026-12-12 in the review of the zoom results | decision 3 was taken on the wrong description that AREPO does this only without hierarchical gravity; the user decided on 2026-12-13 not to port AREPO's rule (decision 41) | cells whose hydro step is smaller than their gravity step get their gravity kicks on the longer step; differences at the level of time-integration errors; not measured |


17. Decisions
=============

Confirmed by the user on 2026-11-10:

1. Master switch name `VORONOI` (section 3.1).
2. Solver instance keeps the name `NgbTree` (section 3.3).
3. Force a cell's gravity time bin down to its hydro time bin when gravity is not hierarchical, as
   AREPO does (section 4). (Found on 2026-12-12: AREPO does it with hierarchical gravity as well; the
   port does not, section 16, item 28. The user decided on 2026-12-13 not to port AREPO's rule: decision 41.)
4. Drop the connectivity at each domain decomposition instead of porting `domain_DC_update.c`
   (section 6.3). Revisited in M12 (section 29.4); the port is deferred by the user's decision of 2026-12-03 (kept for later).
   Ported in M13 as the option `VORONOI_REPAIR_CONNECTIVITY` (decisions 43 and 44, section 31); without it the list is still
   dropped.
5. Make `TREE_BASED_TIMESTEPS` an option under `VORONOI`, as in AREPO (section 9).
6. Decisions D1 to D8 of `TODO_proposed.md`: the defaults in brackets.
7. `VORONOI` and SPH exclude each other (section 3.1).
8. Shared quantities keep the same names as in SPH (section 7).
9. Baryon models come later, from the user, and must work with both methods; tests use adiabatic gas
   only. Milestone M9 is the interface for baryon models (section 13.1), made compatible with
   GADGET-4's existing cooling and star-formation module.
10. `REFLECTIVE_X/Y/Z` are not ported, because GADGET-4 has no such boundaries (section 11).

11. The five examples that need reflective or inflow boundaries are dropped. Two periodic tests
    replace them: a double shock tube in 1D (M3) and a point explosion in 3D (M5), each run with
    AREPO and GADGET-4 on the same initial conditions (`TODO_proposed.md`).

13. `SphP.Hsml` of a cell keeps AREPO's meaning, the ghost-search radius; the cell radius comes
    from an accessor that computes it from the volume (section 7; found in M2).

Decided by the user on 2026-11-21 (questions found in M5 to M9, items 14 to 18 below):

19. Checkers that both codes fail alike (items 14 to 16): the failing criterion is replaced by agreement with AREPO's run,
    with tolerances set from the differences between the codes; the criteria that pass stay; the physical limits of the
    method are documented.
20. Cooling box (item 17): the time at which the mean temperature falls below 1e5 K must agree to 1 per cent between SPH
    and mesh; the temperature and scatter tests (1 per cent) stay at the outputs outside the runaway cooling.
21. Open gravity with a periodic mesh box (item 18): implemented in M9.
22. M11 ports `REFINEMENT_HIGH_RES_GAS`, MHD, `ONEDIMS_SPHERICAL` and `OPTIMIZE_MEMORY_USAGE` (the last also settles
    proposal 12).

Decided by the user on 2026-11-21 for M10:

23. Light-cones: a cell is recorded where its mesh-generating point crosses the light-cone (it moves with the vertex
    velocity); the velocity stored for it is momentum over mass (the fluid velocity in the middle of the step).
24. `LIGHTCONE_PARTICLES_GROUPS` with gas, which fails also in unmodified GADGET-4, is made to work in both builds.
25. A cell created by refinement inherits all merger-tree fields of its parent (`PrevSubhaloNr`, `PrevSizeOfSubhalo`,
    `PrevRankInSubhalo`), as it does now.
26. Pre-existing GADGET-4 bugs met in M10 (uninitialised fields in the merger-tree post-processing; light-cone buffers
    resized while fixed memory blocks exist) are fixed in both builds.

Decided by the user on 2026-11-23 for the M10 gates (section 26):

27. `cosmo_box_adiabatic_3d`: AREPO run on 6 instead of 8 ranks fails limits a, c and d of the checker against its own
    8-rank run. Each of these limits becomes max(fixed limit, 2 x the value of AREPO's 6-rank run against its 8-rank run at
    that output) (AREPO's scatter envelope; the 6-rank run is kept in `~/mm-reference/arepo-351aa81/arepo/run/scatter/`).
    Test b (sorted masses of the ten most massive groups) is reported but not tested: one FoF bridge reorders the list.
28. `lightcone_3d`: the corrections of its checker after the first runs are approved: image labels relative to the first
    snapshot (C2, C3), the mass maps compared shell by shell with the full-sky cone from a = 0.966 (C5), and the comoving
    distance of C3 computed as GADGET-4 computes it (its table, up to 1.7e-3 Mpc/h below the analytic value).
29. `mergertree_box_3d`, test B: the main progenitor of the mesh run must share more than half of its dark matter with
    that of the SPH or of the dark-matter-only run (GADGET-4 chooses main progenitors by the most bound particles; at a
    near-equal merger the SPH tree follows the other progenitor).
30. The metallicity of the gas in the snapshot rewritten by the group finding on a snapshot (`RST_FOF`) is set (it was zero,
    an upstream GADGET-4 bug); fixed in both builds.

Decided by the user on 2026-11-24:

31. MHD is ported as a milestone of its own (M11b) after M11, with AREPO's `alfven_wave_1d` and `current_sheet_2d` as gates
    (compared with AREPO). M11 ports `REFINEMENT_HIGH_RES_GAS`, `ONEDIMS_SPHERICAL` and `OPTIMIZE_MEMORY_USAGE`. This
    replaces the earlier rule that AREPO's MHD examples are not used as tests.

Decided by the user on 2026-12-03 (after M12, section 29.10):

32. `cosmo_box_adiabatic_3d`, `check.py`: AREPO's scatter is its largest 6-rank-against-8-rank value over all outputs, used at
    every output (before: the value at that output, which is unusually small at single outputs).
33. (Revised the same day.) `RCUT=4.5` was used only to measure the speed with AREPO's force split. Runs that are compared with
    AREPO use the same `RCUT` in both codes: GADGET-4's default of 7 where AREPO's configuration does not set it (AREPO's runs
    then set `RCUT=7` in their `Config.sh`); the translator and the examples keep GADGET-4's default. A value that AREPO's
    configuration sets is translated as given (5.5 in the zoom simulation).
34. With `VORONOI`, the domain decomposition balances the gas by the number of cells (section 16, item 26).
35. Porting AREPO's repair of the connectivity at domain decompositions (decision 4) is deferred and kept for later.
36. `PLACEHIGHRESREGION` is allowed with cells, with the random shift of the box (`RANDOMIZE_DOMAINCENTER`), which GADGET-4 needs
    for it; the translator maps the zoom configuration of `cosmo_zoom_adiabatic_3d` (section 30).
37. 2D and plain 1D meshes with self-gravity are not compared with AREPO (no need); they remain untested and are documented as
    such (GADGET-4 applies its 3D gravity to the sheet or line of cells, AREPO a 2D PM solver in 2D).
38. `ISOTHERM_EQS` and stretched boxes stay refused with cells and are put on the list of later work.

Decided by the user on 2026-12-05 (section 30):

39. `cosmo_box_adiabatic_3d`, `check.py`, limit a: the number of massive groups (at least 100 dark-matter particles) is
    compared with the range between AREPO's numbers of groups with at least 110 and at least 90 particles (the threshold
    changed by the criterion's 10 per cent); the distance outside that range must not exceed the limit of a, which is
    unchanged. (The run with `RCUT=7` in both codes had 18 groups against AREPO's 15 at z = 0.5; AREPO has 18 groups with at
    least 90 particles there.)
40. The zoom simulation `cosmo_zoom_adiabatic_3d` is run without the high-resolution PM grid in both codes (no
    `PLACEHIGHRESREGION`, `ENLARGEREGION`, `GRIDBOOST`; AREPO with `DO_NOT_RANDOMIZE_DOMAINCENTER`), because GADGET-4 stops
    with `PLACEHIGHRESREGION` when the high-resolution region spans 1/8 of the box or more (30.5). This concerns only this
    test: `PLACEHIGHRESREGION` and `HRPMGRID` remain available with cells and were tested with initial conditions whose
    region was made smaller (30.5).
41. With `HIERARCHICAL_GRAVITY`, a cell's gravity time bin is not forced down to its hydro time bin (section 16, item 28):
    the user does not consider AREPO's rule a reasonable choice, nor the likely main cause of the differences of the zoom
    run (2026-12-13). Instead, the comparison of the cosmological box is repeated with 2 x 128^3 particles in a 12.5 Mpc/h box
    (section 30.7).
42. The comparison of the 2 x 128^3 box with AREPO is closed with the results of section 30.7 (2026-12-15): the difference
    of the running times is no concern, and no run of both codes with `ErrTolForceAcc` = 0.0005 is made.
43. The repair of the connectivity at domain decompositions (AREPO's `domain_DC_update.c`, decisions 4 and 35) is ported
    now, as milestone M13 (2026-12-15). `ISOTHERM_EQS` with cells and stretched boxes (decision 38) are left to future work
    outside the `moving-mesh` branch; both stay refused with `VORONOI`.
44. M13 (2026-12-15): the repair is a compile-time option, `VORONOI_REPAIR_CONNECTIVITY` (without it the list is dropped at
    every domain decomposition, as before, bitwise unchanged); its memory goes through GADGET-4's Mem with named blocks, and
    two helpers in `data/mymalloc.{h,cc}` (re-register the base pointer of a movable block; does a non-movable block follow a
    block) let the list move when it must grow in front of the neighbour tree. At FoF/SUBFIND outputs and for the group finding
    on the light-cone the list is dropped, as GADGET-4 frees its other structures of the cells there (AREPO keeps it). The debug
    option `DEBUG_VORONOI_CONNECTIVITY` (1: checks of the list; 2: also comparison with meshes built from scratch) is part of
    the code. Granted time: `mergertree_box_3d` on 8 ranks, a second timing pair of the cosmological box, the debug check of the
    zoom with the high-resolution PM grid up to 45 minutes.
45. `VORONOI_REPAIR_CONNECTIVITY` is set in the `Config.sh` of the 14 3D examples (2026-12-16); the 1D and 2D examples and the
    translator `tools/arepo_to_gadget4.py` are unchanged. The example READMEs say so.
46. After the remaining M13 tests (2026-12-16, section 31.2): `SECOND_ORDER_LPT_ICS` is refused with `VORONOI` (`constants.h`;
    its correction rebuilds tree and domain while the first mesh exists, and with HDF5 initial conditions it is incomplete
    upstream); the shortened test of FoF/SUBFIND with cooling and star formation (to a = 0.126, output added at a = 0.123) is
    accepted.

Still a proposal:

12. Port AREPO's `OPTIMIZE_MEMORY_USAGE` with the mesh (section 15). Not done in M4. (Decision 22: in M11; done, section 27.2.)

Open, for the user (found in M5 to M7; decided 2026-11-21, decisions 19 to 21):

14. `sedov_3d` checker: its minimum of 2 for the density maximum of the shell-averaged profile was chosen
    before the first run and is not reached at 32^3 cells by either code (1.85169 in both). All other criteria pass in both codes. Options: lower the minimum (e.g. to 1.5), raise the
    resolution of the test, or drop the criterion. Until this is decided the checker is unchanged and
    reports a failure for both codes. **Decided 2026-11-21 (decision 19):** the criterion is replaced by agreement of the
    density maximum with AREPO's run to 1 per cent; GADGET-4 differs by 3e-9 (static mesh: 3.5e-4).


15. `evrard_3d` checker (M6 gate): the total energy changes by 35 per cent of the initial potential energy between
    t = 0.8 and 1.2 (the shock), in AREPO (0.353) and in GADGET-4 (0.354) alike, against the 3 per cent that I chose
    before the first run. The two codes agree in every energy to 0.1 per cent. The gravity source terms of public AREPO
    (kicks of the cell velocities, `do_gravity_hydro.c`) do not account for the potential energy that the mass fluxes
    between cells carry, so energy is not conserved where mass moves across faces, as in the central shock. Options:
    accept this as a property of the method and change the criterion to a comparison with AREPO; or make the test
    less demanding (e.g. no background cells, or a weaker collapse); or port a conservative coupling later, which would
    be a deviation from AREPO. The checker is unchanged; both codes fail this one criterion and pass the others.
    **Decided 2026-11-21 (decision 19):** the largest energy change must agree with AREPO's to 0.01 |E_pot(0)|;
    the codes differ by 0.0018.

16. `zeldovich_3d` checker (M8 gate): before the caustic, the L1 error of the density must be below 0.05. Both codes
    meet it at a = 0.251 (0.0355 / 0.0356) and miss it at a = 0.398 (0.120 / 0.119), with identical behaviour: the gas in
    the core of the pancake is heated to about 3e6 K (u = 2.7e4 (km/s)^2, against less than 1 K in the cold solution),
    its pressure moves mass out of the core region (the core cells gain 19 per cent mass), and the core is 7 per cent too
    dense. The error does not decrease with resolution (16^3: 0.10), while the positions follow the analytic growth to
    0.3 per cent. Godunov schemes are known to heat cold supersonic flows; public AREPO has no remedy (no entropy switch).
    Options: accept the method's behaviour and compare with AREPO only at this time; check only the earlier output; or
    port an entropy switch for cold flows later (a deviation). The checker is unchanged. **Decided 2026-11-21
    (decision 19):** from 0.6 of the caustic amplitude on, the density error must agree with AREPO's to 0.01; the codes
    differ by 7e-4.

17. `cooling_box_3d` checker (M9 gate): the mean temperatures of the SPH and the mesh run must agree to 1 per cent, and
    the temperature must be uniform to 1 per cent, at every output. Both hold at 16 of the 17 outputs (differences 1e-4
    to 2e-3); they fail at t = 18.3 Myr, which falls into the runaway cooling from 4e5 to 1e4 K, where the temperature
    drops by a factor 30 within two outputs: the mean temperatures differ by 3.0 per cent and the scatter of the mesh run
    is 1.7 per cent. Cause: the SPH density of the lattice is 0.109 per cent below the true density (kernel estimate),
    while the mesh density m/V is exact; SPH therefore cools 0.1 per cent more slowly, which the runaway turns into a
    3 per cent temperature difference. An SPH run with the masses raised by 0.109 per cent agrees with the mesh run to
    4e-8 to 2e-6 before the runaway, 1e-3 at that output and 5e-6 after it (it then fails only the scatter criterion,
    because the density scatter of the cells, 7e-4 at the start from the random offsets of the lattice, against 2.4e-4
    for the SPH estimate, is amplified by the thermal instability). Options: accept; compare the cooling time (e.g. the
    time at which the mean temperature falls below 1e5 K) instead of the temperature at each output; compare outside
    the runaway; or start the SPH run from density-matched initial conditions. The checker is unchanged. **Decided
    2026-11-21 (decision 20):** the cooling time (mean temperature below 1e5 K) must agree to 1 per cent, and the
    temperature and scatter tests apply outside the runaway; passed (section 25.3).

18. Open gravity with a periodic mesh box (AREPO's `GRAVITY_NOT_PERIODIC`, section 10) was planned for M9 because
    `galaxy_merger_star_formation_3d` needs it; that example is no longer a gate (plan, M9). Options: drop it, or
    design and implement the route of section 10 (a new option that gives the mesh box half the integer range). Not
    done. **Decided 2026-11-21 (decision 21):** implemented in M9 (section 25.6).

18. M0 results
==============

See the progress log in `TODO_proposed.md` for the environment, the AREPO reference results and the
SPH regression baseline.


19. M2 skeleton
===============

What exists after M2 (2026-11-10):

| Piece | Where |
|-------|-------|
| master switch and configuration checks | `Template-Config.sh`, `data/constants.h` |
| cell structure in place of the SPH particle structure | `data/cell_data.h`, switch in `data/sph_particle_data.h` |
| AREPO's mesh data types | `mesh/mesh.h`, `mesh/voronoi/voronoi.h` |
| solver class `voronoi`, instantiated as `sim::NgbTree` | `mesh/mesh.h`, `main/simulation.h` |
| start-up `mesh_init()` and placeholders for the solver functions | `mesh/mesh.cc` |
| calls of the solver functions in the main loop (section 4) | `main/run.cc`, `time_integration/kicks.cc` |
| drift of mesh-generating points with `VelVertex` (section 8) | `time_integration/predict.cc` |
| parameters | `data/allvars.h`, `data/allvars.cc` |
| GMP | `Makefile`, `buildsystem/Makefile.path.ubuntu` |
| SPH sources left out of `VORONOI` builds | `Makefile` (`sph/*.cc`, `time_integration/timestep_treebased.cc`) |

Behaviour of a `VORONOI` build after M2:

- Without gas it runs like the plain code: a small cosmological box of dark matter gave bitwise
  identical snapshots with and without `VORONOI`.
- With gas it stops in `mesh_init()` with a message that the solver is not ported. Every placeholder
  (`create_mesh()`, `compute_interface_fluxes()`, ...) returns if there is no gas and stops the run
  otherwise, so no code path can treat gas without a solver.
- `get_timestep_hydro()` for cells is a placeholder that stops the run.

Points for the next milestones that came up in M2:

- **Domain decomposition at step 0.** GADGET-4 does an extra domain decomposition inside
  `do_hydro_step_first_half()` at the first step, i.e. between the mesh construction and the first
  flux half-step of that sync point. It reorders the cells and would invalidate the mesh. M3 must
  either skip it under `VORONOI` or rebuild the mesh after it. **Done in M3: the mesh is rebuilt.**
- **First pass of the loop.** GADGET-4 enters its loop at the "second half" position, so the first
  call of `compute_interface_fluxes()` happens with time bins of zero length and must not change the
  cells (section 4, "Start-up"). To be verified in M3. **Done in M3: faces of cells in time bin 0 are
  skipped (section 16, item 10); the results equal AREPO's to round-off.**
- **Two velocity bounds in the tree nodes** (section 8).
- **Cell radius accessor** (section 7): to be added with the first code that needs it (M3, timestep).
  **Done in M3: `sph_particle_data::get_cell_radius()`.**
- `OUTPUT_VELOCITY_GRADIENT` still refers to the SPH option `IMPROVED_VELOCITY_GRADIENTS` in
  `io/snap_io.cc`; the cell output fields are added with the solver (M3 and M5).
- `clang-format` is not installed on this machine; the M2 code was formatted by hand in the style of
  `.clang-format`.


20. M3: finite-volume solver and 1D mesh
========================================

Done 2026-11-11. Test results are summarized here; the run directories are outside the repository
(`~/mm-reference/gadget4-runs/`, AREPO's in `~/mm-reference/arepo-351aa81/arepo/run/`).

20.1 What was ported
--------------------

| AREPO file (`src/`) | GADGET-4 file (`src/`) | Content |
|---------------------|------------------------|---------|
| `hydro/finite_volume_solver.c` | `hydro/finite_volume_solver.cc` | fluxes across faces, time and space extrapolation, flux limiter, flux exchange |
| `hydro/riemann.c` | `hydro/riemann.cc` | exact Riemann solver (without the isothermal one) |
| `hydro/riemann_hllc.c` | `hydro/riemann_hllc.cc` | HLLC Riemann solver (`RIEMANN_HLLC`) |
| `hydro/gradients.c` | `hydro/gradients.cc` | registration of the gradient fields |
| `hydro/update_primitive_variables.c` | `hydro/update_primitive_variables.cc` | primitive from conserved variables, sound speed |
| `mesh/set_vertex_velocities.c` | `mesh/set_vertex_velocities.cc` | velocity of the mesh-generating points, mesh regularization |
| `mesh/voronoi/voronoi.c` (part) | `mesh/voronoi/voronoi.cc` | `create_mesh()`, `free_mesh()`, `face_get_normals()`, `get_cell_radius()`, ... |
| `mesh/voronoi/voronoi_exchange.c` | `mesh/voronoi/voronoi_exchange.cc` | exchange of cell data between ranks (first exercised in M4) |
| `mesh/voronoi/voronoi_1d.c` | `mesh/voronoi/voronoi_1d.cc` | the 1D mesh; `voronoi_1D_order()` is a member of the domain decomposition |
| `mesh/voronoi/voronoi_gradients_onedims.c` | `mesh/voronoi/voronoi_gradients_onedims.cc` | slope-limited gradients in 1D |
| `time_integration/timestep.c`: `get_timestep_hydro()` | `time_integration/timestep.cc` | Courant timestep of a cell |
| `init/init.c`, `init/begrun.c`, `io/read_ic.c` (cell start-up) | `mesh/mesh.cc`: `mesh_init()`, `mesh_prepare()` | conserved variables from the ICs, allocation factors, `MinEgySpec` from `MinGasTemp` |
| `io/io_fields.c` (cell fields) | `io/snap_io.cc` | `CenterOfMass`, `Volume`, `PressureGradient`, `DensityGradient`, `VertexVelocity`, `SoundSpeed` |
| `io/io.c`: `produce_dump()` with `UPDATE_GRADIENTS_FOR_OUTPUT` | `main/run.cc` | gradients computed anew before a snapshot that contains gradients |

Every ported file keeps AREPO's header and names its source file and commit; a paragraph "Port to
GADGET-4" in the header lists what was changed or left out. The functions are members of class
`voronoi` (`mesh/mesh.h`) and keep their AREPO names. The 2D/3D mesh functions and the connectivity
list are placeholders in `mesh/mesh.cc` (M4).

Hooks in existing GADGET-4 files (all behind `#ifdef VORONOI`): the sorted list of active cells
(`predict.cc`, as AREPO sorts it), the 1D ordering after the Peano-Hilbert order (`domain.cc`), the
mesh around the step-0 domain decomposition (`kicks.cc`), the static mesh and the snapshot output
(`run.cc`, section 4), zeroed unused coordinates in 1D/2D (`init.cc`, as AREPO), the timers of AREPO's
mesh and hydro parts (`logs/timer.h`), and `All.TotCountFluxes`, `All.TotCountReducedFluxes`.

`update_primitive_variables()` additionally sets `SphP.Csnd` and `SphP.VelPred` (the fluid velocity),
which GADGET-4's neighbour tree reads when it builds its nodes.

20.2 Tools
----------

- `tools/arepo_to_gadget4.py` (in the repository): translates AREPO's `Config.sh` and `param.txt`
  (section 14). It stops for options and parameters it does not know and for settings GADGET-4 cannot
  reproduce (e.g. `REFLECTIVE_X`), and warns if the output times would differ (section 16, item 7).
- Outside the repository (`~/mm-reference/`): `run_gadget4_examples.py` (create, make, run, AREPO's
  checker, as `run_arepo_examples.py`; a run only counts if it reached its final time and wrote
  snapshots, because GADGET-4 returns 0 also after an error in the parameter file),
  `run_variant_both.py` (a test with extra options in both codes), `compare_runs_l1.py` (L1 difference
  of two runs), `wave_1d_convergence.py` (resolution sweep).

20.3 Gate: `wave_1d` (AREPO's checker, unchanged)
-------------------------------------------------

Passes (32 cells, 1 rank). The resolution sweep runs both codes on identical ICs; the checker's
tolerance is 5e-5 N^-2 and is met at every N by both codes:

| N | steps (both) | L1 density AREPO | L1 density GADGET-4 | L1 velocity AREPO | L1 velocity GADGET-4 | tolerance |
|---|---|---|---|---|---|---|
| 32 | 257 | 2.4198e-08 | 2.4198e-08 | 7.0354e-09 | 7.0354e-09 | 4.88e-08 |
| 64 | 513 | 5.7343e-09 | 5.7343e-09 | 1.9633e-09 | 1.9633e-09 | 1.22e-08 |
| 128 | 1025 | 1.3886e-09 | 1.3886e-09 | 5.2413e-10 | 5.2414e-10 | 3.05e-09 |
| 256 | 2049 | 3.4138e-10 | 3.4138e-10 | 1.3320e-10 | 1.3320e-10 | 7.63e-10 |
| 512 | 4097 | 8.4617e-11 | 8.4617e-11 | 3.3421e-11 | 3.3421e-11 | 1.91e-10 |
| 1024 | 8193 | 2.1066e-11 | 2.1063e-11 | 8.3389e-12 | 8.3406e-12 | 4.77e-11 |

Both codes converge as N^-2.03 (fit over 32 to 1024 cells). The L1 error of the internal energy (a
test of adiabaticity) is at round-off in both codes; it grows with the number of steps in AREPO (2e-14
to 7e-13) and stays near 1e-14 in GADGET-4, possibly because GADGET-4 adds the displacements of the
points exactly to integer coordinates (not verified). The points move by the same amount in both codes
(net displacement after one period 5.27e-12). At N = 32 the final snapshots of the two codes differ by
at most 1.3e-14 (density, internal energy) and 1e-15 in absolute velocity.

20.4 Gate: periodic double shock tube (replacement of `shocktube_1d`)
----------------------------------------------------------------------

Test definition: `~/mm-reference/extra-examples/shocktube_double_1d/` and `examples/shocktube_double_1d/`
(README there). Box 40, 256 cells, the Sod states of `shocktube_1d` twice; each half is checked with
the three functions of AREPO's `shocktube_1d/check.py` and their tolerances, plus conservation to 1e-12.
Outputs at t = 1.25, 2.5, 3.75, 5 (section 16, item 7).

| | AREPO | GADGET-4 |
|---|---|---|
| checker | pass | pass |
| L1 error at t = 5 (density, velocity, pressure; both halves) | 0.0111091 0.00895347 0.0113887 | 0.0111091 0.00895347 0.0113887 |
| tolerance | 0.015625 | 0.015625 |
| synchronization points | 995 | 995 |
| mass / momentum / energy, relative change at t = 5 | 0 / 0 / 1.3e-16 | 0 / 9.9e-17 / 0 |
| run time (1 rank) | 1.3 s | 1.3 s |

Largest L1 difference between the codes over all snapshots: 6.0e-14; positions agree to 2e-15 of the
box.

20.5 Further checks
-------------------

| Check | Result |
|-------|--------|
| `RIEMANN_HLLC`, both tests, both codes | codes agree to round-off (largest L1 difference 5.5e-14). `wave_1d` passes; the double shock tube fails the total-variation limit of 1 % in velocity (1.0138) in both codes with identical numbers. AREPO's `shocktube_1d` uses the exact solver; the limit is not loosened. |
| `VORONOI_STATIC_MESH`, both tests, both codes | `wave_1d` bitwise identical to AREPO, passes; double shock tube agrees to 1e-15 and fails the L1, total-variation and width limits in both codes identically (a static mesh is more diffusive). |
| output fields (`CenterOfMass`, `Volume`, `PressureGradient`, `DensityGradient`, `VertexVelocity`) | agree with AREPO to 4e-12 after porting `UPDATE_GRADIENTS_FOR_OUTPUT`; before, the gradients were those of the previous synchronization point (differences up to 6 %). `SoundSpeed` equals (γP/ρ)^(1/2) to 2e-16 (AREPO cannot write it without `TREE_BASED_TIMESTEPS`). |
| restart (double shock tube interrupted at t = 4.31, resumed) | all snapshots bitwise identical to the uninterrupted run |
| rank count | not applicable: the 1D mesh runs on one rank, as in AREPO |
| SPH regression `G2-gassphere` (switch off, 4 ranks) | 16 of 16 snapshots bitwise identical to the M0 baseline |
| `VORONOI` without gas (N-GenIC box, 32^3 dark-matter particles, PM grid 64, 4 ranks, a = 0.0156 to 0.06) | 5 of 5 snapshots bitwise identical to the same configuration without `VORONOI` (as in M2) |
| plain `make`: 1D (HLLC, outputs, `READ_MASS_AS_DENSITY_IN_INPUT`); 1D static mesh; 2D; 3D; 3D with PM, N-GenIC, `GENERATE_GAS_IN_ICS`, static mesh and outputs; 3D with FMM, hierarchical gravity, refinement options, HLLC | build, no warnings in the new code |
| rejected at build time, as intended | `ONEDIMS` without `FORCE_EQUAL_TIMESTEPS`; `TREE_BASED_TIMESTEPS`; `ISOTHERM_EQS` |

20.6 Points for the next milestones
-----------------------------------

- `exchange_primitive_variables*()`, `mesh_setup_exchange()` and `apply_flux_list()` have only run on
  one rank, where nothing is exchanged. They are first exercised in M4.
- `create_mesh()` always starts from the active cells (`voronoi_get_local_particles()`); the connectivity
  list (`voronoi_dynamic_update.c`) comes with the 2D/3D mesh in M4 (design decision 4, section 6.3).
- `READ_MASS_AS_DENSITY_IN_INPUT` is built but has not run (the 1D tests store masses).
- The tree nodes need two velocity bounds for `TREE_BASED_TIMESTEPS` (section 8), still open.

All four points were closed in M4/M5 (section 21).


21. M4 and M5: 2D/3D mesh and hydrodynamics on it
=================================================

Done 2026-11-14, in one session, because the mesh could only be tested through the solver. The run
directories are outside the repository (`~/mm-reference/gadget4-runs/`, AREPO's in
`~/mm-reference/arepo-351aa81/arepo/run/`).

21.1 What was ported
--------------------

| AREPO file (`src/`) | GADGET-4 file (`src/`) | Content |
|---------------------|------------------------|---------|
| `mesh/voronoi/voronoi_3d.c` | `mesh/voronoi/voronoi_3d.cc` | 3D Delaunay construction (point insertion, flips, exact predicates), faces and volumes |
| `mesh/voronoi/voronoi_2d.c` | `mesh/voronoi/voronoi_2d.cc` | the same in 2D |
| `utils/mpz_extension.c` | `mesh/voronoi/mpz_extension.cc` | helpers for the GMP integers of the exact predicates |
| `mesh/voronoi/voronoi_ghost_search.c` | `mesh/voronoi/voronoi_ghost_search.cc` | search for the points that complete the mesh (section 6.2) |
| `mesh/voronoi/voronoi_dynamic_update.c`, `domain/peano.c` (part) | `mesh/voronoi/voronoi_dynamic_update.cc` | connectivity list between meshes (section 6.3) |
| `mesh/voronoi/voronoi_check.c` | `mesh/voronoi/voronoi_check.cc` | consistency checks of a tessellation (debugging aids, not called) |
| `mesh/voronoi/voronoi.c` (rest) | `mesh/voronoi/voronoi.cc` | `compute_voronoi_faces_and_volumes()`, `apply_area_list()`, `derefine_refine_compute_volumes()` |
| `mesh/voronoi/voronoi_gradients_lsf.c` | `mesh/voronoi/voronoi_gradients_lsf.cc` | least-squares gradients and their limiter (Pakmor et al. 2016), divergence |
| `time_integration/timestep_treebased.c` | `mesh/timestep_treebased.cc` | tree-based timestep criterion (section 9) |
| `init/init.c`: `setup_smoothinglengths()` | `main/init.cc` | first search radius of the cells |
| `io/io_fields.c` (cell fields) | `io/snap_io.cc` | `SurfaceArea`, `NumFacesCell`, `MaxFaceAngle`, `VelocityGradient` for cells |
| `io/restart.c` (connectivity) | `io/restart.cc` | connectivity list in the restart files |

The large files were converted with a script (function definitions into members of class `voronoi`,
`P[i].Mass` into `P[i].getMass()`, AREPO's memory, timer and MPI calls into GADGET-4's, branches of options
that are not offered removed) and then finished by hand; `voronoi_ghost_search.cc` and
`timestep_treebased.cc` were written by hand along AREPO's files.

Hooks in existing GADGET-4 files (all behind `#ifdef VORONOI`): the two velocity bounds and the sound-speed
bound of the tree nodes (`ngbtree/ngbtree.h`, `ngbtree_build.cc`), the call of the cells' timestep walk
(`timestep.cc`), dropping the connectivity before a domain decomposition (`run.cc`, `kicks.cc`), the
connectivity in restart files (`restart.cc`), the first search radius (`init.cc`), the timers
`CPU_MESH_DYNAMIC`, `CPU_REFINE`, `CPU_DEREFINE` (`logs/timer.h`).

21.2 Tools and tests outside the repository
-------------------------------------------

- `extra-examples/sedov_3d/`: the 3D replacement test (README there; also `examples/sedov_3d/`), registered
  in `run_arepo_examples.py`; AREPO reference run in `arepo/run/examples/sedov_3d`.
- `run_gadget4_examples.py --ic-from DIR`: takes the initial conditions of an AREPO run. Needed for
  `yee_2d` and `gresho_2d`, whose `create.py` draws a random number.
- `compare_runs_l1.py` also compares `Volume` and `CenterOfMass`.
- `galilean_test.py`: boosted run against unboosted run, for GADGET-4 and (`--arepo`) for AREPO.
- `plot_m5_results.py`: the figure in `documentation/12_moving_mesh.md`.

21.3 Gates of M4 (mesh)
-----------------------

| Gate | Result |
|------|--------|
| cell volumes sum to the box volume | 3D (`sedov_3d`, 32768 cells, all snapshots): relative deviation 2e-14 to 4e-14. 2D (`yee_2d`): 100 of 100 in the log, snapshot sums agree with AREPO's |
| per-cell volumes match AREPO's for the same points | `sedov_3d`, initial mesh: L1 difference 3.2e-14, largest 2.4e-13 (`Volume`), centres of mass 2.6e-16. `yee_2d`, `gresho_2d`: cell masses (density times volume, `READ_MASS_AS_DENSITY_IN_INPUT`) agree to 1.3e-14 |
| mesh identical with 1, 2, 4 and 8 ranks | initial snapshots of `yee_2d` and `sedov_3d` agree to 1e-13 between rank counts; final snapshots see 21.5 |

21.4 Gates of M5 (hydrodynamics)
--------------------------------

All runs with the examples' own settings: moving mesh with regularization, `TREE_BASED_TIMESTEPS`, local
timesteps; `yee_2d` and `gresho_2d` on 4 ranks, `sedov_3d` on 8, on the initial conditions of the AREPO
reference runs.

| Test | AREPO's checker | L1 errors (density, velocity, internal energy) | L1 difference to AREPO at the final time |
|------|-----------------|-----------------------------------------------|-------------------------------------------|
| `yee_2d` | pass | 0.000770563, 0.00184623, 0.00158315 (AREPO: the same digits; tolerance 0.005) | 7.8e-13 |
| `gresho_2d` | pass | 0.000871599, 0.0192594, 0.00675933 (AREPO: the same digits; tolerance 0.030) | 5.2e-12 |
| `sedov_3d` | all criteria but one pass in both codes (section 17, item 14) | shock radius 0.33 cell sizes from the Sedov-Taylor value; mass, momentum, energy conserved to 9e-16 | 2.9e-8 (AREPO on 4 against 8 ranks: 4.5e-8) |

The difference in `sedov_3d` is round-off amplified by the flow: it grows from 3e-14 at t = 0 to 3e-12 at
t = 0.01 and 3e-8 at t = 0.04 in both comparisons, and with snapshots every 16th of the first 0.005 time
units the two codes agree to 2e-13 throughout.

Order of the work as planned (static mesh first, global timesteps first), run as variants in both codes:

| Variant | `yee_2d`: difference to AREPO | `sedov_3d`: difference to AREPO |
|---------|-------------------------------|---------------------------------|
| `VORONOI_STATIC_MESH` | 3.6e-12, checker passes | 1.1e-2; AREPO on 4 against 8 ranks 1e-3, GADGET-4 8e-14 (deviation 13: AREPO's timestep walk) |
| `FORCE_EQUAL_TIMESTEPS` | 5.4e-13, checker passes | 5e-12 at t = 0.01, 1e-10 at 0.02, 1e-4 at 0.04 (amplified round-off; four times as many steps) |
| `RIEMANN_HLLC` | 2.6e-10, checker passes | both codes stop with "press < 0" in `compute_interface_fluxes()` (not a property of the port) |

Galilean invariance (`galilean_test.py`; boost (1, 0.5), about the sound speed, the vortex crosses the box
once): the boosted `yee_2d` run reproduces the unboosted one to 3.0e-7 in the L1 norm (density 1.4e-8), far
below the truncation error of 1e-3. AREPO gives the same numbers to all printed digits (2.954e-07). For
`gresho_2d`, which already moves through the box in its standard set-up, the same boost changes the result
by 1.4e-4 in density and 1.2e-3 in velocity (cell masses 1e-2) in both codes, again with identical numbers
(1.048e-02). The scheme is thus Galilean-invariant to the extent AREPO is.

21.5 Further checks
-------------------

| Check | Result |
|-------|--------|
| rank count, `yee_2d` (1, 2, 8 against 4 ranks, final time) | 7.3e-13, 7.6e-13, 6.0e-13 |
| rank count, `sedov_3d` (1, 2, 4 against 8 ranks, final time) | 4.3e-8, 2.4e-8, 2.0e-8 (amplified round-off, as between AREPO runs); 8 against 4 ranks step by step over the first 49 steps: identical time bins, differences at most 8e-12 |
| restart (`sedov_3d` interrupted at t = 0.0206, resumed) | all snapshots bitwise identical to the uninterrupted run (4e-12 before the connectivity list was stored) |
| 1D tests of M3 | pass, differences to AREPO unchanged |
| SPH regression `G2-gassphere` (switch off, 4 ranks) | 16 of 16 snapshots bitwise identical to the M0 baseline |
| plain `make` | the 8 stock examples; the 5 mesh examples; 3D with PM, N-GenIC, `GENERATE_GAS_IN_ICS`, static mesh and all output options; 3D with FMM, hierarchical gravity, HLLC and the refinement options; 2D with refinement options; 1D with HLLC and static mesh |

21.6 Found on the way
---------------------

- **AREPO's tree-based timestep walk is not exact** (section 9, deviation 13). Found because the 8-rank
  run of `sedov_3d` differed from the 4-rank run by 1 %; six cells had a timestep 0.4 % too long, and a
  direct summation over all cells confirmed the 4-rank value.
- **Stale image flags** in the connectivity list when a cell crosses a box face (section 6.3, deviation
  14). Found with the boosted run, which stopped with "invalid coordinate range".
- **Empty top-level leaves** hold a pseudo particle on their own task as well; AREPO's walks stop when
  they meet one in an imported search.
- **`generic_comm` cannot be used by code that grows movable memory blocks** during the walk (section 6.2).
- `sedov_3d` first wrote single-precision snapshots (as `noh_3d`); the 1e-12 checks need
  `OUTPUT_IN_DOUBLEPRECISION`.

21.7 Points for the next milestones
-----------------------------------

- Memory per cell has not been measured (planned for M4 in section 15); it is left to M12.
- `voronoi_check.cc` is compiled but has not run.
- The refinement placeholders (`do_derefinements_and_refinements()`) and the functions for it that are
  already ported (`derefine_refine_compute_volumes()`, `voronoi_remove_connection()`) are first used in M7.
- Star formation and refinement change the number of cells while the connectivity list and the tree
  exist; the order of the memory blocks must be handled there (M7, M9).


22. M6: coupling of the cells to gravity
========================================

Done 2026-11-20 (the tests on 2026-11-14 and 2026-11-20).

22.1 What was ported or changed
-------------------------------

| AREPO (`src/`) | GADGET-4 (`src/`) | Content |
|----------------|-------------------|---------|
| `time_integration/do_gravity_hydro.c`: `kick_particle()` | `time_integration/kicks.cc` | a gravity kick of a cell changes its velocity, momentum and total energy; used at all six kick sites of GADGET-4 (tree and PM, first and second half, with and without `HIERARCHICAL_GRAVITY`) |
| `time_integration/timestep.c`: `update_timesteps_from_gravity()` | `time_integration/timestep.cc` | the hydrodynamical timestep of a cell is limited by its gravity timestep after the gravity timesteps are known |
| `main/run.c`: order of `find_timesteps_without_gravity()` and the gravity half-step | `main/run.cc` | for cells the hydrodynamical timesteps are determined before the gravity half-step, as in AREPO |
| `do_gravity_hydro.c`: gravity bin of a cell not larger than its hydro bin without `HIERARCHICAL_GRAVITY` | `kicks.cc` | decision 3 of section 17 (AREPO does it with `HIERARCHICAL_GRAVITY` as well, in `timestep.c`; not ported, section 16, item 28) |
| `gravity/grav_softening.c`: `get_softeningtype_for_hydro_cell()` | `data/simparticles.h`, set in `create_mesh()` | `ADAPTIVE_HYDRO_SOFTENING` with the cell radius times `GasSoftFactor` |

`mesh_init()` no longer stops runs with gas and gravity; `ADAPTIVE_HYDRO_SOFTENING` is no longer excluded
(`constants.h`). With `VORONOI`, the starting search radius of the cells (`sim::setup_smoothinglengths()`) waits for
all ranks after building its tree: a rank once read top-level nodes in shared memory before they were finished and
walked up the tree forever (found with an 8-rank run of `sedov_3d`).

22.2 Tests
----------

Two new tests in `~/mm-reference/extra-examples/` (README in each; the thresholds were set before the first run):

- `evrard_3d`: the Evrard collapse (M = R = G = 1, 11536 cells in the sphere) in a periodic box of length 6 filled with
  background cells of density 1e-5; periodic gravity in both codes. `check.py`: mass conservation, total energy within
  3 per cent of the initial potential energy, collapse (thermal energy at t = 1.2 at least 5 times the initial one).
- `polytrope_3d`: an n = 1 polytrope (the star of AREPO's `polytrope_1d_spherical`) of radius 0.2 at the centre of a
  periodic box of length 1, 48^3 cells. `check.py`: mass conservation; central density within 10 per cent and rms
  velocity below 10 per cent of the sound speed until t = 2 (about two free-fall times).

AREPO shifts the box randomly at every domain decomposition when self-gravity is on (section 16, item 17) and writes
`CenterOfMass` without undoing the shift, so that its `CenterOfMass` field is wrong in gravity runs by a constant
vector (found because AREPO failed `polytrope_3d`, whose checker uses `CenterOfMass`). The AREPO reference runs of
both tests are therefore made with `DO_NOT_RANDOMIZE_DOMAINCENTER` (`run_variant_both.py --arepo-only`, run
directories `arepo/run/variants/<test>_norand`). GADGET-4 shifts the box only with `RANDOMIZE_DOMAINCENTER`, which was
refused with cells until decision 36 (section 30) and is not set in these tests.

| Test | AREPO | GADGET-4 | Comparison |
|------|-------|----------|------------|
| `polytrope_3d` | pass | pass | central density at t = 0.5, 1, 1.5, 2: 0.92485, 0.87659, 0.88302, 0.86824 (AREPO) and 0.92483, 0.87740, 0.88364, 0.86873 (GADGET-4); snapshots differ by 1.8e-4 (density, L1) at t = 0.5 and 2e-2 (internal energy) at t = 2 |
| `evrard_3d` | fails the energy criterion only | fails the energy criterion only | energies at t = 1.2: thermal 1.42279 / 1.42302, kinetic 0.09378 / 0.09338, potential -1.74765 / -1.74568; total energy changes by 0.3526 / 0.3535 of the initial potential energy (section 17, item 15); radial profiles of density, radial velocity and internal energy agree to 0.04 to 1 per cent (median over radius), up to 13 to 22 per cent at the shock front at t = 1.2 |

The differences between the codes are those of the two gravity solvers (GADGET-4's tree and Ewald summation against
AREPO's), which this port keeps (section 16, item 3): at t = 0 the potentials of the two codes differ by 0.9 per cent
(rms over the cells), the size of the self-potential of a cell, which one code includes in the potential it writes and
the other does not. Forces are not affected by that term.

22.3 Further checks
-------------------

| Check | Result |
|-------|--------|
| SPH regression `G2-gassphere` (switch off, 4 ranks) | 16 of 16 snapshots bitwise identical |
| plain `make`: 3D with PM, N-GenIC, `GENERATE_GAS_IN_ICS`, `ADAPTIVE_HYDRO_SOFTENING`, static mesh and all outputs; 3D with FMM, hierarchical gravity, HLLC and refinement | build |


23. M7: refinement and derefinement
===================================

Done 2026-11-20.

23.1 What was ported
--------------------

| AREPO file (`src/`) | GADGET-4 file (`src/`) | Content |
|---------------------|------------------------|---------|
| `mesh/refinement.c` | `mesh/refinement.cc` | driver, preparation (smallest neighbour volume), moving collisionless particles out of the way |
| `mesh/criterion_refinement.c`, `criterion_derefinement.c` | same names, `.cc` | target-mass, Jeans and volume criteria |
| `mesh/voronoi/voronoi_refinement.c` | `mesh/voronoi/voronoi_refinement.cc` | splitting a cell; the volumes of the two parts from an auxiliary mesh |
| `mesh/voronoi/voronoi_derefinement.c` | `mesh/voronoi/voronoi_derefinement.cc` | dissolving a cell; its content goes to the neighbours in proportion to the volume they gain |
| `domain/domain_rearrange.c` (dissolved cells) | `domain/domain.cc`, `domain_rearrange_particle_sequence()` | dissolved cells are removed at the next domain decomposition |
| `init/init.c` (`ReferenceGasPartMass`, `TargetGasMass`; `calculate_maxid()`) | `mesh/mesh.cc`, `mesh/refinement.cc` | start-up of the refinement |
| `ngbtree/ngbtree.c`: `ngb_update_rangebounds()`, `ngb_finish_rangebounds_update()` | `mesh/refinement.cc` | a new cell enlarges the bounding boxes of the tree nodes that contain it |

Changes to existing GADGET-4 files (all behind `#ifdef VORONOI`): `All.MaxID` exists in refinement builds
(`data/allvars.h`); `tree::treebuild()` keeps the size of the tree when it allocates it again (`tree/tree.cc`; before,
it used `NumPart`, which bypassed the room for new cells and let new cells collide with tree nodes);
`ngbtree::update_velocities()` skips cells dissolved in the same step (marked -1 in the list of active cells, as in
AREPO; without this, ranks spun forever on the lock of a random node); `sim::run()` makes a domain decomposition when the
refinement asks for one (section 16, item 18).

23.2 Gate: `sedov_refine_3d`
----------------------------

AREPO's only examples with refinement form stars, which the tests of this port do not use, so the gate is a new test
(`~/mm-reference/extra-examples/sedov_refine_3d/`, `examples/sedov_refine_3d/`): `sedov_3d` with
`REFINEMENT_SPLIT_CELLS`, `REFINEMENT_MERGE_CELLS` and the mass criteria, the target mass 0.6 times the initial cell
mass (cells are split above 1.2 and merged below 0.3 initial cell masses). A first version with the target mass equal
to the initial cell mass merged 72 cells and split none in GADGET-4; the factor was lowered before AREPO was run.

| | AREPO | GADGET-4 |
|---|---|---|
| `check.py` (IDs unique, volumes and conservation to 1e-12, shock radius) | pass | pass |
| number of cells at t = 0, 0.01, 0.02, 0.03, 0.04 | 32768, 32953, 33379, 33948, 34516 | 32768, 32952, 33396, 33950, 34554 |
| cells per mass bin at t = 0.04 (in target masses: < 0.75, 0.75 to 1, 1 to 1.25, 1.25 to 1.5, 1.5 to 2, above 2) | 147, 1845, 2664, 839, 28856, 165 | 142, 1854, 2734, 828, 28841, 155 |
| density maximum at t = 0.04 | 1.877 | 1.876 |
| restart (interrupted at t = 0.021, resumed) | | all snapshots bitwise identical |
| run time (8 ranks) | 48 s | 38 s |

The derefinement decides with random numbers which of two neighbouring candidates is dissolved, so the two codes (and
runs on different numbers of ranks) cannot agree cell by cell; the cell counts and the mass distributions agree to
0.1 and a few per cent. A few cells stay above twice the target mass in both codes, because a cell is only split if it
is round enough (`can_this_cell_be_split()`).

23.3 Further checks
-------------------

| Check | Result |
|-------|--------|
| all tests of M3 to M5 with the M7 code | as before: `wave_1d`, `shocktube_double_1d`, `yee_2d`, `gresho_2d` pass and agree with AREPO to round-off; `sedov_3d` agrees to 5e-8 and fails the open criterion only (section 17, item 14) |
| `sedov_3d` on 1, 4 and 8 ranks | agree to 4e-8 (the 8-rank run had hung at start-up before the fix of section 22.1) |
| SPH regression `G2-gassphere` (switch off, 4 ranks) | 16 of 16 snapshots bitwise identical |
| plain `make` | the 8 stock examples, the 8 mesh examples, and the option sets of section 22.3; 2D with refinement and without face-angle regularization |

23.4 Points for the next milestones
-----------------------------------

- Refinement has run without gravity only; `JEANS_REFINEMENT` and refinement together with gravity are first
  exercised in M8 (cosmological box).
- `REFINEMENT_VOLUME_LIMIT` is built but has not run.


24. M8: comoving integration
============================

Done 2026-11-20.

24.1 What changed
-----------------

The comoving terms of AREPO's solver were ported with the solver (M3 to M7) and are unchanged. `mesh_init()` no longer
stops cosmological runs with gas. It now counts the cells anew at start-up: with `GENERATE_GAS_IN_ICS`, upstream
GADGET-4 counts the generated gas twice (in advance, when the initial conditions are read or made by N-GenIC, and again
when the gas is generated); the wrong count of cells was only used in tests for "any gas" (the total of all particles, also
counted twice, was corrected after M12, section 30.2). `tools/arepo_to_gadget4.py` drops AREPO's
`DO_NOT_RANDOMIZE_DOMAINCENTER` (GADGET-4 shifts the box only with `RANDOMIZE_DOMAINCENTER`), so that test definitions can
carry it for AREPO. Refinement now splits as many cells as fit into the free storage and leaves the others for their
next active step (section 16, item 18), instead of stopping the run.

24.2 Gate: `zeldovich_3d`
-------------------------

New test (`~/mm-reference/extra-examples/zeldovich_3d/`, `examples/zeldovich_3d/`): a gas-only Zel'dovich pancake in an
Einstein-de Sitter universe, box 64 Mpc/h, 32^3 cells, caustic at z = 1, from z = 50 to 0, TreePM gravity; outputs at
a = 0.251, 0.398 (amplitudes 0.50 and 0.80 of the caustic) and 1. The Lagrangian grid carries random offsets of 1e-3 cell
sizes: on the exact lattice (which y and z keep for ever in this test) nearly every in-sphere test of the Delaunay
construction is degenerate and needs GMP arithmetic, which made the mesh construction about ten times slower (a first
run did not reach the first output in 30 minutes).

| | AREPO | GADGET-4 |
|---|---|---|
| L1 error density / x-velocity at a = 0.251 | 0.0356 / 0.0216 | 0.0355 / 0.0225 |
| L1 error density / x-velocity at a = 0.398 | 0.119 / 0.030 | 0.120 / 0.032 (density above the tolerance in both, section 17, item 16) |
| growth amplitude from the displacements of the cells at a = 0.251 / 0.398, relative to the analytic one | 1.0009 / 1.0023 | 1.0015 / 1.0030 |
| largest density at a = 1 (after the caustic), in units of the mean | 54.9 | 58.3 |
| run time (8 ranks) | 183 s | 242 s |

Snapshots of the two codes differ by 9e-4 (density, L1) at a = 0.251, 2.7e-3 at a = 0.398 and 9 per cent at a = 1
(after the caustic, in the shocked pancake).

24.3 Further checks
-------------------

| Check | Result |
|-------|--------|
| cosmological box with gas made by `GENERATE_GAS_IN_ICS` from N-GenIC (32^3 dark matter and 32^3 cells, 50 Mpc/h, TreePM, z = 63 to 3, 8 ranks, 6 minutes) | runs; gas mass conserved exactly; IDs of cells and dark matter unique and disjoint; density contrast 65 at z = 3 |
| the same with mass-based refinement and derefinement | 51 cells split, 137 merged, IDs unique, gas mass conserved exactly |
| restart of that run (interrupted at z = 6.9) | all later snapshots bitwise identical |
| `zeldovich_3d` at 16^3 cells | growth amplitude 1.007 / 1.011, density L1 0.044 / 0.10, velocity L1 0.046 / 0.042 |

24.4 Points for the next milestones
-----------------------------------

- The zoom test with adiabatic gas (`cosmo_zoom_adiabatic_3d`) is the user's (plan, M8); it needs
  `REFINEMENT_HIGH_RES_GAS`, which is not ported (plan, D2: later or undecided).



25. M9: interface for baryon models
===================================

Done 2026-11-21. The gate of the cooling box passes with the criteria decided by the user (decision 20); open gravity
was added on the user's decision (decision 21, section 25.6).

25.1 What was ported or changed
-------------------------------

- **Passive scalars** (AREPO: `hydro/scalars.c` and the `MAXSCALARS` branches of the solver). `PASSIVE_SCALARS=<n>` gives
  each cell n scalars per unit mass (`PScalars`, primitive) and their products with the mass (`PConservedScalars`,
  conserved), read from and written to the field `PassiveScalars`. All of AREPO's `MAXSCALARS` code is ported: upwind face
  values with the mass flux (`face_set_scalar_states_and_fluxes()`, with AREPO's normalisation of species), time and space
  extrapolation with limited gradients (the scalars are entries of the gradient table), the flux limiter, the flux list,
  the exchange of primitive variables, the update of the primitive variables, the split of a cell in the refinement and
  the distribution of a dissolved cell in the derefinement, and the scaling when a star is spawned. AREPO's global table
  of the scalars (`N_Scalar`, `scalar_elements[]`, `ScalarIndex`) stays global (declared in `data/cell_data.h`), because
  code outside the solver class needs it; `voronoi::init_scalars()` fills it before the gradients are registered, at
  start-up and when restart files are read.
- **Cooling and star formation for cells** (GADGET-4's `cooling_sfr`, section 16, item 19). The module calls three
  functions that now exist for cells as well: `get_utherm_from_entropy()` returns `Utherm`; `set_entropy_from_utherm()`
  sets `Utherm` and changes `Energy` by `a² m Δu` (AREPO: `cool_cell()`); `set_thermodynamic_variables()` sets the
  pressure (AREPO: `set_pressure_of_cell()`, which now calls it). The only other changes to the module, all behind
  `VORONOI`: the SPH-only `DtEntropy` is not touched for cells, the metal yield goes into the conserved metal mass (below),
  and a spawned star scales momentum, energy and scalars of its cell. Star
  formation turns cells into stars at the start of a synchronization point, before the mesh is built
  (`sim::calculate_non_standard_physics_prior_mesh_construction()`, AREPO's place and name); for SPH it stays at the end
  of the step. Both orders use the star formation rate computed at the start of the step that has just ended.
  `voronoi::remove_cells_converted_into_stars()` then does what AREPO does in `convert_cell_into_star()` and
  `make_star()`: it removes the connections of the cell and takes it out of the hydrodynamical time bins; the list of
  active cells is compacted, because GADGET-4's loops over it do not skip removed entries. The volume of the cell goes to
  its neighbours when the mesh is built; the star stays in the gas part of the particle array until the next domain
  decomposition, where GADGET-4 moves it out, and the mesh code skips it as AREPO's does (type check). With
  `STARFORMATION`, the hydrodynamical timestep is limited to 0.1 of the gas consumption time (AREPO's `USE_SFR` branch),
  the refinement splits the star formation rate with the mass, the star formation rate per time bin (`TimeBinSfr`, used
  for `sfr.txt`) moves with a cell that changes its time bin (AREPO's `timebin_move_sfr()`), and the metallicity is an
  advected scalar (item 20). Because star formation now acts between the two flux half-steps, when the conserved metal
  mass of a cell already contains the fluxes of the first half-step, the metal yield is added to the conserved metal mass
  of a cell (and to its metallicity), instead of the metal mass being set from the metallicity as for SPH particles; a
  star takes the metal mass fraction of its cell. Star formation in 1D and with `VORONOI_STATIC_MESH` is refused (the 1D
  mesh needs all particles of the gas part to be cells, and a static mesh would keep a cell turned into a star).
- **Solver-neutral accessors** (`hydro/gas_access.h`, section 13.1, items 1 and 2): `gas_get_utherm()`,
  `gas_set_utherm()`, `gas_add_utherm()`, `gas_get_density()`, `gas_get_pressure()`, `gas_get_sound_speed()`,
  `gas_get_size()` (smoothing length or cell radius), `gas_scale_mass()` (removes a fraction of the mass at fixed specific
  quantities), `gas_add_momentum()` (with the matching change of the total energy of a cell), and
  `gas_update_tree_bounds()`, which a model must call (on all ranks) after it has kicked or heated gas elements outside
  their active step, so that the velocity and sound-speed bounds of the neighbour tree include them; it uses a new public
  function of the neighbour tree, `ngbtree::update_velocities_of_list()`, built from the calls of `update_velocities()`
  and not used by GADGET-4's own code. They compile in both builds; the `hydro` build directory now exists in SPH builds
  as well, for the checks of these headers.
- **Generic neighbour search** (`hydro/gas_ngb_search.h`, item 4): a class template on GADGET-4's generic communication
  pattern; a model supplies its input and output structures and a function that is called for every gas element within
  the search radius, on the rank that stores it (so that it may change it). The node test is that of the SPH density loop
  (periodic and non-periodic boxes); search spheres that reach other ranks are exported as in `TREE_BASED_TIMESTEPS`.
  `run()` first resets the top-level leaves of ranks on other shared-memory nodes, which an SPH loop may have left
  pointing to fetched tree nodes (as the SPH density loop does at its start); this path needs more than one compute node
  and is not tested here.

25.2 Gate: passive scalars
--------------------------

Two new tests (`~/mm-reference/extra-examples/`), run with AREPO and GADGET-4 on the same initial conditions. The limits
of `scalar_advection_2d` for phase and amplitude were set from AREPO's runs before GADGET-4 was run.

`scalar_advection_2d`: uniform flow with velocity (1, 0.5) in a periodic unit square (64² cells, 4 ranks); scalar 0 is a
wave 1 + 0.5 sin(2π(x + y)), scalar 1 is 1 everywhere; t = 0 to 2, after which the wave is back in place. With a moving
mesh the cells move with the gas, so the scalars are carried by the mesh; with a static mesh (`VORONOI_STATIC_MESH`) they
cross the faces with the fluxes.

| at t = 2 | AREPO | GADGET-4 | limit |
|---|---|---|---|
| moving mesh: phase error of the wave / amplitude ratio | 1.4e-9 rad / 1.000000 | 1.4e-9 rad / 1.000000 | 1e-6 / 0.9999 |
| static mesh: phase error / amplitude ratio | -6.80e-3 rad / 0.99633 | -6.80e-3 rad / 0.99633 | 1e-2 / 0.99 |
| conservation of mass and of mass times scalar (relative) | ≤ 3e-16 | ≤ 3e-16 | 1e-10 |
| largest deviation of scalar 1 from 1 | 0 | 0 | 1e-10 |
| difference of the scalars between the codes (L1) | | 1.2e-14 (moving), 3.5e-14 (static) | |

`scalar_refine_3d`: `sedov_refine_3d` (32³ cells, 8 ranks, cells split above 1.2 and merged below 0.3 initial cell masses)
with a dye (scalar 0 = 1 within 0.15 of the explosion centre) and a constant scalar.

| at t = 0.04 | AREPO | GADGET-4 |
|---|---|---|
| cells split / merged | 1751 / 3 | 1789 / 3 |
| conservation of mass and of mass times scalar (relative, every output) | ≤ 1e-16 | ≤ 1.1e-16 |
| largest deviation of scalar 1 from 1 | 0 | 0 |
| mass-weighted mean radius of the dye | 0.235680 | 0.235773 |

Both codes pass both checkers. (Derefinement draws random numbers, so the codes cannot agree cell by cell in the second
test.)

25.3 Gate: cooling box
----------------------

`cooling_box_3d` (new, `~/mm-reference/extra-examples/`): a periodic box of 10 kpc with gas at rest, n_H = 0.1 cm⁻³,
T = 1e6 K, 16³ elements on a lattice with random offsets of 1e-3 spacings, cooled by GADGET-4's cooling (collisional; no
UV background without comoving integration), the same fixed timestep (0.19 Myr) in both runs, 4 ranks; outputs every
3.06 Myr, and every 0.38 Myr during the runaway cooling; `run.py` runs SPH and mesh, `check.py` compares them.

| t [Myr] | T SPH [K] | T mesh [K] | difference | SPH with density matched: difference |
|---|---|---|---|---|
| 3.1 | 8.8161e5 | 8.8148e5 | -1.5e-4 | 3.9e-8 |
| 15.3 | 3.7253e5 | 3.7167e5 | -2.3e-3 | -1.7e-6 |
| 18.3 | 8.572e4 | 8.312e4 | -3.0e-2 (runaway, not tested) | 9.6e-4 |
| 21.4 | 1.0358e4 | 1.0356e4 | -2.0e-4 | 2.1e-5 |
| 48.9 | 9397.3 | 9396.9 | -4.8e-5 | 5.5e-6 |

The first version of the checker required 1 per cent agreement of the mean temperature at every output and failed at
18.3 Myr, inside the runaway cooling (section 17, item 17). The difference comes from the SPH density estimate, which is
0.109 per cent too low on this lattice (the mesh density is exact to 5e-7): with masses raised by that amount, the SPH run
agrees with the mesh run to 4e-8 to 2e-6 outside the runaway. With the criteria decided by the user (decision 20) the
gate passes: the cooling times (mean temperature below 1e5 K) are 18.261 Myr (SPH) and 18.248 Myr (mesh), 6.9e-4 apart
(limit 1 per cent), and at the 16 regular outputs outside the runaway the mean temperatures agree to 5e-5 to 2.3e-3 and
each run is uniform to 1.3e-3 (limits 1 per cent).

25.4 Further checks
-------------------

| Check | Result |
|-------|--------|
| star formation, `sfr_box_3d` (as the cooling box, n_H = 100 cm⁻³, GADGET-4's model; not a gate) | stellar mass fraction at 49 Myr: SPH 0.4451, mesh 0.4449, agreeing to 0.25 per cent at every output; 1825 of 4096 cells turned into stars; gas plus stellar mass conserved to 3e-16 in both |
| the same with refinement (cells split above 0.9 initial masses), one passive scalar | 4096 cells split into 8192, 3543 turned into stars; stellar fraction 0.431; mass conserved to 3e-16 |
| the same with a target mass 1000 times too small (by mistake) | refined to 1.6 million cells in 88 steps with star formation running, without error |
| restart, interrupted twice: `scalar_refine_3d` (8 ranks) and `sfr_box_3d` mesh (4 ranks) | all later snapshots bitwise identical |
| SPH regression (`G2-gassphere`, switch off) | bitwise identical |
| SPH `sfr_box_3d` (cooling and star formation, switch off) against a build of the previous commit | bitwise identical |
| `wave_1d`, `yee_2d`, `sedov_refine_3d`, `zeldovich_3d`, `evrard_3d` again, on their earlier initial conditions | identical to the earlier runs (L1 difference 0) |
| review of the M9 changes by five independent reviewers (scalars against AREPO, star formation for cells, SPH safety and project rules, the two headers, start-up/I/O/restart), each finding checked by a second, adversarial reviewer | 7 findings confirmed and fixed: metal mass rebuilt from a stale metallicity (found by three reviewers), `TimeBinSfr` not moved with the time bin, `VORONOI_STATIC_MESH` with star formation, tree bounds after kicks of inactive elements, fetched top-level leaves in multi-node SPH runs, a missing header guard in `defines_extra`, a stale sentence in the option documentation; 6 findings refuted |
| metal conservation (scratch build with `METAL_YIELD` 0; `sfr_box_3d` with a compressive flow of 200 km/s and a metallicity gradient) | total metal mass of gas and stars: changes by up to 2.2 per cent before the fix, conserved to 2e-16 after it |
| `TimeBinSfr` against the sum of the cell rates at every step (same run, temporary check) | up to 1.0 per cent apart before the fix, 8e-16 after it |
| `gas_ngb_search` against a brute-force search over all ranks (temporary test code, not committed): SPH `G2-gassphere` (non-periodic, 4 ranks, 42 neighbours per centre) and `scalar_refine_3d` (periodic, 8 ranks, after 0, 7 and 40 steps with refinement) | neighbour counts and the elements found exact, mass sums to 6e-16 |

25.6 Open gravity in the periodic box of the cells (decision 21)
---------------------------------------------------------------

`GRAVITY_NOT_PERIODIC` (AREPO's name) makes gravity open while the cells stay periodic, as in AREPO: positions,
drift, domain, tree build and mesh are unchanged; the gravity code takes the true difference of two stored positions
instead of the nearest periodic image (two new functions in `data/intposconvert.h`, `open_gravity_intpos_to_pos()` and
`open_gravity_intpos_to_absolute_intdist()`, called at the five gravity sites: particle and node interactions and the
safety box of the tree walk, `gravtree/gwalk.cc`; direct summation, `gravity/grav_direct.cc`; the reference sum of
`FORCETEST`, `gravity/grav_forcetest.cc`), and the Ewald correction is off (`gravity/gravity.cc`, `main/begrun.cc`,
`grav_forcetest.cc`). All changes are behind `#ifdef GRAVITY_NOT_PERIODIC`. AREPO's `GRAVITY_NEAREST_X(x) = x` does the
same. The approach needs no tree change, because GADGET-4's root node covers exactly the box and is always opened, so that
no node straddles a face (`LONG_X_BITS` stays excluded under `VORONOI`, and `RANDOMIZE_DOMAINCENTER` with
`GRAVITY_NOT_PERIODIC`). `PMGRID` and FMM are
refused (the periodic PM and the FMM's Ewald terms would need their own changes; GADGET-4's non-periodic PM cannot work in a
filled periodic integer range), and so is comoving integration (AREPO's 'big sphere' term is not ported).
`GRAVITY_TALLBOX` is now refused with `VORONOI`, because it makes the shared distance function non-periodic in one
dimension, also for the mesh. The translator maps AREPO's `GRAVITY_NOT_PERIODIC` with `PeriodicBoundariesOn 0` to
`PERIODIC` with `GRAVITY_NOT_PERIODIC`. Deviation: section 16, item 22.

Gate: `evrard_open_3d` (new, also in `examples/`): `evrard_3d` moved by (-1, -1, -1) and wrapped, so that the sphere lies
off the centre of the box and about 1000 cells feel open gravity differently from periodic gravity by more than 10 per
cent. AREPO with `GRAVITY_NOT_PERIODIC`, `PeriodicBoundariesOn 0` and `DO_NOT_RANDOMIZE_DOMAINCENTER`; 8 ranks. The limits
of the force test were set from AREPO's run before GADGET-4 was run.

| | AREPO | GADGET-4 | limit |
|---|---|---|---|
| accelerations at t = 0 against an open direct summation over all cells: median / 99th percentile of the relative error | 7.1e-4 / 2.2e-3 | 5.0e-4 / 1.7e-3 | 3e-3 / 1e-2 |
| cells closer to the open than to the periodic (minimum-image) sum, of those 999 where the two differ by more than 10 per cent | 999 | 999 | all |
| largest change of the total energy relative to \|E_pot(0)\| | 0.2340 | 0.2346 | within 0.01 of AREPO |
| thermal energy at t = 1.2 relative to t = 0 | 28.24 | 28.25 | at least 5 |
| run time (8 ranks) | 186 s | 247 s | |

Negative control: the same run with periodic gravity fails the force test (median 1.7e-2, 99th percentile 1.7, no cell
closer to the open sum). SPH regression bitwise identical. AREPO's `galaxy_merger_star_formation_3d`, the example that
uses `GRAVITY_NOT_PERIODIC`, still cannot be run: it needs `CELL_CENTER_GRAVITY`, `NODEREFINE_BACKGROUND_GRID`,
`ENFORCE_JEANS_STABILITY_OF_CELLS` and `MULTIPLE_NODE_SOFTENING`, which are not ported, and AREPO's star-formation model.

25.5 Points for the next milestones
-----------------------------------

- AREPO's own star-formation model (`star_formation/sfr_eEOS.c`, spawning stars of the target mass from cells) and its
  `SFR_KEEP_CELLS` are not ported (section 16, item 19); a model that should behave as AREPO's would need them.
- `gas_access.h` has no function that adds mass with given velocity, energy and scalars (stellar mass return, wind
  recoupling); it is to be added with the first model that needs it, with a test.
- FoF, SUBFIND and light-cones with cells: M10.


26. M10: analysis compatibility
===============================

FoF, SUBFIND, merger trees and light-cones work with cells. Decisions 23 to 26 (section 17) were taken by the user for
this milestone. The gate results and open points are in sections 26.2, 26.4 and 26.6.

26.1 FoF and SUBFIND
--------------------

GADGET-4's group finders read few gas data (section 13): the star formation rate, the specific internal energy and a start
radius for FoF's search for the nearest dark-matter particle. What needs care with cells is memory and particle order:
FoF and SUBFIND move the particles between tasks, allocate their own storage and give the particles back in another order.

- **Output with group finding** (`sim::create_snapshot_if_desired()`, as AREPO's `fof_fof()` in `fof/fof.c` and
  `savepositions()` in `io/io.c`): the output gradients (`UPDATE_GRADIENTS_FOR_OUTPUT`) are computed first, while the mesh
  of the synchronization point exists and the cells are in their order; then the mesh, the connectivity of the cells and
  the neighbour tree are freed (a cell dissolved by the derefinement must not be left at this point, as AREPO checks);
  after the output the time bins, the neighbour tree and the mesh of the synchronization point are built again, because the
  first half-step of the next step uses it. With `STARFORMATION`, GADGET-4's extra domain decomposition before FoF does
  not build the tree (it is built after the output). Without `FOF`, the output path is unchanged (the mesh is kept).
- **Start radius** of the search for the nearest primary particle (`fof/fof_nearest.cc`): the cell radius, as in AREPO
  (`fof_nearest.c` uses `get_cell_radius()`), through the new accessor `get_fof_nearest_start_radius()` (smoothing length
  in SPH; zero, i.e. a fraction of the linking length, for light-cone particles).
- **Group finding on a snapshot** (`RST_FOF`, `init.cc`): cells keep their specific internal energy (no conversion to
  entropy); the cell fields that the snapshot is written again with (volume, centre of mass, gradients, ...) are read if
  present (`READ_IF_PRESENT` for `RST_FOF` only, `snap_io.cc`), the others are derived (volume from mass and density,
  centre from the position, pressure and sound speed).
- **Refinement** (`mesh/refinement.cc`): `move_collisionless_particle()` no longer copies the SUBFIND data (`PS`). They
  exist only while the group finder runs, never during the refinement; AREPO copies them from a freed array (latent bug).
  In GADGET-4 the copy stopped the code after the first FoF output (`PS` is then NULL) and read an uninitialised pointer
  before it.

26.2 Gate: `cosmo_box_adiabatic_3d`
-----------------------------------

AREPO's L8n32 initial conditions (7.5 Mpc/h, 32^3 dark-matter particles) with a gas cell added next to each particle
(`create.py`), adiabatic, refinement and derefinement, FoF and SUBFIND at z = 3, 2, 1, 0.5 and 0, run by both codes on 8
ranks (AREPO with `DO_NOT_RANDOMIZE_DOMAINCENTER`); GADGET-4 takes 20 min, AREPO 14 min. The checker compares the
catalogues at every output with at least 5 groups of at least 100 dark-matter particles (decision 27):

| output | massive groups (G4/AREPO) | matched | median abs(dpos)/R200 (limit) | median dM200/M200 (limit) | central subhalo dM/M (limit) |
|--------|---------------------------|---------|-------------------------------|---------------------------|------------------------------|
| z = 3  | 8 / 8   | 8 / 8   | 0.159 (0.312) | 0.046 (0.071) | 0.076 (0.127) |
| z = 2  | 13 / 13 | 13 / 13 | 0.141 (0.247) | 0.041 (0.078) | 0.039 (0.069) |
| z = 1  | 15 / 15 | 15 / 15 | 0.061 (0.100) | 0.019 (0.074) | 0.041 (0.125) |
| z = 0.5| 16 / 17 | 17 / 17 | 0.119 (0.306) | 0.039 (0.090) | 0.053 (0.087) |
| z = 0  | 17 / 17 | 17 / 17 | 0.156 (0.290) | 0.040 (0.068) | 0.038 (0.055) |

The gas fractions of the matched groups and of the bound parts of their central subhalos agree to 0.002 to 0.007 (limit
0.02); the total mass is conserved to 1e-12. With the limits fixed before the first run (0.1, 0.05, 0.05) the run failed
at four outputs in the positions and at two in the subhalo masses, and in the sorted masses of the ten most massive groups at
z = 3 (0.126, limit 0.05). AREPO run on 6 ranks fails the same position and subhalo-mass limits against its own 8-rank run
(0.048 to 0.156 R200; 0.028 to 0.063). The offsets point in no common direction and grow as the groups get smaller (0.03
to 0.04 R200 for the groups of 1000 to 3000 particles, up to 0.66 R200 for those of 100 to 200): the potential minimum of
a small group moves with every small change of the particles. The top-ten failure at z = 3 comes from two FoF bridges
(GADGET-4's group of 217 particles is AREPO's groups of 118 and 89 particles, its group of 144 AREPO's of 107 and 25). The
dark-matter particles of the two codes differ by a median of 1.6 kpc/h at z = 3 (a quarter of the softening; AREPO against
AREPO: 0.004 kpc/h), as expected from two different TreePM codes at `ErrTolForceAcc` = 0.0025. The FoF linking lengths are
identical (46.88 kpc/h). The user decided (decision 27) to judge the run against AREPO's scatter envelope; with it the
gate passes.

26.3 Light-cones
----------------

Public AREPO has no light-cones; the code is GADGET-4's (`lightcone/`), used for cells as follows (decision 23):

- **Crossing.** A cell is recorded where its mesh-generating point crosses the light-cone: the crossing test uses the
  velocity with which the drift moves the point, the vertex velocity, and the velocity stored for the entry is momentum
  over mass (the fluid velocity; in the middle of the step, see section 8). Cells dissolved by the derefinement (mass zero)
  are skipped. `lightcone::lightcone_particle_velocities()` returns the two velocities (both `P.Vel` for all other
  particles); `drift_particle()` passes them to the crossing test.
- **Buffers (decision 26, both builds).** GADGET-4 enlarges a light-cone buffer when an entry does not fit, wherever the
  entry is created, and shrinks it after an output or a binning of the mass maps. The buffers are movable memory blocks;
  with fixed blocks behind them (e.g. the shared-memory arrays of the neighbour tree) the resize stops the code
  ("behind block=... there are subsequent non-movable allocated blocks"). Now all particles are drifted at the beginning of
  every step, right after the active time bins are marked and before any other function drifts particles
  (`sim::drift_all_particles_into_lightcone()`; GADGET-4 did this with `LIGHTCONE_MASSMAPS` and
  `LIGHTCONE_PARTICLES_GROUPS` only). The entries this drift will create are counted first
  (`lightcone_buffers_too_small()`, with the tasks to which the next binning of the mass maps sends them); if a buffer is
  too small, the neighbour tree is freed, the buffer enlarged, the particles drifted and a domain decomposition done (the
  neighbour tree cannot be rebuilt for particles that have left their domain). Buffers are shrunk only at domain
  decompositions (`lightcone_resize_buffers()`), and never below the size the count of the present step needs (for the
  mass maps including the entries the next binning imports from other tasks). Drifting all particles at every step changes SPH light-cone runs at the
  level of round-off (the drift of a particle is split differently) and costs a little time.
- **Light-cone groups (decision 24, both builds).** `LIGHTCONE_PARTICLES_GROUPS` with gas failed in unmodified GADGET-4:
  the domain decomposition and FoF treat type 0 as particles with gas data (`SphP`), which the light-cone particles do not
  have. The templated code now asks `has_hydro_data(n)` (type 0 for the simulation particles, never for light-cone
  particles); FoF's start radius is zero for them. `Lp.TotNumGas`, which decides the linking length
  (`fof_get_comoving_linking_length()`), was never set; it is set to `Sp.TotNumGas` before the group finding. The
  neighbour tree (with `VORONOI` also the mesh and the connectivity)
  is freed around the group finding on the light-cone particles, whose storage is resized, and built again after it. The
  list `numlist` of the light-cone ID assignment had `Lp.NumPart` instead of `NTask` entries (out of bounds with fewer
  entries than tasks).

26.4 Gate: `lightcone_3d`
-------------------------

The Zel'dovich pancake of `zeldovich_3d` (EdS, 64 Mpc/h, 32^3 gas elements, z = 50 to 0) with a particle light-cone (an
octant from a = 0.95, the full sky from a = 0.966) and full-sky mass maps (Nside 16, shells of 25 Mpc/h to z = 0.031),
snapshots at the last eight top-level steps; run with the mesh and, as the control, with SPH (AREPO has no light-cones;
4 ranks). `check.py` (decision 28):

| criterion | mesh | SPH | limit |
|-----------|------|-----|-------|
| C1 largest abs(abs(x) - R(a)) of 0.81 million entries | 1.3e-2 Mpc/h | 5.0e-3 Mpc/h | 0.05 |
| C2 images recorded twice | 0 | 0 | 0 |
| C3 missing / extra images in the four snapshot intervals of the full-sky cone | 0 / 0 | 0 / 0 | 0 |
| C4 largest deviation from the interpolation between snapshots | 6.9e-5 Mpc/h | 1.4e-5 Mpc/h | 1e-4 |
| C5 largest relative difference of a mass-map shell and its entries | 2.2e-16 | 1.7e-15 | 1e-5 |

Negative control: the mesh run with the crossing computed with the fluid velocity instead of the vertex velocity (a
temporary build) fails C4 with 8.3e-2 Mpc/h, and C2 and C3 (cells recorded twice or not at all).

The light-cone buffers start at 10 per cent of the particle storage and are enlarged several times during the run. The
setup needed corrections before its first complete run: GADGET-4 refuses output lists spaced more finely than
`MaxSizeTimestep`, while its top-level step is the largest power-of-two subdivision below it, so `MaxSizeTimestep` is set
1e-6 above the step and the listed times slightly wider apart (they are moved back onto the grid). The checker was
corrected after the first runs (decision 28): replicas labelled with floor(x / L) gave two images of a particle that wraps
at a face during its crossing step the same label; the outermost mass-map shell begins at a = 0.9669, before the first
full-sky cone (from 0.97); and GADGET-4's comoving distance, interpolated in a table of 1000 points in ln a, is up to
1.7e-3 Mpc/h smaller than the analytic one, which put up to 28 entries per interval into the neighbouring interval in both
runs. The first run also found the bug of section 26.3 (entries created by `make_list_of_active_particles()` before the
count).

Light-cone groups with gas (`LIGHTCONE_PARTICLES_GROUPS`, decision 24) were run as a smoke test in both builds (the same
box from the first snapshot, FoF on the gas): seven light-cone group catalogues, the light-cone buffers enlarged twice.
(GADGET-4's linking length assumes dark matter as the primary type: with gas as the primary type and `OmegaBaryon` equal
to `Omega0` it is infinite, so the smoke test sets `OmegaBaryon` to 0.)

26.5 Merger trees
-----------------

No change for cells (decision 25: a cell created by refinement inherits `PrevSubhaloNr`, `PrevSizeOfSubhalo` and
`PrevRankInSubhalo` of its parent; refinement is the only process that creates IDs, from `All.MaxID`). New: the refinement
stops if new IDs would exceed `ID_MAX` (the bit above marks formerly most-bound particles). Decision 26: the
post-processing of the descendants (`mergertree/postproc_descendants.cc`) left `PrevSubhaloNr` and `PrevSubhaloLen`
uninitialised for particles without a match in the previous output; they are set to "none".

26.6 Gate: `mergertree_box_3d`
------------------------------

The box of section 26.2 to a = 0.5 with 16 outputs, FoF, SUBFIND and `MERGERTREE`, run with the mesh (with refinement and
derefinement), with SPH and with dark matter only on the same initial conditions (4 ranks), the trees built afterwards
(restart flag 8). `check.py` (decision 29): A. in each run the trees hold every subhalo of the catalogues once (533, 675
and 394 subhalos in 77, 86 and 58 trees), no descendant is earlier than its progenitor, every progenitor points to its
descendant and the main progenitor is among the progenitors: passed. B. The three most massive subhalos at a = 0.5 have
matching subhalos in the other two runs; along the main branches, at every output with at least 50 dark-matter particles,
the mesh progenitor shares at least 0.705, 0.777 and 0.788 of its dark matter with the closer control (limit 0.5), and the
branch lengths agree to one output. For the most massive subhalo the SPH tree follows the other progenitor of a merger of
two progenitors of 114 and 105 particles between the outputs 6 and 7 (GADGET-4 chooses the main progenitor by the most
bound particles, not by mass); the mesh and dark-matter-only branches agree at every output. C. Every subhalo of at least
50 particles at the outputs 0 to 14 has a descendant, in the mesh and in the SPH run.

26.7 Further checks
-------------------

| check | result |
|-------|--------|
| catalogue on the fly (8 ranks) against the group finding on the same snapshot (`RST_FOF`, 4 ranks), last output of `cosmo_box_adiabatic_3d` | all 55 groups and 56 subhalos matched one to one; lengths per type and most-bound IDs identical; all properties equal to 1.4e-12 (groups of equal length are listed in another order) |
| restart across a FoF output (box of 26.2 to a = 0.4, stopped right after the first output, resumed; 8 ranks) | all snapshots and catalogues bitwise identical to the uninterrupted run (after the fix of `MinEgySpec` at restarts, section 12) |
| the same run without `FOF`/`SUBFIND` | snapshot at the first output bitwise identical; afterwards the runs differ by amplified round-off (dark-matter particles at a = 0.333: median 7e-4 kpc/h, rms 0.6 kpc/h; AREPO against AREPO on 6 and 8 ranks at the same time: 0.027 and 22 kpc/h). The mesh, the neighbour tree and the time bins are built anew after the group finding, the mesh without the connectivity list. AREPO's runs with and without FoF differ as well: `fof_fof()` makes an extra domain decomposition before the group finding |
| light-cone groups with gas (`LIGHTCONE_PARTICLES_GROUPS`), SPH and mesh | run to the end; seven light-cone group catalogues each (section 26.4) |
| SPH regression (`G2-gassphere`, 4 ranks) | bitwise identical to the baseline |

26.8 Points for the next milestones
-----------------------------------

- With `LIGHTCONE`, all particles are drifted at every synchronization point (in SPH builds too); the cost is to be
  measured in M12.
- The light-cone linking length of GADGET-4 is computed from the mean mass of the light-cone particles of the primary
  type; with cells as the primary type it varies slightly (cell masses differ), and with gas as the primary type in a run
  with `OmegaBaryon` equal to `Omega0` it is infinite (GADGET-4's formula assumes dark matter).
- Converting or rearranging snapshots (`RST_CONVERTSNAP`, `RST_SNPREARRANGE`) writes the derived cell fields (volume,
  gradients, ...) as zeros, as GADGET-4 does for its derived SPH fields; only `RST_FOF` reads them back.


27. M11: optional features
==========================

Scope decided by the user (decisions 22 and 31): `ONEDIMS_SPHERICAL`, `OPTIMIZE_MEMORY_USAGE` and
`REFINEMENT_HIGH_RES_GAS`; MHD follows as milestone M11b.

27.1 `ONEDIMS_SPHERICAL`
------------------------

A spherically symmetric 1D mesh (AREPO: `mesh/voronoi/voronoi_1d_spherical.c`, ported as
`mesh/voronoi/voronoi_1d_spherical.cc`). The x-coordinate is the radius; cells are shells between the midpoints of their
neighbours, with face areas 4 pi r^2 and volumes 4/3 pi (r_2^3 - r_1^3). The inner boundary at `CoreRadius` is reflective:
the mirror point of the innermost cell lies at 2 `CoreRadius` - r_0, and its velocity and vertex velocity are reversed in
the face states (the `ONEDIMS_SPHERICAL` branches of AREPO's `face_boundary_check()` and `face_boundary_check_vertex()`;
the first version of the port lacked them, and the inner face let mass in, see 27.4). The outer boundary is the mirror
point of the outermost cell at 2 `BoxSize` - r_N. Also ported: the geometric source term of the pressure in the radial
momentum (`apply_spherical_source_terms()`), the term 2 p / (rho r) in the time extrapolation of the face states, zero
gradients in the boundary cells, no periodic wrap of the radial offset to a face, and the check that keeps the innermost
point outside `CoreRadius` (`validate_vertex_velocities_1d()`). The self-gravity is AREPO's monopole of the cells plus
`CoreMass` (`gravity_monopole_1d_spherical()`, AREPO: `gravity/grav_external.c`), called by GADGET-4's gravity driver in
place of the tree (`sim::gravity()`), without the gravitational constant, which the driver multiplies in; with
`EVALPOTENTIAL` the driver does not add the tree's self-interaction term to it, so that the potential is AREPO's monopole;
no Ewald tables are computed (`FORCETEST` and `ALLOW_DIRECT_SUMMATION`, whose direct summation AREPO would use for few
active cells without the gravitational constant, are refused). New in the port: the half-width of a shell is stored with the faces (`ShellHalfWidth`), because the port's
cell radius (`get_cell_radius()`, used for the timestep, adaptive softening and FoF) knows only the cell data, while
AREPO's reads the faces of the mesh; the values are the same. One MPI rank, `FORCE_EQUAL_TIMESTEPS`; `PMGRID`, `FMM` and
`GRAVITY_NOT_PERIODIC` are refused. Since the coverage tests after M12 (section 30.3), `VORONOI_STATIC_MESH` is required: run
as a moving mesh, AREPO's `polytrope_1d_spherical` stops in both codes with the same negative timestep.

27.2 `OPTIMIZE_MEMORY_USAGE`
----------------------------

AREPO's option (65 places): the points of the tessellation do not store their mapped coordinates (`xx`, `yy`, `zz`, `ix`,
`iy`, `iz`); the exact and quick geometric predicates of the 3D mesh compute them with `get_integers_for_point()` when
they need them (AREPO's 15 branches of `voronoi_3d.c` in the same functions of `voronoi_3d.cc`, matched line by line, and
`get_integers_for_point()`, an inline function of AREPO's `voronoi.h`), and the mesh construction and the refinement do
not store them. Faces and circumcentres become `MyFloat`, which is `double`
with `DOUBLEPRECISION=1`. The point shrinks from 96 to 48 bytes. As in AREPO, the option cannot be used in 2D (AREPO's
`voronoi_2d.c` reads the stored coordinates; the port refuses the combination).

27.3 `REFINEMENT_HIGH_RES_GAS`
------------------------------

For zoom simulations: only flagged cells are refined and derefined (AREPO: `criterion_refinement.c`,
`criterion_derefinement.c`). The flag `AllowRefinement` (read from the initial conditions if present, written to snapshots)
is set at the start for gas of the initial conditions lighter than 1.2 `ReferenceGasPartMass` (AREPO: `read_ic.c`), and for
gas made by `GENERATE_GAS_IN_ICS` from dark matter of type 1 (GADGET-4's generation in `init.cc`, which, as AREPO's, moves
the flags of gas already present with the particles; AREPO copies them upwards, which overwrites flags before they are
copied if fewer cells are added than present, the port downwards); each split adds 2 to it
in both cells (a generation counter). The mass of high-resolution gas (`HighResMass`, written as `HighResGasMass`) starts
as the mass of the flagged cells and is advected with the mass flux as the first passive scalar (AREPO: `scalars.c`); the
mean mass that defines the target gas mass (with `ReferenceGasPartMass` 0) is taken over the flagged cells. The group
finding on a snapshot (`RST_FOF`) reads `HighResGasMass` back, because it writes the snapshot again. Not ported:
the uses of the high-resolution mass in AREPO's SUBFIND and star formation (section 16, item 24).

27.4 Gates
----------

| test | criterion | result |
|------|-----------|--------|
| `polytrope_1d_spherical` (AREPO's example, 256 shells, 1 rank) | AREPO's `check.py` (L1 of density, velocity, energy within r < 0.7 below 1e-3 at every output) | passed, with the same L1 values as AREPO's run (largest 1.3e-4); the two codes agree to 1.5e-13 at all 8 outputs |
| `OPTIMIZE_MEMORY_USAGE`: `sedov_3d` and `sedov_refine_3d` (8 ranks), `wave_1d` | with and without the option | bitwise identical in GADGET-4; `sedov_3d` also bitwise identical in AREPO with and without it, and GADGET-4 with the option against AREPO with the option as without (L1 below 5e-8 at the end); the array of points shrinks from 0.87 to 0.44 MB |
| `sedov_highres_3d` (new, 8 ranks): a blast in a box of two resolutions, 16384 light cells (mass m) in the left half and 8192 heavy ones (2 m) in the right half, `ReferenceGasPartMass` m | C1 conservation and volumes to 1e-12; C2 the 8192 heavy cells never split or merged, flags odd, new cells >= 3; C3 total high-resolution mass conserved to 1e-12; C4 against AREPO: cells within 1 per cent, split cells within 5 per cent, high-resolution mass in the heavy cells within 5 per cent (or 1e-3 of the total) | passed in both codes; cells 26329 / 26281 at the end, split cells 3511 / 3410, high-resolution mass in the heavy cells 1.597e-3 / 1.613e-3 |
| negative control of `sedov_highres_3d` (GADGET-4 without the option) | | all 8192 heavy cells split at once (8376 new cells at t = 0.01 instead of 190) |
| `sedov_refine_3d` with `REFINEMENT_HIGH_RES_GAS` (all cells flagged) | against the run without the option | bitwise identical; the high-resolution mass equals the cell mass exactly |

The first run of `polytrope_1d_spherical` failed AREPO's checker (L1 1.3e-3 to 1.6e-3): comparing both codes step by step
showed that only the innermost cell differed after the first step and that AREPO conserved the total mass exactly; the
missing reflection of the inner mirror point (27.1) had let 1e-7 of mass in per step.


28. M11b: magnetohydrodynamics
==============================

Scope decided by the user (decision 31): AREPO's ideal MHD, with AREPO's `alfven_wave_1d` and `current_sheet_2d` as gates
(`mhd_shocktube_1d` needs reflective boundaries, which are not ported).

28.1 What was ported
--------------------

| AREPO | GADGET-4 | content |
|-------|----------|---------|
| `hydro/riemann_hlld.c` | `hydro/riemann_hlld.cc` (new) | the HLLD Riemann solver with its HLL and Lax-Friedrichs fall-backs, unchanged; `godunov_flux_3d_hlld()` is a member of class voronoi |
| `hydro/mhd.c` | `hydro/mhd.cc` (new) | the cosmological source term of the magnetic energy, `do_mhd_source_terms_first_half()` and `..._second_half()`, called where AREPO's `run()` calls them: after the update of the primitive variables that closes a step (`sim::do_hydro_step_second_half()`) and before the gradients of the next step (`sim::do_hydro_step_first_half()`); both end with an update of the primitive variables, as in AREPO |
| `hydro/finite_volume_solver.c` | `hydro/finite_volume_solver.cc` | states with the magnetic field (and its divergence with `MHD_POWELL`), its time extrapolation (induction equation and Lorentz force) and spatial extrapolation (without the normal component in 1D), rotation into the frame of the face, the cosmological factors sqrt(a), the conversion of the fluxes to the lab frame and their rotation, the flux list, the Powell source terms of momentum, energy and field, and the mirroring of the field at the inner boundary of `ONEDIMS_SPHERICAL` |
| `hydro/update_primitive_variables.c` | `hydro/update_primitive_variables.cc` | B = BConserved / V; the magnetic energy is part of the total energy (thermal energy, energy floor, `LimitUBelowThisDensity`); the sound speed is the upper bound of the fast magnetosonic speed, also in the accessor `SphP.get_sound_speed()` that GADGET-4's code calls |
| `hydro/gradients.c`, `mesh/voronoi/voronoi_gradients_lsf.c` | `hydro/gradients.cc`, `mesh/voronoi/voronoi_gradients_lsf.cc` | gradients of the three components of the field; its curl (from the unlimited gradients) and its divergence (`compute_divergences()`, by Gauss' law over the faces); in 1D AREPO computes neither, and both stay zero |
| `mesh/set_vertex_velocities.c` | `mesh/set_vertex_velocities.cc` | the Lorentz force in the half-step acceleration of the mesh-generating points |
| `mesh/voronoi/voronoi_exchange.c` | `mesh/voronoi/voronoi_exchange.cc` | field (and divergence) of ghost cells |
| `mesh/voronoi/voronoi_refinement.c`, `..._derefinement.c` | `.cc` | a split cell keeps the mean field, the new cell gets it extrapolated with the gradient to its position; a dissolved cell gives its conserved field to its neighbours with the volume fractions |
| `time_integration/timestep.c` | `time_integration/timestep.cc` | `MHD_POWELL_LIMIT_TIMESTEP` |
| `init/init.c` | `mesh/mesh.cc` (`mesh_init()`) | BConserved from the field read from the initial conditions, the magnetic energy in the total energy, `MHD_SEEDFIELD` with the parameters `MHDSeedDir` and `MHDSeedValue` |
| `io/io_fields.c`, `io/io.c` | `io/snap_io.cc`, `io/snap_io.h`, `io/io.cc` | `MagneticField` (written in Gaussian units, read from initial conditions and snapshots if present, zero otherwise, as AREPO does; also from short legacy initial conditions of format 1, as in AREPO), `MagneticFieldDivergence`, `BfieldGradient` (`OUTPUT_BFIELD_GRADIENT`), with AREPO's units |
| `star_formation/starformation.c` | `data/simparticles.h` (`scale_conserved_variables_of_cell()`) | when a star takes part of the mass of a cell, the magnetic energy stays with the cell |
| `main/allvars.h`, `hydro/riemann_hllc.c` | `data/constants.h` | `MHD` requires `RIEMANN_HLLD`, which excludes `RIEMANN_HLLC` (AREPO's checks); new checks with explicit messages: `RIEMANN_HLLD` requires `MHD`, the other MHD options require `MHD` (section 16, item 25) |

The field is stored in Heaviside-Lorentz units (AREPO's convention): B^2 / 2 is the magnetic pressure. Not ported: AREPO's
magnetic properties of subhaloes and the Powell sums of `VERBOSE` (section 16, item 25), and the members `CurlB` of the
exchange and state structures, which AREPO neither sets nor reads. As in AREPO, `ONEDIMS_SPHERICAL` with `MHD` has no
geometric source terms of the magnetic field.

28.2 Gates
----------

| test | criterion | result |
|------|-----------|--------|
| `alfven_wave_1d` (AREPO's example, 32 cells, 1 rank) | AREPO's `check.py` (L1 errors against the analytic wave below 1e-4 / N^2 at every output) | passed, with AREPO's L1 values to all printed digits; with double-precision output in both codes, the transverse velocity and field (amplitude 1e-6) agree to 1e-20, density, energy and the longitudinal field to 6e-14 |
| `current_sheet_2d` (AREPO's example, 256^2 cells) | criteria fixed before the first run (`TODO_proposed.md`): C1 AREPO's `check.py` (magnetic energy above 0.7 of the initial value); C2 L1 differences to AREPO's 4-rank run of density, velocity, thermal energy and field at most 10 times those of AREPO's own 8-rank run; C3 the same for the magnetic energy | passed: magnetic energy 0.750 of the initial value at t = 4 (AREPO 0.789 on 4 ranks, 0.770 on 8); C2 ratios 0.93 to 1.19 at every output; C3 ratios up to 4.3 |

GADGET-4 needs about 32 minutes for `current_sheet_2d` on 4 ranks (AREPO 22), more than the limit of 30 minutes per test;
the 4-rank run was stopped at t = 3.5 and the gate was run on 8 ranks (18.5 minutes), compared with AREPO's 4-rank reference
(the setup change is recorded in `TODO_proposed.md`, before the results). The stopped 4-rank run lies within the same scatter
for the fields (ratios 0.81 to 1.21) and passes the checker; its magnetic energy differs from AREPO's by 2.0e-2 at t = 3, where
AREPO's two runs happen to differ by only 1.6e-3 (at t = 2.5 and 3.5 by 1.2e-2 and 1.3e-2). The extra time is in the ghost
search (3.3 times AREPO's), the exchange of cell data and fluxes (3 to 3.6 times), the tree-based timesteps and the gradients
(section 15 and M12).

The current sheet amplifies round-off: AREPO's own runs on 4 and 8 ranks differ by 1.9e-2 in density (L1) at t = 0.5 and 0.21
at t = 4. The precise comparison was therefore made at 64^2 with double-precision output: GADGET-4 against AREPO and AREPO on 2
against 4 ranks both grow from 1e-14 to 1e-11 by t = 0.22 and jump to 1e-5 at t = 0.25 (a discrete event of the mesh), and the
two pairs stay within a factor 1.2 of each other afterwards. Without the Powell terms (negative control) GADGET-4 differs from
AREPO by 1e-6 at t = 0.03 and 1.2e-2 at t = 0.25.

28.3 Further checks
-------------------

| Check | Result |
|-------|--------|
| `sedov_3d` with `MHD`, `MHD_POWELL`, `MHD_POWELL_LIMIT_TIMESTEP` and a seed field of 5e-3 G along z (plasma beta about 1 outside the blast), 8 ranks, both codes | agree to round-off up to t = 0.01 (density 4e-14, field 6e-14); at t = 0.0103 GADGET-4's exact tree-based timestep walk puts 24 cells into a smaller time bin than AREPO's (deviation 13), and the runs then differ by 6e-6 at t = 0.02 and 1.4e-4 at t = 0.04 (AREPO on 4 against 8 ranks: identical time bins, 4e-9 at the end). Without `TREE_BASED_TIMESTEPS` in both codes the time bins are identical at all 152 synchronization points, and GADGET-4 against AREPO (1.2e-12 at t = 0.02, 4.5e-10 at 0.03, 1.1e-5 at 0.04) equals AREPO on 4 against 8 ranks (1.6e-12, 6.9e-10, 1.8e-5); without `MHD_POWELL_LIMIT_TIMESTEP` nothing changes. The divergence of the field written to the snapshots agrees with AREPO's to 4e-11 at t = 0.01 |
| `zeldovich_3d` with MHD and a comoving seed field of 1e-8 G along y (compressed by the pancake), 8 ranks, both codes | differences as without MHD (TreePM gravity, section 24.2): density 9.9e-4 / 2.7e-3 / 9 per cent at a = 0.25 / 0.4 / 1, field 1.0e-3 / 3.1e-3 / 25 per cent; the cosmological factors of the field and the source term of the magnetic energy are therefore those of AREPO |
| `sedov_refine_3d` with MHD and the seed field, 8 ranks, both codes (cells cannot be matched: the derefinement draws random numbers) | within AREPO's own scatter (AREPO on 8 and 4 ranks) at every output: at t = 0.04, 34312 cells (AREPO 34307, 34310), magnetic energy 1.1105e-6 (1.1108e-6, 1.1106e-6), magnetic flux 1.407299e-3 (1.407309e-3, 1.407262e-3), total energy 1.0000024904 (1.0000024906, 1.0000024903; the Powell terms change it) |
| negative control: `current_sheet_2d` at 64^2 without `MHD_POWELL` against AREPO with it | differs by 1e-6 at t = 0.03 and 1.2e-2 at t = 0.25 (the port with the Powell terms: 4e-14 to 1e-11) |
| restart (`current_sheet_2d` at 64^2, 4 ranks, interrupted 8 times) | all snapshots bitwise identical to the uninterrupted run |
| start from a snapshot (`alfven_wave_1d` from t = 1 to 2, double precision) | agrees with the uninterrupted run to round-off (transverse field 2e-20 of 3e-6); the field is read back in the right units |
| `TILING=2` with cells (`sedov_3d` with MHD, 262144 cells) | runs; the copies carry the thermal energy and the field (before, the cell data of the copies were zero, an upstream GADGET-4 gap that also affects SPH; fixed for cells, as AREPO's `tile_ics()`) |
| plain `make` | 3D MHD with all MHD options, refinement, PM, `OUTPUT_DIVVEL`, `OUTPUT_CURLVEL`; with cooling, star formation, FoF/SUBFIND, passive scalars and `OPTIMIZE_MEMORY_USAGE`; `ONEDIMS_SPHERICAL`; 2D with `REFINEMENT_HIGH_RES_GAS`; refused with messages: `RIEMANN_HLLD` alone, `MHD` without `RIEMANN_HLLD`, HLLC with HLLD, `MHD_POWELL` without `MHD`, MHD without `VORONOI` |
| regression | `wave_1d`, `gresho_2d` (on AREPO's initial conditions, against the M11 commit), `sedov_3d`, `scalar_refine_3d` bitwise identical to the M11 code; SPH regression `G2-gassphere` bitwise identical |
| review of the changes (five reviewers, each finding checked by a sceptic) | no difference from AREPO that changes results; fixed: `sqrt(atime)` of an unset value on faces of time bin 0 (the outputs of `face_timestep()` are now set there; no effect on results), comments and deviation 25 (AREPO itself refuses HLLC with HLLD), the magnetic field of short legacy initial conditions (format 1), the documentation of `MHD_SEEDFIELD`, the `TILING` gap above |

28.4 Found on the way
---------------------

- With MHD, AREPO's three one-dimensional node-opening tests of the tree-based timestep walk miss limiting cells in
  `sedov_3d` (the signal speed includes the magnetic field); GADGET-4's walk is exact (deviation 13). This is the only
  source of the differences in the MHD variant of `sedov_3d`.
- AREPO computes gradients after the update of the primitive variables only in its start-up block, not in the loop; in the
  loop, the divergence of the field used by `MHD_POWELL_LIMIT_TIMESTEP` and written to snapshots is that of the gradients
  of the first half-step, as in the port (an attempt to add a gradient pass at the end of the second half-step made the
  written divergence differ from AREPO's by 36 per cent and was removed).
- `VORONOI_STATIC_MESH` with `REFINEMENT_SPLIT_CELLS` does not compile (`CellShapingFactor` exists only with a moving mesh);
  in AREPO the parameter is not read then and stays zero, so that no cell is split. Not changed.

28.5 Points for the next milestones
-----------------------------------

- `current_sheet_2d` took about 1.5 times AREPO's time in the 4-rank gate runs; the ghost search and the exchanges of cell
  data and fluxes looked three times slower than AREPO's (for M12). M12 measured both codes under equal conditions (pinned
  to the same cores, nothing else running): the current sheet at 128^2 takes 64.0 s against AREPO's 68.8 s on 4 ranks
  (section 29.2); the gate runs had not been made under equal conditions.


29. M12: performance
====================

29.1 Method
-----------

The machine (Intel Core Ultra 7 265U) has cores of three speeds: CPUs 0-3 are two hyper-threaded cores at 5.4 GHz, CPUs 4-11
eight cores at 4.3 GHz, CPUs 12-13 two cores at 2.4 GHz. All measurements below were made back to back for both codes on an
otherwise idle machine, pinned to CPUs 4-11 (`taskset -c 4-11 mpiexec --bind-to none`; script
`~/mm-reference/m12/timepair.sh`). The earlier timings of the milestones were not pinned and were made on different days with
other work running; they are not comparable (the 4-rank `current_sheet_2d` run of section 28.2, which seemed 1.5 times slower
than AREPO, ran at about half speed: code that is the same in both codes, such as the flux loop, took 1.8 times as long as in
AREPO's run, and as long as AREPO's in the clean 8-rank pair). AREPO is built with `-O3`, GADGET-4 with `-O3 -march=native`
(their default flags).

29.2 Wall-clock time against AREPO
----------------------------------

| problem | ranks | AREPO | GADGET-4 |
|---------|-------|-------|----------|
| current sheet, 128^2 cells, to t = 1 (2D MHD) | 4 | 68.8 s | 64.0 s |
| `sedov_3d` (32^3 cells) | 8 | 49.6 s | 39.9 s |
| `sedov_refine_3d` (refinement) | 8 | 49.9 s | 39.1 s |
| `sedov_3d` at 64^3 cells, to t = 0.005 | 4 | 299.8 s | 274.7 s |
| `cosmo_box_adiabatic_3d` (32^3 dark matter and gas, TreePM, FoF/SUBFIND) | 8 | 867.5 s | 1246.6 s (1220.8 s after 29.5) |

Hydrodynamics on the mesh is 7 to 22 per cent faster than in AREPO. The flux and gradient loops do the same work at the same
speed (same faces and cells, the same code; GADGET-4's build vectorizes more); the mesh construction including the ghost
search costs about the same. In the cosmological box, GADGET-4's gravity takes 506 s against AREPO's 241 s, and the mesh 488 s
against 387 s (29.4).

29.3 Strong scaling
-------------------

| problem | code | 1 rank | 2 | 4 | 8 | efficiency on 8 |
|---------|------|--------|---|---|---|-----------------|
| `sedov_3d` (32768 cells) | AREPO | 234.8 s | 130.9 s | 78.6 s | 48.9 s | 0.60 |
| | GADGET-4 | 205.3 s | 116.0 s | 66.2 s | 39.3 s | 0.65 |
| current sheet, 128^2 cells, to t = 1 | AREPO | 227.7 s | 118.9 s | 67.0 s | 42.2 s | 0.67 |
| | GADGET-4 | 189.5 s | 106.1 s | 61.7 s | 36.9 s | 0.64 |

Both codes scale alike; with 2000 to 4000 cells per rank on 8 ranks, and a laptop that lowers its clock when all cores are
busy, 0.6 to 0.7 is what both reach.

29.4 Where the time differs
---------------------------

From the analysis of the timers and logs of both codes (five analysts, each checked by a sceptic):

- **Gravity in the cosmological box.** GADGET-4 does not compute gravity more often or for more particles: the gravity steps,
  the active particles summed over them (5.73e7 in both), the PM steps (643) and the tree constructions per step are the same.
  Its walk does 2.3 times as many interactions per particle (571 against 254; in `zeldovich_3d` 3.4 times), at the same cost
  per interaction. The main reason is GADGET-4's short-range cut-off `RCUT` = 7.0 (`constants.h`) against AREPO's 4.5, 3.8
  times the volume of the short-range walk; GADGET-4's node-opening tests are also more conservative than AREPO's (a full
  safety box, `ErrTolThetaMax`). Both are GADGET-4's gravity (deviation 3), not the port; changing them changes the forces at the
  level of the force errors (29.6).
- **Connectivity dropped at each domain decomposition** (deviation 1, decision 4). After a decomposition the mesh is built from
  the local cells and the ghost search needs more passes (current sheet: 5.3 instead of 3.1 per mesh; in 3D a second pass over
  240000 to 280000 undecided tetrahedra instead of a few thousand). AREPO instead repairs its connectivity (`domain_DC_update.c`)
  at a similar cost per decomposition: summed over both, the ghost search and the connectivity take 116 s against AREPO's 202 s
  in the 8-rank current sheet, and 233 s against 204 s in the cosmological box; insertion and cell checks add about 60 s there.
- **Domain decomposition.** GADGET-4's decomposition leaves a cell-count imbalance of about 9 to 10 per cent at the top-level
  steps (AREPO 0.2 to 2.5 per cent) and more top-level leaves (500 to 1400 against 50 to 106). The imbalance appears as waiting
  in the exchanges of cell data and fluxes (about 2 per cent of the current sheet); their code and messages are the same as
  AREPO's.
- **Tree-based timesteps.** GADGET-4's exact walk (deviation 13) costs 14 to 27 per cent more per active cell than AREPO's
  (about 1.5 per cent of a run): larger tree nodes (240 against 92 bytes) and the conservative opening test.
- Accounting: AREPO books its connectivity repair under "dynamic" and the cell-tree construction under "ngbtreebuild";
  GADGET-4 books the corresponding work under "findpoints" and "treegrav". Comparisons must sum these timers.

29.5 Changes (results bitwise identical)
----------------------------------------

- The neighbour tree of the cells has its own allocation factor (`All.NgbTreeAllocFactor`, as in AREPO): GADGET-4's tree code
  adapts the shared `All.TreeAllocFactor` to the last tree built, and the gravity tree and the cell tree, which need different
  factors, made each other's allocation wrong in turn, so that most tree constructions were repeated (`voronoi::treeallocate()`
  and `voronoi::treebuild()` in `mesh/mesh.h`). The cosmological box takes 1220.8 s instead of 1246.6 s; all snapshots are
  bitwise identical.
- `nearest_x()`, `nearest_y()` and `nearest_z()` are inline functions, so that the loops of `limit_gradients()` inline them
  as AREPO's macros (`NEAREST_X`) are.
- Verified: `wave_1d`, `gresho_2d`, `sedov_3d`, `scalar_refine_3d` and `alfven_wave_1d` bitwise identical to the M11b code, the
  cosmological box bitwise identical, SPH regression bitwise identical.

29.6 Memory
-----------

| problem, cells per rank | AREPO | GADGET-4 |
|-------------------------|-------|----------|
| current sheet 128^2 (2D), 4096 | 2355 bytes per cell | 2146 |
| `sedov_3d` 32^3, 4096 | 3489 | 4198 |
| `sedov_3d` 64^3, 65536 | 2447 | 3091 |

Peak of the memory managed by each code's allocator (task 0, from `memory.txt`, without the input/output buffer and the
generic communication buffer, which both take what is free), at the full synchronization point of the start. The data
structures have nearly the same sizes (cell 496 against 472 bytes, particle 112 against 120, the points, tetrahedra, faces and
connections of the mesh identical); the mesh arrays at the peak are the same. GADGET-4 needs more in 3D because it reserves
more spare particle slots (1.67 times the particles per rank, `ALLOC_TOLERANCE`, against AREPO's 1.25) and because the
generic communication buffers of the tree-based timestep walk are larger at the time of the peak. The resident memory of
GADGET-4's ranks grows by 4.0 kB per cell between 16^3 and 64^3 cells.

29.7 Two shared-memory islands with listener ranks
--------------------------------------------------

There is no cluster for a multi-node run (decision D8). GADGET-4's multi-node code paths (listener ranks that serve one-sided
requests, communication between shared-memory islands) were exercised on this machine with
`NUMBER_OF_MPI_LISTENERS_PER_NODE=2`, which splits the node into two islands: `sedov_3d` on 10 ranks (two islands of 5 ranks,
one listener each, 8 ranks computing) runs, and all its snapshots are bitwise identical to the plain 8-rank run (40.5 s against
39.9 s).

29.8 Cost of drifting all particles with `LIGHTCONE`
----------------------------------------------------

With `LIGHTCONE`, all particles are drifted at every synchronization point (section 26.3). In `lightcone_3d` (4 ranks) the
drifts take 3.5 s with the light-cone options and 3.1 s without (mesh; SPH: 3.5 and 2.8 s), of 793 s (mesh) and 388 s (SPH)
in total: the extra drift costs less than 0.2 per cent; the runs take the same time within the noise.

29.9 Options that change results (as proposed at the end of M12; decided on 2026-12-03, see 29.10)
---------------------------------------------------------------------------------------------

- AREPO's force split (`RCUT=4.5`, a GADGET-4 option) for the mesh runs that are compared with AREPO, and in
  `tools/arepo_to_gadget4.py` when AREPO's configuration has `PMGRID` but no `RCUT`: about 16 to 21 per cent less time in the
  cosmological box (estimate); the forces change at the level of the force errors.
- Porting AREPO's repair of the connectivity at domain decompositions (decision 4): **deferred by the user (2026-12-03), kept for
  later**. The from-scratch rebuild
  costs about as much as AREPO's repair (less in 2D, up to about 7 per cent of the run more in the cosmological box), and the port would
  change the order of insertion, hence the results at round-off level.
- Weighting GADGET-4's domain cost function so that the cells are balanced at top-level steps (under `VORONOI`): about 1 to
  2 per cent; changes the domains, hence the results at round-off level.

Results-preserving improvements found but not made (small or delicate): skipping local tree nodes whose cells are all in the
mesh during the ghost search after a domain decomposition (estimated 3 to 7 per cent in 3D runs with many decompositions; safe
only right after a tree construction and with the periodic test restricted to the dimensions of the run); cheaper node tests
and a compact node layout for the tree-based timestep walk (up to about 1 per cent); a redundant loop of
`update_velocities()` (an upstream inefficiency, about 0.1 per cent).

29.10 After M12: the user's decisions of 2026-12-03
--------------------------------------------------

- **Force split** (decision 33, revised the same day): with `RCUT=4.5` the cosmological box takes 1063 s on 8 ranks instead of
  1238 s (gravity tree 327 s instead of 504 s); AREPO 867 s. This was a measurement of speed only: the examples and the
  translator keep GADGET-4's `RCUT=7`, and AREPO's runs that are compared with GADGET-4 set `RCUT=7` as well (section 30.4;
  AREPO with `RCUT=7` takes 967 s, so GADGET-4 needs 1.28 times AREPO's time with the same force split).
- **Domain balance** (decision 34, deviation 26): the hydrodynamical runs without gravity become faster (`sedov_3d` 39.0 to
  33.7 s on 8 ranks; current sheet 128^2 63.2 to 57.4 s on 4 ranks and 36.1 to 31.5 s on 8); the cosmological box is unchanged
  within the noise (1221 to 1238 s with `RCUT=7`). All checkers of the regression (`gresho_2d`, `yee_2d`, `wave_1d`,
  `shocktube_double_1d`, `sedov_3d`, `sedov_refine_3d`, `scalar_advection_2d`, `scalar_refine_3d`, `evrard_3d`,
  `polytrope_3d`, `zeldovich_3d`, `sedov_highres_3d`, `alfven_wave_1d`) pass; `gresho_2d` and `yee_2d` agree with AREPO to
  4e-12 and 6e-13; the SPH regression is bitwise identical.
- **Connectivity repair** (decision 35): deferred.
- **Consistency of the cosmological box with AREPO** (`RCUT=4.5` in GADGET-4 and AREPO's default 4.5, new domain balance,
  8 ranks; with `RCUT=7` in both codes see section 30.4). The group checker `check.py`
  failed with the scatter of each single output at z = 1 only: median group offset 0.107 R200 against the limit 0.1, which there
  is the floor because AREPO's 6- and 8-rank runs agree to 0.048 (0.12 to 0.16 at the other outputs); the run with `RCUT=7` and
  the new domain balance fails it in the same way (0.112), the M10 run with the old balance did not (0.061), so it is the
  chaotic scatter of the group centres. With the scatter envelope over all outputs (decision 32) all three runs pass. The new
  comparison `compare_fields.py` (criteria fixed before the run, corrected after a review before it was evaluated) passes at
  every output; each statistic is at most the given fraction of its limit:

| statistic | GADGET-4 against AREPO 8 ranks | AREPO 6 against 8 ranks | largest fraction of the limit |
|-----------|-------------------------------|-------------------------|-------------------------------|
| power spectrum of dark matter / gas / all matter (rms of P/P_A8 - 1 up to the particle Nyquist frequency) | 0.001-0.011 / 0.003-0.016 / 0.002-0.010 | 0.001-0.013 / 0.002-0.005 / 0.000-0.012 | 0.38 / 0.54 / 0.32 |
| density distribution of dark matter (L1) | 0.002-0.004 | 0.001-0.004 | 0.12 |
| density distribution of the cells, volume- / mass-weighted (L1) | 0.004-0.022 / 0.011-0.035 | 0.002-0.026 / 0.009-0.035 | 0.45 / 0.49 |
| thermal-energy distribution, mass-weighted (L1) | 0.017-0.044 | 0.016-0.043 | 0.67 |
| projected density, dark matter / gas (mean dlog10) | 0.0005-0.008 / 0.002-0.020 | 0.0003-0.007 / 0.002-0.018 | 0.16 / 0.41 |
| N(>M) of FoF groups / M_Crit200 / subhaloes (in sqrt(N)) | 1-1.4 / 1-1.0 / 1-1.4 | 1-1.2 / 1-1.3 / 1-1.2 | 0.56 / 0.51 / 0.71 |

  The density fields of GADGET-4 and AREPO are correlated with r >= 0.997 up to the particle Nyquist frequency (AREPO against
  itself r >= 0.999). The gas power spectrum differs from AREPO's by up to 1.6 per cent (rms of P/P_A8 - 1 up to the particle Nyquist frequency), three times
  AREPO's own scatter but below the floor of 3 per cent; all other statistics are within AREPO's scatter.

30. After M12: coverage of the options, second batch of decisions (2026-12-03)
==============================================================================

An audit after M12 went through every option of `Template-Config.sh` that can be combined with `VORONOI`, and every option of
AREPO's examples, and asked which test exercises it. Options without a test were either tested now (30.3), refused (30.2),
or left to the user, who decided on 2026-12-03 (decisions 33 revised, 36 to 38) and on 2026-12-05 (decisions 39, 40).

30.1 Decisions
--------------

- Zoom simulations: `PLACEHIGHRESREGION` with cells, with the random shift of the box that GADGET-4 requires for it
  (decision 36; 30.2, 30.5).
- 2D and plain 1D meshes with self-gravity are not compared with AREPO (decision 37).
- `ISOTHERM_EQS` and stretched boxes go to the list of later work (decision 38).
- Force split: runs compared with AREPO use the same `RCUT` in both codes, GADGET-4's 7 unless AREPO's configuration sets a
  value; `RCUT=4.5` was a measurement of speed only (decision 33, revised; 30.4).
- Limit a of the group checker of the cosmological box counts against AREPO's numbers above 90 and 110 particles (decision 39;
  30.4).
- The zoom simulation is run without the high-resolution PM grid in both codes (decision 40; 30.5); the grid itself is tested
  with cells separately (30.5).

30.2 Changes
------------

- **`RANDOMIZE_DOMAINCENTER` with cells** (decision 36, deviation 17). The mesh code reads positions through
  `intpos_to_pos()`, which removes the shift, and the connectivity list is dropped at every domain decomposition anyway, so
  only two places had to change: the ghost search (`voronoi_ghost_search.cc`) and the tree-based timesteps
  (`timestep_treebased.cc`) compare node boxes with double positions and now convert the node centres without the shift.
  The other uses of integer positions in `src/mesh/` and `src/hydro/` take differences, or compare integer positions with
  node centres in the same frame (refinement, `gas_ngb_search.h`). Refused in 1D (the 1D mesh orders the cells by `IntPos`)
  and with `GRAVITY_NOT_PERIODIC` (its gravity needs a root node aligned with the box, section 25.6).
- **Translator** (`tools/arepo_to_gadget4.py`) for zoom configurations: `GRIDBOOST` (default 2) gives `HRPMGRID` =
  `GRIDBOOST` x `PMGRID`, the same number of cells (the regions the grids cover are sized differently: AREPO takes
  `ENLARGEREGION` times the region plus margins of the short-range cut-off, GADGET-4 the smallest power-of-two block of at
  least 1.125 times the region, so the cell sizes differ); `PLACEHIGHRESREGION` adds `RANDOMIZE_DOMAINCENTER` and a warning
  about GADGET-4's limit of the region to less than 1/8 of the box (30.5); `HIERARCHICAL_GRAVITY` with `PMGRID` adds
  `TREEPM_NOTIMESPLIT` (GADGET-4 requires it; AREPO splits the PM force in time also with hierarchical gravity);
  `ActivePartFracForPMinsteadOfEwald` gets 0.1 where GADGET-4 registers it; `MULTIPLE_NODE_SOFTENING` and `ENLARGEREGION` are
  dropped (GADGET-4 has neither: it evaluates a node with the larger of the target's softening and the largest softening in
  the node, opens a node whose particles have different softenings when that largest softening exceeds the target's own and
  the target lies within it (`gravtree/gwalk.cc`), and enlarges the high-resolution region by a fixed factor); `OUTPUT_COORDINATES_IN_DOUBLEPRECISION` becomes `OUTPUT_IN_DOUBLEPRECISION`;
  `DIRECT_SUMMATION_THRESHOLD` is kept, and set to AREPO's default of 3000 when AREPO's configuration has
  `ALLOW_DIRECT_SUMMATION` without it (GADGET-4's default is 500; found by the review of these changes). Parameter values are read as AREPO reads them (the first word after the name, so that
  trailing comments do not end up in the value). The `RCUT=4.5` that the translator added after M12 is removed (decision 33).
- **`ONEDIMS_SPHERICAL` requires `VORONOI_STATIC_MESH`.** Run as a moving mesh, AREPO's `polytrope_1d_spherical` stops in
  both codes with the same negative timestep: the spherical mesh does not work as a moving mesh in AREPO either.
- **Snapshot units** of cell fields as in AREPO's `io/io_fields.c`: `Pressure` scales as a^-3 (the cell pressure is
  computed from the comoving density and the specific energy; the SPH pressure, from the entropy, scales as a^(-3 gamma));
  `VelocityDivergence` and `VelocityCurl` have units (before: none). Values unchanged.
- **Generated gas counted twice** (upstream GADGET-4, found with the zoom): with `GENERATE_GAS_IN_ICS`, the totals
  `TotNumGas` and `TotNumPart` are raised by the gas to be generated when the header of the initial conditions is read
  (`snap_io::read_file_header()`; with N-GenIC's grid by `ngenic::create_grid()`), and again after the generation (`init()`,
  upstream commit `6c19ea6`). M8 corrected `TotNumGas` in `mesh_init()`, after the first domain decomposition; `TotNumPart` stayed 1.5 times too large in the zoom (it
  enters the choice between PM and Ewald forces with `TREEPM_NOTIMESPLIT`, the test for all particles active in
  `kicks.cc`, the top-level tree of the domain decomposition and SUBFIND's group-size thresholds). Under `VORONOI` both totals
  are now counted anew right after the generation; SPH unchanged. Besides the zoom, only the N-GenIC checks of M8 generate
  their gas (section 24.3); the total of all particles was too large there as well. Neither is part of the regression.
- **Translator**: initial conditions in AREPO's formats 1 and 2 (`ICFormat`) add `GADGET2_HEADER`; these files have the
  256-byte header of GADGET-2, which GADGET-4 reads only with this option (found with the zoom, whose MUSIC initial
  conditions have format 1).
- **Restart files** store the flag of the refinement that requests a domain decomposition at the next step
  (`NeedDomainDecomposition`, deviation 18). A restart in the step after the flag was set lost the request before; the
  format of the restart files changes with refinement.

30.3 Coverage tests (GADGET-4 against AREPO, same settings in both codes)
--------------------------------------------------------------------------

| test | what it covers | result |
|------|----------------|--------|
| `sedov_3d`, all output fields | `OUTPUT_*` options of the cells | at the first output (t = 0.01) all fields agree to 1e-11 to 1e-15 except two, explained below; at the end (t = 0.04) to 3e-7 or better (the gradients), the amplified round-off of this test (section 21) |
| `sedov_3d` without `REGULARIZE_MESH_FACE_ANGLE` | `CellShapingFactor` branch of the mesh regularization | 3.8e-10 |
| `sedov_refine_3d` with `REFINEMENT_VOLUME_LIMIT` | volume limits of refinement and derefinement | both checkers pass; cells at t = 0.04: 34,634 against AREPO's 34,654 (0.06 per cent); mass and energy conserved to round-off in both |
| `yee_2d` with refinement and derefinement, target mass 12.5 and 37.5 times the mean initial cell mass | derefinement in 2D | no cell is refined in either code; cells at t = 10: 279 against AREPO's 286 / 95 against 97 (after 10 time units of a non-linear flow, cells close to the thresholds of the criteria decide differently in the two codes); mass and energy conserved exactly in both; the checker, which needs a fixed number of cells, cannot run in either code |
| `yee_2d` with refinement and derefinement, target mass 0.25 times the mean initial cell mass | refinement in 2D | the 2,497 cells become 7,404 against AREPO's 7,400 at t = 10 (in GADGET-4, 807 of the cells that wanted to be split in the first step did not fit into the free storage and were split at the next step, deviation 18); mass and energy conserved exactly in both |
| `polytrope_1d_spherical` as a moving mesh | `ONEDIMS_SPHERICAL` without static mesh | both codes stop with the same negative timestep: refused (30.2) |
| `evrard_3d` with `HIERARCHICAL_GRAVITY`, `ALLOW_DIRECT_SUMMATION`, `ADAPTIVE_HYDRO_SOFTENING` | gravity options | density against AREPO 1.3e-3 (L1) at t = 0.4, as without the options (1.2e-3), with GADGET-4's `DIRECT_SUMMATION_THRESHOLD` of 500 as with AREPO's 3000 (1.31e-3 and 1.30e-3); time below |
| `sedov_3d` with `RANDOMIZE_DOMAINCENTER` (4 ranks) | the random shift with cells | checker passes (density maximum 1.9e-9 from AREPO's); against the unshifted 8-rank run 4.2e-8 at the end, 3e-12 after the first output: the amplified round-off of different rank counts (section 21) |
| `evrard_3d` with `RANDOMIZE_DOMAINCENTER` (4 ranks) | the random shift with self-gravity | checker passes (energy change 0.358 of E_pot(0) against AREPO's 0.355); against AREPO's run, which shifts the box too, density 1.6e-3 at t = 0.4 and 1.8e-2 at the end (unshifted pair: 1.2e-3 and 1.9e-2); the shift changes GADGET-4's results by as much as AREPO's (2.2e-3 and 2.8e-2 against 2.7e-3 and 2.9e-2) |
| `cosmo_box_adiabatic_3d` with `RANDOMIZE_DOMAINCENTER` (8 ranks, `RCUT=7`) | the shift with PM gravity, refinement, FoF and SUBFIND | the run ends normally; against AREPO without shift, `compare_fields.py` fails at two outputs (thermal-energy distribution 0.044 at z = 3, volume-weighted density distribution 0.032 at z = 0; limits 0.03) and `check.py` fails limit c at z = 0.5 (median mass difference 0.086, limit 0.085). AREPO with its own random shift against AREPO without fails in the same way (thermal-energy distribution 0.043 at z = 3 and at z = 2, gas power spectrum 0.033 at z = 1; fewer FoF groups at z = 3, 43 against 48, GADGET-4 with shift 39); GADGET-4 with against without the shift: 0.040 at z = 3. The limits are built on AREPO's scatter between rank counts, which contains no shift: see below |
| restart of `sedov_refine_3d` (2 ranks, stopped 3 times by `TimeLimitCPU`) | the new restart field | all 5 snapshots bitwise identical to the uninterrupted run (whether a restart fell on a step at which the refinement had asked for a domain decomposition is not recorded) |

The shift in the cosmological box: it changes the tree geometry and the phase between the particle lattice and the PM grid at
every domain decomposition (2472 times in this run), whereas all unshifted runs keep the phase of the initial lattice. The
perturbation of the forces is therefore of the size of the force errors, much larger than the round-off by which runs on 6 and
8 ranks differ, and the runs diverge further. At z = 3 the dark-matter power spectrum of both shifted runs lies below that of
AREPO's unshifted run by the same amount between k = 3.4 and 13.4 h/Mpc (GADGET-4 0.977 to 0.996 of it, AREPO 0.969 to 0.996;
AREPO on 6 ranks and GADGET-4 without shift 0.996 to 1.000), and the projected dark-matter densities differ by 0.009 (unshifted
runs: 0.0003 to 0.0005). GADGET-4's shifted run differs from AREPO by the same amounts as AREPO's shifted run does; an independent
review of the code paths (state that survives a domain decomposition, where the shift changes) found nothing that depends on
the shift beyond the tree, the PM grid, the domains and the random-number sequence.

The two fields of `sedov_3d` that differ: `NumFacesCell` counts faces of zero area on the initial lattice, where the
tessellation is degenerate and the two codes resolve the ties differently (means 10.03 and 10.01 faces per cell at the first
output, 11.07 in both at the end; the face areas agree); `SoundSpeed` is in AREPO the value of the last timestep calculation
(`Csnd`), 7.5 per cent off its own sqrt(gamma P / rho) at the first output and 5.2 per cent at the end, while GADGET-4 writes the
current value (deviation 16).

The `ALLOW_DIRECT_SUMMATION` variant alone is refused by GADGET-4 itself (it needs `HIERARCHICAL_GRAVITY`).

Time of the gravity options. GADGET-4 had run out of the 30 minutes in the first attempt (t = 0.53 of 1.6), which looked like a
cost per step 16 times that of plain `evrard_3d`. Measured in isolation (8 ranks pinned to the same cores, to t = 0.2, without
the start-up): plain 19 s, with `HIERARCHICAL_GRAVITY` 38 s, with `ADAPTIVE_HYDRO_SOFTENING` 249 s, with all three options
299 s; AREPO with all three 242 s. The cost comes from AREPO's parameter `GasSoftFactor` = 0.01 of this variant: the softening
of a cell is 0.01 of its radius, the gravitational timesteps are short, and every cell is active at every step in both codes
(106 synchronization points to t = 0.2 instead of 17; all 19,432 cells are active at 72 of them in both codes, in plain
`evrard_3d` at 9 of 17). Per step GADGET-4 needs 1.23 times AREPO's time, close to the 1.28 of
the cosmological box: gravity 150 s against 104 s (of which 44 s waiting for other ranks), domain decomposition 20 s against
7 s; the mesh costs the same (100 s against 94 s). Not included is the time booked as `misc`, mostly the start-up (80 to
100 s), in which GADGET-4 computed its Ewald tables because the run directories were new (it keeps them in a file for later
starts).

30.4 Comparisons with `RCUT=7` in both codes
--------------------------------------------

AREPO was run again with `RCUT=7` (`arepo/run/variants/<test>_rcut7`, on 8 ranks; the 6-rank run of the cosmological box for
AREPO's scatter in `arepo/run/scatter/cosmo_box_adiabatic_3d_rcut7_np6`).

- `zeldovich_3d`: the checker passes; L1 of the density against AREPO 1.8e-4, 6.9e-4 and 4.5e-2 at z = 3, 1.5 and 0 (against
  AREPO with its default 4.5: 9.3e-4, 2.7e-3 and 9.4e-2). With MHD: density 6.6e-4 at z = 1.5, magnetic field 7.9e-4 at
  z = 1.5 and 0.12 at z = 0.
- `cosmo_box_adiabatic_3d`, `compare_fields.py`: passes at every output, every statistic at most 0.73 of its limit. The
  largest is the gas power spectrum at z = 1: rms of P/P_A8 - 1 up to the particle Nyquist frequency 2.2 per cent (AREPO's
  6-rank run 1.2 per cent there, at most 1.45 per cent; floor 3 per cent); at the smallest scales (k = 11.8 to 13.4 h/Mpc)
  GADGET-4's gas spectrum lies 3.8 to 4.2 per cent below AREPO's 8-rank run, AREPO's 6-rank run 1.8 to 2.3 per cent. The
  other statistics are at most 0.67 of their limits.
- `cosmo_box_adiabatic_3d`, `check.py`: criteria c and d pass at every output; criterion a as first defined failed at
  z = 0.5: 18 massive groups (at least 100 dark-matter particles) against AREPO's 15, limit 2 (10 per cent or 2 groups, at
  least twice AREPO's own scatter, which is 1 over all outputs). Two of the three extra groups are matched groups just across
  the threshold (106 and 101 dark-matter particles in GADGET-4, 99 and 97 in AREPO; their M_Crit200 differ by 24 and 9 per
  cent). AREPO has 15 groups with at least 110 and 18 with at least 90 particles there. With limit a as decided by the user
  (decision 39: distance outside the range between AREPO's numbers above 110 and above 90 particles) the run passes at every
  output (distances 0, 0, 1, 0, 0; limit 2).
- Timing (8 ranks, pinned): GADGET-4 1238 s, AREPO 967 s.

30.5 Zoom simulation (`examples/cosmo_zoom_adiabatic_3d`)
---------------------------------------------------------

The full run was first put on hold (about 13 hours by the first estimate). Its first part, to z = 20, ran on this machine;
the user then made the whole run on a server (both at the end of this section). The user's MUSIC initial conditions are `ics_zoom_l8`
(128^3 background, levelmax 8: 84,456 high-resolution and 2,086,595 low-resolution particles) and `ics_zoom_l9` (levelmax 9,
the example's resolution: 629,640 and 2,208,322); the planned file with a 32^3 background, `ics_zoom_min5_l8` (the default of
`create.py`), was never produced (MUSIC stopped: "subgrid is larger than half the box").
Found when the zoom was started in GADGET-4:

- MUSIC writes format 1 with GADGET-2's header: the translator now adds `GADGET2_HEADER` (30.2).
- The generated gas was counted twice (upstream; corrected under `VORONOI`, 30.2).
- **GADGET-4 cannot run this zoom with `PLACEHIGHRESREGION`.** The high-resolution particles span 0.208 of the box (20,757
  kpc/h in x; in `ics_zoom_l9` 0.206), and GADGET-4 stops at the first domain decomposition when they span 1/8 of the box or more
  (`domain_find_type_extension()`, `domain/domain_box.cc`: "inappropriately big region selection"); it places the region
  inside a power-of-two block of the top-level tree, with room for the random shift. AREPO has no such limit. This holds for
  SPH as well; the translator now warns. The user decided (decision 40) to run the zoom without the high-resolution grid in
  both codes: the test definition (`~/mm-reference/extra-examples/cosmo_zoom_adiabatic_3d/Config.sh`, the original kept as
  `Config.sh.with_highres_grid`) and `examples/cosmo_zoom_adiabatic_3d` were changed accordingly.

Short run without the high-resolution grid in both codes (GADGET-4 without `PLACEHIGHRESREGION`, `RANDOMIZE_DOMAINCENTER`,
`HRPMGRID`; AREPO without `PLACEHIGHRESREGION`, `ENLARGEREGION`, `GRIDBOOST`, with `DO_NOT_RANDOMIZE_DOMAINCENTER`), everything
else as translated (gas from all dark matter, refinement of high-resolution gas only, hierarchical gravity with direct summation,
adaptive softening, FoF, SUBFIND), 8 ranks, from z = 50 to a = 0.0202195 (8 full steps; `TimeMax` 1 in both codes, so that the
time lines agree, stopped after the snapshot): the numbers of cells (2,171,051) and of cells that may be refined (84,456) are
the same; nothing was refined or derefined yet; the high-resolution gas mass agrees to 8e-8. Mass and density of the cells
(matched by position, the gas IDs of the codes differ) agree to 3e-8 and 7e-8 (L1), about the precision of AREPO's
single-precision output (2e-8); the specific energy differs by 1.6e-6, the velocities of the cells by 2.9e-5, the dark-matter
velocities by 2e-4 (high-resolution) and 2e-5 (low-resolution). Time per full step about 91 s in GADGET-4 and 82 s in AREPO (both with another job on the other
cores of the machine).

**The high-resolution PM grid with cells** (asked for by the user on 2026-12-05). Initial conditions with a smaller region:
`examples/cosmo_zoom_adiabatic_3d/make_region_ics.py` keeps as type 1 only the 17,637 high-resolution particles of `ics_zoom_l8`
inside a cube of 0.1 box around their median position (they span 0.099 of the box) and turns the other 66,819 into type 3 with
the same mass; the matter distribution is unchanged, and the gas is split from types 1, 2 and 3 (`SPLIT_PARTICLE_TYPE=2+4+8`).
Otherwise the zoom's original settings with the grid (`PLACEHIGHRESREGION=2`, in GADGET-4 with `RANDOMIZE_DOMAINCENTER` and
`HRPMGRID=512`), 8 ranks, z = 50 to a = 0.0202195 as above. GADGET-4 places the region (9,938 kpc/h) in a block of 12,500 kpc/h
and computes the grid at every step. Velocities of the dark matter matched by ID (L1), inside the region / outside, and of the
cells:

| comparison | dark matter in the region | outside | cells |
|------------|---------------------------|---------|-------|
| GADGET-4 against AREPO, both with the grid and the random shift | 6.8e-4 | 2.4e-4 | 2.8e-4 |
| AREPO with against without its random shift, both with the grid | 6.3e-4 | 7.2e-4 | 7.2e-4 |
| AREPO with against without the grid, both without shift | 2.6e-4 | 5e-7 | 3e-6 |
| GADGET-4 against AREPO, both without grid and shift (above) | 2.2e-4 | 2.6e-5 | 2.9e-5 |

GADGET-4 and AREPO with the grid differ less than AREPO with and without its random shift; the grid changes the forces only
inside its region, by about the same amount in both codes. The numbers of cells are the same (2,171,051), the masses of the
cells agree to 1.2e-7, their densities to 9e-7. Time to the snapshot (8 full steps and the start-up): GADGET-4 1070 s, AREPO
924 s.

**First part of the full run** (2026-12-05/06, on this machine; the user granted a few hours). Settings of the test without
the grid (decision 40), `ics_zoom_l8`; both codes at the same time with 6 ranks each, stopped by `TimeLimitCPU` after 17,889 s
(GADGET-4) and 17,862 s (AREPO) of computing, with restart files. GADGET-4 got to z = 19.69 (235 full steps), AREPO to z =
17.02 (270 full steps; it stopped at sync point 271). The output list of these runs adds z = 40, 35, 30, 20, 15, 10, 7 and 5
to the test's outputs; all times lie on the common time line. Runs, scripts and the analysis (four analysts, each checked by a
sceptic who re-derived the numbers; the text was then checked against the data by two reviewers) are in
`~/mm-reference/m12/zoomfull/`, with source archives of both codes for continuing on another machine. Common outputs at
z = 49.8, 40, 35, 30 and 20:

- **Fields.** At z = 20 the high-resolution dark matter differs by a median of 0.40 kpc/h (maximum 1.39), which is 0.08 of
  its softening and 1.7e-3 of its displacement since z = 50; the low-resolution dark matter by 0.057 kpc/h (0.01 of its
  softening). Velocity differences (L1): 1.2e-3, 1.6e-3, 1.9e-3 and 2.2e-3 for high-resolution dark matter at z = 40, 35, 30
  and 20; 4.9e-4 for low-resolution dark matter at z = 20. Over all cells (matched by position) the differences at z = 20 are
  5.5e-5 in density, 9.7e-4 in specific energy and 5.6e-4 in velocity (L1); matched high-resolution cells differ by a median
  of 4.6e-4 in density. Every percentile of density and specific energy of the high-resolution gas agrees to 3e-3.
- **Growth.** The differences start at the first step: median relative difference of the kicks 4.7e-3 for high-resolution
  and 3.4e-4 for low-resolution dark matter. After that they grow roughly as such a force difference would make them grow:
  the effective relative difference of the kicks accumulated since z = 50 falls from 5.0e-3 to 3.1e-3 (rms) for
  high-resolution dark matter by z = 20, and rises from 5.6e-4 to 7.6e-4 for low-resolution dark matter, somewhat faster
  than a fixed difference. The 8-rank short runs above show the same relative kick differences after their 8 steps (median
  4.7e-3 and 3.5e-4), so they are deterministic differences between the codes, not decomposition noise. The high-resolution
  differences are about twice `ErrTolForceAcc` = 0.0025, of the size expected from two TreePM codes at this tolerance, as
  in the cosmological box (26.2).
- **Systematic part.** GADGET-4's forces along the displacement are larger by 3.3e-4 (low resolution) and 9e-4 (high
  resolution), well below `ErrTolForceAcc`. GADGET-4's dark matter is slightly further evolved: rms displacement since z = 50
  larger by 3.9e-4 (high resolution) and 2.0e-4 (low resolution) at z = 20. Its gas is hotter on average, by 1.6e-3 in the
  high-resolution region and 2e-4 elsewhere; the bias depends on how strongly a cell has been heated (+4e-4 for unheated
  cells, +2.5e-3 for cells heated 2 to 5 times, -6e-4 above 20 times), and its cause is not established. An independent
  TreePM evaluation at the first step agrees with GADGET-4's kick to 2e-5 (low resolution) and 2e-4 (high resolution). It uses
  the same PM scheme (CIC, deconvolution, 4-point differences), sums the short-range forces exactly, and assumes that the
  acceleration grows in proportion to a during the step. AREPO's kicks are weaker than this evaluation; a fit puts most of
  the deficit in the component that follows the PM force (3.3e-4 and 8.4e-4), and for high-resolution particles AREPO's
  short-range component is weak as well. AREPO's random force errors against the evaluation are also larger: rms 5.0e-4 and
  5.2e-3, against GADGET-4's 1.6e-4 and 7.6e-4. GADGET-4 conserves the total momentum to 3.7e-7 of the sum of m|p| (at most),
  AREPO to 3.7e-5 (40 to 200 times worse at the five outputs). The cause inside AREPO was not found at first (its PM potential
  normalisation agrees with GADGET-4's to 2.5e-6, and a first-order estimate of the error of `MULTIPLE_NODE_SOFTENING`
  points opposite to its momentum drift); it is AREPO's tree walk at `ErrTolForceAcc` = 0.0025 (found on 2026-12-13,
  section 30.7).
- **Mass, refinement, time steps.** GADGET-4's sums of the gas mass and of `HighResGasMass` are bitwise the same in all
  snapshots; AREPO's change only by the rounding of its single-precision output (up to 2e-10). Refinement starts at the same
  sync point (155, z = 27.13) in both codes, and by z = 20 the refined cells of both codes lie at the same four places
  (nearest counterparts 5 to 180 kpc/h apart): cells at the edge of the high-resolution region that gathered more than twice
  the target mass, not collapsing gas. Up to sync point 235 both codes made 8 refinements and 1 derefinement and have
  2,171,058 cells; single events happen a few steps apart, so the z = 20 snapshot has one cell less in AREPO. All particles
  and cells stayed on the largest time step at all sync points in both codes.
- **Groups.** Neither code finds a FoF group at any of these outputs (linking length 78.13 kpc/h in both). The closest pair
  of high-resolution particles at z = 20 is the same in both codes, 2.5 linking lengths apart. By a spherical-collapse estimate
  the first groups form at z of about 9 to 10. FoF and SUBFIND are therefore not tested by this part of the run.
- **Conventions.** The output potentials differ by a constant per particle type, for three reasons. GADGET-4 removes the
  softened self-potential G m/eps, which AREPO keeps in the potential it writes (3705 for high-resolution, 29636 for
  low-resolution particles; AREPO removes it only for `energy.txt`). GADGET-4 adds the TreePM zero point 4 pi r_s^2 G M / V
  (1105). And GADGET-4's tree walk keeps the r = 0 term of the short-range correction, +G m/(sqrt(pi) r_s), which cancels
  the particle's own contribution to the PM potential; AREPO skips it, so its potential and `energy.txt` keep the PM
  self-potential (21 and 171). The potential energies in `energy.txt` therefore cannot be compared as written; without the
  last two terms they agree at the first output within AREPO's six printed digits. In both codes
  `INDIVIDUAL_GRAVITY_SOFTENING` puts the low-resolution particles into the 5 kpc/h class, chosen by their mass; the 40 kpc/h
  of `SofteningComovingClass2` is used by no particle. With `TREEPM_NOTIMESPLIT`, GADGET-4 has no time-step limit from the PM
  displacement; AREPO's limit (0.015 in ln a at z = 17) is three times `MaxSizeTimestep` and does not bind yet.
- **Cost.** The machine was suspended for 8.85 hours (the codes' timers do not count it), and its speed changed during the
  run: at the switches between battery and AC power the hydrodynamics changed by 20 to 30 per cent and gravity by 7 per cent
  or less; at 11:53, on AC power, all parts sped up by about 30 per cent for an unknown reason. In the same state at the end
  (steps 225 to 235), a full step took 60.2 s in GADGET-4 and 49.7 s in AREPO (1.21); at the same steps in earlier charging
  states the ratio was 1.13 to 1.14. The gap is the gravity tree walk: 33.3 s against 23.5 s. GADGET-4 does 1.3 times as many
  interactions per particle, probably because of its more cautious opening rules (a larger safety box, `ErrTolThetaMax`, the
  opening of nodes that mix softenings; their shares were not measured), and about a third of the gap is waiting from load
  imbalance (5.0 s against 1.5 s), which depends partly on the machine state. Mesh construction (15.9 s against 15.6 s),
  hydrodynamics (6.9 s against 6.7 s) and PM (1.45 s against 1.48 s) cost the same. The physical memory was about 1.0 GB per
  rank.
- **Rest of the run.** 789 (GADGET-4) and 754 (AREPO) full steps remain to z = 0, about 13 to 20 hours per code with both
  running side by side on this machine (range 9 to 35 hours). The runs so far do not show how much sub-stepping will come.
  GADGET-4 may become relatively more expensive once sub-steps start: with `TREEPM_NOTIMESPLIT`, a sub-step with 10 per cent
  of the particles active or fewer gets no PM step and no short-range cut-off; its tree, built from the active particles only
  (`HIERARCHICAL_GRAVITY`), is walked over the whole box with Ewald corrections (below 1024 active particles direct
  summation is used), while AREPO's sub-steps compute only the short-range part. `~/mm-reference/m12/zoomfull/run_both.sh 1`
  continued from the restart files (same rank numbers) for about 5 hours per call (`TimeLimitCPU` 21000 in both parameter
  files, which may be raised on restart). The user made the whole run on a server instead (below); the 6-rank restart files
  are still in `g4/output/restartfiles` and `arepo/output/restartfiles`, next to the server's outputs, which a restart there
  would overwrite.

**Full run to z = 0** (2026-12-06, on the user's server, 32 ranks per code). Both codes were compiled there from the source
archives of the first part and started again from the initial conditions (the restart files of the first part need 6 ranks),
with its output list (15 outputs, z = 50 to 0); the Config options written into the snapshots are those of the first part. The
outputs and logs were copied back to `~/mm-reference/m12/zoomfull/{g4,arepo}/` (they replace the first part's snapshots), the
analysis is in `~/mm-reference/m12/zoomfull/analysis_z0/` (five analysts; every item they flagged was re-derived with its own
scripts by a sceptic). Both runs reached a = 1 without a warning in their logs: GADGET-4 after 13,914 s (12,492 sync points,
1,151 full steps), AREPO after 11,494 s (12,516 sync points, 1,365 full steps). `check.py` of the test passes in both codes (run
on the seven outputs of the test's own list, linked from the 15). Halos, profiles and gas statistics agree within the
expected scatter; three small systematic differences were confirmed (growth amplitude, heating of cold gas, gas in
low-resolution halos, the last one unexplained):

- **Main halo.** At z = 0, M200c 9.646e13 against 9.588e13 Msun (+0.60 per cent), R200c 655.0 against 653.7 kpc/h, FoF mass
  -0.69 per cent, centres 10.6 kpc/h apart (0.016 R200c), Vmax -0.16 per cent, spin parameter 0.030 in both, gas inside
  R200c 0.971 against 0.963 of the cosmic baryon fraction; the closest low-resolution particle is 3.58 (GADGET-4) and 2.50
  (AREPO) R200c from the centre. From z = 4 to 0, M200c agrees within 1 per cent at every output, and the main progenitors are
  the same groups. The profiles of dark matter, gas density, specific energy, entropy, radial velocity and velocity dispersion
  at z = 0, 0.5, 1 and 2 agree to about 1 per cent outside the inner few softening lengths, within the spread of the next
  three halos. The core entropy differs by 2.4 per cent at z = 0 (about 60 cells; the sign changes between outputs), and
  the accretion shock lies at 2320 against 2311 physical kpc/h (at the edge of the high-resolution region).
- **Halos.** 307 against 298 FoF groups and 103 against 108 subhalos at z = 0. The excess of 9 groups is in groups of fewer
  than 100 particles (230 against 216); with 100 particles or more the counts are 77 against 82, with 1000 or more 13 in
  both. The differences change sign between outputs. Groups matched by their
  particles agree in M200c by -0.0014 +- 0.0019 dex in the median (z = 3 to 0, groups of 1000 particles or more), with a
  scatter of 0.01 dex. Most groups found in one code only are small (fewer than 100 particles, most with fewer than 5
  high-resolution dark-matter particles); the larger ones are FoF bridges or mergers at a slightly different time, and so
  is the difference of the FoF mass of the second-largest group (5 per cent; M200c 0.5 per cent). An excess of the gas
  fraction inside R200c in GADGET-4 (+0.0010 to +0.0014 at a gas fraction of about 0.13, after correcting a mismatched pair;
  first reported as +0.0017) was not confirmed: about 2.5 sigma before the number of
  tests is taken into account, not significant for well-centred halos, the opposite sign at z = 0.5. GADGET-4's SUBFIND writes
  `SubhaloHalfmassRad` and `SubhaloVmaxRad` in physical units, AREPO's in comoving units (upstream conventions).
- **Gas.** The sums of the gas mass and of `HighResGasMass` stay bitwise constant in GADGET-4 and change by up to 6e-11 (gas
  mass) and 2.3e-10 (`HighResGasMass`) in AREPO's single-precision output. The numbers of cells agree to 7e-5 at z = 0 (2,262,446 against 2,262,606). Refinements
  150,443 against 155,283 and derefinements 59,048 against 63,728 give nearly the same net change (+91,395 against +91,555, the 160 cells by which the cell numbers
  differ): AREPO's extra events are
  short-lived cells at a few places on the edge of the high-resolution region between a = 0.33 and 0.66, where AREPO's largest
  step is half GADGET-4's (time steps, below). The density distribution and the density-temperature diagram of the
  high-resolution gas agree within their noise; no cell has a non-finite or non-positive density, energy or mass
  (`HighResGasMass` is negative at round-off level, above -5e-7 of the cell mass, in about a million cells in GADGET-4 and
  30,000 to 150,000 in AREPO). Both codes use the same energy
  floor (`MinEgySpec` 0.0507646 from `MinGasTemp`; AREPO's `Parameters` group shows the parameter's value 0).
- **Fields.** The 32-rank runs give the same comparison numbers as the 6-rank runs of the first part at z >= 20, in all
  printed digits; per cell, the rank count changes the velocities by about 1e-8 at z = 20 (AREPO's runs are bitwise
  identical at z >= 30), against 2e-3 between the codes: the differences between the codes are deterministic. They grow smoothly; by z = 0 the particles in halos are decorrelated
  (high-resolution dark matter: median offset 106 kpc/h, 0.27 of its mean spacing; 9 kpc/h in voids; low-resolution dark
  matter in voids 2.2 kpc/h). The total momentum has drifted by 4.3e-5 (GADGET-4) and 4.9e-5 (AREPO) of the sum of m|p| at
  z = 0, in nearly the same direction; GADGET-4's drift stayed below 7e-7 to z = 7 and grew as the sub-steps filled (they
  start at z = 11.8 in both codes and hold about 2,000 particles at z = 7 and 26,000 at z = 5); AREPO's was 1e-5 to 4e-5 from
  z = 40 on.
- **Growth amplitude (systematic, 2e-4).** GADGET-4's large-scale density field is larger by 2.2e-4 in amplitude (power
  +4.5e-4 at k < 0.2 h/Mpc at z = 0), in dark matter and gas alike; otherwise the two fields are the same (1 minus their
  correlation coefficient is below 2e-7). A linear-theory fit to all outputs needs GADGET-4's force to be larger by 3.9e-4
  from z = 50 to about z = 20 and equal afterwards (a constant difference at all times is excluded); the amplitude difference
  has not changed since z of about 5. This is the force difference of the first part, where GADGET-4 agreed with an exact
  TreePM evaluation; it lasts about 230 steps, not only the first one, and why it fades by z = 20 is not known. The force
  difference is AREPO's tree-walk error at the common `ErrTolForceAcc` (30.7). At fixed
  positions, AREPO's potential is also shallower than an exact evaluation, for all particle types; for low-resolution dark
  matter it scatters about the exact value 18 (z = 40) and 10 (z = 20) times as much as GADGET-4's (high-resolution dark
  matter 4 and 2 times; for gas the scatters are similar). This makes up most of the difference of the potential energies in `energy.txt` (with the
  conventions above taken out) at z >= 20, about half at z = 5 and a tenth at z = 0; at z = 0 GADGET-4's kinetic energy is
  higher by 4.4e-4 and its potential energy lower by 7.5e-4, mostly from the larger amplitude. The Layzer-Irvine residuals
  are 1.7e-2 of the source integral at z = 0 in both codes; to z = 1 AREPO's shallower potential more than accounts for
  their difference (130 to 160 per cent; the rest has the sign of AREPO's weaker force); at z = 0 (4 per cent of the
  residuals) the difference comes mostly from a part that builds up after a = 0.63, at the same time as the time steps of
  the codes diverge (below); a link was not tested.
- **Heating of cold gas (systematic, 3e-3 in u).** The same cells are hotter in GADGET-4: mean difference of ln u for the
  low-resolution gas +1.9e-4 at z = 20, +7.5e-4 at z = 10 and +3.5e-3 at z = 0, largest in voids and absent in halos. Both
  codes raise the entropy of this gas far above its initial value (mean ln(A/A_0) = 13.6 by z = 0 in both, no cell below
  it); from z = 10 on, GADGET-4's extra heating is on average 2 to 3e-4 of the entropy both generate (4e-5 at z = 40,
  1.3e-4 at z = 20); it is largest in weakly heated gas and about zero in the most heated gas. Per cell it follows the
  excess of GADGET-4's local velocity differences (correlation 0.5 to 0.6 at z = 40 to 20) and, more weakly (0.3 to 0.4),
  the same excess measured on the partner dark-matter particle, which has no hydrodynamics. The time steps are nearly the
  same while most of the offset builds up: all particles on one step to z = 15 (301 steps), then the same largest step and
  nearly the same sub-steps until a = 0.35 (z = 1.85), by when about 86 per cent of the z = 0 offset exists. The routines
  that change the energy are AREPO's. It is therefore most likely, at least in large part, the imprint of the larger amplitude on the small-scale velocity field, heated alike by the same Godunov scheme. In a second
  verification, fits against the local excess of velocity or displacement leave 24 to 75 per cent of it at zero excess, so
  a hydrodynamical part of up to that size is not excluded; separating the two would need another run.
  Revised by the 128^3 box (30.7): there the large-scale amplitude favours AREPO, yet the cold gas is again hotter in
  GADGET-4 by the same amount; the excess follows GADGET-4's larger small-scale (4 to 16 h/Mpc) amplitude, which comes from
  AREPO's weaker tree force at those scales. The zoom's small-scale amplitude was not measured.
- **Gas in low-resolution halos (systematic, unexplained).** At z = 1 the gas of halos more than 4 Mpc/h from the
  high-resolution region (only unrefinable cells) is more concentrated in GADGET-4: gas denser than 200 times the mean
  +1.2 +- 0.2 per cent, gas inside 0.5 R200m +0.5 per cent, inside R200m +0.1 per cent, with the dark matter equal within 0.2
  per cent; inside 0.5 R200m and R200m +0.5 and +0.3 per cent at z = 0.5, +0.5 and +0.2 per cent at z = 0; nothing at z = 3
  and 2. The growth amplitude accounts for +0.08 per cent. It starts where the largest steps of the codes differ, the
  probable cause (not tested).
- **Time steps.** AREPO's time-step limit from the PM displacement halves its largest step from a = 0.35 on (top bin 18
  instead of 19); GADGET-4 has no such limit (`TREEPM_NOTIMESPLIT`) and stays on bin 19 until a = 0.62, when more than a
  third of its particles need a smaller step (33.0 per cent at the first of 126 such steps) and all move one bin down.
  AREPO's push-down at every level of the cascade (section 16, item 27) leaves its bin 17 empty while its top bin is 18: for
  0.61 <= a < 0.85 (6.0 to 8.1e5 particles in bin 16 instead) and again for 0.95 <= a <= 0.99 (8.5 to 8.7e5).
  Independently, GADGET-4 has 3 to 8 per cent fewer particles in bins 15 and below from a = 0.3 on (bins 16 and below agree
  within 0.5 per cent before); the cause was not identified (AREPO's cells also take their hydro bin as gravity bin,
  section 16, item 28). The smallest bin is 14 in both (d ln a = 1.2e-4). GADGET-4 computes
  the PM force 2,745 times against AREPO's 1,366 (at every force computation with more than 10 per cent of the particles
  active, sub-steps included). Its
  flux limiter reduced 14,169 fluxes against 4,517, mostly at its larger steps between a = 0.33 and 0.67.
- **Cost.** 13,914 s against 11,494 s (1.21, as on the laptop). Gravity walk 6,837 s against 4,504 s: 0.94 times the force
  evaluations but 1.35 times the interactions (374 against 260 per evaluation; on sub-steps with 10 per cent of the particles
  active or fewer, which have no PM step and no short-range cut-off in GADGET-4, 488 against 192). Tree construction 504 s
  against 127 s for all trees (GADGET-4's timer includes the neighbour trees; AREPO's 127 s are its tree timer, 64 s, plus
  its separate neighbour-tree timer, 62 s); about 6 times for the gravity trees alone (389 s against 64 s). Mesh construction 3,594 s against 3,908 s, hydrodynamics 1,252 s against 1,276 s, PM 379 s against 285 s.
  Memory allocated on task 0 at most 339 MB against 265 MB.

30.6 Not tested
---------------

2D and plain 1D meshes with self-gravity (decision 37); `ISOTHERM_EQS` and stretched boxes are refused (decision 38).

30.7 Cosmological box with 2 x 128^3 particles (user request of 2026-12-13)
-------------------------------------------------------------------------

To check the differences of the zoom run in a uniform box, the comparison of `cosmo_box_adiabatic_3d` is repeated with
128^3 dark-matter particles and 128^3 cells in a 12.5 Mpc/h box (decision 41), in both codes with the settings of the
example scaled to the new resolution: `PMGRID=256`, `RCUT=7` in both codes, softening 2.5 comoving and 1.25 physical kpc/h
(6 and 3 in the 7.5 Mpc/h box of 32^3), no `HIERARCHICAL_GRAVITY` and a separate PM time step (no
`TREEPM_NOTIMESPLIT`), so that the time-step deviations 27 and 28 hardly act. Initial conditions at z = 127 from GADGET-4's
N-GenIC (2LPT, Eisenstein & Hu, Planck 2015, sigma8 0.8159, n_s 0.9667; rms displacement 0.28 of the particle spacing),
gas added as by the example's `create.py`; 12 outputs from the first step (z = 125.8) to z = 0. Everything is in
`~/mm-reference/m12/box128/` (`create_box128.py`, `icgen/`, `g4/`, `arepo/`); `server_box128.tar.gz` holds the source
archives, settings, initial conditions, `run_both.sh` and build notes for the user's server, tested here (build from the
archives and start). On 6 ranks per code side by side a step at z = 120 takes 72 s (GADGET-4) and 63 s (AREPO); the full run
(about 1.5 to 3 days here) is made by the user on the server, without a second AREPO run for the scatter (user decision).

**First step** (local runs, `box128/analysis_local/`). The momentum change of the first step was compared with an exact
TreePM evaluation as in the zoom run (30.5), now with the exact accelerations at both ends of the step (initial positions
and first-step positions), which removes the assumption that the force grows as a (it grows 1.002 times as fast here):

- Both codes kick the first step by 1.16e-3 too little, for every particle alike (in GADGET-4 the deviation from the
  evaluation has a random part of only 9e-6). The cause is the look-up of the kick factor, identical in both codes
  (GADGET-4 `time_integration/driftfac.cc`, AREPO `time_integration/driftfac.c`, from GADGET-2): the factor is tabulated at
  1000 points in ln a, and for times in the second interval of the table (index 1) it is extrapolated from the first
  interval (`u * table[0]`) instead of interpolated. The integrand grows as a^0.5, so the kick to a time in that interval
  is too small by 0.24 per cent of one table interval. Only times within the first 2/1000 of the run's range in ln a are
  affected, and the error cancels in the next step (kicks are differences of the tabulated integral), so the runs are not
  changed beyond a transient; only a snapshot written in that interval shows it. The first step of the zoom run ended
  inside the first interval and was not affected. Upstream behaviour of both codes; not changed.
- With the codes' kick factor in the evaluation, GADGET-4's first kick agrees with the exact one to 7e-7 (random part 9e-6).
  AREPO's is larger by 3.7e-4 (random part 4.9e-4); AREPO's output acceleration (`OUTPUTACCELERATION`) shows the same:
  +3.65e-4 in the component that follows the PM force, median error 3.6e-4 per particle. It is not a shift of the PM grid
  read-out, not AREPO's short-range table (127 single-precision entries; changes the forces by 1e-6), and not its Green's
  function, deconvolution or finite differences (identical to GADGET-4's). It is AREPO's tree walk: with
  `ErrTolForceAcc` = 0.0005 instead of 0.0025, AREPO agrees with the exact acceleration to 4e-7 (random part 1.7e-5).
  At the same nominal tolerance AREPO opens fewer nodes than GADGET-4 (whose walk does 1.35 times the interactions in the
  zoom run, section 29 and 30.5), and part of its error follows the large-scale force, with a sign that depends on the setup.
- The same holds for the zoom run (30.5): AREPO with `ErrTolForceAcc` = 0.0005 (one step, 6 ranks) agrees with the exact
  first kick of the low-resolution dark matter to +1.6e-5 (GADGET-4 +1.4e-5, AREPO at 0.0025 -3.2e-4), with a random part of
  1.3e-4 instead of 4.8e-4; for high-resolution dark matter AREPO's deficit halves (-1.09e-3 to -5.6e-4; GADGET-4 -1.8e-4,
  where the evaluation's treatment of mixed softenings limits the comparison). The larger growth amplitude of GADGET-4 in
  the zoom run (30.5) is therefore AREPO's tree-force error at the common `ErrTolForceAcc`, not an error of the port. In this
  box AREPO's error has the opposite sign at the first step, so AREPO's large-scale amplitude is expected to be the larger
  one early in the run.

**Full run** (2026-12-14, on the user's server, 32 ranks per code; outputs and logs in `box128/server_runs/{g4,arepo}/`, the
`ics.hdf5` links there point to a file that was not copied, the same file as `box128/g4/ics.hdf5`). Both codes reached a = 1
without a warning: GADGET-4 after 11,674 s (15,576 sync points), AREPO after 11,942 s (15,798). Analysis in
`box128/analysis_server/` (five analysts: growth, field statistics, gas thermodynamics, halos, conservation/logs/cost; every
finding re-derived from scratch by a sceptic in `verify_*`), and two follow-up tests in `box128/forcetest/` and
`box128/floorheat/` (each with a sceptic, `box128/verify_forcetest/`, `box128/verify_floorheat/`). The 32-rank first step
reproduces the local 6-rank one to 3e-8 (velocities) in both codes, against 3.7e-4 between the codes: the differences between
the codes are deterministic. Results:

- **Large-scale amplitude: the prediction holds.** AREPO's density field is the larger one at k < 2 h/Mpc at every output:
  P_G4/P_AREPO - 1 for dark matter at k < 1 h/Mpc (13 independent modes, k_f = 0.503 h/Mpc) -2.80e-4 +- 0.19e-4 at z = 31
  (all 13 modes negative), -2.4e-4 at z = 7, -1.9e-4 at z = 1, -2.45e-4 +- 0.6e-4 at z = 0, in gas alike to z of about 2; 1
  minus the correlation coefficient below 3e-8. Matched dark-matter displacements and the kinetic energy show the same
  (K_DM -2.9e-4 at z = 31, negative to z of about 3). The size is about half the zoom's, with the opposite sign, as AREPO's
  first-step force error (+3.7e-4 here, -3.2e-4 in the zoom) predicts. The integrated force difference, int eps d ln a =
  -2.06e-4 +- 0.18e-4, is 56 times the first step's own share, so AREPO's excess lasted beyond the first step; how long is
  not constrained (no output between z = 125.8 and 31). At z = 31 and 15 it no longer exists (force tests below), and the
  large-scale deficit of GADGET-4 shrinks after z = 31 (14 to 30 per cent by z = 2).
- **Small-scale amplitude: GADGET-4 is the larger one.** At k = 4 to 16 h/Mpc, GADGET-4's displacements are larger from
  z = 15 to 2 (+1.1e-4 at z = 15, +2.4e-4 to +5e-4 at z = 7 to 2, dark matter and gas alike), visible in the velocities at
  z = 31. GADGET-4's voids are emptier from z = 7 on (volume with rho < 0.1 mean +3.7e-5 at z = 7 to +5.2e-4 at z = 2, 8 of 8
  octants; confirmed by ID without a grid), with a sharper contrast between voids and walls.
- **Force tests at z = 31 and 15** (`forcetest/`): both codes and both tolerances started from the same snapshot (AREPO's
  snap_001 or snap_002; repeated from GADGET-4's snap_001) and wrote the acceleration at the start (AREPO
  `OUTPUTACCELERATION`, GADGET-4 `OUTPUT_ACCELERATION`); the sceptic computed an exact TreePM force for all 4.2 million
  particles. At 8 to 32 k_f (4 to 16 h/Mpc) both codes at `ErrTolForceAcc` = 0.0025 underestimate the force, AREPO more:
  dark matter at 8-16 k_f GADGET-4 -4.2e-4 (z = 31) and -1.4e-3 (z = 15), AREPO -7.2e-4 and -1.8e-3, so GADGET-4's force is
  stronger by +3.0e-4 and +3.75e-4 (16-32 k_f: +0.6e-4 and +5.9e-4; gas +3e-4 to +5e-4; errors 1e-5 to 2e-5). At 32-64 k_f
  at z = 31 both codes are too strong and AREPO is stronger by 8e-4, matching GADGET-4's smaller displacements there. The
  linear response to the measured difference reproduces the 8-16 k_f velocity excess at z = 15 (+2.68e-4 against +2.79e-4)
  and 68 (z = 15) to 91 per cent (z = 7) of the displacement excess; 30 to 55 per cent stays unexplained in some shells.
  GADGET-4 at 0.0005 is within 1.6e-6 of the exact force at z = 31 (7e-5 too weak at 8-16 k_f at z = 15); AREPO at 0.0005
  is still 2.0e-4 too weak there. At large scales AREPO at 0.0025 is now too weak (PM-like part -1.1e-4 at z = 31, -2.6e-4
  at z = 15) and GADGET-4 slightly stronger (+3e-5, 1.6 sigma at z = 31). GADGET-4 opens more nodes at the same tolerance
  (it also applies `ErrTolThetaMax`; 1.30 times AREPO's interactions over the run). So both systematic differences of the
  dark matter, large and small scales, are AREPO's larger tree-force error, which has a different sign on different scales
  and at different times.
- **Heating of cold gas.** The zoom's difference appears again with the same size and time course: matched cells are hotter
  in GADGET-4, d ln u = -1.3e-4 at z = 31 (AREPO hotter), then +3.0e-4 (z = 15), +1.1e-3 (z = 7), +3.4e-3 (z = 2), +2.5e-3
  +- 1.0e-3 (z = 0), in voids up to +6e-3 in ln A, none in halos; the most heated gas is cooler in GADGET-4 at z = 15 and 7.
  It does not follow the large-scale amplitude, which favours AREPO, so the zoom's explanation (30.5, the imprint of
  GADGET-4's larger large-scale amplitude) is wrong as stated. It follows the small-scale amplitude: in the Lagrangian
  regions of the cold gas that carries the excess, GADGET-4's dark-matter displacement excess at z = 7 is +5.8e-4 (8-16 k_f)
  and +1.2e-3 (16-32 k_f), and the gas follows the dark matter there within 1 to 5 per cent. By gravity alone, a gas-only
  excess could give the dark matter at most about a fifth of itself; the dark matter carries 77 to 104 per cent. The driver
  is therefore gravitational (the tree-force difference above), and the identical hydrodynamics turns the larger local flow
  amplitude into heat (non-adiabatic heating of 2 to 5 times the local amplitude excess; adiabatically GADGET-4's emptier voids
  would be colder). The energy floor (`MinEgySpec`, bitwise the same in both codes) cannot create it: clipping only raises the
  colder code's u, and GADGET-4 has slightly less gas at the floor. The energy code paths (update of u with the floor, energy
  kick, refinement and derefinement, limiters) behave the same. A small gas-specific part is not explained: at z = 31 the gas
  velocity excess at 16-32 k_f is 1.5e-4 above the dark matter's (10 times AREPO's first-step force difference between the
  gas and dark-matter lattices), +1.0e-4 at z = 15, gone by z = 7. Globally, the mass-weighted <ln T> is higher in GADGET-4
  by 2.5e-4 (z = 15) to 2.7e-3 (z = 3), its total thermal energy lower by 0.03 to 0.13 per cent at z = 31 to 7 (hot gas
  cooler), and the fraction of gas above 1e5 K agrees within 2e-4.
- **Field statistics.** The `compare_fields.py` metrics, adapted to 128^3 with AREPO's run as reference, are 3 to 10 times
  below those of the 32^3 comparison (as expected from 64 times the particles) and below its floors at every output. The gas
  power at k = 12 to 32 h/Mpc is higher in GADGET-4 by 0.4 to 2.9 per cent from z = 0.5 on (1 to 2.9 sigma per output, not
  established), and lower by 2e-3 to 4e-3 at k = 2 to 12 h/Mpc at z = 0 (not established). Refinements 235,490 against
  234,649, derefinements 404,245 against 403,901, first refinement at the same sync point; GADGET-4 ends with 497 more cells.
  The gas mass is conserved bitwise in both codes and the two totals are bitwise equal at all outputs (AREPO writes double
  precision here). No cell has a non-finite or non-positive density, energy or mass.
- **Halos.** Group and subhalo counts agree within about 2 sigma of a sub-volume jackknife at every output (z = 7 to 0), and
  the mass functions within their errors (8 of about 200 correlated thresholds beyond 1.9 sigma). 96 to 100 per cent of
  groups with 100 or more dark-matter particles are matched by their particles; matched groups agree in M200c within 1e-3
  dex in the median (scatter 0.006 dex above 1000 particles), and in FoF mass, Vmax and spin; the unmatched large groups are
  FoF bridges or mergers at a slightly different time. `check.py` of the 32^3 box, unchanged, fails only the position part
  of criterion c at all outputs (median offset 0.12 to 0.16 R200c against 0.1): the centres of small halos are rarely the
  same particle (19 per cent of pairs at z = 7, under 4 per cent at z <= 3) and the offset is twice the displacement of
  their members at z = 7, i.e. the choice of the potential minimum in flat cores; AREPO's own scatter in the 32^3 box was
  0.05 to 0.16. The zoom's excess of dense gas in low-resolution halos (+1.2 per cent at z = 1) is not seen: -0.25 +- 0.16
  per cent here, and about -0.1 per cent of gas inside R200c of matched halos (-0.0012 +- 0.0004 as an inverse-variance mean
  over correlated outputs). The setups differ in more than the time steps (the zoom's low-resolution particles are 512 times
  heavier and its low-resolution cells cannot refine), so this does not identify the zoom's cause. The 10 largest halos agree
  in their profiles within 0.5 per cent between 0.1 and 1 R200c; a lower core entropy in GADGET-4 (0.03 to 0.1 R200c) is
  not established (0.7 to 2.4 sigma).
- **Time steps.** Without `HIERARCHICAL_GRAVITY` both codes assign bins with the same rule (a cell's bin is the smaller of
  its gravity and hydro bins, GADGET-4 `kicks.cc`, AREPO `do_gravity_hydro.c`), so deviations 27 and 28 cannot act. Both
  runs have the same 1372 full steps and 1373 PM steps at identical times, the same history of the top bin and the first
  sub-step at the same time; the summed active work agrees to 1e-4; the lowest occupied bin is 12 in both. The zoom's
  shortfall of GADGET-4 particles in bins 15 and below (3 to 8 per cent) is absent (bins 16 and below: -0.12 +- 0.03 per
  cent). The zoom's time-bin differences therefore come from a setting only the zoom has (`HIERARCHICAL_GRAVITY` with
  deviations 27 and 28, `TREEPM_NOTIMESPLIT` in GADGET-4, adaptive softening, direct summation); this box cannot say which.
- **Conservation.** Total momentum: GADGET-4 1.0e-9 of sum m|p| at the first step, AREPO 1.7e-6; 6.8e-7 against 1.7e-5 at
  z = 31 and 8.0e-7 against 7.0e-6 at z = 15; from z = 7 on both drift alike (to 5e-5 to 1.1e-4, cosine of the directions
  0.74 to 1.00). The runs computed no potentials, so no Layzer-Irvine residual. Both codes write the gas kinetic energy in
  `energy.txt` without the factor 1/a^2 (upstream). AREPO's `energy.txt` has the accumulated energy of the floor
  (`EgyInjection`, last column); the port accumulates it but GADGET-4's `energy.txt` does not write it.
- **Cost (not a code comparison).** GADGET-4 ran on host `brutus`, AREPO on `taurus` (a first launch of GADGET-4 together
  with AREPO stopped after 2.7 s with an illegal instruction, probably the `-march=native` build on another processor; it was
  started separately). AREPO's log holds 85 million OpenMPI messages `Read -1, expected N, errno = 1` (failed single-copy
  transfers between ranks, all phases of the run), and one snapshot write of AREPO stalled for 277 s. The results are not
  affected (the first step reproduces the 6-rank run), but the times are not comparable: 11,674 s against 11,942 s, gravity
  walk 1.02 times AREPO's at 1.30 times the interactions, tree construction 1.32, mesh and hydrodynamics as in the zoom.
- **Summary.** Every systematic difference between the codes found in this box goes back to AREPO's larger tree-force error
  at the common `ErrTolForceAcc` = 0.0025, as in the zoom: larger early forces at large scales (AREPO's larger large-scale
  amplitude), weaker forces at 4 to 16 h/Mpc (GADGET-4's larger small-scale amplitude and emptier voids), and through the
  latter the extra heating of cold gas in GADGET-4. Unexplained: a gas-specific velocity excess at 16-32 k_f at z = 31 to 15
  (1e-4) and 30 to 55 per cent of the small-scale excess in some shells. Not tested: a run of both codes at
  `ErrTolForceAcc` = 0.0005, which would remove the force differences (both codes at 0.0025 are 1.3e-3 to 1.9e-3 too weak at
  4 to 16 h/Mpc at z = 15). The user decided not to make it (decision 42).

31. M13: repair of the connectivity at domain decompositions
=============================================================

Decisions 43 and 44 (2026-12-15). Design notes, the critic's review and all runs are outside the repository in
`~/mm-reference/m13/` (`design/`, `pre/` with the baseline, `runs/` with `results.jsonl`, `stage3.out`, `timing/`).

31.1 What was ported
--------------------

- `mesh/voronoi/voronoi_dc_update.cc` (AREPO: `domain/domain_DC_update.c` and the three calling functions of `domain/domain.c`,
  GPLv3 header, AREPO's function names), compiled with `VORONOI_REPAIR_CONNECTIVITY`. `domain_voronoi_dynamic_flag_particles()`
  is called at the start of `domain<simparticles>::domain_rearrange_particle_sequence()`, before stars and dissolved cells
  leave the gas block and before the exchange; `domain_voronoi_dynamic_update_execute()` after the local Peano-Hilbert
  reordering, AREPO's places. The domain object of the simulation particles knows the mesh through `domain::VoronoiMesh`, set
  by `voronoi::treeallocate()`; it stays NULL for SUBFIND's and the light-cone's domains, whose decompositions do not repair.
- The cells carry their old index and task through GADGET-4's particle exchange in `SphP.first_connection` and
  `last_connection`; their chains are kept in the translation table meanwhile. Step 1 tells each old task where its cells are
  now, step 2 translates the neighbour references (locally in place, otherwise by a request to the neighbour's old task), step
  4 sends each entry to the new task of its cell, step 5 relinks the chains in arrival order and rebuilds the free list. The
  differences from AREPO are item 1 of section 16. Always-on checks stop the code on an invalid old index or task, a cell
  reported twice, indices out of range, loops, an entry in two chains, and an entry whose owner ID does not match its cell.
- Memory: all buffers are movable Mem blocks with their own names. After a decomposition the list lies in front of the
  neighbour tree, whose non-movable blocks (top-level nodes on the first task of a single shared-memory island) it cannot pass;
  if it must grow there, `voronoi_grow_connectivity()` moves it to the top of the memory stack and keeps the old block under
  `DCAbandoned`, which the new `voronoi::treefree()` frees. For this, `data/mymalloc.{h,cc}` have two helpers behind
  `#ifdef VORONOI_REPAIR_CONNECTIVITY`: `mychange_basepointer_movable()` and `myblock_has_fixed_successor()`.
- `main/run.cc`, `time_integration/kicks.cc`: with the option the drops before the decompositions of the main loop, step 0
  and the light-cone buffer enlargement are left out; the drops at FoF/SUBFIND outputs and for the light-cone groups come after
  the tree has been freed (with `STARFORMATION`, before the extra decomposition at the output, which therefore does not repair).
- Range checks of the neighbour index in `voronoi_get_connected_particles()` (local entries before the particle is read,
  requests from other tasks: new). They never fire on a valid list; results are unchanged.
- `DEBUG_VORONOI_CONNECTIVITY` (`mesh/voronoi/voronoi_check_connectivity.cc`): value 1 checks the structure of the list at
  every mesh and around every repair and compares a hash over the pairs (cell ID, neighbour ID) before and after each repair,
  makes the list small at the start and moves it at every update where a non-movable block lies behind it; value 2 also builds
  the first mesh after each repair a second time from scratch and compares the faces (keyed by cell ID, neighbour ID and
  periodic image; faces below 1e-10 of the cell's surface area are not compared; geometry differences are reported only,
  thresholds fixed before the first run). The reference mesh saves and restores the cells, the mesh structure and the state of
  the random number generator, which the point location uses for ties (found in the review: without it the debug build changed
  results at round-off). The value 2 cannot be combined with `LIGHTCONE`.

31.2 Gates
----------

Baseline: the code of commit `1c3e4d5` (`git archive`, `~/mm-reference/m13/src_pre`), 15 regression tests plus the
star-formation and cooling boxes; all checkers pass (those that look up AREPO's run by the directory name were run with
`AREPO_REFERENCE_RUN` set).

- **Option off, bitwise.** All 17 baseline runs repeated with the new code without the option: bitwise identical. SPH
  regression (`G2-gassphere`, 4 ranks): bitwise identical.
- **Option on, checkers.** `gresho_2d`, `yee_2d`, `sedov_3d`, `sedov_refine_3d`, `scalar_advection_2d`, `scalar_refine_3d`,
  `sedov_highres_3d`, `evrard_3d`, `polytrope_3d`, `zeldovich_3d`, `evrard_open_3d`, the star-formation and cooling boxes, the
  current sheet on 8 ranks (`check.py` and criteria C2, C3), `cosmo_box_adiabatic_3d` (`check.py` and `compare_fields.py`
  against AREPO with `RCUT=7`: pass), `lightcone_3d` (mesh, 4 ranks), `mergertree_box_3d` (mesh, 8 ranks), and the variants
  with `VORONOI_STATIC_MESH` (`yee_2d`, without the regularization parameters, which the static mesh refuses with or without
  the option) and `OPTIMIZE_MEMORY_USAGE` (`sedov_refine_3d`): all pass. The list is set up from scratch once per run, plus once
  after each FoF output; every other decomposition repairs it.
- **Round-off.** Against the baseline the results differ at the level of round-off amplified by the flow, within the
  baseline's own rank-count scatter (8 against 4 ranks): largest L1 difference at the end `gresho_2d` 3.3e-12, `yee_2d`
  6.1e-13, `sedov_3d` 2.1e-8 (scatter 3.1e-8), `zeldovich_3d` 9.5e-3 (9.9e-3), `evrard_3d` 3.2e-2 (5.9e-2); in
  `sedov_refine_3d` the refinement differs by a few of 34,500 cells, as between rank counts.
- **Exact checks, value 1** (structure and hash at every repair, forced moves): `yee_2d` on 1, 2, 3 and 8 ranks,
  `gresho_2d`, `scalar_advection_2d`, `sedov_3d` on 1 and 2 ranks, `sedov_refine_3d` on 2 and 6 ranks and with a
  decomposition at every step and fragmented domains (`ActivePartFracForNewDomainDecomp` 0, `TopNodeFactor` 20; 111 repairs,
  57 entries of dissolved cells dropped), `scalar_refine_3d`, `sedov_highres_3d`, `evrard_3d`, `evrard_open_3d`,
  `zeldovich_3d`, the star-formation box on 1 and 4 ranks, the cosmological box to a = 0.26 (762 repairs, FoF and SUBFIND at
  two outputs, 13,610 entries dropped), and the zoom with the high-resolution PM grid (2.17 million cells, 8 ranks, 10 sync
  points, 31.7 million connections per repair): every check passes; the move of the list ran at nearly every update.
- **Mesh comparison, value 2** (on the 2D runs, `sedov_3d`, `sedov_refine_3d`, `evrard_3d`, `zeldovich_3d`): 8,103 meshes
  built from the repaired list compared with meshes built from scratch; no face missing or extra; largest relative
  differences of face areas 2.2e-13 and of volumes 3.4e-13 (`evrard_3d`; 1e-13 or less in the others). With the generator
  restored, the value-2 build of `sedov_refine_3d` (8 ranks) is bitwise identical to the build with the option alone.
- **Restarts, bitwise** (interrupted against uninterrupted, option on): `gresho_2d` (4 ranks, 5 restarts), `sedov_refine_3d`
  (8, 6), star-formation box (4), `zeldovich_3d` (8, 5), cosmological box to a = 0.26 (8 ranks, 8 restarts, snapshots and
  group catalogues): all bitwise identical.
- **Determinism**: `gresho_2d` and `sedov_refine_3d` run twice with the same binary: bitwise identical.
- **Listener ranks**: `sedov_3d` with two listener ranks (10 ranks) is bitwise identical to the 8-rank run: only the
  domain's communicator is used.
- A test build that fills every new Mem block with a fixed byte (0, then 255) gave bitwise identical results
  (`sedov_refine_3d` with the option, 8 ranks, to t = 0.01): the mesh code reads no uninitialized memory there.

Further tests (2026-12-16; 3 or 4 ranks, each run checked by a second agent; runs in `~/mm-reference/m13/runs/`, reports in
`~/mm-reference/m13/remaining/`). Group catalogues were compared dataset by dataset (`compare_snapshots.py` reads only the
particle data of a file and reports any group catalogue as identical).

- **Light-cone groups** (`LIGHTCONE_PARTICLES_GROUPS` with gas, the smoke test of section 26.4 restarted from its first
  snapshot on 3 ranks, value 1): 12 repairs, all checks pass. Both enlargements of the light-cone buffers are followed by a
  decomposition that repairs the list, and each of the 7 group findings by a new set-up of the list; the 7 light-cone group
  catalogues are written as before. The run without the debug option is bitwise identical in all 40 HDF5 outputs
  (snapshots, FoF and light-cone catalogues, cone files, maps; only the `Config` attribute of the debug option differs).
  Against commit `1c3e4d5` the largest L1 difference at the end is 1.1e-4, against 7.6e-5 between that code's runs on 3 and
  4 ranks. All catalogues of this setup contain no group (before M13 too): the test covers the code path, not the content.
- **Galilean invariance in 3D** (`galilean_test.py sedov_3d 1 0.5 0`, boosted run on 4 ranks against the unboosted run on 8):
  largest L1 difference 4.6e-2 at t = 0.04 (internal energy; velocity 2.5e-2, density 3.9e-3), the same to every printed digit
  with the option and without it (code of commit `1c3e4d5`). The two boosted runs differ by 1.7e-10, the two unboosted ones by
  2.1e-8 (scatter of `1c3e4d5` between 4 and 8 ranks 3.1e-8), with 24 repairs while cells cross the periodic faces: the option
  does not change the Galilean behaviour. The break itself is much larger than in `yee_2d` (3e-7, section 21); the boosted
  runs take 103 steps instead of 105 and their timestep hierarchies differ by sync point 50. AREPO breaks it by as much:
  its boosted run of `sedov_3d` (`galilean_test.py sedov_3d 1 0.5 0 --arepo`) differs from its unboosted run by 4.62e-2
  (internal energy; velocity 2.44e-2, density 3.90e-3), against GADGET-4's 4.64e-2: the break belongs to the scheme for this
  strong shock, not to the port.
- **FoF/SUBFIND with cooling and star formation** (the cosmological box with `COOLING`, `STARFORMATION`,
  `FOF_SECONDARY_LINK_TYPES=17` and the cooling and star-formation parameters of the star-formation box): the run to a = 0.26
  was not possible. GADGET-4's cooling (unchanged since the import) stops at a = 0.1433 (z = 5.98) with a convergence failure
  in `convert_u_to_temp()`: after the UV background switches on (z = 6.08), the temperature iteration of cold gas at mean
  density alternates between 9.07 K and 10.0 K across the bottom of the cooling table (10 K), below which the gas is taken as
  neutral. `MinGasTemp` is 5 K, the adiabatic box's value; that this is the cause is inferred (a higher floor, a physics
  choice, was not tried), and no run without the option reached that time. Up to the stop all 466 repairs passed the checks
  (value 1). Instead the runs stop at a = 0.126 with an output added at a = 0.123 (two FoF/SUBFIND outputs; changes beyond the
  planned test, accepted by the user, decision 46). With value 1 all 525 repairs pass; the option alone is bitwise identical to it
  (snapshots and group catalogues). At both outputs the extra decomposition of `STARFORMATION` does not repair, and the list
  is set up anew after the group finding (`main/run.cc`). One star forms (a = 0.1203, in the most massive group). Without the
  option no star forms (0.4 and 0.25 stars expected from `sfr.txt` with and without), and FoF finds 3 groups instead of 2 (the
  third with 33 particles, at the limit of 32); gas plus stars conserve the mass exactly, and the dark-matter positions differ by
  1e-5 kpc/h (median) and up to 30 kpc/h in the collapsed regions. No scatter run of this setup exists, so that this is amplified
  round-off plus one random star-formation event is inferred. `check.py` was not run (it assumes no star formation).
- **`FORCETEST`** (`evrard_3d` to t = 0.4, with `EVALPOTENTIAL`): `FORCETEST=0.01` makes no extra domain decomposition; with
  `DEBUG_VORONOI_CONNECTIVITY=1` all 18 repairs pass and `forcetest.txt` is written (relative force error median 5.4e-4, largest 3.5e-3, as
  without the option). Only `FORCETEST` >= 2 repeats the force test after a new decomposition (`gravity/gravity.cc`); there
  the list is repaired (272,918 connections, all checks pass) before `endrun()` ends the run, as designed. Without the
  option that repeat neither drops nor repairs the list, which is harmless only because the run ends: like
  `SECOND_ORDER_LPT_ICS` below, it rebuilds the neighbour tree and the domain while the mesh exists.
- **`SECOND_ORDER_LPT_ICS`**: not usable with cells, with or without the option. On a copy of the cosmological box's initial
  conditions moved back by the Zel'dovich displacement (with `SecondOrderICMasses`), the correction runs (fac1 = 203.562) and
  the decomposition after it repairs the list correctly, but the run stops at the first `free_mesh()` (`kicks.cc`) with
  "behind block=31 there are subsequent non-movable allocated blocks": `second_order_ic_correction()` frees and rebuilds the
  neighbour tree and the domain inside the gravity of step 0, after `create_mesh()`. Upstream limits besides: with HDF5
  initial conditions (without `GADGET2_HEADER`) neither the flag of second-order initial conditions nor `LptScalingfactor`
  is read, so fac2 = 0. The user decided to refuse the combination (decision 46): `constants.h` stops the build for
  `SECOND_ORDER_LPT_ICS` with `VORONOI`.
- **`RANDOMIZE_DOMAINCENTER`** (`evrard_3d`, full run, value 2): 526 repairs, all checks pass; the 526 meshes built from the
  repaired list have no face missing or extra, largest relative differences of face areas 2.1e-13, volumes 4.0e-13, cell
  centres 1.5e-12 (face centres 4.8e-6, most likely from a face just above the 1e-10 area threshold, whose centre is poorly
  defined; 1e-12 elsewhere). `check.py` passes (energy change 0.3579 of |E_pot(0)|, AREPO 0.3553). The run is not bitwise
  equal to the shifted run without the option: from the third decomposition on the shift vectors differ, because the shift
  (`domain_box.cc`) and the tie-breaking of the 3D point location draw from the same random number generator, and building
  the first mesh from the repaired list changes how often it is called. The present code without the option reproduces the
  earlier shifted run bitwise (all 19 shift vectors equal, to t = 0.4). The density L1 difference, 2.9e-4 at t = 0.4 and
  1.8e-2 at the end, is within the effect of the shift itself (section 30.3: 2.2e-3 and 2.8e-2).

31.3 Cost
---------

Pre-M13 binaries (commit `1c3e4d5`) against binaries with the option, same Config otherwise, interleaved, pinned to CPUs 4-11
(8 ranks) or 4-7 (4 ranks) on the otherwise idle laptop (`~/mm-reference/m13/timepair.py`, `timing/results.jsonl`). Times are
GADGET-4's own cumulative timers (`cpu.txt`); "mesh" is the timer `voronoi` (mesh construction including the ghost search
`findpoints`, the cell checks and `dynamic`, which now includes the repair).

| case | ranks | pairs | total before (s) | total after (s) | mesh before / after (s) | ghost search before / after (s) | repair (s) |
|------|-------|-------|------------------|-----------------|-------------------------|---------------------------------|------------|
| cosmological box (`cosmo_box_adiabatic_3d`, `RCUT=7`, z = 127 to 0) | 8 | 1 | 531.6 | 480.3 | 206.3 / 158.7 | 99.3 / 66.1 | 17.6 |
| `evrard_3d` | 8 | 2 | 606.4, 601.4 | 508.8, 473.4 | 186, 184 / 129, 120 | 88, 88 / 59, 55 | 6.6 |
| zoom with the high-resolution PM grid (2.17 million cells, first 10 sync points) | 8 | 1 | 1417.0 | 1357.8 | 471.7 / 395.6 | 188.4 / 147.3 | 28.1 |
| `gresho_2d` | 4 | 3 | 34.2, 36.0, 38.2 | 34.6, 37.8, 37.7 | 13.3-14.9 / 13.1-14.2 | 7.5-8.4 / 5.8-6.4 | 2.3 |

- In 3D the first mesh after a decomposition no longer needs the second pass of the ghost search over most tetrahedra, and the
  cell checks shrink (cosmological box 16.3 s to 3.4 s): the runs become 4 to 21 per cent faster, the cosmological box 9.6 per
  cent. In 2D the cheaper ghost search is used up by the repair, as M12 expected (section 29.4): `gresho_2d` is unchanged.
- The current sheet (128^2, 4 and 8 ranks) and `sedov_3d` (8 ranks) varied by up to 30 per cent between repeats of the same
  binary during these measurements; their differences (-24 to +27 per cent) are not significant.
- A first pair of the cosmological box is not used: the run before the change took 1345 s with the gravity tree at 591 s, the
  one after it 497 s with 218 s, i.e. the machine state changed between the runs; in the second pair the gravity tree took 213.7
  s and 213.3 s.
- Memory: the largest allocation over the tasks (without the generic buffers) is unchanged within 0.3 MB in all cases (for
  example 1338.8 against 1338.6 MB in `evrard_3d`, 2859.3 against 2859.1 MB in the zoom): the list now survives the particle
  exchange of the decomposition, but that is not the high-water mark.
- The option stays off by default (decision 44); the user switched it on in the 14 3D examples on 2026-12-16 (decision 45),
  not in the 1D and 2D examples (where it is refused, or brings nothing) and not in `tools/arepo_to_gadget4.py`.
