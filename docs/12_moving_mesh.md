
Moving-mesh hydrodynamics
=========================

[TOC]

This fork of GADGET-4 contains a port of the moving Voronoi-mesh
hydrodynamics of AREPO (public version, commit 351aa81; Springel 2010,
Pakmor et al. 2016, Weinberger, Springel & Pakmor 2020) as a
compile-time alternative to SPH. Gravity, time integration, domain
decomposition, I/O and restart files are GADGET-4's. The design, the
mapping of AREPO's files and variables to GADGET-4, and all
intentional deviations from AREPO are described in
`documentation/moving_mesh_design.md`.

**Status (milestones M4 to M13).** The finite-volume solver (exact and
HLLC Riemann solvers, slope-limited linear reconstruction, the two flux
half-steps per step of Pakmor et al. 2016, motion and regularization
of the mesh), the construction of the mesh in 1D, 2D and 3D on any
number of MPI ranks, local timesteps and the tree-based timestep
criterion, the coupling of the cells to self-gravity, refinement and
derefinement, comoving integration and passive scalars are ported and
tested against AREPO. GADGET-4's cooling and star formation act on
cells as on SPH particles. GADGET-4's analysis modules (FoF, SUBFIND,
merger trees, light-cones) work with cells. AREPO's spherically
symmetric 1D mesh (`ONEDIMS_SPHERICAL`), its memory option
`OPTIMIZE_MEMORY_USAGE`, its refinement restricted to
high-resolution gas (`REFINEMENT_HIGH_RES_GAS`) and its ideal
magnetohydrodynamics (`MHD`, with the HLLD Riemann solver and Powell
cleaning) are ported. AREPO's repair of the list of cell neighbours at
domain decompositions is ported as an option
(`VORONOI_REPAIR_CONNECTIVITY`).


Usage                                                      {#mm_usage}
=====

The switch is `VORONOI`; it requires `PERIODIC` and
`DOUBLEPRECISION=1`, and with it no SPH code is compiled. The options
of the mesh keep their AREPO names and are listed in the section
"Moving-mesh hydrodynamics" of the compile-time options. Gas particles
(type 0) are the mesh-generating points; the initial conditions are
read as for SPH (`InternalEnergy` holds the specific thermal energy).
Snapshots contain the same fields as AREPO's, with AREPO's dataset
names (`CenterOfMass`, `Volume`, `PressureGradient`, ...).

At present, gas in a periodic box can be simulated, with or without
self-gravity (periodic, or open with `GRAVITY_NOT_PERIODIC`, as in
AREPO) and in static or comoving coordinates: in 3D, in 2D (`TWODIMS`) and in 1D (`ONEDIMS`; on one MPI
rank and with `FORCE_EQUAL_TIMESTEPS`, as in AREPO's 1D examples).
Cells may have individual timesteps; `TREE_BASED_TIMESTEPS` adds
AREPO's non-local timestep criterion, which all of AREPO's 2D and 3D
examples use. In 2D and 3D cells can be split and merged
(`REFINEMENT_SPLIT_CELLS`, `REFINEMENT_MERGE_CELLS`).

**Cooling, star formation, passive scalars.** `COOLING` and
`STARFORMATION` use GADGET-4's module (the Katz et al. cooling and the
Springel & Hernquist multiphase model) for cells as well; its
parameters are those of the SPH runs. Cooling changes the thermal
energy of a cell and its total energy by the same amount; star
formation turns cells into star particles at the start of a
synchronization point, before the mesh is built, so that the
neighbours take over the volume of the cell. The metallicity of the
model is carried with the gas like a passive scalar.
`PASSIVE_SCALARS=<n>` adds n scalars per unit mass to every cell
(field `PassiveScalars` in initial conditions and snapshots), which are
exchanged with the mass flux and split and merged with the cells.

**Magnetohydrodynamics.** `MHD` with `RIEMANN_HLLD` (and usually
`MHD_POWELL`, as in AREPO's examples) evolves a magnetic field in every
cell. Initial conditions give it as `MagneticField` in Gaussian code
units (AREPO's convention; internally the field is stored without the
factor sqrt(4 pi)); `MHD_SEEDFIELD` sets a uniform field at the start
instead. Snapshots contain `MagneticField` and
`MagneticFieldDivergence` (and `BfieldGradient` with
`OUTPUT_BFIELD_GRADIENT`).

**Neighbour list across domain decompositions.** Each mesh is seeded
with the list of the neighbours of every cell in the previous mesh
(AREPO's connectivity list). By default this list is dropped at every
domain decomposition, and the first mesh after it is built without it.
With `VORONOI_REPAIR_CONNECTIVITY` the list is repaired there instead,
as AREPO always does (`domain_DC_update.c`): its references are
translated to the new order and task of the cells, and entries of
cells that have become stars or have been dissolved are dropped. The
mesh is the same either way; the option changes the order in which
the points are inserted, hence the results at the level of round-off
(with `RANDOMIZE_DOMAINCENTER` also the sequence of random shifts, see
the option's entry in the list of compile options), and it makes the
first mesh after a decomposition much cheaper. In 3D the timed runs
(cosmological box, `evrard_3d`, a zoom) are 4 to 21 per cent faster
with it (the cosmological box of the examples 10 per cent), with the same memory peak; in 2D the
saving is used up by the repair. The option is off by default, is set
in the `Config.sh` of the 14 3D examples, and is not available in 1D,
whose mesh has no list. At outputs with group finding and for the
group finding on the light-cone the list is still dropped and built
anew. For tests of new setups, `DEBUG_VORONOI_CONNECTIVITY=1` checks
the list at every mesh and around every repair (its structure, and a
hash over all pairs of neighbours before and after the repair) and
stops the code at any mismatch; `DEBUG_VORONOI_CONNECTIVITY=2` also
compares the first mesh after each repair with a mesh built from
scratch, which roughly doubles the cost of these meshes and is not
available with `LIGHTCONE`. In the tests neither value changed the
results.

**Writing baryon models for both methods.** A model that reads and
changes gas only through the functions of `src/hydro/gas_access.h`
(specific internal energy, density, pressure, sound speed, size,
removal of mass, addition of momentum) runs with SPH and with the
mesh; on the mesh these functions keep the conserved and the primitive
variables of the cell consistent. After kicking or heating gas
elements outside their active step, a model calls
`gas_update_tree_bounds()` on all ranks. `src/hydro/gas_ngb_search.h` finds
the gas elements within a radius of any point, across MPI ranks, in
both builds; the model supplies the function that acts on each of
them. Per-mass fields that must move with the gas are registered as
scalars (`voronoi::init_scalars()` in `src/hydro/scalars.cc`). The
rules and the differences between the methods that no interface hides
are listed in `documentation/moving_mesh_design.md`, section 13.1.

AREPO's settings can be translated with

    python3 tools/arepo_to_gadget4.py <directory with AREPO's Config.sh and param.txt> <output directory>

The script maps the names of options and parameters (e.g.
`NumFilesWrittenInParallel` to `MaxFilesWithConcurrentIO`, the
softening types to softening classes), drops AREPO's run-time switches
that are compile-time options in GADGET-4, sets `Hubble` from the
units as AREPO does, and stops for anything it cannot translate. It
warns if the output times would differ between the two codes: GADGET-4
rounds a requested output time to the nearest multiple of the largest
power-of-two step not larger than `MaxSizeTimestep`, while AREPO
writes at the first synchronization point after it.

Twenty-two examples are included: `examples/wave_1d` (AREPO's sound-wave
test), `examples/shocktube_double_1d` (a periodic double shock tube
that replaces AREPO's `shocktube_1d`, whose inflow/outflow boundaries
are not ported), `examples/yee_2d` and `examples/gresho_2d` (AREPO's
two vortex tests), `examples/sedov_3d` (a point explosion in a
periodic box, which replaces AREPO's `noh_3d` for the same reason),
`examples/evrard_3d` and `examples/polytrope_3d` (self-gravity) and
`examples/sedov_refine_3d` (refinement and derefinement),
`examples/zeldovich_3d` (a Zel'dovich pancake in comoving coordinates),
`examples/scalar_advection_2d` and `examples/scalar_refine_3d`
(passive scalars), and `examples/cooling_box_3d` and
`examples/sfr_box_3d` (cooling and star formation, each with an SPH
version for comparison), `examples/evrard_open_3d` (open gravity
in the periodic box of the cells), and `examples/cosmo_box_adiabatic_3d`
(FoF and SUBFIND), `examples/lightcone_3d` (light-cones),
`examples/mergertree_box_3d` (merger trees),
`examples/polytrope_1d_spherical` (spherically symmetric 1D mesh),
`examples/sedov_highres_3d` (refinement of high-resolution gas only),
`examples/alfven_wave_1d` and `examples/current_sheet_2d` (AREPO's
MHD examples), and `examples/cosmo_zoom_adiabatic_3d` (a cosmological
zoom simulation with gas, run without the high-resolution PM grid,
whose full run takes about a day on 6 ranks of a laptop and
about 4 hours on 32 ranks of a server).
Their `README.md` files explain how to run and check them with
AREPO's `create.py` and `check.py`.


Tests                                                      {#mm_tests}
=====

All tests are run with GADGET-4 and with AREPO on identical initial
conditions, and checked with AREPO's checkers.

**Sound wave (`wave_1d`).** The test passes AREPO's checker, whose
tolerance on the L1 error falls as N^-2, at all resolutions from 32
to 1024 cells. The errors of the two codes agree to 5 digits up to 512
cells and to 3 digits at 1024 cells, and both converge as N^-2.03:

![wave_1d convergence](../../documentation/img/moving_mesh_wave_1d_convergence.png)

**Periodic double shock tube.** The Sod problem of `shocktube_1d` sits
twice in a periodic box; until t = 5.7 each half holds the exact
solution, which is checked with the three criteria of AREPO's
`shocktube_1d` checker (L1 error, total variation, width of the
discontinuities). Both codes pass with identical errors; their
snapshots differ by at most 6e-14 (L1), and mass, momentum and energy
are conserved to round-off:

![double shock tube](../../documentation/img/moving_mesh_shocktube_double_1d.png)

With `RIEMANN_HLLC` and with `VORONOI_STATIC_MESH` the two codes also
agree to round-off (the static mesh in `wave_1d` bit for bit).

**Vortices in 2D (`yee_2d`, `gresho_2d`) and point explosion in 3D
(`sedov_3d`).** The two vortex tests pass AREPO's checkers with the
errors of AREPO's reference runs. On identical initial conditions the
final snapshots of the two codes differ by 8e-13 (`yee_2d`) and 5e-12
(`gresho_2d`) in the L1 norm, with local timesteps and on 4 MPI ranks.
In `sedov_3d` the cell volumes of the initial mesh agree with AREPO's
to 3e-14 and add up to the box volume to 2e-14; at the final time the
codes differ by 3e-8, which is the level at which AREPO differs from
itself when it runs on 4 instead of 8 ranks (round-off, amplified by
the flow). Mass, momentum and energy are conserved to round-off.

![2D and 3D tests](../../documentation/img/moving_mesh_2d3d_tests.png)

The results do not depend on the number of MPI ranks beyond round-off
(1, 4 and 8 ranks). A run with boosted initial conditions reproduces
the unboosted one to 3e-7 (`yee_2d`, boost of about the sound speed);
AREPO gives the same number. A run interrupted and resumed from
restart files gives bitwise identical snapshots. With the switch off,
the SPH code gives bitwise identical results to the unmodified code.

**Self-gravity (`evrard_3d`, `polytrope_3d`) and refinement
(`sedov_refine_3d`).** A polytrope in hydrostatic equilibrium stays in
equilibrium in both codes: its central density agrees between them to
0.1 per cent at all times. In the Evrard collapse the thermal, kinetic
and potential energies agree to 0.1 per cent and the radial profiles to
0.04 to 1 per cent (median), with larger local differences at the shock
front. The differences are those of the two gravity solvers, which
this port does not unify. Both codes change the total energy of the
Evrard collapse by 35 per cent of the initial potential energy in the
central shock: public AREPO couples gravity to the cells through their
velocities only, and the mass that flows across faces carries
potential energy that is not accounted for. With refinement and
derefinement, the number of cells of the two codes agrees to 0.1 per
cent and the distribution of cell masses to a few per cent; a restarted
run gives bitwise identical snapshots.

![gravity and refinement](../../documentation/img/moving_mesh_gravity_refinement.png)

**Comoving integration (`zeldovich_3d`).** A plane-wave perturbation of
cold gas in an Einstein-de Sitter universe collapses into a pancake.
Before the caustic the cells follow the analytic growth to 0.3 per
cent, and density and velocity agree with the analytic solution to
3.6 and 2.2 per cent (L1) at half the caustic amplitude, in both codes
alike. Closer to the caustic (80 per cent of the amplitude) both codes
heat the gas in the core of the pancake to about 3e6 K, where the cold
solution stays below 1 K; the core is then 7 per cent too dense. Godunov
schemes are known to heat cold supersonic flows, and public AREPO has
no remedy. A cosmological box with gas generated from N-GenIC dark
matter, with refinement and derefinement, runs and restarts bitwise
identically.

**Open gravity (`evrard_open_3d`).** With `GRAVITY_NOT_PERIODIC` the
cells stay periodic but gravity is open. In the Evrard collapse moved
off the centre of the box, the accelerations agree with an open
direct summation to 5e-4 (median; AREPO 7e-4) and are closer to it than
to the periodic sum at every cell where the two differ; the energy
budget agrees with AREPO's to 5e-4 of the potential energy.

**Passive scalars, cooling and star formation.** A scalar wave carried
by a uniform flow (`scalar_advection_2d`) moves exactly with the gas on
the moving mesh (phase error 1e-9 rad after three wavelengths); on a
static mesh, where it crosses the faces, it keeps 99.6 per cent of its
amplitude. Both codes give the same numbers; their scalar fields
differ by 1e-14. Mass times scalar is conserved to round-off, also
while cells are split and merged (`scalar_refine_3d`), and a scalar
that starts at 1 everywhere stays exactly 1. A box of hot gas cooled
by GADGET-4's cooling (`cooling_box_3d`) follows the same temperature
history with cells as with SPH particles, to 1e-4 to 2e-3, except
during the runaway cooling from 4e5 to 1e4 K, where it differs by up
to 3 per cent: the SPH density estimate is 0.1 per cent too low on the
lattice of this test, and with density-matched SPH initial conditions
the two agree to 1e-6. The cooling times (mean temperature below
1e5 K) agree to 7e-4. Star formation in a dense box (`sfr_box_3d`) converts
the same fraction of the gas into stars with cells as with SPH
particles, to 0.25 per cent.

![passive scalars, cooling, star formation](../../documentation/img/moving_mesh_baryons.png)

**Group finders, merger trees and light-cones.** In an adiabatic
cosmological box with cells (`cosmo_box_adiabatic_3d`, 32^3 dark-matter
particles and cells), FoF and SUBFIND find the same massive groups as
AREPO at every output; their positions, masses and gas fractions agree
within the scatter between AREPO's own runs on 6 and 8 ranks. Group
finding on a snapshot gives the same catalogue as during the run. The
merger trees of the same box with cells are consistent and follow the
same main branches as with SPH or dark matter only. In a light-cone of
a Zel'dovich pancake (`lightcone_3d`), every cell crossing the
light-cone is recorded once, where the snapshots before and after put
it (to 7e-5 Mpc/h), and the mass maps hold exactly the recorded
mass, as with SPH.

**Spherical 1D mesh, memory option, high-resolution gas.** A polytrope
in hydrostatic equilibrium on a spherically symmetric 1D mesh
(`polytrope_1d_spherical`) stays in equilibrium as in AREPO; the two
codes agree to 1e-13. With `OPTIMIZE_MEMORY_USAGE` the results are bit
for bit those without it, and the points of the mesh take half the
memory. In a blast in a box of two resolutions (`sedov_highres_3d`),
only the cells of the high-resolution half are refined and derefined;
the number of cells and the high-resolution gas that flows into the
low-resolution half agree with AREPO to a few per cent.

**Magnetohydrodynamics.** AREPO's Alfvén wave (`alfven_wave_1d`) passes
AREPO's checker with AREPO's errors; the two codes agree to round-off
(1e-20 in the wave amplitude of 1e-6). AREPO's current sheet
(`current_sheet_2d`) passes AREPO's checker; this problem amplifies
round-off so strongly that AREPO's own runs on 4 and 8 ranks differ by
20 per cent at the end, and GADGET-4 stays within that scatter (in the
first 0.2 time units the codes agree to round-off). Timed under equal
conditions (see below), GADGET-4 is faster than AREPO on this problem.

**Repair of the neighbour list.** Without `VORONOI_REPAIR_CONNECTIVITY`
the results are bitwise those of the code before the option was added.
With it, all checkers pass, and in the regression tests the results
differ from those without it by less than the scatter between runs on
4 and 8 ranks (in a light-cone run by about the scatter between 3 and
4 ranks); with `RANDOMIZE_DOMAINCENTER` the sequence of random shifts
changes, and the results differ by less than the shift itself changes
them. About 8,600 meshes built from repaired lists (in 2D and 3D, with
refinement, self-gravity, comoving integration and the random box
shift) have the same faces as meshes built from scratch at the same
time (faces below 1e-10 of a cell's surface are not compared), with
areas and volumes equal within 4e-13. The checks of the list pass in runs
on 1 to 8 ranks, with star formation, FoF and SUBFIND (also with
cooling and star formation together), light-cone group finding, the
force test and a zoom simulation with 2.2 million cells. Runs
interrupted and resumed from restart files are bitwise identical to
uninterrupted ones.

**Performance.** Pinned to identical cores, the mesh hydrodynamics runs
7 to 22 per cent faster than AREPO and scales alike from 1 to 8 ranks
(and 9 to 14 per cent faster again since the domain decomposition
balances the cells by their number). A cosmological box with dark
matter takes 1.2 to 1.3 times AREPO's time with the same force split
in both codes (1.23 times with AREPO's default `RCUT=4.5`, 1.28 times
with GADGET-4's default `RCUT=7`, which the examples, the translator
and AREPO's comparison runs use wherever AREPO's configuration sets no
`RCUT`): GADGET-4's gravity opens tree
nodes more conservatively, and the mesh connectivity is rebuilt after
each domain decomposition (these timings are without
`VORONOI_REPAIR_CONNECTIVITY`, which makes this box about 10 per cent
faster). Its matter distribution (power spectra,
density distributions, images, mass functions) agrees with AREPO's
within AREPO's own scatter between rank counts. A cell needs 2.1 kB of memory in
2D and about 3 kB in 3D (AREPO 2.4 kB). Runs with several shared-memory
islands and listener ranks give the same results as without them.

AREPO shifts the whole box by a random vector at every domain
decomposition when self-gravity is on, and then writes a wrong
`CenterOfMass` field; it is run with `DO_NOT_RANDOMIZE_DOMAINCENTER` for
the comparisons. GADGET-4 shifts the box only with
`RANDOMIZE_DOMAINCENTER`, which these tests do not set.

Two differences to AREPO were found with these tests and are
described in `documentation/moving_mesh_design.md`: the tree walk of
`TREE_BASED_TIMESTEPS` is exact here, whereas AREPO's can skip the
cell that sets the timestep (its result then depends on the number of
MPI ranks, by up to 1e-3 in `sedov_3d` with a static mesh); and
`sedov_3d` with `RIEMANN_HLLC` stops with a negative pressure in both
codes.


Limitations                                                {#mm_limits}
===========

- The 1D mesh runs on one MPI rank and needs `FORCE_EQUAL_TIMESTEPS`,
  as in AREPO.
- FoF and SUBFIND treat cells as gas particles. At an output with group
  finding the mesh is freed and built again afterwards, as in AREPO.
  In the light-cone, a cell is recorded where its mesh-generating point
  crosses the past light-cone, with the fluid velocity (momentum over
  mass). With `LIGHTCONE`, all particles are drifted at every
  synchronization point (in SPH builds too), so that the light-cone
  buffers can be enlarged in time.
- Cooling and star formation are GADGET-4's, not AREPO's: AREPO's
  star-formation model (which spawns stars of the target mass from
  cells when refinement is on) is not ported. Star formation is not
  available in 1D or with `VORONOI_STATIC_MESH`.
- Refinement and derefinement work in 2D and 3D only (as in AREPO).
- Not ported, by decision: reflective and inflow/outflow boundaries
  (AREPO's `REFLECTIVE_X/Y/Z`); mesh runs are always periodic (gravity
  may be open, `GRAVITY_NOT_PERIODIC`, but not with `PMGRID`, FMM,
  comoving integration or a cosmological constant in physical
  coordinates; particles wrap at the faces of the box).
- `ISOTHERM_EQS` and stretched boxes (`LONG_X_BITS` etc.) are not
  available with cells (future work, outside this branch).
- `SECOND_ORDER_LPT_ICS` is refused with cells: its correction rebuilds
  the neighbour tree and the domain while the first mesh exists, which
  then cannot be freed (and with HDF5 initial conditions GADGET-4 reads
  neither the flag nor the scale factor of second-order initial
  conditions). Use initial conditions that already contain the
  second-order displacements (e.g. N-GenIC with `NGENIC_2LPT`, or
  MUSIC).
- Self-gravity in 2D and in the plain 1D mesh has not been tested: the
  gravity of GADGET-4 is three-dimensional (AREPO uses a 2D PM solver in
  2D).
- `RANDOMIZE_DOMAINCENTER` (and with it `PLACEHIGHRESREGION`) works with
  cells, but not in 1D and not with `GRAVITY_NOT_PERIODIC`. The
  high-resolution PM grid of `PLACEHIGHRESREGION` (size `HRPMGRID`) agrees
  with AREPO's in a zoom simulation with cells. As with SPH, GADGET-4
  stops if the particles that define the high-resolution region span 1/8
  of the box or more (AREPO has no such limit). The shift changes the results as much as AREPO's own random
  shift does (it changes the force errors at every domain decomposition).
- `tools/arepo_to_gadget4.py` translates the settings of an AREPO run;
  it adds what GADGET-4 needs beyond AREPO's options (for example
  `RANDOMIZE_DOMAINCENTER` and `HRPMGRID` for zoom simulations,
  `GADGET2_HEADER` for initial conditions in format 1 or 2) and takes
  AREPO's default `DIRECT_SUMMATION_THRESHOLD` of 3000.
- MHD: AREPO's magnetic-field properties of subhaloes are not available
  (GADGET-4's SUBFIND is used); with `ONEDIMS_SPHERICAL`, as in AREPO,
  the magnetic field has no geometric source terms.
- The search for the neighbours of a cell across a periodic boundary
  takes the nearest image; the box must therefore be at least a few
  cells wide in every dimension.
