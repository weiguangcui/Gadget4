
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

**Status (milestones M4 to M8).** The finite-volume solver (exact and
HLLC Riemann solvers, slope-limited linear reconstruction, the two flux
half-steps per step of Pakmor et al. 2016, motion and regularization
of the mesh), the construction of the mesh in 1D, 2D and 3D on any
number of MPI ranks, local timesteps and the tree-based timestep
criterion, the coupling of the cells to self-gravity, refinement and
derefinement, and comoving integration are ported and tested against
AREPO. Cooling, star formation and the analysis modules (FoF, SUBFIND,
light-cones) are not yet available for gas cells.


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
self-gravity and in static or comoving coordinates: in 3D, in 2D (`TWODIMS`) and in 1D (`ONEDIMS`; on one MPI
rank and with `FORCE_EQUAL_TIMESTEPS`, as in AREPO's 1D examples).
Cells may have individual timesteps; `TREE_BASED_TIMESTEPS` adds
AREPO's non-local timestep criterion, which all of AREPO's 2D and 3D
examples use. In 2D and 3D cells can be split and merged
(`REFINEMENT_SPLIT_CELLS`, `REFINEMENT_MERGE_CELLS`).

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

Eight examples are included: `examples/wave_1d` (AREPO's sound-wave
test), `examples/shocktube_double_1d` (a periodic double shock tube
that replaces AREPO's `shocktube_1d`, whose inflow/outflow boundaries
are not ported), `examples/yee_2d` and `examples/gresho_2d` (AREPO's
two vortex tests), `examples/sedov_3d` (a point explosion in a
periodic box, which replaces AREPO's `noh_3d` for the same reason),
`examples/evrard_3d` and `examples/polytrope_3d` (self-gravity) and
`examples/sedov_refine_3d` (refinement and derefinement) and
`examples/zeldovich_3d` (a Zel'dovich pancake in comoving coordinates).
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

AREPO shifts the whole box by a random vector at every domain
decomposition when self-gravity is on, and then writes a wrong
`CenterOfMass` field; it is run with `DO_NOT_RANDOMIZE_DOMAINCENTER` for
the comparisons. GADGET-4 does not shift the box.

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
- No cooling or star formation for gas cells yet; no FoF, SUBFIND or
  light-cones with `VORONOI`.
- Refinement and derefinement work in 2D and 3D only (as in AREPO).
- Not ported, by decision: reflective and inflow/outflow boundaries
  (AREPO's `REFLECTIVE_X/Y/Z`); mesh runs are always periodic.
- `ISOTHERM_EQS` is not available yet.
- The search for the neighbours of a cell across a periodic boundary
  takes the nearest image; the box must therefore be at least a few
  cells wide in every dimension.
