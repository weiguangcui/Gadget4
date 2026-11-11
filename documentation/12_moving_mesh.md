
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

**Status (milestone M3).** The finite-volume solver (exact and HLLC
Riemann solvers, slope-limited linear reconstruction, the two flux
half-steps per step of Pakmor et al. 2016, motion and regularization
of the mesh) and the one-dimensional mesh are ported and tested
against AREPO. The 2D/3D mesh, the coupling to gravity, comoving
integration and refinement follow in the next milestones; until then
a run with gas stops at start-up if it needs one of them.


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

At present, gas can be simulated in 1D (`ONEDIMS`), on one MPI rank
and with `FORCE_EQUAL_TIMESTEPS`, as in AREPO's 1D examples.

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

Two examples are included, `examples/wave_1d` (AREPO's sound-wave
test) and `examples/shocktube_double_1d` (a periodic double shock tube
that replaces AREPO's `shocktube_1d`, whose inflow/outflow boundaries
are not ported). Their `README.md` files explain how to run and check
them with AREPO's `create.py` and `check.py`.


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
agree to round-off (the static mesh in `wave_1d` bit for bit). A run
interrupted and resumed from restart files gives bitwise identical
snapshots. With the switch off, the SPH code gives bitwise identical
results to the unmodified code.


Limitations                                                {#mm_limits}
===========

- 1D only, on one MPI rank, with `FORCE_EQUAL_TIMESTEPS` (milestone M3).
  The 2D/3D mesh comes with M4.
- No gravity, no comoving integration, no refinement and no cooling or
  star formation for gas cells yet.
- Not ported, by decision: reflective and inflow/outflow boundaries
  (AREPO's `REFLECTIVE_X/Y/Z`); mesh runs are always periodic.
- `TREE_BASED_TIMESTEPS`, `JEANS_REFINEMENT`, `OUTPUT_SURFACE_AREA`,
  `OUTPUT_MESH_FACE_ANGLE` and `ISOTHERM_EQS` are not available yet.
