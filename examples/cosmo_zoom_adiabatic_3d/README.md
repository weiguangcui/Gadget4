# cosmo_zoom_adiabatic_3d (GADGET-4 moving-mesh port, after M12)

Cosmological zoom simulation with adiabatic gas: AREPO's `cosmo_zoom_gravity_only_3d` with gas cells split off all dark-matter
particles at start-up (`GENERATE_GAS_IN_ICS`, `SPLIT_PARTICLE_TYPE=2+4`), mesh regularization, refinement and derefinement of
the high-resolution gas only (`REFINEMENT_HIGH_RES_GAS`) and adaptive gas softening. It is not an AREPO example; the test
definition, with AREPO's settings, is in `~/mm-reference/extra-examples/cosmo_zoom_adiabatic_3d/`. The full run is on hold
(user decision of 2026-11-10): it takes about 13 hours on 8 ranks of this machine, and the user runs it on a larger server.

- `create.py <directory>` copies the zoom initial conditions (dark matter only, made by the user with MUSIC in
  `~/mm-reference/music-src/`) and writes the output list (z = 50, 4, 3, 2, 1, 0.5, 0). Its default file,
  `ics_zoom_min5_l8` (32^3 background), was never produced (MUSIC stopped: "subgrid is larger than half the box"). Two files
  exist and are selected with `ZOOM_ICS`: `ics_zoom_l8` (128^3 background, levelmax 8: 84,456 high-resolution and 2,086,595
  low-resolution particles, 2,171,051 gas cells after the split) and `ics_zoom_l9` (levelmax 9, the resolution of AREPO's
  example: 629,640 and 2,208,322 particles).
- **No high-resolution PM grid** (user decision of 2026-12-05, decision 40 of `documentation/moving_mesh_design.md`): with
  `PLACEHIGHRESREGION`, GADGET-4 stops at the first domain decomposition when the high-resolution particles span 1/8 of the box
  or more ("inappropriately big region selection", `src/domain/domain_box.cc`; upstream GADGET-4, SPH as well). In these
  initial conditions they span 0.21 of the box. AREPO has no such limit. The test is therefore run without the grid in both
  codes: the test definition comments out `PLACEHIGHRESREGION`, `ENLARGEREGION` and `GRIDBOOST` and adds
  `DO_NOT_RANDOMIZE_DOMAINCENTER` for AREPO (the original is kept as `Config.sh.with_highres_grid`).
- `Config.sh`/`param.txt`: translated from that test definition by `tools/arepo_to_gadget4.py`. GADGET-4 needs two options
  that AREPO does not: `TREEPM_NOTIMESPLIT` (required by `HIERARCHICAL_GRAVITY` with `PMGRID`) and `GADGET2_HEADER` (MUSIC
  writes GADGET-2's header). `RCUT=5.5` is AREPO's setting of this example and is the same in both codes.
- `make_region_ics.py <input ICs> <output ICs> [side]` writes initial conditions in which only the high-resolution particles
  inside a cube of the given side (default 0.1 of the box) around their median stay type 1 and the others become type 3 (same
  mass), so that the region of the high-resolution PM grid is smaller than 1/8 of the box. With these ICs, the original
  settings with `PLACEHIGHRESREGION` (and `SPLIT_PARTICLE_TYPE=2+4+8`) run in GADGET-4 and agree with AREPO (section 30.5 of
  `documentation/moving_mesh_design.md`).
- `check.py <run directory>` checks invariants (all outputs, gas mass conserved, finite values) and wide sanity ranges for the
  main halo at z = 0, and writes `summary_z0.txt` and `profiles_z0.txt`, which are to be compared between the two codes.

Short run on this machine with these settings (8 ranks, `ics_zoom_l8`, z = 50 to a = 0.0202195; section 30.5 of
`documentation/moving_mesh_design.md`): the same numbers of cells and of refinable cells; the high-resolution gas mass agrees
to 8e-8, mass and density of the cells to 3e-8 and 7e-8 (L1; about the precision of AREPO's single-precision output); the
specific energy differs by 1.6e-6, the velocities by 3e-5 (gas) and 2e-4 (high-resolution dark matter).
