# cosmo_zoom_adiabatic_3d (GADGET-4 moving-mesh port, after M12)

Cosmological zoom simulation with adiabatic gas: AREPO's `cosmo_zoom_gravity_only_3d` with gas cells split off all dark-matter
particles at start-up (`GENERATE_GAS_IN_ICS`, `SPLIT_PARTICLE_TYPE=2+4`), mesh regularization, refinement and derefinement of
the high-resolution gas only (`REFINEMENT_HIGH_RES_GAS`) and adaptive gas softening. It is not an AREPO example; the test
definition, with AREPO's settings, is in `~/mm-reference/extra-examples/cosmo_zoom_adiabatic_3d/`. The full run was put on
hold on this machine (user decision of 2026-11-10; about a day per code on 6 ranks, from its first part below) and made by
the user on a server (32 ranks, about 4 hours per code; below).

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

First part of the full run on this machine (2026-12-05/06; section 30.5 of `documentation/moving_mesh_design.md`): both codes
side by side with 6 ranks each, about 5 hours of computing, GADGET-4 to z = 19.7 and AREPO to z = 17.0, with restart files
(`~/mm-reference/m12/zoomfull/`, also source archives of both codes for continuing elsewhere). At the common outputs (z = 50
to 20) the fields agree closely; the differences start at the first step and grow roughly as the force difference of the two
TreePM codes would make them grow (z = 20: high-resolution dark matter 0.08 softening lengths apart in the median,
low-resolution 0.01; cell densities 5.5e-5 in L1 over all cells, median 4.6e-4 for the high-resolution cells). Refinement
starts at the same step in both codes, and by z = 20 the refined cells lie at the same four places. No FoF groups exist yet
(first groups at z of about 9 to 10), so the halo checks of `check.py` need the rest of the run: about 750 to 790 full steps,
13 to 20 hours per code with both running side by side on this machine. In both codes the low-resolution particles get the
5 kpc/h softening class (chosen by mass with `INDIVIDUAL_GRAVITY_SOFTENING`); `SofteningComovingClass2` is used by no
particle.

Full run on the user's server (2026-12-06, 32 ranks per code, both from the start, `ics_zoom_l8`, the first part's output
list; section 30.5 of `documentation/moving_mesh_design.md`; outputs and analysis in `~/mm-reference/m12/zoomfull/`):
`check.py` passes in both codes (on the seven outputs of the test's list); halos, profiles and gas statistics agree within the
expected scatter, apart from three small systematic differences (below). Main halo at
z = 0: M200c 9.646e13 against 9.588e13 Msun (+0.6 per cent), R200c 0.967 against 0.965 Mpc, centres 10.6 kpc/h apart, gas
inside R200c 0.971 against 0.963 of the cosmic baryon fraction, profiles within about 1 per cent outside the inner few
softening lengths. Group and subhalo counts (307 against 298, 103 against 108) differ only for small objects; groups matched
by their particles agree in M200c to 0.3 per cent in the median. The three systematic differences: GADGET-4's large-scale
amplitude is higher by 2.2e-4 (its force was larger by about 4e-4 before z = 20, and AREPO is the code that departs from an
exact TreePM evaluation); its low-resolution gas is hotter by 0.35 per cent in u at z = 0 (mean; largest in the cold gas of
voids, none in halos), most likely, at least in part, from the same cause; and the gas of low-resolution halos is more
concentrated in GADGET-4 at z = 1 (gas denser than 200 times the mean +1.2 per cent, gas inside 0.5 R200m +0.5 per cent),
probably from AREPO's smaller largest step (its time-step limit from the PM displacement, which GADGET-4 does not have with
`TREEPM_NOTIMESPLIT`). Wall-clock time 3.87 h against 3.19 h (1.21).

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
