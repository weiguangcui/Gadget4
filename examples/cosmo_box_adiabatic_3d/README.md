# cosmo_box_adiabatic_3d (GADGET-4 moving-mesh port, milestone M10)

Gate test of FoF and SUBFIND with gas cells: AREPO's `cosmo_box_star_formation_3d` initial conditions (L8n32: 7.5 Mpc/h,
32^3 dark matter, z = 127) with gas added in the same way as `GENERATE_GAS_IN_ICS` (`create.py`), run adiabatically (no
cooling or star formation; fixed softening; PMGRID 64; refinement and derefinement) to z = 0 in AREPO and GADGET-4, with FoF
and SUBFIND at z = 3, 2, 1, 0.5 and 0.

- `create.py <directory>` reads the dark-matter initial conditions from AREPO's repository
  (`examples/cosmo_box_star_formation_3d/L8n32/ics`, or a copy named `ics_L8n32_dm`) and writes `ics.hdf5` and the output
  list.
- `Config.sh`/`param.txt`: GADGET-4 (translated from AREPO's settings by `tools/arepo_to_gadget4.py`); AREPO is run with
  `DO_NOT_RANDOMIZE_DOMAINCENTER`.
- `check.py <run directory>` compares the catalogues with AREPO's run of the same test (see its docstring). Its limits were
  set before the first run; on the user's decision of 2026-11-23 they are widened to AREPO's own scatter (2 x the
  difference between AREPO's runs on 6 and 8 ranks), and the sorted masses of the ten most massive groups are reported only.
- Result (8 ranks): passed. All of AREPO's massive groups matched at every output; medians of the group offsets 0.06 to 0.16
  R200, of the M200 differences 0.02 to 0.05, of the central subhalo masses 0.04 to 0.08, of the gas fractions 0.002 to 0.007
  (AREPO against AREPO: 0.05 to 0.16 R200, 0.03 to 0.04, 0.03 to 0.06, 0.001 to 0.006). See section 26.2 of
  `documentation/moving_mesh_design.md`.

Update of 2026-12-03 (user decisions, section 29.10 of the design document):

- Force split: with `RCUT=4.5` (AREPO's default short-range cut-off) the run takes 1063 s on 8 ranks instead of 1238 s
  (AREPO 867 s). This was a measurement of speed only (decision 33, revised the same day): `Config.sh` keeps GADGET-4's default
  `RCUT=7`, and AREPO's runs for the comparison set `RCUT=7` too (`arepo/run/variants/cosmo_box_adiabatic_3d_rcut7`, 967 s on
  8 ranks; 6-rank run for AREPO's scatter in `arepo/run/scatter/cosmo_box_adiabatic_3d_rcut7_np6`).
- `check.py`: the scatter is now AREPO's largest 6-rank-against-8-rank value over all outputs (decision 32), because AREPO's
  two runs happen to agree unusually well at single outputs. Passed with `RCUT=4.5` against AREPO's default runs. With
  `RCUT=7` in both codes, limit a as first defined failed at z = 0.5 (18 massive groups against AREPO's 15, limit 2; two of the
  extra groups are matched groups just above the threshold of 100 dark-matter particles). Since the user's decision of
  2026-12-05 (decision 39), limit a compares the number with the range between AREPO's numbers of groups with at least 110
  and at least 90 particles; with it the `RCUT=7` run passes (section 30.4 of the design document).
- `compare_fields.py <run directory>` (new) compares the matter distribution with AREPO's runs: power spectra of dark matter,
  gas and all matter, volume- and mass-weighted density distributions, the thermal-energy distribution, projected density
  images, and the mass functions of FoF groups, of M_Crit200 and of subhaloes, each against max(2 x AREPO's own 6-against-8-rank
  value, a floor) (criteria in its docstring, fixed before the run). Passed at every output; every statistic at most 0.71 of
  its limit (with `RCUT=7` in both codes: at most 0.73); cross-correlation of the density fields with AREPO's at least 0.997 up to the particle Nyquist frequency. Plots are
  written to `<run directory>/plots_fields/`.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
