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
