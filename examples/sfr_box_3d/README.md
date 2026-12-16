# sfr_box_3d

Smoke test of milestone M9 (not a gate): GADGET-4's star formation acting on cells.

- Setup: as `cooling_box_3d`, but with n_H = 100 cm^-3, `STARFORMATION` (GADGET-4's multiphase model with the parameters
  of `examples/CollidingGalaxiesSFR`) and double-precision output; about 45 per cent of the gas is turned into stars in
  49 Myr. `Config.sh`/`param.txt`: mesh run; `Config-sph.sh`/`param-sph.txt`: SPH run (run them as described in
  `../cooling_box_3d/README.md`).
- `check.py <SPH run> <mesh run>`: gas plus stellar mass conserved to 1e-12 in both runs and stars formed; it prints the
  stellar mass fraction, the numbers of gas elements and stars and the mean metallicity at each output.
- Result: stellar mass fraction at 49 Myr 0.4451 (SPH) and 0.4449 (mesh), agreeing to 0.25 per cent at every output;
  mass conserved to 3e-16.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
