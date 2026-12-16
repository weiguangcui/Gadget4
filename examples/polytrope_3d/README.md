# polytrope_3d

Not an example shipped with AREPO. It is the second gate test of milestone M6 (`TODO_proposed.md`): a 3D polytrope in
hydrostatic equilibrium, with the cells coupled to self-gravity, must stay static. Run with AREPO and GADGET-4.

- Setup (`create.py`): the star of AREPO's `polytrope_1d_spherical` (index 1: density rho_0 sin(r/a)/(r/a), pressure
  K rho^2 with K = 2 pi G a^2, `GAMMA=2`), with radius 0.2 at the centre of a periodic box of length 1, on a Cartesian
  grid of 48^3 cells (9.6 cells per radius). Outside the star the density is 1e-4 of the central one.
- Gravity is periodic in both codes; the tidal field of the images is 1.6 per cent of the star's gravity at its
  surface. Softening 0.01 (half a cell).
- Central sound speed 0.226, sound crossing time of the radius 0.89, free-fall time 0.98; the run ends at t = 2.
- `Config.sh`, `param.txt`: as `evrard_3d`, with `GAMMA=2`, `READ_MASS_AS_DENSITY_IN_INPUT`, `BoxSize 1`, `TimeMax 2`,
  `TimeBetSnapshot 0.5`, `MaxSizeTimestep 0.03125`.
- `check.py`: in every snapshot the mass is conserved to 1e-12, the central density stays within 10 per cent of its
  initial value and the rms velocity inside 0.8 radii stays below 10 per cent of the central sound speed. The
  thresholds were set before the first run of either code.

- In this directory, `Config.sh` and `param.txt` are the GADGET-4 versions, made with `tools/arepo_to_gadget4.py`
  from the AREPO settings described above. The reference runs use 8 MPI ranks (about 7 minutes).
- AREPO shifts the box randomly at every domain decomposition when self-gravity is on and then writes a wrong
  `CenterOfMass` field, which `check.py` uses; for comparisons, run AREPO with `DO_NOT_RANDOMIZE_DOMAINCENTER`
  (`documentation/moving_mesh_design.md`, section 22). Both codes pass.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
