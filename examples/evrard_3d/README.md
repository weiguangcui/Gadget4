# evrard_3d

Not an example shipped with AREPO. It is the gate test of milestone M6 (`TODO_proposed.md`): the Evrard collapse of a
cold gas sphere, with the cells coupled to self-gravity, run with AREPO and GADGET-4 on the same initial conditions.

- Setup (`create.py`): M = R = G = 1, density M / (2 pi R^2 r), thermal energy per unit mass 0.05, gas at rest; the
  sphere is cut from a 28^3 grid that is stretched radially (as in GADGET-4's `examples/G2-gassphere`), about 11500
  cells. A mesh code cannot hold a vacuum: the sphere sits at the centre of a periodic box of length 6 that is filled
  with background cells of density 1e-5 on two nested grids (spacing 0.125 out to r = 1.6, 0.5 beyond).
- Gravity is periodic in both codes (AREPO's default; GADGET-4 has no open gravity in a periodic box). The periodic
  images of the sphere are 6 radii away; results are compared between the codes, not with the literature values
  for an isolated sphere.
- `Config.sh`, `param.txt`: from `noh_3d` without the `REFLECTIVE` options, with `SELFGRAVITY`, `EVALPOTENTIAL`,
  `OUTPUTPOTENTIAL`, `OUTPUT_VOLUME`, `OUTPUT_IN_DOUBLEPRECISION`; `GravityConstantInternal 1`, softening 0.02 (fixed),
  `ErrTolForceAcc 0.0005`, `ErrTolIntAccuracy 0.025`, `TimeMax 1.6`, `TimeBetSnapshot 0.4`, `MaxSizeTimestep 0.025`
  (outputs on GADGET-4's output grid).
- `check.py`: mass conserved to 1e-12; total energy (with the potential written in the snapshots) constant to 3 per
  cent of the initial potential energy; thermal energy at t = 1.2 at least 5 times the initial one. The thresholds
  were set before the first run of either code.

- In this directory, `Config.sh` and `param.txt` are the GADGET-4 versions, made with `tools/arepo_to_gadget4.py`
  from the AREPO settings described above. The reference runs use 8 MPI ranks (about 8 minutes).
- AREPO shifts the box randomly at every domain decomposition when self-gravity is on and then writes a wrong
  `CenterOfMass` field; for comparisons, run AREPO with `DO_NOT_RANDOMIZE_DOMAINCENTER`
  (`documentation/moving_mesh_design.md`, section 22).
- **Open point.** Both codes change the total energy by 35 per cent of the initial potential energy (in the central
  shock), against the 3 per cent of `check.py`, and agree with each other in every energy to 0.1 per cent
  (`documentation/moving_mesh_design.md`, section 17, item 15). The criterion is left as it was until the author of
  the test plan decides how to change it.
