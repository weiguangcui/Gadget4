# evrard_3d

Not an example shipped with AREPO. It is the gate test of milestone M6 (`TODO_proposed.md`): the Evrard collapse of a
cold gas sphere, with the cells coupled to self-gravity, run with AREPO and GADGET-4 on the same initial conditions.

- Setup (`create.py`): M = R = G = 1, density M / (2 pi R^2 r), thermal energy per unit mass 0.05, gas at rest; the
  sphere is cut from a 28^3 grid that is stretched radially (as in GADGET-4's `examples/G2-gassphere`), about 11500
  cells. A mesh code cannot hold a vacuum: the sphere sits at the centre of a periodic box of length 6 that is filled
  with background cells of density 1e-5 on two nested grids (spacing 0.125 out to r = 1.6, 0.5 beyond).
- Gravity is periodic in both codes (AREPO's default). The periodic images of the sphere are 6 radii away; results are
  compared between the codes, not with the literature values for an isolated sphere. `../evrard_open_3d` runs the same
  collapse with open gravity in the periodic box of the cells (`GRAVITY_NOT_PERIODIC`).
- `Config.sh`, `param.txt`: from `noh_3d` without the `REFLECTIVE` options, with `SELFGRAVITY`, `EVALPOTENTIAL`,
  `OUTPUTPOTENTIAL`, `OUTPUT_VOLUME`, `OUTPUT_IN_DOUBLEPRECISION`; `GravityConstantInternal 1`, softening 0.02 (fixed),
  `ErrTolForceAcc 0.0005`, `ErrTolIntAccuracy 0.025`, `TimeMax 1.6`, `TimeBetSnapshot 0.4`, `MaxSizeTimestep 0.025`
  (outputs on GADGET-4's output grid).
- `check.py`: mass conserved to 1e-12; the largest change of the total energy (with the potential written in the
  snapshots), relative to |E_pot(0)|, agrees with that of AREPO's run of the same test to 0.01 (it replaces the first
  limit of 3 per cent, see the last item); thermal energy at t = 1.2 at least 5 times the initial one. The first
  thresholds were set before the first run of either code.

- In this directory, `Config.sh` and `param.txt` are the GADGET-4 versions, made with `tools/arepo_to_gadget4.py`
  from the AREPO settings described above. The reference runs use 8 MPI ranks (about 8 minutes).
- AREPO shifts the box randomly at every domain decomposition when self-gravity is on and then writes a wrong
  `CenterOfMass` field; for comparisons, run AREPO with `DO_NOT_RANDOMIZE_DOMAINCENTER`
  (`documentation/moving_mesh_design.md`, section 22).
- Energy criterion: both codes change the total energy by 35 per cent of the initial potential energy (in the central
  shock), against the 3 per cent that the first version of `check.py` allowed; public AREPO's gravity coupling does not
  account for the potential energy carried by the mass fluxes between cells. As decided by the author of the test plan on
  2026-11-21 (`documentation/moving_mesh_design.md`, section 17, decision 19), `check.py` now requires the largest change
  of the total energy (relative to |E_pot(0)|) to agree with that of AREPO's run of the same test to 0.01 (AREPO's run
  is found as described in `../sedov_3d/README.md`). Both codes pass; the energy changes differ by 0.0018.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
