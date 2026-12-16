# zeldovich_3d

Not an example shipped with AREPO. It is the gate test of milestone M8 (`TODO_proposed.md`): comoving integration of
cells, checked against the analytic Zel'dovich solution.

- Setup (`create.py`): Einstein-de Sitter universe (Omega0 = OmegaBaryon = 1, gas only, h = 0.5), periodic box of
  64 Mpc/h, 32^3 cells on a Lagrangian grid (with random offsets of 1e-3 cell sizes; on an exact lattice the mesh
  construction is about ten times slower, because nearly every geometric test is degenerate; a first run without the
  offsets did not reach the first output within 30 minutes), displaced by a single plane wave along x so that the
  pancake forms at
  z = 1. Start at z = 50 with T = 100 K at the mean density (adiabatic, u proportional to rho^(2/3)), end at z = 0.
  Self-gravity with TreePM (`PMGRID=64`).
- `Config.sh`, `param.txt`: from `evrard_3d`, with `PMGRID=64` and `DO_NOT_RANDOMIZE_DOMAINCENTER` (AREPO's random box
  shift corrupts its `CenterOfMass` output; GADGET-4 shifts the box only with `RANDOMIZE_DOMAINCENTER`, so the translator
  drops the option), comoving integration, units Mpc/h, 1e10 Msun/h, km/s, softening 0.1 Mpc/h, `MaxSizeTimestep 0.025`.
- Output times (`outputs.txt`, written by `create.py`): a = 0.2510, 0.3980 and 1, i.e. 166, 196 and 256 of 256 equal
  steps in ln a from a = 1/51 to 1. GADGET-4 rounds output times to this grid for `MaxSizeTimestep 0.025`, and AREPO
  writes at the first synchronization point after the requested time, which then lies on the grid as well.
- `check.py`: mass conservation to 1e-12 in every snapshot; before the caustic (a = 0.251 and 0.398, amplitudes 0.50
  and 0.80 of the caustic), L1 errors of the comoving density and of the x-velocity against the analytic solution below
  0.05 each (except the density error at a = 0.398, see below); the error of the internal energy is reported, not
  checked. The threshold was set before the first run of either code. The last snapshot is after the caustic and is
  only reported (comparison of the two codes).
- In this directory, `Config.sh` and `param.txt` are the GADGET-4 versions, made with `tools/arepo_to_gadget4.py`
  from the AREPO settings described above. `create.py` also writes `outputs.txt`. The reference runs use 8 MPI ranks
  (GADGET-4 4 minutes, AREPO 3 minutes).
- Density criterion close to the caustic: both codes meet it at a = 0.251 and miss it at a = 0.398 (L1 error 0.12 in
  both): the gas in the core of the pancake is heated to about 3e6 K long before the caustic, a known weakness of Godunov
  schemes in cold supersonic flows that public AREPO does not treat (`documentation/moving_mesh_design.md`, section 24).
  As decided by the author of the test plan on 2026-11-21 (section 17, decision 19), from 0.6 of the caustic amplitude on
  (here a = 0.398) `check.py` requires the density error to agree with that of AREPO's run of the same test to 0.01
  instead (AREPO's run is found as described in `../sedov_3d/README.md`). Both codes pass; their errors differ by 7e-4.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
