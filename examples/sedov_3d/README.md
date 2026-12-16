# sedov_3d

Not an example shipped with AREPO. It replaces AREPO's `noh_3d`, which needs inflow boundaries (`REFLECTIVE_X/Y/Z=2`);
these are not ported to GADGET-4. It is the 3D test of pure hydrodynamics with a shock: a point explosion in a
periodic box, stopped before the shock reaches the box faces, run with AREPO and GADGET-4 on the same initial
conditions.

- Setup (`create.py`, from `noh_3d/create.py`): box of length 1, 32^3 cells on a Cartesian grid, density 1, pressure
  1e-6, gas at rest, gamma = 5/3. The thermal energy E = 1 is put into the 8 cells that touch the centre of the box.
  The initial conditions contain no random numbers.
- The Sedov-Taylor shock radius is R(t) = 1.15167 (E t^2 / rho)^(1/5). The run ends at t = 0.04, where R = 0.318; the
  box faces are at distance 0.5 from the centre.
- `Config.sh`, `param.txt`: the GADGET-4 versions, made with `tools/arepo_to_gadget4.py` from the settings of `noh_3d`
  without the three `REFLECTIVE` options, with `OUTPUT_IN_DOUBLEPRECISION` and `OUTPUT_VOLUME`, `BoxSize 1`,
  `TimeMax 0.04`, `TimeBetSnapshot 0.01`, `MaxSizeTimestep 0.005` and `MinSizeTimestep 1e-8`. The output times are
  multiples of `MaxSizeTimestep`, which is a power-of-two fraction of the run time, so that GADGET-4 and AREPO write
  at exactly the same times.
- `check.py`: in every snapshot, the cell volumes add up to the box volume and mass, momentum and energy are conserved,
  all to a relative 1e-12. In the last snapshot, the density maximum of the spherically averaged profile lies within 2
  cell sizes of the analytic shock radius and agrees with that of AREPO's run of the same test to 1 per cent, and the
  gas more than 3 cell sizes ahead of the shock is undisturbed to 1e-3. AREPO's run is found from the name of the run
  directory (`~/mm-reference/arepo-351aa81/arepo/run/examples/sedov_3d`, or `.../run/variants/<name>` for a variant)
  or given by the environment variable `AREPO_REFERENCE_RUN`.
- The comparison with AREPO replaces the first criterion "the density maximum exceeds twice the initial density",
  which neither code met at this resolution (1.85 in both; the analytic jump of 4 is smeared over the cells that
  resolve the blast). Decided by the author of the test plan on 2026-11-21 (`documentation/moving_mesh_design.md`,
  section 17, decision 19). Both codes pass; their density maxima differ by 3e-9.

Run (the reference runs use 8 MPI ranks; about 25 s):

    make -j 8 DIR=examples/sedov_3d
    cd <run directory> && cp <repository>/examples/sedov_3d/{Gadget4,param.txt,create.py,check.py} .
    python3 create.py ./ && mpiexec -np 8 ./Gadget4 param.txt && python3 check.py ./ False

GADGET-4 and AREPO agree to 3e-8 (L1) at t = 0.04, which is the level at which AREPO agrees with itself when the
number of MPI ranks is changed (`documentation/moving_mesh_design.md`, section 21).

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
