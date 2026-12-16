# evrard_open_3d

Not an example shipped with AREPO. It is the gate test of open gravity in the periodic box of the cells
(`GRAVITY_NOT_PERIODIC`, AREPO's option), milestone M9 (`TODO_proposed.md`).

- Setup (`create.py`): the Evrard collapse of `evrard_3d` (gas sphere of mass 1 and radius 1 with density proportional to
  1/r in a periodic box of side 6 with a low-density background, G = 1), moved by (-1, -1, -1) and wrapped, so that the
  sphere lies off the centre of the box: about 1000 cells then feel open gravity differently from periodic gravity by more
  than 10 per cent.
- `Config.sh`, `param.txt`: the GADGET-4 versions translated from the AREPO settings (`evrard_3d` plus
  `GRAVITY_NOT_PERIODIC`, `OUTPUTACCELERATION`, `DO_NOT_RANDOMIZE_DOMAINCENTER` and `PeriodicBoundariesOn 0` for AREPO;
  GADGET-4 keeps `PERIODIC` for the cells).
- `check.py`: mass conservation; the accelerations at t = 0 against an open-boundary direct summation over all cells
  (median and 99th percentile of the relative error below 3e-3 and 1e-2, set from AREPO's run, 7.1e-4 and 2.2e-3, before
  GADGET-4 was run) and, at every cell where open and periodic (minimum-image) sums differ by more than 10 per cent,
  closer to the open sum; the largest change of the total energy within 0.01 |E_pot(0)| of AREPO's (AREPO's run is found
  as described in `../sedov_3d/README.md`); the collapse.
- Result: both codes pass. GADGET-4: median 5.0e-4, 99th percentile 1.7e-3, all 999 cells closer to the open sum,
  energy change 0.2346 against AREPO's 0.2340. The same run with periodic gravity fails (99th percentile 1.7, no cell
  closer to the open sum). Reference runs on 8 ranks: about 4 minutes in each code, plus 2 minutes for the check.

Run: `python3 create.py ./`, `make -j 8 DIR=examples/evrard_open_3d`, `mpiexec -np 8 ./Gadget4 param.txt`,
`python3 check.py ./ False`.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
