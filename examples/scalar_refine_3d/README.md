# scalar_refine_3d

Not an example shipped with AREPO. It is a gate test of milestone M9 (`TODO_proposed.md`): passive scalars while cells
are split and merged.

- Setup (`create.py`): the point explosion of `sedov_refine_3d` (32^3 cells, refinement above 1.2 and derefinement
  below 0.3 initial cell masses), with two scalars per unit mass: a dye (scalar 0 = 1 within 0.15 of the centre of the
  explosion, 0 elsewhere) and scalar 1 = 1 everywhere.
- `check.py`: in every snapshot, mass and mass times scalar conserved to 1e-10 and scalar 1 equal to 1 to 1e-10; at the
  end, cells must have been split and merged. It prints the number of cells, splits and merges and the mass-weighted
  mean radius of the dye for the comparison of the two codes (derefinement draws random numbers, so they cannot agree
  cell by cell).
- In this directory, `Config.sh` and `param.txt` are the GADGET-4 versions (translated from the AREPO settings). The
  reference runs use 8 MPI ranks (40 seconds).
- Result: both codes pass (AREPO 1751 splits and 3 merges, GADGET-4 1789 and 3; dye radius 0.23568 and 0.23577).

Run: `python3 create.py ./`, `make -j 8 DIR=examples/scalar_refine_3d`, `mpiexec -np 8 ./Gadget4 param.txt`,
`python3 check.py ./`.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
