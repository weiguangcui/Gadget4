# sedov_refine_3d

Not an example shipped with AREPO. It is the gate test of milestone M7 (`TODO_proposed.md`): refinement and
derefinement of cells with adiabatic gas. AREPO's only examples with refinement form stars, which the tests of this
port do not use.

- Setup: `sedov_3d` (point explosion in a periodic box, 32^3 cells, `create.py` unchanged), with
  `REFINEMENT_SPLIT_CELLS` and `REFINEMENT_MERGE_CELLS`, `RefinementCriterion 1` and `DerefinementCriterion 1`
  (AREPO's mass criteria: a cell is split above twice the target mass and merged below half of it), and the target mass
  0.6 times the initial cell mass (`ReferenceGasPartMass` 1/32^3, `TargetGasMassFactor 0.6`): cells are split above
  1.2 and merged below 0.3 initial cell masses. (A first version used `TargetGasMassFactor 1`; GADGET-4 then merged 72
  cells and split none, because no cell grew beyond 1.43 initial masses. The factor was lowered so that both
  operations are tested; AREPO had not been run with the first version.)
- `check.py`: IDs unique; cell volumes add up to the box volume, and mass, momentum and energy are conserved, to 1e-12;
  shock radius as in `sedov_3d`. It prints the number of cells and the histogram of the cell masses in every snapshot,
  for the comparison of the two codes (`compare.py`), and the largest cell mass. Derefinement draws random numbers to
  decide which of two neighbouring cells is merged, so the two codes cannot agree cell by cell.
- In this directory, `Config.sh` and `param.txt` are the GADGET-4 versions, made with `tools/arepo_to_gadget4.py`
  from the AREPO settings described above. The reference runs use 8 MPI ranks (about 40 seconds). Both codes pass;
  their cell counts agree to 0.1 per cent (`documentation/moving_mesh_design.md`, section 23).

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
