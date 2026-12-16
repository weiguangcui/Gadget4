# mergertree_box_3d (GADGET-4 moving-mesh port, milestone M10)

Gate test of merger trees with gas cells (public AREPO has none): the box of `cosmo_box_adiabatic_3d` to a = 0.5 with 16
outputs, FoF, SUBFIND and MERGERTREE on the fly, run with the moving mesh (with refinement and derefinement, which create and
remove cells), with SPH and with dark matter only on the same initial conditions; the trees of each run are built afterwards
with restart flag 8 (`Gadget4 param.txt 8 15`).

- `create.py <directory>` writes `ics.hdf5` (dark matter and gas, as in `cosmo_box_adiabatic_3d`), `ics_dm.hdf5` (dark matter
  only, with the total matter mass) and the output list.
- `Config.sh`/`param.txt`: mesh run; `Config-sph.sh`/`param-sph.txt`: SPH run; `Config-dm.sh`/`param-dm.txt`: dark matter
  only (with `InitCondFile ./ics_dm`).
- `check.py <mesh run> <SPH run> <dark-matter-only run>` (see its docstring): A. tree structure in each run; B. main branches
  of the three most massive subhalos against the controls (test B as decided by the user on 2026-11-23: agreement with at
  least one of the two controls); C. subhalos with descendants.
- Result (4 ranks): passed. 533, 675 and 394 subhalos in 77, 86 and 58 trees, all consistent; the mesh main branches share at
  least 0.70 of their dark matter with the closer control at every output. See section 26.6 of
  `documentation/moving_mesh_design.md`.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
