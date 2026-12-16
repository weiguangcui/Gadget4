# sedov_highres_3d (GADGET-4 moving-mesh port, milestone M11)

Gate test of `REFINEMENT_HIGH_RES_GAS` (not an example shipped with AREPO; the zoom test `cosmo_zoom_adiabatic_3d` that
needs the option takes about 13 hours). A point explosion in a periodic box of two resolutions: the left half holds 16384
light cells (mass m = 1/32^3, spacing 1/32), the right half 8192 heavy cells (mass 2 m, spacing 1/16 in x), density 1
everywhere; the explosion is in the middle of the light half. With `ReferenceGasPartMass` m and `TargetGasMassFactor` 0.6
(as `sedov_refine_3d`), only the light cells are flagged for refinement and derefinement; the heavy cells, which are above
the splitting threshold, must stay as they are while the shock and the high-resolution gas enter them.

- `create.py <dir>`: initial conditions (with `AllowRefinement` 0 for all cells; both codes flag the light cells).
- `Config.sh`, `param.txt`: GADGET-4's, translated with `tools/arepo_to_gadget4.py` from those of the test in
  `~/mm-reference/extra-examples/sedov_highres_3d/` (`sedov_refine_3d`'s with `REFINEMENT_HIGH_RES_GAS`).
- `check.py <run directory>`: criteria C1 to C4 in its docstring, fixed before the first run.
- Result (8 ranks): passed in AREPO and GADGET-4; without the option all heavy cells split at once (negative control).
  See section 27.4 of `documentation/moving_mesh_design.md`.

Run (8 MPI ranks):

    make -j 8 DIR=examples/sedov_highres_3d
    cd <run directory> && cp <repository>/examples/sedov_highres_3d/{Gadget4,param.txt,create.py,check.py} .
    python3 create.py ./ && mpiexec -np 8 ./Gadget4 param.txt && AREPO_REFERENCE_RUN=<AREPO run> python3 check.py ./

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
