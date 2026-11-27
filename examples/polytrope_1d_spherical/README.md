# polytrope_1d_spherical

AREPO's example `polytrope_1d_spherical` (public version, commit 351aa81): a polytrope of index 1 in hydrostatic
equilibrium on a spherically symmetric 1D mesh (`ONEDIMS_SPHERICAL`, static mesh, 256 shells from r = 0.1 to 1, monopole
self-gravity with `CoreRadius` 0.1 and `CoreMass` 4.12e-3), followed to t = 1.

- `Config.sh`, `param.txt`: AREPO's, translated with `tools/arepo_to_gadget4.py`.
- `create.py`, `check.py`: AREPO's, unchanged. The checker requires that density,
  velocity and specific thermal energy inside r = 0.7 stay within an L1 distance of 1e-3 of the initial profile.
- Result: passed, with the same L1 errors as AREPO's run; the two codes agree to 1.5e-13 at every output (milestone M11,
  `documentation/moving_mesh_design.md`).

Run (one MPI rank; the 1D mesh does not support more):

    make -j 8 DIR=examples/polytrope_1d_spherical
    cd <run directory> && cp <repository>/examples/polytrope_1d_spherical/{Gadget4,param.txt,create.py,check.py} .
    python3 create.py ./ && mpiexec -np 1 ./Gadget4 param.txt && python3 check.py ./ False
