# gresho_2d

AREPO's example `gresho_2d` (public version, commit 351aa81): the Gresho vortex, a stationary vortex in pressure
equilibrium, in a periodic 2D box of length 1, followed to t = 3 with the moving-mesh solver (`VORONOI`, `TWODIMS`),
with local timesteps (`TREE_BASED_TIMESTEPS`).

- `Config.sh`, `param.txt`: AREPO's, translated with `tools/arepo_to_gadget4.py`.
- `create.py`, `check.py`: AREPO's (with `np.float` replaced by `float` for NumPy 2). `create.py` draws a random
  number for the orientation of the initial mesh, so two calls give different initial conditions. The checker
  compares density, velocity and internal energy with the analytic solution.

Run (AREPO's reference run uses 4 MPI ranks):

    make -j 8 DIR=examples/gresho_2d
    cd <run directory> && cp <repository>/examples/gresho_2d/{Gadget4,param.txt,create.py,check.py} .
    python3 create.py ./ && mpiexec -np 4 ./Gadget4 param.txt && python3 check.py ./ False

On the initial conditions of AREPO's reference run, GADGET-4 and AREPO agree to 5e-12 (L1) at t = 3
(`documentation/moving_mesh_design.md`, section 21).
