# lightcone_3d (GADGET-4 moving-mesh port, milestone M10)

Gate test of light-cones with cells: the Zel'dovich pancake of `zeldovich_3d` (EdS, 64 Mpc/h, 32^3 gas elements, z = 50 to 0)
with a particle light-cone (an octant from a = 0.95, the full sky from a = 0.966) and full-sky mass maps (Nside 16, shells of
25 Mpc/h), run with the moving mesh and, as a positive control, with SPH on the same initial conditions (AREPO has no
light-cones). Snapshots are written at the last eight top-level steps.

- `create.py <directory>` writes the initial conditions, the output list and the light-cone definition (`lightcones.txt`).
- `Config.sh`/`param.txt`: mesh run; `Config-sph.sh`/`param-sph.txt`: SPH run. The light-cone output needs chealpix and
  cfitsio; without system packages, set `HEALPIX_DIR` (see `buildsystem/Makefile.path.ubuntu`).
- `check.py <run directory>` (see its docstring): the entries lie on the light-cone (C1), no particle image appears twice
  (C2), the full-sky cone is complete between the snapshots (C3), its entries sit where the snapshots before and after the
  crossing put the particle (C4), and each mass-map shell holds the mass of its entries (C5). C2, C3 and C5 were corrected
  after the first runs with the user's approval (2026-11-23). The default buffer size (10 per cent of the particle storage)
  makes the code enlarge the light-cone buffers several times.
- Result (4 ranks): passed with the mesh and with SPH. No missing or extra entry; largest deviation from the interpolation
  between the snapshots 6.9e-5 Mpc/h (mesh) and 1.4e-5 Mpc/h (SPH), limit 1e-4; mass maps equal to their entries to 2e-15.
  See section 26.4 of `documentation/moving_mesh_design.md`.

Run each version in its own directory: copy `create.py`, `check.py`, `param.txt` and `Config.sh` (or `param-sph.txt` and
`Config-sph.sh`, renamed to `param.txt` and `Config.sh`) there, then `python3 create.py ./`, `make -j 8 DIR=<directory>`,
`mpiexec -np 4 ./Gadget4 param.txt`, `python3 check.py ./`.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
