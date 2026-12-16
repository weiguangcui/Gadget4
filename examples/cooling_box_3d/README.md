# cooling_box_3d

Gate test of milestone M9 (`TODO_proposed.md`): GADGET-4's cooling module acting on cells gives the same temperature
evolution as with SPH.

- Setup (`create.py`): periodic box of 10 kpc, gas at rest with n_H = 0.1 cm^-3 and T = 1e6 K, 16^3 elements of equal
  mass on a lattice with random offsets of 1e-3 spacings (fixed seed); units kpc, 1e10 Msun, km/s; no gravity. The run
  is not comoving, so GADGET-4's cooling has no UV background (collisional cooling only). Both runs use the same fixed
  timestep, `MaxSizeTimestep` = 0.19 Myr, and write 31 outputs up to 49 Myr (17 regular ones every 3.06 Myr and dense
  ones during the runaway cooling, see below).
- `Config.sh`/`param.txt`: mesh run (`VORONOI`, `COOLING`); `Config-sph.sh`/`param-sph.txt`: SPH run (`COOLING`). The
  cooling tables are read from `../CollidingGalaxiesSFR/TREECOOL`.
- `create.py` also writes `outputs.txt`: an output every 3.06 Myr, and every 0.38 Myr (two steps) between 15.3 and
  21.4 Myr, where the runaway cooling through 1e5 K happens.
- `check.py <SPH run> <mesh run>` (criteria decided by the user on 2026-11-21): the cooling time, at which the mean
  temperature falls below 1e5 K, agrees between the runs to 1 per cent; at the regular outputs outside the runaway
  cooling (mean temperature above 1e5 K or below 2e4 K in both runs) the mean temperatures agree to 1 per cent and each
  run is uniform to 1 per cent; at the end the gas has cooled below 0.1 of the initial temperature.
- Result: passed. Cooling times 18.261 Myr (SPH) and 18.248 Myr (mesh), 7e-4 apart; mean temperatures at the tested
  outputs agree to 5e-5 to 2.3e-3. At the one regular output inside the runaway (18.3 Myr) they differ by 3 per cent: the
  SPH density estimate of the lattice is 0.11 per cent below the true density (the mesh density is exact), so SPH cools
  slightly later, which the runaway amplifies; with density-matched SPH initial conditions the runs agree to 1e-6
  outside the runaway (`documentation/moving_mesh_design.md`, section 25).

Run each version in its own directory: copy `create.py`, `check.py`, `param.txt` and `Config.sh` (or `param-sph.txt`
and `Config-sph.sh`, renamed to `param.txt` and `Config.sh`) there, then `python3 create.py ./`,
`make -j 8 DIR=<directory>`, `mpiexec -np 4 ./Gadget4 param.txt`; finally `python3 check.py <SPH dir> <mesh dir> True`.

`Config.sh` also sets `VORONOI_REPAIR_CONNECTIVITY` (milestone M13, user decision of 2026-12-16): the list of neighbours
of the cells is repaired at domain decompositions, as AREPO always does, instead of being built anew; this changes results
at the level of round-off and makes 3D runs faster (documentation/moving_mesh_design.md, section 31).
