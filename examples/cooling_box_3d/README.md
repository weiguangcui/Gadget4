# cooling_box_3d

Gate test of milestone M9 (`TODO_proposed.md`): GADGET-4's cooling module acting on cells gives the same temperature
evolution as with SPH.

- Setup (`create.py`): periodic box of 10 kpc, gas at rest with n_H = 0.1 cm^-3 and T = 1e6 K, 16^3 elements of equal
  mass on a lattice with random offsets of 1e-3 spacings (fixed seed); units kpc, 1e10 Msun, km/s; no gravity. The run
  is not comoving, so GADGET-4's cooling has no UV background (collisional cooling only). Both runs use the same fixed
  timestep, `MaxSizeTimestep` = 0.19 Myr, and write 17 outputs up to 49 Myr.
- `Config.sh`/`param.txt`: mesh run (`VORONOI`, `COOLING`); `Config-sph.sh`/`param-sph.txt`: SPH run (`COOLING`). The
  cooling tables are read from `../CollidingGalaxiesSFR/TREECOOL`.
- `check.py <SPH run> <mesh run>`: at every output the mass-weighted mean temperatures agree to 1 per cent, the
  temperature in each run is uniform to 1 per cent, and at the end it has fallen below 0.1 of the initial one.
- Result: the criteria hold at 16 of the 17 outputs and fail at 18.3 Myr, in the runaway cooling from 4e5 to 1e4 K: the
  SPH density estimate of the lattice is 0.11 per cent below the true density (the mesh density is exact), SPH cools
  correspondingly more slowly, and the runaway turns this into a 3 per cent temperature difference. With density-matched
  initial conditions for SPH the runs agree to 1e-6 outside the runaway. Open question for the author of the test plan
  (`documentation/moving_mesh_design.md`, section 17, item 17).

Run each version in its own directory: copy `create.py`, `check.py`, `param.txt` and `Config.sh` (or `param-sph.txt`
and `Config-sph.sh`, renamed to `param.txt` and `Config.sh`) there, then `python3 create.py ./`,
`make -j 8 DIR=<directory>`, `mpiexec -np 4 ./Gadget4 param.txt`; finally `python3 check.py <SPH dir> <mesh dir> True`.
