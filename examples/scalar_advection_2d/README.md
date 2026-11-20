# scalar_advection_2d

Not an example shipped with AREPO. It is a gate test of milestone M9 (`TODO_proposed.md`): passive scalars
(`PASSIVE_SCALARS`, AREPO's `hydro/scalars.c`) carried with the gas.

- Setup (`create.py`): periodic unit square, uniform density 1, pressure 1 (gamma 5/3) and velocity (1, 0.5); 64^2
  cells on a lattice with random offsets of 1e-3 cell sizes (fixed seed). Two scalars per unit mass (field
  `PassiveScalars`): scalar 0 is a wave 1 + 0.5 sin(2 pi (x + y)), scalar 1 is 1 everywhere. From t = 0 to 2, after
  which the gas has moved by (2, 1) box lengths and the wave is back in place; outputs every 0.5.
- `check.py`: in every snapshot, mass and mass times scalar conserved to 1e-10, scalar 1 equal to 1 to 1e-10, and the
  phase and amplitude of the mass-weighted Fourier mode of scalar 0 as expected for a wave moving with the gas: on a
  moving mesh phase error below 1e-6 rad and amplitude ratio above 0.9999, on a static mesh (`VORONOI_STATIC_MESH`,
  where the scalars cross the faces with the fluxes) below 1e-2 rad and above 0.99. These limits were set from AREPO's
  runs before GADGET-4 was run.
- In this directory, `Config.sh` and `param.txt` are the GADGET-4 versions, made with `tools/arepo_to_gadget4.py`
  from the AREPO settings (`TWODIMS`, `READ_MASS_AS_DENSITY_IN_INPUT`, `PASSIVE_SCALARS=2`, the mesh regularization of
  AREPO's 2D examples, `TREE_BASED_TIMESTEPS`). The reference runs use 4 MPI ranks (a few seconds).
- Result: both codes pass, with identical numbers (static mesh at t = 2: phase error -6.8e-3 rad, amplitude ratio
  0.99633); their scalar fields differ by 1e-14 (L1). See `documentation/moving_mesh_design.md`, section 25.

Run: `python3 create.py ./`, `make -j 8 DIR=examples/scalar_advection_2d` (from the main directory),
`mpiexec -np 4 ./Gadget4 param.txt`, `python3 check.py ./ True` (plots in `plots/`).
