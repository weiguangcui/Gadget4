# shocktube_double_1d

Not an example shipped with AREPO. It replaces AREPO's `shocktube_1d`, which needs inflow/outflow boundaries
(`REFLECTIVE_X=2`); these are not ported to GADGET-4 (`documentation/moving_mesh_design.md`, section 11).

- Setup (`create.py`): the Sod states of `shocktube_1d` twice in a periodic box of length 40 with 256 cells (the
  cell size of `shocktube_1d`): low state on [0,10) and [30,40), high state on [10,30). The Riemann problem of
  `shocktube_1d` sits at x=30, its mirror image at x=10.
- The two wave systems do not meet before t = 5.7 (shocks, at x=0=40) and t = 8.5 (rarefaction heads, at x=20). The
  run ends at t = 5, as `shocktube_1d`. Until then each half of the box holds the exact
  solution of `shocktube_1d`.
- `Config.sh`, `param.txt`: those of `shocktube_1d` without `REFLECTIVE_X=2`, with `BoxSize 40` and with
  `TimeBetSnapshot 1.25` instead of 1. Reason: GADGET-4 rounds every output time to the nearest multiple of the
  largest power-of-two subdivision of the run time that is not larger than `MaxSizeTimestep` (here 5/64), whereas
  AREPO writes at the first synchronization point after the requested time. With outputs at multiples of 1.25 both
  codes write at exactly the same times (t = 1.25, 2.5, 3.75, 5), as needed for the side-by-side comparison.
- `check.py`: each half is mapped onto the coordinates of `shocktube_1d` (left half mirrored, velocity sign flipped)
  and checked with the three check functions of AREPO's `shocktube_1d/check.py` (L1 error, total variation, width
  of the discontinuities), copied unchanged with their tolerances. In addition, mass, momentum and energy must be
  conserved to a relative 1e-12 (periodic box, no gravity; the total momentum is zero by symmetry and is measured
  relative to the sum of the absolute momenta).
- `Riemann.py`: AREPO's exact Riemann solver of `shocktube_1d`, unchanged.
- In this directory, `Config.sh` and `param.txt` are the GADGET-4 versions, made with `tools/arepo_to_gadget4.py`
  from the AREPO settings described above. Run on one MPI rank, as `wave_1d`.
