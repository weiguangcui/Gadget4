# current_sheet_2d

AREPO's example `current_sheet_2d` (public version, commit 351aa81; Gardiner & Stone 2005): two current sheets in a
periodic box of side 2 with 256^2 cells, plasma beta 0.2, perturbed with a velocity 0.1 sin(pi y); the sheets reconnect and
form magnetic islands (`MHD`, `MHD_POWELL`, `RIEMANN_HLLD`, moving mesh with regularization, `TREE_BASED_TIMESTEPS`),
followed to t = 4.

- `Config.sh`, `param.txt`: AREPO's, translated with `tools/arepo_to_gadget4.py`.
- `create.py`, `check.py`: AREPO's, unchanged. The checker requires that the magnetic energy stays above 0.7 of its
  initial value at every output.
- The problem amplifies round-off strongly: AREPO's own runs on 4 and 8 ranks differ by 2 per cent in density (L1) at
  t = 0.5 and by 20 per cent at t = 4. GADGET-4 agrees with AREPO to round-off for the first 0.2 time units (checked at
  64^2) and afterwards stays within AREPO's own scatter.
- Result (milestone M11b, `documentation/moving_mesh_design.md`, section 28): the checker passes (magnetic energy 0.750 of
  the initial value at t = 4; AREPO 0.789 on 4 ranks, 0.770 on 8). Against AREPO's 4-rank run, the L1 differences of
  density, velocity, thermal energy and magnetic field of GADGET-4 on 8 ranks are 0.93 to 1.19 times those of AREPO on 8
  ranks at every output.

Run (8 MPI ranks take about 19 minutes; on 4 ranks GADGET-4 needs about 32 minutes, AREPO 22):

    make -j 8 DIR=examples/current_sheet_2d
    cd <run directory> && cp <repository>/examples/current_sheet_2d/{Gadget4,param.txt,create.py,check.py} .
    python3 create.py ./ && mpiexec -np 8 ./Gadget4 param.txt && python3 check.py ./ False
