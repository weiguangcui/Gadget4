# alfven_wave_1d

AREPO's example `alfven_wave_1d` (public version, commit 351aa81): a circularly polarized Alfvén wave of relative
amplitude 1e-6 along a uniform magnetic field (`MHD`, `MHD_POWELL`, `RIEMANN_HLLD`), 32 cells in a periodic box of length
1, followed for two crossing times (t = 2).

- `Config.sh`, `param.txt`: AREPO's, translated with `tools/arepo_to_gadget4.py`.
- `create.py`, `check.py`: AREPO's, unchanged. The checker requires that the L1 errors of density, transverse velocity,
  transverse magnetic field and pressure against the analytic wave stay below 1e-4 / N^2 at every output.
- Result: passed, with the same L1 errors as AREPO's run (all printed digits); with double-precision output in both codes,
  the transverse velocity and magnetic field agree to 1e-20 (amplitude 1e-6), and density, energy and the longitudinal
  field to 6e-14 (milestone M11b, `documentation/moving_mesh_design.md`, section 28).

Run (one MPI rank; the 1D mesh does not support more):

    make -j 8 DIR=examples/alfven_wave_1d
    cd <run directory> && cp <repository>/examples/alfven_wave_1d/{Gadget4,param.txt,create.py,check.py} .
    python3 create.py ./ && mpiexec -np 1 ./Gadget4 param.txt && python3 check.py ./ False
