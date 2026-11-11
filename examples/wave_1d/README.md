# wave_1d

AREPO's example `wave_1d` (public version, commit 351aa81): a sound wave of amplitude 1e-6 in a periodic box,
followed for one crossing time with the moving-mesh solver (`VORONOI`, 1D).

- `Config.sh`, `param.txt`: AREPO's, translated with `tools/arepo_to_gadget4.py`.
- `create.py`, `check.py`: AREPO's, unchanged (`create.py <dir> True <N>` sets the number of cells, default 32).
  The checker requires an L1 error below 5e-5 N^-2, i.e. second-order convergence.

Run (one MPI rank; the 1D mesh does not support more):

    make -j 8 DIR=examples/wave_1d
    cd <run directory> && cp <repository>/examples/wave_1d/{Gadget4,param.txt,create.py,check.py} .
    python3 create.py ./ && mpiexec -np 1 ./Gadget4 param.txt && python3 check.py ./ False
