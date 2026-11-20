""" Checker of scalar_refine_3d (GADGET-4 moving-mesh port, milestone M9); works on AREPO and GADGET-4 output.

The run is sedov_refine_3d with two passive scalars, so that cells are split and merged while they carry scalars.
For every snapshot:
  1. the total mass and the totals of mass times scalar are conserved (relative change < 1e-10);
  2. scalar 1, which starts at 1 in every cell, stays 1 (largest deviation < 1e-10);
and in the last snapshot cells have been split (IDs above the initial ones) and merged (initial IDs missing).
Printed for the comparison of the two codes: number of cells, splits, merges, and the mass and the mass-weighted mean
radius of the dye (scalar 0).

usage: python3 check.py <directory> [create_figures]
"""
import os
import sys
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
MAX_CONSERVATION_ERROR = 1e-10
MAX_CONSTANT_DEVIATION = 1e-10

outdir = os.path.join(simulation_directory, "output")
snaps = sorted(f for f in os.listdir(outdir) if f.startswith("snap_") and f.endswith(".hdf5"))
if len(snaps) < 2:
    print("scalar_refine_3d/check.py: no snapshots")
    sys.exit(1)

ok = True
ref = None
for snap in snaps:
    with h5py.File(os.path.join(outdir, snap), "r") as f:
        t = f["Header"].attrs["Time"]
        box = f["Header"].attrs["BoxSize"]
        mass = np.array(f["PartType0/Masses"], dtype=np.float64)
        pos = np.array(f["PartType0/CenterOfMass"], dtype=np.float64)
        ids = np.array(f["PartType0/ParticleIDs"])
        sc = np.array(f["PartType0/PassiveScalars"], dtype=np.float64)
    tot = np.array([np.sum(mass), np.sum(mass * sc[:, 0]), np.sum(mass * sc[:, 1])])
    if ref is None:
        ref = (tot, ids.max(), len(ids))
    cons = np.max(np.abs(tot / ref[0] - 1.0))
    dev1 = np.max(np.abs(sc[:, 1] - 1.0))
    nsplit = np.sum(ids > ref[1])
    nmerged = ref[2] - np.sum(ids <= ref[1])
    r = np.sqrt(np.sum((pos - 0.5 * box) ** 2, axis=1))
    rdye = np.sum(mass * sc[:, 0] * r) / tot[1]
    print("t=%6.3f  cells %6d  split %5d  merged %5d  conservation %.2e  scalar1 deviation %.2e  dye mass %.10f  "
          "dye radius %.6f" % (t, len(ids), nsplit, nmerged, cons, dev1, tot[1], rdye))
    if not cons < MAX_CONSERVATION_ERROR:
        print("   FAIL: total mass or mass times scalar not conserved")
        ok = False
    if not dev1 < MAX_CONSTANT_DEVIATION:
        print("   FAIL: constant scalar has changed")
        ok = False
if nsplit == 0 or nmerged == 0:
    print("   FAIL: no cells were split or merged; the test does not test what it should")
    ok = False

print("scalar_refine_3d/check.py: %s" % ("passed" if ok else "FAILED"))
sys.exit(0 if ok else 1)
