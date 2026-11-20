""" compare.py of sedov_refine_3d: number of cells and cell-mass histogram of two runs, snapshot by snapshot.

usage: python3 compare.py <run directory A> <run directory B>
"""
import sys, os, glob
import numpy as np
import h5py

TargetGasMass = 0.6 / 32**3
bins = np.array([0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 1e30])
a, b = sys.argv[1], sys.argv[2]
for fa in sorted(glob.glob(os.path.join(a, "output", "snap_*.hdf5"))):
    fb = os.path.join(b, "output", os.path.basename(fa))
    out = []
    for fn in (fa, fb):
        with h5py.File(fn, "r") as f:
            m = np.array(f["PartType0/Masses"]) / TargetGasMass
            out.append((float(f["Header"].attrs["Time"]), len(m), np.histogram(m, bins=bins)[0]))
    print("%s  t=%g/%g  cells %d / %d (%+.2f%%)" % (os.path.basename(fa), out[0][0], out[1][0], out[0][1], out[1][1],
                                                  100. * (out[1][1] - out[0][1]) / out[0][1]))
    print("    mass/target bins:  " + "  ".join("[%g,%g)" % (bins[k], bins[k + 1]) for k in range(len(bins) - 1)))
    print("    A: " + "  ".join("%6d" % x for x in out[0][2]))
    print("    B: " + "  ".join("%6d" % x for x in out[1][2]))
