""" Gate checker of the cooling box (cooling_box_3d), GADGET-4 moving-mesh port, milestone M9.

Compares a GADGET-4 SPH run and a GADGET-4 mesh run (VORONOI) of the same cooling box: uniform gas at rest, cooled by
GADGET-4's cooling module (no UV background without comoving integration), with the same fixed timestep in both runs.
Criteria, for every snapshot (both runs must have the same output times):
  1. the mass-weighted mean temperatures of the two runs agree to 1 per cent (relative);
  2. in each run, the relative rms scatter of the temperature among the gas elements is below 1 per cent;
and the mean temperature at the end has fallen below 0.1 of the initial one in both runs (the gas has cooled).

usage: python3 check.py <SPH run directory> <mesh run directory> [create_figures]
"""
import os
import sys
import numpy as np
import h5py

PROTONMASS, BOLTZMANN, X, GAMMA = 1.67262178e-24, 1.38065e-16, 0.76, 5.0 / 3.0
MAX_MEAN_T_DIFFERENCE = 1e-2
MAX_T_SCATTER = 1e-2
MAX_FINAL_T_RATIO = 0.1


def temperatures(fname):
    with h5py.File(fname, "r") as f:
        t = f["Header"].attrs["Time"]
        uv = f["Parameters"].attrs["UnitVelocity_in_cm_per_s"] if "Parameters" in f else 1e5
        g = f["PartType0"]
        m = np.array(g["Masses"], dtype=np.float64)
        u = np.array(g["InternalEnergy"], dtype=np.float64) * uv**2
        ne = np.array(g["ElectronAbundance"], dtype=np.float64)
    mu = 4.0 / (1.0 + 3.0 * X + 4.0 * X * ne)
    T = (GAMMA - 1.0) * u * mu * PROTONMASS / BOLTZMANN
    Tm = np.sum(m * T) / np.sum(m)
    scatter = np.sqrt(np.sum(m * (T - Tm) ** 2) / np.sum(m)) / Tm
    return t, Tm, scatter


def main():
    a, b = sys.argv[1], sys.argv[2]
    snaps = sorted(f for f in os.listdir(os.path.join(a, "output")) if f.startswith("snap_") and f.endswith(".hdf5"))
    ok = len(snaps) > 1
    rows = []
    for s in snaps:
        fb = os.path.join(b, "output", s)
        if not os.path.exists(fb):
            print("%s missing in %s" % (s, b))
            ok = False
            continue
        ta, Ta, sa = temperatures(os.path.join(a, "output", s))
        tb, Tb, sb = temperatures(fb)
        d = Tb / Ta - 1.0
        rows.append((ta, Ta, Tb))
        print("%s  t=%.6f/%.6f  T_sph=%.6e K  T_mesh=%.6e K  rel. difference %+.2e  scatter sph %.1e mesh %.1e"
              % (s, ta, tb, Ta, Tb, d, sa, sb))
        if ta != tb:
            print("   FAIL: different output times")
            ok = False
        if not abs(d) < MAX_MEAN_T_DIFFERENCE:
            print("   FAIL: mean temperatures differ by more than %g" % MAX_MEAN_T_DIFFERENCE)
            ok = False
        if not (sa < MAX_T_SCATTER and sb < MAX_T_SCATTER):
            print("   FAIL: temperature not uniform")
            ok = False
    if rows and not (rows[-1][1] < MAX_FINAL_T_RATIO * rows[0][1] and rows[-1][2] < MAX_FINAL_T_RATIO * rows[0][2]):
        print("   FAIL: the gas has not cooled below %g of the initial temperature" % MAX_FINAL_T_RATIO)
        ok = False
    if len(sys.argv) > 3 and sys.argv[3] == "True" and rows:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        r = np.array(rows)
        fig, ax = plt.subplots(figsize=(5, 3.5))
        ax.semilogy(r[:, 0] * 977.8, r[:, 1], "o", mfc="none", label="SPH")
        ax.semilogy(r[:, 0] * 977.8, r[:, 2], "x", label="moving mesh")
        ax.set_xlabel("t [Myr]")
        ax.set_ylabel("mean temperature [K]")
        ax.legend()
        fig.tight_layout()
        os.makedirs(os.path.join(b, "plots"), exist_ok=True)
        fig.savefig(os.path.join(b, "plots", "cooling_box.png"), dpi=120)
    print("cooling_box_3d/check.py: %s" % ("passed" if ok else "FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
