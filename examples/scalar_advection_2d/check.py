""" Checker of the passive-scalar advection test (scalar_advection_2d).

Written for the GADGET-4 moving-mesh port (milestone M9); not part of AREPO. Works on AREPO and GADGET-4 output.

For every snapshot (t = 0, 0.5, 1, 1.5, 2):
  1. the total of mass times scalar is conserved, for both scalars, and the total mass (relative change < 1e-10);
  2. scalar 1, which starts at 1 in every cell, stays 1 (largest deviation < 1e-10);
  3. scalar 0, a wave 1 + 0.5 sin(k.x) with k = 2 pi (1, 1), moves with the gas velocity v = (1, 0.5): the phase of the
     mass-weighted Fourier mode k of scalar 0 (cell centres of mass as positions) differs from the analytic phase k.v t
     by less than MAX_PHASE_ERROR radians, and its amplitude has not decayed below MIN_AMPLITUDE_RATIO of the initial
     one. The two limits are different for a moving and a static mesh (VORONOI_STATIC_MESH), on which the scalar is
     carried through the faces by the fluxes.

usage: python3 check.py <directory> [create_figures]
"""
import os
import sys
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
createFigures = len(sys.argv) > 2 and sys.argv[2] == "True"

VEL = np.array([1.0, 0.5])
KVEC = 2.0 * np.pi * np.array([1.0, 1.0])
MAX_CONSERVATION_ERROR = 1e-10
MAX_CONSTANT_DEVIATION = 1e-10
# Set from AREPO's runs (64^2 cells, 4 ranks) before GADGET-4 was run. AREPO at t = 2: moving mesh phase error 1.4e-9 rad,
# amplitude ratio 1.000000; static mesh phase error -6.8e-3 rad, amplitude ratio 0.99633.
LIMITS = {"moving": {"MAX_PHASE_ERROR": 1e-6, "MIN_AMPLITUDE_RATIO": 0.9999},
          "static": {"MAX_PHASE_ERROR": 1e-2, "MIN_AMPLITUDE_RATIO": 0.99}}


def static_mesh(directory):
    for name in ("Config.sh", "Config-used.sh", "build/gadgetconfig.h"):
        f = os.path.join(directory, name)
        if os.path.exists(f) and any(l.split()[:1] == ["VORONOI_STATIC_MESH"] or "define VORONOI_STATIC_MESH" in l
                                     for l in open(f)):
            return True
    return False


def mode(pos, mass, s):
    phase = pos[:, 0] * KVEC[0] + pos[:, 1] * KVEC[1]
    return np.sum(mass * (s - np.sum(mass * s) / np.sum(mass)) * np.exp(-1j * phase)) / np.sum(mass)


mesh = "static" if static_mesh(simulation_directory) else "moving"
lim = LIMITS[mesh]
outdir = os.path.join(simulation_directory, "output")
snaps = sorted(f for f in os.listdir(outdir) if f.startswith("snap_") and f.endswith(".hdf5"))
if len(snaps) < 5:
    print("scalar_advection_2d/check.py: expected 5 snapshots, found %d" % len(snaps))
    sys.exit(1)

ok = True
ref = None
rows = []
for snap in snaps:
    with h5py.File(os.path.join(outdir, snap), "r") as f:
        t = f["Header"].attrs["Time"]
        mass = np.array(f["PartType0/Masses"], dtype=np.float64)
        pos = np.array(f["PartType0/CenterOfMass"], dtype=np.float64)
        sc = np.array(f["PartType0/PassiveScalars"], dtype=np.float64)
    tot = np.array([np.sum(mass), np.sum(mass * sc[:, 0]), np.sum(mass * sc[:, 1])])
    a = mode(pos, mass, sc[:, 0])
    if ref is None:
        ref = (tot, a)
    cons = np.max(np.abs(tot / ref[0] - 1.0))
    dev1 = np.max(np.abs(sc[:, 1] - 1.0))
    expected = ref[1] * np.exp(-1j * np.dot(KVEC, VEL) * t)
    dphase = np.angle(a / expected)
    ampl = np.abs(a) / np.abs(ref[1])
    rows.append((t, cons, dev1, dphase, ampl, pos, sc[:, 0]))
    print("t=%5.2f  conservation %.2e  scalar1 deviation %.2e  phase error %+.3e rad  amplitude ratio %.6f"
          % (t, cons, dev1, dphase, ampl))
    if not cons < MAX_CONSERVATION_ERROR:
        print("   FAIL: total mass or mass times scalar not conserved")
        ok = False
    if not dev1 < MAX_CONSTANT_DEVIATION:
        print("   FAIL: constant scalar has changed")
        ok = False
    if lim["MAX_PHASE_ERROR"] is not None and not abs(dphase) < lim["MAX_PHASE_ERROR"]:
        print("   FAIL: phase error above %g (%s mesh)" % (lim["MAX_PHASE_ERROR"], mesh))
        ok = False
    if lim["MIN_AMPLITUDE_RATIO"] is not None and not ampl > lim["MIN_AMPLITUDE_RATIO"]:
        print("   FAIL: amplitude ratio below %g (%s mesh)" % (lim["MIN_AMPLITUDE_RATIO"], mesh))
        ok = False

if createFigures:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(os.path.join(simulation_directory, "plots"), exist_ok=True)
    fig, axs = plt.subplots(1, len(rows), figsize=(3.2 * len(rows), 3), sharey=True)
    for ax, (t, cons, dev1, dphase, ampl, pos, s0) in zip(axs, rows):
        xi = np.mod(pos[:, 0] + pos[:, 1] - (VEL[0] + VEL[1]) * t, 1.0)
        ax.plot(xi, s0, ",", color="C0")
        xx = np.linspace(0, 1, 200)
        ax.plot(xx, 1 + 0.5 * np.sin(2 * np.pi * xx), "k-", lw=0.8)
        ax.set_title("t = %g" % t)
        ax.set_xlabel(r"$x + y - (v_x + v_y)\,t$ (mod 1)")
    axs[0].set_ylabel("scalar 0")
    fig.tight_layout()
    fig.savefig(os.path.join(simulation_directory, "plots", "scalar_advection.png"), dpi=120)

print("scalar_advection_2d/check.py (%s mesh): %s" % (mesh, "passed" if ok else "FAILED"))
sys.exit(0 if ok else 1)
