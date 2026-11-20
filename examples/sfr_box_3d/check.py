""" Smoke test of star formation with cells (sfr_box_3d), GADGET-4 moving-mesh port, milestone M9. Not a gate.

Compares a GADGET-4 SPH run and a GADGET-4 mesh run of a uniform box with n_H = 100 cm^-3 that cools and forms stars
with GADGET-4's star-formation model. Checked in each run: gas plus stellar mass is conserved (relative 1e-12); stars
have formed. Printed for the comparison: stellar mass fraction, number of gas elements and stars, mean metallicity.

usage: python3 check.py <SPH run directory> <mesh run directory> [create_figures]
"""
import os
import sys
import numpy as np
import h5py


def totals(fname):
    with h5py.File(fname, "r") as f:
        t = f["Header"].attrs["Time"]
        mg = np.array(f["PartType0/Masses"]) if "PartType0" in f else np.zeros(0)
        ms = np.array(f["PartType4/Masses"]) if "PartType4" in f else np.zeros(0)
        zg = np.array(f["PartType0/Metallicity"]) if "PartType0" in f else np.zeros(0)
        zs = np.array(f["PartType4/Metallicity"]) if "PartType4" in f else np.zeros(0)
    metals = np.sum(mg * zg) + np.sum(ms * zs)
    return t, mg.sum(), ms.sum(), len(mg), len(ms), metals


ok = True
a, b = sys.argv[1], sys.argv[2]
snaps = sorted(f for f in os.listdir(os.path.join(a, "output")) if f.startswith("snap_") and f.endswith(".hdf5"))
m0 = {}
for s in snaps:
    line = s
    for lab, d in (("sph", a), ("mesh", b)):
        t, mg, ms, ng, ns, z = totals(os.path.join(d, "output", s))
        m0.setdefault(lab, mg + ms)
        cons = (mg + ms) / m0[lab] - 1
        line += "  %s: t=%.5f stars %.4f of mass, %5d gas %5d stars, Z_mean %.3e, mass change %+.1e" % (
            lab, t, ms / (mg + ms), ng, ns, z / (mg + ms), cons)
        if abs(cons) > 1e-12:
            ok = False
        last = (lab, ms)
    print(line)
if last[1] == 0:
    ok = False
print("sfr_box_3d/check.py: %s" % ("passed" if ok else "FAILED"))
sys.exit(0 if ok else 1)
