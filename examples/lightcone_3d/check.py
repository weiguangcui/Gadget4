""" check.py of lightcone_3d (GADGET-4 moving-mesh port, milestone M10)

The Zel'dovich pancake of zeldovich_3d (Einstein-de Sitter, 64 Mpc/h, 32^3 gas elements, z = 50 to 0) with a particle
light-cone (an octant from a = 0.95, the full sky from a = 0.966, both to a = 1), mass maps (full sky, Nside 16, shells of
25 Mpc/h out to z = 1/0.97 - 1; GADGET-4 makes four shells, out to 100 Mpc/h, i.e. from a = 0.9669), and snapshots at the last
eight top-level steps (a = 0.9477 ... 1). Works for the mesh run and for the SPH run on the same initial conditions (positive
control). Criteria, fixed before the first run (C2, C3 and C5 corrected after the first runs, see below):

C1 every light-cone entry lies on the light-cone: | |x| - R(Ascale) | < 0.05 Mpc/h, with R(a) = 2 c/H0 (1 - sqrt(a)) (EdS);
   the code interpolates R linearly within a step, which differs from R(a) by less than about 0.01 Mpc/h here;
C2 no image of a particle appears twice in a cone. The image of an entry is (ID, n) with the replica vector
   n = round((x - x_0) / L), x_0 being the position of the particle in the first snapshot (a = 0.9477, before any entry; the
   particles move by much less than L / 2 until a = 1, which is checked). (Labelling entries with floor(x / L) instead, as
   first written, gives two entries of different images one label when a particle wraps at a face of the box during the step
   in which it crosses: in a first run 0.35 per cent of the entries, all 64 Mpc/h from their partner);
C3 completeness of the full-sky cone in the snapshot intervals inside its range (a = 0.970 to 1): the entries with Ascale in
   (a_k, a_k+1] are exactly the images (ID, n) inside R_code(a_k) at snapshot k and outside R_code(a_k+1) at snapshot k+1
   (positions unwrapped relative to the first snapshot), except images within 1e-6 Mpc/h of the light-cone at a snapshot
   (ambiguous). R_code is the comoving distance as GADGET-4 computes it (time_integration/driftfac.cc: a table of the
   integral of da / (a^2 H) at 1000 points equally spaced in ln a, linearly interpolated), which is up to 1.7e-3 Mpc/h below
   R(a) here. (First written with R(a): in the first runs up to 28 images per interval within 1.7e-3 Mpc/h of the
   light-cone at a snapshot fell into the neighbouring interval; changed with the user's approval of 2026-11-23, decision 28
   of documentation/moving_mesh_design.md, like the corrections of C2 and C5 below.)
C4 the positions of the full-sky entries in these intervals, of particles whose last step spanned the whole interval (they moved
   with one velocity), equal the interpolation between the snapshots, x_k + (x_k+1 - x_k) w, with the comoving drift factor
   w = (a_k^-1/2 - A^-1/2) / (a_k^-1/2 - a_k+1^-1/2): largest deviation below 1e-4 Mpc/h (the second-order residual of the
   linearisation within a step is below about 2e-5 Mpc/h, while a crossing computed with another velocity than that of the
   motion of the point, e.g. the fluid instead of the vertex velocity of a cell, is off by about 1e-2 Mpc/h);
C5 each mass-map shell holds the mass of the full-sky entries with AscaleStart <= Ascale < AscaleEnd of the shell (from the
   header of its file) to a relative 1e-5 (both are made from the same crossings; one entry has about 3e-6 of the total), and
   no full-sky entry inside the range of the maps is left out. (First written as a comparison of the totals, with the full-sky
   cone from a = 0.97, inside the outermost shell, which then holds more mass than the cone.)

usage: python3 check.py <simulation directory>
"""
import sys
import os
import glob
import numpy as np
import h5py

d = sys.argv[1]
L = 64.0
CH0 = 2997.92458  # c/H0 in Mpc/h
TOL_C1, AMBIG, TOL_C4, TOL_C5 = 0.05, 1e-6, 1e-4, 1e-5


def R(a):
    return 2.0 * CH0 * (1.0 - np.sqrt(a))


A_BEGIN, A_MAX, NTAB = 1.0 / 51.0, 1.0, 1000  # TimeBegin, TimeMax (param-common.txt), DRIFT_TABLE_LENGTH (driftfac.h)
_lnr = np.log(A_MAX / A_BEGIN)
_tab = 2.0 * CH0 * (np.sqrt(A_BEGIN * np.exp(_lnr / NTAB * (np.arange(NTAB) + 1))) - np.sqrt(A_BEGIN))  # c * GravKickTable (EdS)


def _tab_interp(u):
    """driftfac::get_gravkick_factor()'s interpolation of the table at the table coordinate u (times c)"""
    i = min(int(u), NTAB - 1)
    return u * _tab[0] if i <= 1 else _tab[i - 1] + (_tab[i] - _tab[i - 1]) * (u - i)


def R_code(a):
    """comoving distance at scale factor a as GADGET-4 computes it (driftfac::get_comoving_distance())"""
    return _tab_interp(float(NTAB)) - _tab_interp(np.log(a / A_BEGIN) / _lnr * NTAB)


def read_snap(k):
    with h5py.File(os.path.join(d, "output", "snap_%03d.hdf5" % k), "r") as f:
        a = float(f["Header"].attrs["Time"])
        g = f["PartType0"]
        ids = np.array(g["ParticleIDs"])
        o = np.argsort(ids)
        return a, ids[o], np.array(g["Coordinates"])[o], np.array(g["TimeStep"])[o]


def read_cone(c):
    files = sorted(glob.glob(os.path.join(d, "output", "lightcone_%02d" % c, "conesnap_*.hdf5")) +
                   glob.glob(os.path.join(d, "output", "lightcone_%02d" % c, "conedir_*", "conesnap_*.hdf5")))
    x, ids, asc, m = [], [], [], []
    for fn in files:
        with h5py.File(fn, "r") as f:
            if "PartType0" not in f:
                continue
            g = f["PartType0"]
            x.append(np.array(g["Coordinates"]))
            ids.append(np.array(g["ParticleIDs"]))
            asc.append(np.array(g["Ascale"]))
            m.append(np.array(g["Masses"]))
    if not x:
        return np.zeros((0, 3)), np.zeros(0, dtype=np.uint64), np.zeros(0), np.zeros(0), 0
    return np.concatenate(x), np.concatenate(ids), np.concatenate(asc), np.concatenate(m), len(files)


status = 0
snaps = [read_snap(k) for k in range(8)]
avals = np.array([s[0] for s in snaps])
print("lightcone_3d: snapshots at a =", " ".join("%.5f" % a for a in avals))

A_FULL = 0.966  # start of the full-sky cone (lightcones.txt)
ids0, x0 = snaps[0][1], snaps[0][2]


def image_of(ids, x):
    """replica vectors of entries relative to the position of the particle in the first snapshot, and the largest distance of an
    entry from that image of the particle (must stay far below L / 2)"""
    p = x0[np.searchsorted(ids0, ids)]
    n = np.round((x - p) / L).astype(np.int64)
    off = np.sqrt(np.sum((x - p - n * L)**2, axis=1))
    return n, (off.max() if len(off) else 0.0)


cones = []
for c in (0, 1):
    x, ids, asc, m, nf = read_cone(c)
    cones.append((x, ids, asc, m))
    r = np.sqrt(np.sum(x**2, axis=1))
    dev = np.abs(r - R(asc)) if len(r) else np.zeros(1)
    img, offmax = image_of(ids, x)
    keys = set(zip(ids.tolist(), img[:, 0].tolist(), img[:, 1].tolist(), img[:, 2].tolist()))
    print("cone %d: %d files, %d entries, Ascale %.5f ... %.5f; C1 largest | |x| - R(a) | = %.3e (limit %g); C2 duplicates %d "
          "(largest distance from the image in the first snapshot %.3f Mpc/h)" %
          (c, nf, len(ids), asc.min() if len(asc) else 0, asc.max() if len(asc) else 0, dev.max(), TOL_C1, len(ids) - len(keys), offmax))
    if len(ids) == 0 or dev.max() > TOL_C1 or len(keys) != len(ids) or offmax > L / 8:
        print("\t ERROR: C1 or C2 failed (or no entries)")
        status = 1

# C3 and C4: full-sky cone, the snapshot intervals inside its range
x1, ids1, asc1, m1 = cones[1]
rep1, _ = image_of(ids1, x1)
kfirst = int(np.nonzero(avals >= A_FULL)[0][0])
nrep = int(np.ceil(R(avals[kfirst]) / L)) + 1
reps = np.array([(i, j, k) for i in range(-nrep, nrep) for j in range(-nrep, nrep) for k in range(-nrep, nrep)])
c4_max = 0.0
n_c4 = 0
for k in range(kfirst, len(snaps) - 1):
    ak, ids_k, xk, tsk = snaps[k]
    ak1, ids_k1, xk1, tsk1 = snaps[k + 1]
    if not np.array_equal(ids_k, ids_k1) or not np.array_equal(ids_k, ids0):
        print("ERROR: different particles in snapshots 0, %d and %d" % (k, k + 1))
        status = 1
        continue
    dx = xk1 - xk
    dx -= L * np.round(dx / L)  # unwrapped motion over the interval
    uk = xk - L * np.round((xk - x0) / L)  # position at snapshot k in the image of the first snapshot
    Rk, Rk1 = R_code(ak), R_code(ak1)
    expected, ambiguous = set(), set()
    for rp in reps:
        pa = uk + rp * L
        pb = pa + dx
        ra = np.sqrt(np.sum(pa**2, axis=1))
        rb = np.sqrt(np.sum(pb**2, axis=1))
        amb = (np.abs(ra - Rk) < AMBIG) | (np.abs(rb - Rk1) < AMBIG)
        cross = (ra < Rk) & (rb > Rk1)
        for i in np.nonzero(cross & ~amb)[0]:
            expected.add((int(ids_k[i]), int(rp[0]), int(rp[1]), int(rp[2])))
        for i in np.nonzero(amb)[0]:
            ambiguous.add((int(ids_k[i]), int(rp[0]), int(rp[1]), int(rp[2])))
    sel = (asc1 > ak) & (asc1 <= ak1)
    got = set(zip(ids1[sel].tolist(), rep1[sel, 0].tolist(), rep1[sel, 1].tolist(), rep1[sel, 2].tolist()))
    got -= ambiguous
    missing, extra = expected - got, got - expected
    # C4
    idx = np.searchsorted(ids_k, ids1[sel])
    top = tsk1[idx] >= tsk1.max() * (1 - 1e-12)
    a_e = asc1[sel]
    w = (ak**-0.5 - a_e**-0.5) / (ak**-0.5 - ak1**-0.5)
    # (the replica offset is that of the interpolated position)
    pk = xk[idx]
    offs = np.round((x1[sel] - pk - w[:, None] * dx[idx]) / L) * L
    pred = pk + offs + w[:, None] * dx[idx]
    dev4 = np.sqrt(np.sum((x1[sel] - pred)**2, axis=1))
    if top.any():
        c4_max = max(c4_max, dev4[top].max())
    n_c4 += top.sum()
    print("interval %d (a = %.5f ... %.5f): C3 expected %d, recorded %d, missing %d, extra %d; C4 entries with full-interval steps %d"
          " of %d, largest deviation %.3e (others: %.3e)" % (k, ak, ak1, len(expected), len(got), len(missing), len(extra), top.sum(),
                                                            len(top), dev4[top].max() if top.any() else 0,
                                                            dev4[~top].max() if (~top).any() else 0))
    if missing or extra:
        print("\t ERROR: C3 failed")
        status = 1
print("C4: %d entries checked, largest deviation %.3e Mpc/h (limit %g)" % (n_c4, c4_max, TOL_C4))
if n_c4 == 0 or c4_max > TOL_C4:
    print("\t ERROR: C4 failed")
    status = 1

# C5: each mass-map shell against the full-sky entries in its range
nmap = 0
worst = 0.0
lo_all, hi_all = 1.0, 0.0
covered = np.zeros(len(asc1), dtype=bool)
for fn in sorted(glob.glob(os.path.join(d, "output", "mapsdir_*", "maps_*.hdf5")) + glob.glob(os.path.join(d, "output", "maps_*.hdf5"))):
    mshell = [0.0]
    with h5py.File(fn, "r") as f:
        a0, a1 = float(f["Header"].attrs["AscaleStart"]), float(f["Header"].attrs["AscaleEnd"])

        def visit(name, obj):
            if isinstance(obj, h5py.Dataset) and name.split("/")[-1] == "Mass":
                mshell[0] += float(np.sum(obj[()]))
        f.visititems(visit)
    sel = (asc1 >= a0) & (asc1 < a1)
    covered |= sel
    mc = float(np.sum(m1[sel]))
    rel = abs(mshell[0] / mc - 1) if mc > 0 else 1.0
    worst = max(worst, rel)
    lo_all, hi_all = min(lo_all, a0), max(hi_all, a1)
    nmap += 1
    print("C5: %s: a = %.5f ... %.5f, mass in the map %.10g, of the %d full-sky entries %.10g, relative difference %.2e" %
          (os.path.basename(fn), a0, a1, mshell[0], sel.sum(), mc, rel))
inside = (asc1 >= lo_all) & (asc1 < hi_all)
print("C5: %d shells, largest relative difference %.2e (limit %g); full-sky cone from a = %.5f, maps from a = %.5f; entries in the "
      "range of the maps not in a shell: %d" % (nmap, worst, TOL_C5, asc1.min() if len(asc1) else 0, lo_all, int(np.sum(inside & ~covered))))
if nmap == 0 or worst > TOL_C5 or np.any(inside & ~covered) or (len(asc1) and asc1.min() > lo_all + 1e-3):
    print("\t ERROR: C5 failed")
    status = 1

print("lightcone_3d/check.py: %s" % ("passed" if status == 0 else "FAILED"))
sys.exit(status)
