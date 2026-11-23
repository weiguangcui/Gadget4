""" check.py of mergertree_box_3d (GADGET-4 moving-mesh port, milestone M10)

Merger trees with cells: the adiabatic box of cosmo_box_adiabatic_3d to a = 0.5 with 16 outputs (a = 0.1 ... 0.5), FoF,
SUBFIND and MERGERTREE on the fly and the trees built afterwards (restart flag 8), run with the moving mesh (with refinement,
so that cells are created and removed), with SPH and with dark matter only on the same initial conditions (public AREPO has no
merger trees). Criteria, fixed before the first run:

A in each run: the trees hold every subhalo of the 16 catalogues exactly once; descendants are later in time; every progenitor
  of a halo has that halo as descendant; the main progenitor of a halo is one of its progenitors;
B for the three most massive subhalos at the last output of the mesh run: the matching subhalos of the SPH and of the
  dark-matter-only run (the ones with most of their dark-matter particles) hold more than half of them; along the main branches
  (TreeMainProgenitor), at every output at which the three progenitors have at least 50 dark-matter particles, the mesh
  progenitor shares more than half of its dark-matter particles with the progenitor of the SPH or of the dark-matter-only run
  (first written: with each of the two; changed by the user's decision of 2026-11-23, decision 29 of
  documentation/moving_mesh_design.md, after the first run: GADGET-4 chooses the main progenitor by the most bound
  particles, and at a near-equal merger the SPH tree followed the other progenitor, while the mesh and dark-matter-only
  branches agreed); the main branches (counted while they have at least 50 dark-matter particles) have equal lengths to
  within one output;
C the fraction of subhalos with at least 50 particles at the outputs 0 ... 14 that have a descendant is in the mesh run at least
  that of the SPH run minus 0.05.

usage: python3 check.py <mesh run> <SPH run> <dark-matter-only run>
"""
import sys
import os
import numpy as np
import h5py

runs = {"mesh": sys.argv[1], "sph": sys.argv[2], "dm": sys.argv[3]}
NSNAP = 16
MIN_DM = 50
status = 0


def load_trees(d):
    with h5py.File(os.path.join(d, "output", "trees.hdf5"), "r") as f:
        th = f["TreeHalos"]
        t = {k: np.array(th[k]) for k in ("SnapNum", "SubhaloNr", "TreeDescendant", "TreeFirstProgenitor", "TreeNextProgenitor",
                                           "TreeMainProgenitor")}
        tt = f["TreeTable"]
        t["Length"] = np.array(tt["Length"])
        t["StartOffset"] = np.array(tt["StartOffset"])
    t["tree"] = np.repeat(np.arange(len(t["Length"])), t["Length"])
    t["start"] = t["StartOffset"][t["tree"]]
    return t


def load_cats(d):
    cats = []
    for n in range(NSNAP):
        c = {}
        with h5py.File(os.path.join(d, "output", "fof_subhalo_tab_%03d.hdf5" % n), "r") as f:
            c["nsub"] = int(f["Header"].attrs["Nsubhalos_Total"])
            if c["nsub"] > 0:
                c["lentype"] = np.array(f["Subhalo/SubhaloLenType"])
                c["offtype"] = np.array(f["Subhalo/SubhaloOffsetType"])
                c["mass"] = np.array(f["Subhalo/SubhaloMass"])
                c["len"] = np.array(f["Subhalo/SubhaloLen"])
        snapname = os.path.join(d, "output", "snapshot_%03d.hdf5" % n)
        if not os.path.exists(snapname):
            snapname = os.path.join(d, "output", "snap_%03d.hdf5" % n)
        with h5py.File(snapname, "r") as f:
            c["dmids"] = np.array(f["PartType1/ParticleIDs"])
        cats.append(c)
    return cats


def dm_of(cats, n, s):
    c = cats[n]
    o, l = c["offtype"][s, 1], c["lentype"][s, 1]
    return c["dmids"][o:o + l]


trees, cats = {}, {}
for k, d in runs.items():
    trees[k] = load_trees(d)
    cats[k] = load_cats(d)

# A. structure
for k in runs:
    t, c = trees[k], cats[k]
    nh = len(t["SnapNum"])
    ok = True
    total = sum(x["nsub"] for x in c)
    pairs = set(zip(t["SnapNum"].tolist(), t["SubhaloNr"].tolist()))
    if nh != total or len(pairs) != nh:
        print("%s: ERROR: %d halos in the trees, %d subhalos in the catalogues, %d distinct (SnapNum, SubhaloNr)" % (k, nh, total, len(pairs)))
        ok = False
    g = np.arange(nh)
    desc = np.where(t["TreeDescendant"] >= 0, t["start"] + t["TreeDescendant"], -1)
    bad_time = np.sum((desc >= 0) & (t["SnapNum"][np.maximum(desc, 0)] <= t["SnapNum"]))
    bad_prog = 0
    bad_main = 0
    for i in range(nh):
        p = t["TreeFirstProgenitor"][i]
        progs = []
        while p >= 0:
            q = t["start"][i] + p
            progs.append(q)
            if desc[q] != i:
                bad_prog += 1
            p = t["TreeNextProgenitor"][q]
            if len(progs) > nh:
                bad_prog += 1
                break
        mp = t["TreeMainProgenitor"][i]
        if mp >= 0 and (t["start"][i] + mp) not in progs:
            bad_main += 1
    print("%s: %d trees, %d halos (catalogues %d); descendants not later %d, progenitors without that descendant %d, main "
          "progenitors not among the progenitors %d" % (k, len(t["Length"]), nh, total, bad_time, bad_prog, bad_main))
    if bad_time or bad_prog or bad_main or not ok:
        print("\t ERROR: A failed")
        status = 1


def halo_index(t, n, s):
    w = np.nonzero((t["SnapNum"] == n) & (t["SubhaloNr"] == s))[0]
    return w[0] if len(w) else -1


def main_branch(t, i):
    """(SnapNum, SubhaloNr) along the main progenitors of halo i"""
    out = []
    while i >= 0:
        out.append((int(t["SnapNum"][i]), int(t["SubhaloNr"][i])))
        mp = t["TreeMainProgenitor"][i]
        i = t["start"][i] + mp if mp >= 0 else -1
    return out


# B. main branches of the three most massive subhalos at the last output
cm = cats["mesh"][NSNAP - 1]
order = np.argsort(cm["mass"])[::-1][:3]
for s in order:
    ids_m = dm_of(cats["mesh"], NSNAP - 1, s)
    branches = {"mesh": main_branch(trees["mesh"], halo_index(trees["mesh"], NSNAP - 1, s))}
    okb = True
    for k in ("sph", "dm"):
        c = cats[k][NSNAP - 1]
        best, bestn = -1, 0
        for s2 in range(c["nsub"]):
            nshare = len(np.intersect1d(ids_m, dm_of(cats[k], NSNAP - 1, s2), assume_unique=True))
            if nshare > bestn:
                best, bestn = s2, nshare
        if bestn <= 0.5 * len(ids_m):
            print("subhalo %d: ERROR: no matching subhalo in the %s run (best shares %d of %d)" % (s, k, bestn, len(ids_m)))
            okb = False
            continue
        branches[k] = main_branch(trees[k], halo_index(trees[k], NSNAP - 1, best))
    if not okb:
        status = 1
        continue
    bmap = {k: dict(b) for k, b in branches.items()}
    worst = 1.0
    nchk = 0
    lens = {}
    for k in branches:
        lens[k] = sum(1 for (n, x) in branches[k] if cats[k][n]["lentype"][x, 1] >= MIN_DM)
    for n in range(NSNAP):
        if not all(n in bmap[k] for k in branches):
            continue
        sub = {k: bmap[k][n] for k in branches}
        if any(cats[k][n]["lentype"][sub[k], 1] < MIN_DM for k in branches):
            continue
        im = dm_of(cats["mesh"], n, sub["mesh"])
        frac = max(len(np.intersect1d(im, dm_of(cats[k], n, sub[k]), assume_unique=True)) / len(im) for k in ("sph", "dm"))
        worst = min(worst, frac)
        nchk += 1
    dl = max(abs(lens["mesh"] - lens["sph"]), abs(lens["mesh"] - lens["dm"]))
    print("subhalo %d at the last output (mass %.4g, %d DM): main branches checked at %d outputs, smallest shared fraction with "
          "the closer control %.3f (limit 0.5); lengths mesh/sph/dm %d/%d/%d" % (s, cm["mass"][s], len(ids_m), nchk, worst, lens["mesh"], lens["sph"], lens["dm"]))
    if nchk == 0 or worst <= 0.5 or dl > 1:
        print("\t ERROR: B failed")
        status = 1

# C. subhalos with descendants
frac = {}
for k in ("mesh", "sph"):
    t, c = trees[k], cats[k]
    nhas, ntot = 0, 0
    for i in range(len(t["SnapNum"])):
        n, s = t["SnapNum"][i], t["SubhaloNr"][i]
        if n < NSNAP - 1 and c[n]["len"][s] >= MIN_DM:
            ntot += 1
            nhas += t["TreeDescendant"][i] >= 0
    frac[k] = nhas / max(ntot, 1)
print("C: fraction of subhalos (>= %d particles, outputs 0-14) with a descendant: mesh %.3f, SPH %.3f" % (MIN_DM, frac["mesh"], frac["sph"]))
if frac["mesh"] < frac["sph"] - 0.05:
    print("\t ERROR: C failed")
    status = 1

print("mergertree_box_3d/check.py: %s" % ("passed" if status == 0 else "FAILED"))
sys.exit(status)
