""" check.py of cosmo_box_adiabatic_3d (GADGET-4 moving-mesh port, milestone M10)

An adiabatic cosmological box with gas cells (AREPO's L8n32 initial conditions with gas added, see create.py), with FoF and
SUBFIND run on the fly at every output (z = 3, 2, 1, 0.5, 0). Works on AREPO and GADGET-4 output. Checks:

1. in every snapshot the total mass (cells and dark matter) is conserved to a relative 1e-12;
2. every snapshot has a group catalogue, and the last one has groups;
3. comparison with AREPO's run of the same test (found from the run directory name or AREPO_REFERENCE_RUN, as in the other
   checkers; not done on AREPO's own run), at every output at which AREPO has at least 5 groups with at least 100 dark-matter
   particles ("massive groups"); the limits were set before the first run of either code:
   a. the numbers of massive groups agree to 10 per cent (or 2 groups, whichever is larger);
   b. the masses (GroupMass) of the ten most massive groups, sorted, agree to 5 per cent (median of the relative differences);
   c. the groups are matched by their dark-matter particles (a pair of groups is matched if each holds more than half of the
      dark-matter particles of the other); at least 90 per cent of AREPO's massive groups are matched, and for the matched
      pairs the medians of |Delta GroupPos| / R_Crit200, of |Delta M_Crit200| / M_Crit200 and of |Delta f_gas|
      (f_gas = gas mass / GroupMass) are below 0.1, 0.05 and 0.02;
   d. for the central subhalos of the matched pairs, the medians of |Delta SubhaloMass| / SubhaloMass and of the difference
      of the bound gas fraction are below 0.05 and 0.02.
   Changed by the user's decision of 2026-11-23 (decision 27 of documentation/moving_mesh_design.md), after the first runs
   showed that AREPO run on 6 instead of 8 ranks fails limits a, c and d against its own 8-rank run: each limit of a, c and d
   is max(limit above, 2 x the value of AREPO's 6-rank run against AREPO's 8-rank run at that output) (AREPO's scatter
   envelope; the 6-rank run is ~/mm-reference/arepo-351aa81/arepo/run/scatter/cosmo_box_adiabatic_3d_np6, or
   AREPO_SCATTER_RUN), and b is reported but not tested (a single FoF bridge between two groups reorders the sorted list;
   the matched pairs of c test the masses).
   Changed by the user's decision of 2026-12-03 (decision 32), after the run with RCUT=4.5 and the domain balance by cell
   number failed only the position limit of c at z = 1 (0.107 against 0.1), where AREPO's 6- and 8-rank runs happen to
   agree to 0.048 while they differ by 0.12 to 0.16 at the other outputs: the scatter is now AREPO's largest 6-rank-against-
   8-rank value over all outputs compared (for the matched fraction its smallest value), used at every output; the limits
   are max(limit above, 2 x that envelope) as before.
   Changed by the user's decision of 2026-12-05 (decision 39), after the run with RCUT=7 in both codes failed only limit a at
   z = 0.5 (18 massive groups against AREPO's 15, limit 2), where two of the extra groups were matched groups just above the
   threshold (106 and 101 dark-matter particles against AREPO's 99 and 97): limit a compares the number of massive groups with
   the range between AREPO's numbers of groups with at least 110 and at least 90 dark-matter particles (the threshold changed by
   the 10 per cent of the mass tolerance); the distance outside that range must not exceed the limit of a (max(2 groups,
   10 per cent, 2 x AREPO's scatter envelope of the plain difference), unchanged).

usage: python3 check.py <simulation directory> [True|False (plots)]
"""
import sys
import os
import glob
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("cosmo_box_adiabatic_3d: checking simulation output in directory " + simulation_directory)

MassTolerance = 1e-12
MIN_DM = 100
LIM = {"ngroups": 0.10, "top10": 0.05, "matched": 0.90, "pos": 0.10, "m200": 0.05, "fgas": 0.02, "submass": 0.05,
       "subfgas": 0.02}


def arepo_reference_run(simulation_directory, test):
    """AREPO's run of the same test and variant (see sedov_3d/check.py); None if the checked run is that AREPO run"""
    ref = os.environ.get("AREPO_REFERENCE_RUN")
    if ref is None:
        name = os.path.basename(os.path.normpath(os.path.abspath(simulation_directory)))
        root = os.path.expanduser("~/mm-reference/arepo-351aa81/arepo/run")
        ref = os.path.join(root, "examples", test) if name == test else os.path.join(root, "variants", name)
    if os.path.realpath(ref) == os.path.realpath(simulation_directory):
        return None
    return ref


def load(directory, n):
    """catalogue of output n and the dark-matter IDs of each group (snapshots are written in group order by both codes)"""
    cat = {}
    with h5py.File(os.path.join(directory, "output", "fof_subhalo_tab_%03d.hdf5" % n), "r") as f:
        hd = f["Header"].attrs
        cat["box"] = float(hd["BoxSize"]) if "BoxSize" in hd else None
        cat["time"] = float(hd["Time"])
        ng = int(hd["Ngroups_Total"])
        cat["ngroups"] = ng
        if ng > 0:
            g = f["Group"]
            for k in ("GroupLenType", "GroupMass", "GroupMassType", "GroupPos", "Group_M_Crit200", "Group_R_Crit200",
                      "GroupFirstSub"):
                cat[k] = np.array(g[k])
            s = f["Subhalo"]
            cat["SubhaloMass"] = np.array(s["SubhaloMass"])
            cat["SubhaloMassType"] = np.array(s["SubhaloMassType"])
    with h5py.File(os.path.join(directory, "output", "snap_%03d.hdf5" % n), "r") as f:
        cat["box"] = float(f["Header"].attrs["BoxSize"])
        ids = np.array(f["PartType1/ParticleIDs"])
    if ng > 0:
        off = np.concatenate([[0], np.cumsum(cat["GroupLenType"][:, 1])])
        cat["dmids"] = [ids[off[i]:off[i + 1]] for i in range(ng)]
    return cat


def arepo_scatter_run():
    """AREPO's run of this test on 6 instead of 8 ranks (AREPO's scatter, decision 27)"""
    return os.environ.get("AREPO_SCATTER_RUN", os.path.expanduser(
        "~/mm-reference/arepo-351aa81/arepo/run/scatter/cosmo_box_adiabatic_3d_np6"))


def compare(a, r):
    """the quantities of tests a to d for catalogue a against the reference catalogue r (both from load())"""
    big = np.nonzero(a["GroupLenType"][:, 1] >= MIN_DM)[0] if a["ngroups"] > 0 else np.array([], dtype=int)
    rbig = np.nonzero(r["GroupLenType"][:, 1] >= MIN_DM)[0] if r["ngroups"] > 0 else np.array([], dtype=int)
    q = {"nbig": len(big), "nrbig": len(rbig)}
    box = a["box"]
    # a. numbers of massive groups; and the distance outside the range of the reference's numbers with the threshold changed by
    # 10 per cent (decision 39)
    q["dn"] = abs(len(big) - len(rbig))
    rn = r["GroupLenType"][:, 1] if r["ngroups"] > 0 else np.array([], dtype=int)
    q["nr_hi"] = int(np.sum(rn >= int(round(1.1 * MIN_DM))))
    q["nr_lo"] = int(np.sum(rn >= int(round(0.9 * MIN_DM))))
    q["dn_range"] = max(0, q["nr_hi"] - len(big), len(big) - q["nr_lo"])
    # b. ten most massive groups
    ma = np.sort(a["GroupMass"])[::-1][:10]
    mr = np.sort(r["GroupMass"])[::-1][:10]
    k = min(len(ma), len(mr))
    q["top10"] = np.median(np.abs(ma[:k] / mr[:k] - 1))
    # c. matching by dark-matter IDs
    gmap = {}
    for i, ids in enumerate(a["dmids"]):
        for x in ids:
            gmap[int(x)] = i
    pairs = []
    for j in rbig:
        ids = r["dmids"][j]
        hits = np.array([gmap.get(int(x), -1) for x in ids])
        hits = hits[hits >= 0]
        if len(hits) == 0:
            continue
        i = np.bincount(hits).argmax()
        shared = np.sum(hits == i)
        if shared > 0.5 * len(ids) and shared > 0.5 * len(a["dmids"][i]):
            pairs.append((i, j))
    q["npairs"] = len(pairs)
    q["matched"] = len(pairs) / len(rbig)
    ia = np.array([p[0] for p in pairs])
    jr = np.array([p[1] for p in pairs])
    dpos = a["GroupPos"][ia] - r["GroupPos"][jr]
    dpos -= box * np.round(dpos / box)
    q["pos"] = np.median(np.sqrt(np.sum(dpos**2, axis=1)) / r["Group_R_Crit200"][jr])
    q["m200"] = np.median(np.abs(a["Group_M_Crit200"][ia] / r["Group_M_Crit200"][jr] - 1))
    fga = a["GroupMassType"][ia, 0] / a["GroupMass"][ia]
    fgr = r["GroupMassType"][jr, 0] / r["GroupMass"][jr]
    q["fgas"] = np.median(np.abs(fga - fgr))
    # d. central subhalos
    sa, sr = a["GroupFirstSub"][ia], r["GroupFirstSub"][jr]
    good = (sa >= 0) & (sr >= 0)
    sa, sr = sa[good], sr[good]
    q["nsub"] = len(sa)
    q["submass"] = np.median(np.abs(a["SubhaloMass"][sa] / r["SubhaloMass"][sr] - 1)) if len(sa) else np.nan
    sfa = a["SubhaloMassType"][sa, 0] / a["SubhaloMass"][sa]
    sfr = r["SubhaloMassType"][sr, 0] / r["SubhaloMass"][sr]
    q["subfgas"] = np.median(np.abs(sfa - sfr)) if len(sa) else np.nan
    return q


def total_mass(snapname):
    with h5py.File(snapname, "r") as f:
        return sum(float(np.sum(f["PartType%d/Masses" % t])) for t in range(6) if "PartType%d" % t in f)


status = 0
snaps = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snaps) < 5:
    print("ERROR: expected 5 snapshots, found %d" % len(snaps))
    sys.exit(1)

m0 = total_mass(snaps[0])
for s in snaps:
    dm = abs(total_mass(s) / m0 - 1.0)
    if dm > MassTolerance:
        print("ERROR: %s: mass not conserved (%g)" % (os.path.basename(s), dm))
        status = 1
    n = int(os.path.basename(s)[5:8])
    if not os.path.exists(os.path.join(simulation_directory, "output", "fof_subhalo_tab_%03d.hdf5" % n)):
        print("ERROR: no group catalogue for %s" % os.path.basename(s))
        status = 1

nlast = len(snaps) - 1
reference = arepo_reference_run(simulation_directory, "cosmo_box_adiabatic_3d")
scatter = arepo_scatter_run()
if os.path.realpath(scatter) == os.path.realpath(simulation_directory):
    scatter = None

# AREPO's scatter envelope over all outputs (decision 32): the largest value of each quantity of AREPO's 6-rank run against its
# 8-rank run over the outputs at which the runs are compared (for the matched fraction the smallest)
envelope = None
if scatter is not None and reference is not None:
    for n in range(len(snaps)):
        fr = os.path.join(reference, "output", "fof_subhalo_tab_%03d.hdf5" % n)
        fs = os.path.join(scatter, "output", "fof_subhalo_tab_%03d.hdf5" % n)
        if not (os.path.exists(fr) and os.path.exists(fs)):
            continue
        r = load(reference, n)
        rbig = np.nonzero(r["GroupLenType"][:, 1] >= MIN_DM)[0] if r["ngroups"] > 0 else np.array([], dtype=int)
        if len(rbig) < 5:
            continue
        sc = compare(load(scatter, n), r)
        if envelope is None:
            envelope = dict(sc)
        else:
            envelope["dn"] = max(envelope["dn"], sc["dn"])
            envelope["matched"] = min(envelope["matched"], sc["matched"])
            for k in ("pos", "m200", "fgas", "submass", "subfgas"):
                envelope[k] = max(envelope[k], sc[k])
    if envelope is not None:
        print("AREPO's scatter envelope over all outputs (6 ranks against 8): massive groups differ by up to %d, matched at least "
              "%.3f, |dpos|/R200 %.4f, |dM200|/M200 %.4f, |df_gas| %.4f, subhalo |dM|/M %.4f, |d f_gas,bound| %.4f" %
              (envelope["dn"], envelope["matched"], envelope["pos"], envelope["m200"], envelope["fgas"], envelope["submass"],
               envelope["subfgas"]))
for n in range(len(snaps)):
    a = load(simulation_directory, n)
    big = np.nonzero(a["GroupLenType"][:, 1] >= MIN_DM)[0] if a["ngroups"] > 0 else np.array([], dtype=int)
    print("output %d: a=%.6f  groups %d, massive groups %d" % (n, a["time"], a["ngroups"], len(big)))
    if n == nlast and a["ngroups"] == 0:
        print("ERROR: no groups at the last output")
        status = 1
    if reference is None:
        continue
    if not os.path.exists(os.path.join(reference, "output", "fof_subhalo_tab_%03d.hdf5" % n)):
        print("ERROR: AREPO's run not found in %s (set AREPO_REFERENCE_RUN)" % reference)
        status = 1
        break
    r = load(reference, n)
    rbig = np.nonzero(r["GroupLenType"][:, 1] >= MIN_DM)[0] if r["ngroups"] > 0 else np.array([], dtype=int)
    if abs(r["time"] - a["time"]) > 1e-6 * a["time"]:
        print("ERROR: the outputs of AREPO's run are at other times")
        status = 1
        break
    if len(rbig) < 5:
        print("\t AREPO has %d massive groups: no comparison at this output" % len(rbig))
        continue
    q = compare(a, r)
    lim = dict(LIM)
    lim["ngroups_abs"] = max(2, LIM["ngroups"] * len(rbig))
    scat = None
    if scatter is not None and os.path.exists(os.path.join(scatter, "output", "fof_subhalo_tab_%03d.hdf5" % n)):
        scat = compare(load(scatter, n), r)
    if envelope is not None:
        lim["ngroups_abs"] = max(lim["ngroups_abs"], 2 * envelope["dn"])
        lim["matched"] = min(LIM["matched"], 1 - 2 * (1 - envelope["matched"]))
        for k in ("pos", "m200", "fgas", "submass", "subfgas"):
            lim[k] = max(LIM[k], 2 * envelope[k])
    ok_a = q["dn_range"] <= lim["ngroups_abs"]
    ok_c = q["matched"] >= lim["matched"] and q["pos"] < lim["pos"] and q["m200"] < lim["m200"] and q["fgas"] < lim["fgas"]
    ok_d = q["nsub"] > 0 and q["submass"] < lim["submass"] and q["subfgas"] < lim["subfgas"]
    print("\t AREPO: groups %d, massive groups %d" % (r["ngroups"], len(rbig)))
    if scat is not None:
        print("\t AREPO 6 ranks against AREPO 8 ranks at this output: massive groups %d / %d, top-10 %.4f, matched %.3f, |dpos|/R200 %.4f, "
              "|dM200|/M200 %.4f, |df_gas| %.4f, subhalo |dM|/M %.4f, |d f_gas,bound| %.4f" %
              (scat["nbig"], scat["nrbig"], scat["top10"], scat["matched"], scat["pos"], scat["m200"], scat["fgas"], scat["submass"],
               scat["subfgas"]))
    else:
        print("\t AREPO's scatter run not found (%s): fixed limits" % scatter)
    print("\t a. massive groups %d / %d (difference %d); AREPO's groups with >= %d / >= %d dark-matter particles: %d / %d, "
          "outside that range by %d (limit %g) %s" % (q["nbig"], len(rbig), q["dn"], int(round(1.1 * MIN_DM)),
                                                     int(round(0.9 * MIN_DM)), q["nr_hi"], q["nr_lo"], q["dn_range"],
                                                     lim["ngroups_abs"], "" if ok_a else "  ERROR"))
    print("\t b. ten most massive groups: median relative mass difference %.4f (not tested, decision 27)" % q["top10"])
    print("\t c. matched %d of %d (%.3f, limit %.3g); medians: |dpos|/R200 %.4f, |dM200|/M200 %.4f, |df_gas| %.4f (limits %.4g, %.4g, "
          "%.4g) %s" % (q["npairs"], len(rbig), q["matched"], lim["matched"], q["pos"], q["m200"], q["fgas"], lim["pos"], lim["m200"],
                        lim["fgas"], "" if ok_c else "  ERROR"))
    print("\t d. central subhalos: median |dM|/M %.4f, median |d f_gas,bound| %.4f (limits %.4g, %.4g) %s" %
          (q["submass"], q["subfgas"], lim["submass"], lim["subfgas"], "" if ok_d else "  ERROR"))
    if not (ok_a and ok_c and ok_d):
        status = 1

if status == 0:
    print("normal exit")
sys.exit(status)
