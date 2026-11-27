""" check.py of sedov_highres_3d (GADGET-4 moving-mesh port, milestone M11)

The point explosion of create.py in a box of two resolutions, with REFINEMENT_HIGH_RES_GAS: only the light cells of the left
half and the cells split off them may be refined and derefined. Criteria, fixed before the first run of either code:

C1 in every snapshot: the IDs are unique, the cell volumes add up to the volume of the box, and mass, momentum and energy
   are conserved, to a relative 1e-12 (momentum relative to sqrt(2 E M)) (as sedov_refine_3d);
C2 in every snapshot: the cells with AllowRefinement 0 are exactly the 8192 heavy cells of the initial conditions (IDs 16385
   ... 24576), i.e. none of them was split or merged away; all other cells have an odd AllowRefinement (1 + 2 per split),
   and cells with IDs that are not in the initial conditions have AllowRefinement >= 3;
C3 in every snapshot: the total HighResGasMass equals the initial mass of the light half (16384 m) to a relative 1e-12;
C4 (not on AREPO's own run) agreement with AREPO's run of the same test (found as in the other checkers, or
   AREPO_REFERENCE_RUN) at every output: number of cells within 1 per cent, number of cells with AllowRefinement >= 3 within
   5 per cent, and the HighResGasMass held by the heavy cells (high-resolution gas that has flowed into the low-resolution
   region) within 5 per cent of AREPO's value, or within 1e-3 of the total HighResGasMass if AREPO's is smaller than that.
   (The derefinement draws random numbers, so the codes cannot agree cell by cell; sedov_refine_3d agreed to 0.1 and a few
   per cent.)

usage: python3 check.py <simulation directory> [True|False (plots)]
"""

import sys
import os
import glob
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("sedov_highres_3d: checking simulation output in directory " + simulation_directory)

Boxsize = 1.0
m = 1.0 / 32**3
NLIGHT, NHEAVY = 16384, 8192
HEAVY_IDS = np.arange(NLIGHT + 1, NLIGHT + NHEAVY + 1)
ConservationTolerance = 1e-12
TOL_NCELLS, TOL_NSPLIT, TOL_MIX, TOL_MIX_ABS = 0.01, 0.05, 0.05, 1e-3


def arepo_reference_run(simulation_directory, test):
    """AREPO's run of the same test and variant (as in sedov_3d/check.py); None if the checked run is that AREPO run"""
    ref = os.environ.get("AREPO_REFERENCE_RUN")
    if ref is None:
        name = os.path.basename(os.path.normpath(os.path.abspath(simulation_directory)))
        root = os.path.expanduser("~/mm-reference/arepo-351aa81/arepo/run")
        ref = os.path.join(root, "examples", test) if name == test else os.path.join(root, "variants", name)
    if os.path.realpath(ref) == os.path.realpath(simulation_directory):
        return None
    return ref


def read(snapname):
    with h5py.File(snapname, "r") as snap:
        g = snap["PartType0"]
        d = {"time": float(snap["Header"].attrs["Time"])}
        for k in ("ParticleIDs", "Masses", "Velocities", "InternalEnergy", "Volume", "HighResGasMass", "AllowRefinement"):
            d[k] = np.array(g[k]) if k in g else None
    return d


def stats(d):
    ids, ar = d["ParticleIDs"], d["AllowRefinement"]
    heavy = ar == 0
    return {"ncells": len(ids), "nsplit": int(np.sum(ar >= 3)), "mix": float(np.sum(d["HighResGasMass"][heavy]))}


snapshots = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snapshots) < 2:
    print("ERROR: less than two snapshots found")
    sys.exit(1)

reference = arepo_reference_run(simulation_directory, "sedov_highres_3d")
status = 0
ref = None
for snapname in snapshots:
    d = read(snapname)
    if d["AllowRefinement"] is None or d["HighResGasMass"] is None:
        print("ERROR: %s has no AllowRefinement or HighResGasMass (REFINEMENT_HIGH_RES_GAS off?)" % os.path.basename(snapname))
        status = 1
        break
    ids, mass, vel, u, vol = d["ParticleIDs"], d["Masses"], d["Velocities"], d["InternalEnergy"], d["Volume"]
    ar, hm = d["AllowRefinement"], d["HighResGasMass"]

    # C1
    tm = np.sum(mass)
    mom = np.sum(mass[:, None] * vel, axis=0)
    en = np.sum(mass * u) + 0.5 * np.sum(mass * np.sum(vel**2, axis=1))
    if ref is None:
        ref = (tm, en)
    dmass, denergy = abs(tm - ref[0]) / ref[0], abs(en - ref[1]) / ref[1]
    dmom = np.max(np.abs(mom)) / np.sqrt(2. * ref[1] * ref[0])
    dvol = abs(np.sum(vol) - Boxsize**3) / Boxsize**3
    unique = len(np.unique(ids)) == len(ids)
    ok1 = unique and max(dmass, denergy, dmom, dvol) <= ConservationTolerance

    # C2
    heavy_now = np.sort(ids[ar == 0])
    ok_heavy = len(heavy_now) == NHEAVY and np.array_equal(heavy_now, HEAVY_IDS)
    rest = ar[ar != 0]
    ok_odd = np.all(rest % 2 == 1)
    new = ids > NLIGHT + NHEAVY
    ok_new = np.all(ar[new] >= 3)
    ok2 = ok_heavy and ok_odd and ok_new

    # C3
    dhm = abs(np.sum(hm) - NLIGHT * m) / (NLIGHT * m)
    ok3 = dhm <= ConservationTolerance

    s = stats(d)
    vals, counts = np.unique(ar, return_counts=True)
    print("sedov_highres_3d: %s  t=%g  cells=%d (new %d)  AllowRefinement: %s" %
          (os.path.basename(snapname), d["time"], len(ids), int(np.sum(new)), ", ".join("%d: %d" % (a, c) for a, c in zip(vals, counts))))
    print("\t C1: IDs unique %s; relative change of mass %.2e, energy %.2e; momentum %.2e; volume sum %.2e (tolerance %g) %s" %
          (unique, dmass, denergy, dmom, dvol, ConservationTolerance, "" if ok1 else "  ERROR"))
    print("\t C2: heavy cells (AllowRefinement 0) %d, all initial heavy IDs %s; other values odd %s; new cells >= 3 %s %s" %
          (len(heavy_now), ok_heavy, bool(ok_odd), bool(ok_new), "" if ok2 else "  ERROR"))
    print("\t C3: total HighResGasMass / initial light mass - 1 = %.2e (tolerance %g); held by heavy cells %.6g (fraction %.3e) %s" %
          (np.sum(hm) / (NLIGHT * m) - 1, ConservationTolerance, s["mix"], s["mix"] / (NLIGHT * m), "" if ok3 else "  ERROR"))
    if not (ok1 and ok2 and ok3):
        status = 1

    # C4
    if reference is not None:
        rfile = os.path.join(reference, "output", os.path.basename(snapname))
        if not os.path.exists(rfile):
            print("\t ERROR: AREPO's run not found: %s (set AREPO_REFERENCE_RUN)" % rfile)
            status = 1
            continue
        r = read(rfile)
        if abs(r["time"] - d["time"]) > 1e-9:
            print("\t ERROR: AREPO's output is at another time (%g)" % r["time"])
            status = 1
            continue
        rs = stats(r)
        dn = abs(s["ncells"] - rs["ncells"]) / rs["ncells"]
        ds = abs(s["nsplit"] - rs["nsplit"]) / max(rs["nsplit"], 1)
        mix_ok = abs(s["mix"] - rs["mix"]) <= max(TOL_MIX * rs["mix"], TOL_MIX_ABS * NLIGHT * m)
        ok4 = dn <= TOL_NCELLS and ds <= TOL_NSPLIT and mix_ok
        print("\t C4: AREPO: cells %d (difference %.4f, limit %g), AllowRefinement >= 3: %d / %d (difference %.4f, limit %g), "
              "HighResGasMass in heavy cells %.6g / %.6g %s" % (rs["ncells"], dn, TOL_NCELLS, s["nsplit"], rs["nsplit"], ds, TOL_NSPLIT,
                                                                 s["mix"], rs["mix"], "" if ok4 else "  ERROR"))
        if not ok4:
            status = 1

if status == 0:
    print("normal exit")
sys.exit(status)
