""" check.py of evrard_open_3d (GADGET-4 moving-mesh port, milestone M9)

The Evrard collapse of evrard_3d, moved off the centre of the periodic box, with open gravity in the periodic box of the
cells (GRAVITY_NOT_PERIODIC). Works on AREPO and GADGET-4 output. Checks:

1. the total gas mass is conserved to a relative 1e-12 in every snapshot;
2. the gravitational accelerations of the first snapshot (t = 0) agree with an open-boundary direct summation over all
   cells (true distances, no periodic images; spline softening with h = 2.8 x 0.02, as in both codes): median and 99th
   percentile of |a - a_direct| / |a_direct| below MAX_MEDIAN_ERROR and MAX_P99_ERROR; and the accelerations are open, not
   periodic: for every cell at which the open sum and the minimum-image sum differ by more than 10 per cent, the
   acceleration is closer to the open sum. The limits were set from AREPO's run before GADGET-4 was run;
3. the largest change of the total energy over the run, relative to |E_pot(0)|, agrees with that of AREPO's run of the
   same test to 0.01 (as in evrard_3d; AREPO's run is found as described there); not checked on AREPO's own run;
4. the collapse takes place: the thermal energy at t = 1.2 is at least 5 times the initial one.

usage: python3 check.py <simulation directory> [True|False (plots)]
"""

import sys
import os
import glob
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("evrard_open_3d: checking simulation output in directory " + simulation_directory)

Boxsize = 6.0
G = 1.0
hsoft = 2.8 * 0.02
MassTolerance = 1e-12
EnergyChangeTolerance = 0.01
MinThermalGrowth = 5.0
# set from AREPO's run (8 ranks) before GADGET-4 was run: AREPO has median 7.1e-4 and 99th percentile 2.2e-3; the limits
# leave room for the different tree codes (opening criteria, multipole orders, node layouts)
MAX_MEDIAN_ERROR = 3e-3
MAX_P99_ERROR = 1e-2


def arepo_reference_run(simulation_directory, test):
    """AREPO's run of the same test and variant (see evrard_3d/check.py); None if the checked run is that AREPO run"""
    ref = os.environ.get("AREPO_REFERENCE_RUN")
    if ref is None:
        name = os.path.basename(os.path.normpath(os.path.abspath(simulation_directory)))
        root = os.path.expanduser("~/mm-reference/arepo-351aa81/arepo/run")
        ref = os.path.join(root, "examples", test) if name == test else os.path.join(root, "variants", name)
    if os.path.realpath(ref) == os.path.realpath(simulation_directory):
        return None
    return ref


def energy_table(directory, verbose):
    rows = []
    for snapname in sorted(glob.glob(os.path.join(directory, "output", "snap_*.hdf5"))):
        with h5py.File(snapname, "r") as snap:
            time = float(snap["Header"].attrs["Time"])
            g = snap["PartType0"]
            Mass = np.array(g["Masses"], dtype=np.float64)
            Vel = np.array(g["Velocities"], dtype=np.float64)
            Uthermal = np.array(g["InternalEnergy"], dtype=np.float64)
            Potential = np.array(g["Potential"], dtype=np.float64)
        etherm = np.sum(Mass * Uthermal)
        ekin = 0.5 * np.sum(Mass * np.sum(Vel**2, axis=1))
        epot = 0.5 * np.sum(Mass * Potential)
        rows.append((time, np.sum(Mass), etherm, ekin, epot, etherm + ekin + epot))
        if verbose:
            print("evrard_open_3d: %s  t=%g  mass=%.15g  E_therm=%.6g  E_kin=%.6g  E_pot=%.6g  E_tot=%.6g" %
                  ((os.path.basename(snapname),) + rows[-1]))
    return np.array(rows)


def direct_sum(pos, mass, periodic):
    """accelerations by direct summation over all cells, with the spline-softened force law of GADGET-4 and AREPO"""
    n = len(mass)
    acc = np.zeros((n, 3))
    for i0 in range(0, n, 256):
        i1 = min(n, i0 + 256)
        dx = pos[None, :, :] - pos[i0:i1, None, :]
        if periodic:
            dx -= Boxsize * np.round(dx / Boxsize)
        r = np.sqrt(np.sum(dx**2, axis=2))
        u = r / hsoft
        fac = np.zeros_like(r)
        far = r >= hsoft
        fac[far] = 1.0 / r[far]**3
        a = (~far) & (u < 0.5)
        fac[a] = (10.666666666667 + u[a]**2 * (32.0 * u[a] - 38.4)) / hsoft**3
        b = (~far) & (u >= 0.5) & (r > 0)
        fac[b] = (21.333333333333 - 48.0 * u[b] + 38.4 * u[b]**2 - 10.666666666667 * u[b]**3 - 0.066666666667 / u[b]**3) / hsoft**3
        fac[r == 0] = 0.0
        acc[i0:i1] = G * np.sum((mass[None, :] * fac)[:, :, None] * dx, axis=1)
    return acc


snapshots = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snapshots) < 2:
    print("ERROR: less than two snapshots found")
    sys.exit(1)

status = 0
table = energy_table(simulation_directory, True)
dmass = np.max(np.abs(table[:, 1] - table[0, 1])) / table[0, 1]
denergy = np.max(np.abs(table[:, 5] - table[0, 5])) / abs(table[0, 4])
print("evrard_open_3d: largest relative change of the mass: %g (tolerance %g)" % (dmass, MassTolerance))
if dmass > MassTolerance:
    print("\t ERROR: mass not conserved")
    status = 1

## 2. accelerations at t = 0
with h5py.File(snapshots[0], "r") as snap:
    g = snap["PartType0"]
    pos = np.array(g["Coordinates"], dtype=np.float64)
    mass = np.array(g["Masses"], dtype=np.float64)
    acc = np.array(g["Acceleration"], dtype=np.float64)
a_open = direct_sum(pos, mass, False)
a_mi = direct_sum(pos, mass, True)
amag = np.sqrt(np.sum(a_open**2, axis=1))
err = np.sqrt(np.sum((acc - a_open)**2, axis=1)) / amag
err_mi = np.sqrt(np.sum((acc - a_mi)**2, axis=1)) / amag
differ = np.sqrt(np.sum((a_open - a_mi)**2, axis=1)) > 0.1 * amag
closer_open = err[differ] < err_mi[differ]
med, p99 = np.median(err), np.percentile(err, 99)
print("evrard_open_3d: t=0 accelerations against the open direct sum: median relative error %.3e, 99th percentile %.3e "
      "(limits %s, %s)" % (med, p99, MAX_MEDIAN_ERROR, MAX_P99_ERROR))
print("\t against the minimum-image direct sum: median %.3e; cells where open and minimum-image sums differ by > 10 per "
      "cent: %d, of which closer to the open sum: %d" % (np.median(err_mi), differ.sum(), closer_open.sum()))
if MAX_MEDIAN_ERROR is not None and not (med < MAX_MEDIAN_ERROR and p99 < MAX_P99_ERROR):
    print("\t ERROR: accelerations differ from the open direct sum")
    status = 1
if differ.sum() == 0 or not np.all(closer_open):
    print("\t ERROR: accelerations are not those of open gravity")
    status = 1

## 3. energy change against AREPO
print("evrard_open_3d: largest change of the total energy relative to |E_pot(0)|: %g" % denergy)
reference = arepo_reference_run(simulation_directory, "evrard_open_3d")
if reference is None:
    print("\t this is AREPO's reference run: no comparison of the energy change")
else:
    tref = energy_table(reference, False) if glob.glob(os.path.join(reference, "output", "snap_*.hdf5")) else None
    if tref is None:
        print("\t ERROR: AREPO's run not found in %s (set AREPO_REFERENCE_RUN)" % reference)
        status = 1
    elif tref.shape != table.shape or np.max(np.abs(tref[:, 0] - table[:, 0])) > 1e-6:
        print("\t ERROR: the snapshots of AREPO's run (%s) are at other times" % reference)
        status = 1
    else:
        denergy_ref = np.max(np.abs(tref[:, 5] - tref[0, 5])) / abs(tref[0, 4])
        print("\t AREPO (%s): %g; difference %g (tolerance %g)" % (reference, denergy_ref, abs(denergy - denergy_ref),
                                                                  EnergyChangeTolerance))
        if abs(denergy - denergy_ref) > EnergyChangeTolerance:
            print("\t ERROR: the energy change differs from AREPO's")
            status = 1

## 4. collapse
i12 = np.argmin(np.abs(table[:, 0] - 1.2))
growth = table[i12, 2] / table[0, 2]
print("evrard_open_3d: thermal energy at t=%g relative to t=0: %g (minimum %g)" % (table[i12, 0], growth, MinThermalGrowth))
if growth < MinThermalGrowth:
    print("\t ERROR: no collapse")
    status = 1

if status == 0:
    print("normal exit")
sys.exit(status)
