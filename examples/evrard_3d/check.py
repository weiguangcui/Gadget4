""" check.py of evrard_3d

Reports the energy budget of the Evrard collapse in a periodic box (see create.py and README.md) and checks:

1. the total gas mass is conserved to a relative 1e-12 in every snapshot,
2. the largest change of the total energy (thermal + kinetic + potential, the latter as half the sum of mass times the
   potential written in the snapshot) over the run, relative to |E_pot(0)|, agrees with that of AREPO's run of the same
   test to 0.01 (decided by the user on 2026-11-21; it replaces the criterion "changes by less than 0.03", which neither
   code met: 0.353 and 0.354; public AREPO's gravity coupling does not account for the potential energy that the mass
   fluxes carry between cells, documentation/moving_mesh_design.md, section 17, item 15),
3. the collapse takes place: the thermal energy at t = 1.2 is at least 5 times the initial one (in the literature the
   thermal energy peaks near t = 1.1 at about 0.6 G M^2 / R, from an initial 0.05).

usage: python3 check.py <simulation directory> [True|False (plots)]
"""

import sys
import os
import glob
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("evrard_3d: checking simulation output in directory " + simulation_directory)

makeplots = True
if len(sys.argv) > 2:
    makeplots = sys.argv[2] == "True"

MassTolerance = 1e-12
EnergyChangeTolerance = 0.01   ## difference to AREPO's run, in units of |E_pot(0)| (codes: 0.001)
MinThermalGrowth = 5.0

def arepo_reference_run(simulation_directory, test):
    """AREPO's run of the same test and variant, for the comparison criterion (decision of the user of 2026-11-21,
    documentation/moving_mesh_design.md, section 17, decision 19): the directory in the environment variable
    AREPO_REFERENCE_RUN, else ~/mm-reference/arepo-351aa81/arepo/run/examples/<test> for a run directory named <test>,
    and ~/mm-reference/arepo-351aa81/arepo/run/variants/<name> for a run directory with another name (a variant such as
    <test>_static). Returns None if the checked run is that AREPO run itself."""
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
            print("evrard_3d: %s  t=%g  mass=%.15g  E_therm=%.6g  E_kin=%.6g  E_pot=%.6g  E_tot=%.6g" %
                  ((os.path.basename(snapname),) + rows[-1]))
    return np.array(rows)


snapshots = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snapshots) < 2:
    print("ERROR: less than two snapshots found")
    sys.exit(1)

status = 0
table = energy_table(simulation_directory, True)
dmass = np.max(np.abs(table[:, 1] - table[0, 1])) / table[0, 1]
denergy = np.max(np.abs(table[:, 5] - table[0, 5])) / abs(table[0, 4])
print("evrard_3d: largest relative change of the mass: %g (tolerance %g)" % (dmass, MassTolerance))
print("evrard_3d: largest change of the total energy relative to |E_pot(0)|: %g" % denergy)
if dmass > MassTolerance:
    print("\t ERROR: mass not conserved")
    status = 1
reference = arepo_reference_run(simulation_directory, "evrard_3d")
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

i12 = np.argmin(np.abs(table[:, 0] - 1.2))
growth = table[i12, 2] / table[0, 2]
print("evrard_3d: thermal energy at t=%g relative to t=0: %g (minimum %g)" % (table[i12, 0], growth, MinThermalGrowth))
if growth < MinThermalGrowth:
    print("\t ERROR: no collapse")
    status = 1

if makeplots:
    import matplotlib.pyplot as plt
    if not os.path.exists(simulation_directory + "/plots"):
        os.mkdir(simulation_directory + "/plots")
    fig, ax = plt.subplots(figsize=(5, 4))
    for k, lab in ((2, "thermal"), (3, "kinetic"), (4, "potential"), (5, "total")):
        ax.plot(table[:, 0], table[:, k], 'o-', label=lab)
    ax.set_xlabel("time"); ax.set_ylabel("energy"); ax.legend()
    fig.tight_layout()
    fig.savefig(simulation_directory + "/plots/energies.png", dpi=150)

if status == 0:
    print("normal exit")
sys.exit(status)
