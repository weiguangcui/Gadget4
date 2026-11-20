""" check.py of evrard_3d

Reports the energy budget of the Evrard collapse in a periodic box (see create.py and README.md) and checks:

1. the total gas mass is conserved to a relative 1e-12 in every snapshot,
2. the total energy (thermal + kinetic + potential, the latter as half the sum of mass times the potential written in
   the snapshot) changes by less than 3 per cent of the initial potential energy over the run,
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
EnergyTolerance = 0.03
MinThermalGrowth = 5.0

snapshots = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snapshots) < 2:
    print("ERROR: less than two snapshots found")
    sys.exit(1)

status = 0
table = []
for snapname in snapshots:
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
    table.append((time, np.sum(Mass), etherm, ekin, epot, etherm + ekin + epot))
    print("evrard_3d: %s  t=%g  mass=%.15g  E_therm=%.6g  E_kin=%.6g  E_pot=%.6g  E_tot=%.6g" %
          ((os.path.basename(snapname),) + table[-1]))

table = np.array(table)
dmass = np.max(np.abs(table[:, 1] - table[0, 1])) / table[0, 1]
denergy = np.max(np.abs(table[:, 5] - table[0, 5])) / abs(table[0, 4])
print("evrard_3d: largest relative change of the mass: %g (tolerance %g)" % (dmass, MassTolerance))
print("evrard_3d: largest change of the total energy relative to |E_pot(0)|: %g (tolerance %g)" % (denergy, EnergyTolerance))
if dmass > MassTolerance:
    print("\t ERROR: mass not conserved")
    status = 1
if denergy > EnergyTolerance:
    print("\t ERROR: energy not conserved")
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
