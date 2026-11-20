""" check.py of sedov_refine_3d

The point explosion of sedov_3d with refinement and derefinement of cells (see README.md). In every snapshot:

1. the particle IDs are unique,
2. the cell volumes add up to the volume of the box to a relative 1e-12,
3. mass, momentum and energy are conserved to a relative 1e-12 (momentum relative to sqrt(2 E M)),
4. (reported, not checked) the largest cell mass in units of the target mass,

and it reports the number of cells and the distribution of the cell masses (in units of the target mass), which are
compared between AREPO and GADGET-4 by compare.py. In the last snapshot, the shock radius is checked as in sedov_3d.

usage: python3 check.py <simulation directory> [True|False (plots)]
"""

import sys
import os
import glob
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("sedov_refine_3d: checking simulation output in directory " + simulation_directory)

Boxsize = 1.0
density_0 = 1.0
energy_explosion = 1.0
xi0 = 1.15167
TargetGasMass = 0.6 / 32**3   ## TargetGasMassFactor * ReferenceGasPartMass

ConservationTolerance = 1e-12
DeltaShockRadius = 2.0    ## in cell sizes of the initial grid

snapshots = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snapshots) < 2:
    print("ERROR: less than two snapshots found")
    sys.exit(1)

status = 0
ref = None
bins = np.array([0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 1e30])

for snapname in snapshots:
    with h5py.File(snapname, "r") as snap:
        time = float(snap["Header"].attrs["Time"])
        g = snap["PartType0"]
        IDs = np.array(g["ParticleIDs"])
        Pos = np.array(g["CenterOfMass"], dtype=np.float64)
        Mass = np.array(g["Masses"], dtype=np.float64)
        Vel = np.array(g["Velocities"], dtype=np.float64)
        Uthermal = np.array(g["InternalEnergy"], dtype=np.float64)
        Density = np.array(g["Density"], dtype=np.float64)
        Volume = np.array(g["Volume"], dtype=np.float64)

    mass = np.sum(Mass)
    momentum = np.sum(Mass[:, None] * Vel, axis=0)
    energy = np.sum(Mass * Uthermal) + 0.5 * np.sum(Mass * np.sum(Vel**2, axis=1))
    if ref is None:
        ref = (mass, energy)

    dmass = abs(mass - ref[0]) / ref[0]
    denergy = abs(energy - ref[1]) / ref[1]
    dmomentum = np.max(np.abs(momentum)) / np.sqrt(2. * ref[1] * ref[0])
    dvol = abs(np.sum(Volume) - Boxsize**3) / Boxsize**3
    nunique = len(np.unique(IDs))
    hist, _ = np.histogram(Mass / TargetGasMass, bins=bins)

    print("sedov_refine_3d: %s  t=%g  cells=%d  unique IDs=%d  max ID=%d" % (os.path.basename(snapname), time, len(IDs), nunique, IDs.max()))
    print("\t relative change of mass: %g, of energy: %g; momentum: %g; volume sum: %g (tolerance %g)" %
          (dmass, denergy, dmomentum, dvol, ConservationTolerance))
    print("\t cell masses / target mass: " + "  ".join("[%g,%g): %d" % (bins[k], bins[k + 1], hist[k]) for k in range(len(hist))))
    print("\t largest cell mass / target mass: %g" % (Mass.max() / TargetGasMass))

    if nunique != len(IDs):
        print("\t ERROR: IDs are not unique")
        status = 1
    if max(dmass, denergy, dmomentum, dvol) > ConservationTolerance:
        print("\t ERROR: conservation violated")
        status = 1

Radius = np.sqrt(np.sum((Pos - 0.5 * Boxsize)**2, axis=1))
dx = Boxsize / 32.
edges = np.arange(0., 0.5 * Boxsize + 0.5 * dx, dx)
msum, _ = np.histogram(Radius, bins=edges, weights=Mass)
vsum, _ = np.histogram(Radius, bins=edges, weights=Volume)
good = vsum > 0
rmid = 0.5 * (edges[1:] + edges[:-1])[good]
profile = msum[good] / vsum[good]
R_shock = xi0 * (energy_explosion * time**2 / density_0)**0.2
r_peak = rmid[np.argmax(profile)]
print("sedov_refine_3d: last snapshot, t=%g: analytic shock radius %g, density maximum %g at radius %g" % (time, R_shock, profile.max(), r_peak))
if abs(r_peak - R_shock) > DeltaShockRadius * dx:
    print("\t ERROR: shock radius off")
    status = 1

if status == 0:
    print("normal exit")
sys.exit(status)
