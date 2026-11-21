""" check.py of sedov_3d

Checks the point explosion in a periodic 3d box (see create.py and README.md).

1. In every snapshot: the cell volumes add up to the volume of the box (if the snapshot has volumes), and mass,
   momentum and energy are conserved to round-off (periodic box, no gravity). The momentum is zero initially; it is
   measured relative to sqrt(2 E M).
2. In the last snapshot: the spherically averaged density profile is compared with the Sedov-Taylor solution:
   - the density maximum lies at the analytic shock radius R(t) = xi0 (E t^2 / rho_0)^(1/5), xi0 = 1.15167 for
     gamma = 5/3, to within 2 cell sizes,
   - the density maximum agrees with that of AREPO's run of the same test to 1 per cent (decided by the user on
     2026-11-21; it replaces the criterion "the density maximum exceeds 2 rho_0", which neither code met: 1.85 in both
     at 32^3 cells, the analytic jump of 4 being smeared over the about 10 cells that resolve the blast radius),
   - the gas more than 3 cell sizes ahead of the analytic shock radius is undisturbed (|rho/rho_0 - 1| < 1e-3).

usage: python3 check.py <simulation directory> [True|False (plots)]
"""

import sys
import os
import glob
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("sedov_3d: checking simulation output in directory " + simulation_directory)

makeplots = True
if len(sys.argv) > 2:
    makeplots = sys.argv[2] == "True"

if makeplots:
    import matplotlib.pyplot as plt

## parameters of the test (create.py)
Boxsize = 1.0
density_0 = 1.0
energy_explosion = 1.0
gamma = 5. / 3.
xi0 = 1.15167   ## Sedov-Taylor constant for gamma = 5/3

## tolerances
ConservationTolerance = 1e-12   ## round-off of sums over the cells and over the steps
DeltaShockRadius = 2.0          ## in cell sizes
PeakDensityTolerance = 0.01     ## relative difference to AREPO's run (codes: 1e-6; AREPO with 4 and 8 ranks, static mesh: 1e-3)
UpstreamTolerance = 1e-3
UpstreamOffset = 3.0            ## in cell sizes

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


def density_maximum(snapname):
    """time, radius and value of the maximum of the shell-averaged density profile (shells one cell size wide)"""
    with h5py.File(snapname, "r") as snap:
        t = float(snap["Header"].attrs["Time"])
        g = snap["PartType0"]
        pos = np.array(g["CenterOfMass"] if "CenterOfMass" in g else g["Coordinates"], dtype=np.float64)
        mass = np.array(g["Masses"], dtype=np.float64)
        vol = np.array(g["Volume"], dtype=np.float64) if "Volume" in g else mass / np.array(g["Density"], dtype=np.float64)
    h = Boxsize / np.round(len(mass) ** (1. / 3.))
    r = np.sqrt(np.sum((pos - 0.5 * Boxsize)**2, axis=1))
    e = np.arange(0., 0.5 * Boxsize + 0.5 * h, h)
    ms, _ = np.histogram(r, bins=e, weights=mass)
    vs, _ = np.histogram(r, bins=e, weights=vol)
    ok = vs > 0
    prof = ms[ok] / vs[ok]
    i = np.argmax(prof)
    return t, 0.5 * (e[1:] + e[:-1])[ok][i], prof[i]


snapshots = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snapshots) < 2:
    print("ERROR: less than two snapshots found")
    sys.exit(1)

status = 0
ref = None

for snapname in snapshots:
    with h5py.File(snapname, "r") as snap:
        time = float(snap["Header"].attrs["Time"])
        g = snap["PartType0"]
        Pos = np.array(g["CenterOfMass"] if "CenterOfMass" in g else g["Coordinates"], dtype=np.float64)
        Mass = np.array(g["Masses"], dtype=np.float64)
        Vel = np.array(g["Velocities"], dtype=np.float64)
        Uthermal = np.array(g["InternalEnergy"], dtype=np.float64)
        Density = np.array(g["Density"], dtype=np.float64)
        Volume = np.array(g["Volume"], dtype=np.float64) if "Volume" in g else None

    NumberOfCells = len(Mass)
    dx = Boxsize / np.round(NumberOfCells ** (1. / 3.))

    mass = np.sum(Mass)
    momentum = np.sum(Mass[:, None] * Vel, axis=0)
    energy = np.sum(Mass * Uthermal) + 0.5 * np.sum(Mass * np.sum(Vel**2, axis=1))

    if ref is None:
        ref = (mass, energy)

    dmass = abs(mass - ref[0]) / ref[0]
    denergy = abs(energy - ref[1]) / ref[1]
    dmomentum = np.max(np.abs(momentum)) / np.sqrt(2. * ref[1] * ref[0])

    print("sedov_3d: %s  t=%g  cells=%d" % (os.path.basename(snapname), time, NumberOfCells))
    print("\t relative change of mass: %g, of energy: %g; momentum: %g (tolerance %g)" %
          (dmass, denergy, dmomentum, ConservationTolerance))

    if dmass > ConservationTolerance or denergy > ConservationTolerance or dmomentum > ConservationTolerance:
        print("\t ERROR: conservation violated")
        status = 1

    if Volume is not None:
        dvol = abs(np.sum(Volume) - Boxsize**3) / Boxsize**3
        print("\t relative deviation of the summed cell volumes from the box volume: %g (tolerance %g)" %
              (dvol, ConservationTolerance))
        if dvol > ConservationTolerance:
            print("\t ERROR: cell volumes do not add up to the box volume")
            status = 1

## profile of the last snapshot
Radius = np.sqrt(np.sum((Pos - 0.5 * Boxsize)**2, axis=1))
CellVolume = Volume if Volume is not None else Mass / Density
edges = np.arange(0., 0.5 * Boxsize + 0.5 * dx, dx)
msum, _ = np.histogram(Radius, bins=edges, weights=Mass)
vsum, _ = np.histogram(Radius, bins=edges, weights=CellVolume)
good = vsum > 0
rmid = 0.5 * (edges[1:] + edges[:-1])[good]
profile = msum[good] / vsum[good]

R_shock = xi0 * (energy_explosion * time**2 / density_0)**0.2
ipeak = np.argmax(profile)
r_peak, rho_peak = rmid[ipeak], profile[ipeak]

print("sedov_3d: last snapshot, t=%g: analytic shock radius %g, density maximum %g at radius %g (cell size %g)" %
      (time, R_shock, rho_peak, r_peak, dx))
print("\t distance of the density maximum from the analytic shock radius: %g cell sizes (tolerance %g)" %
      (abs(r_peak - R_shock) / dx, DeltaShockRadius))
print("\t density maximum: %g" % (rho_peak / density_0))

if abs(r_peak - R_shock) > DeltaShockRadius * dx:
    print("\t ERROR: shock radius off")
    status = 1

reference = arepo_reference_run(simulation_directory, "sedov_3d")
if reference is None:
    print("\t this is AREPO's reference run: no comparison of the density maximum")
else:
    refsnaps = sorted(glob.glob(os.path.join(reference, "output", "snap_*.hdf5")))
    if not refsnaps:
        print("\t ERROR: AREPO's run not found in %s (set AREPO_REFERENCE_RUN)" % reference)
        status = 1
    else:
        t_ref, r_ref, rho_ref = density_maximum(refsnaps[-1])
        drho = abs(rho_peak / rho_ref - 1.0)
        print("\t AREPO (%s, t=%g): density maximum %g at radius %g; relative difference %g (tolerance %g)" %
              (reference, t_ref, rho_ref / density_0, r_ref, drho, PeakDensityTolerance))
        if abs(t_ref - time) > 1e-6 * max(time, 1.0):
            print("\t ERROR: the last snapshots of the two runs are at different times")
            status = 1
        elif drho > PeakDensityTolerance:
            print("\t ERROR: density maximum differs from AREPO's")
            status = 1

upstream = Radius > R_shock + UpstreamOffset * dx
dev = np.max(np.abs(Density[upstream] / density_0 - 1.0))
print("\t largest deviation of the density from the initial one ahead of the shock: %g (tolerance %g)" %
      (dev, UpstreamTolerance))
if dev > UpstreamTolerance:
    print("\t ERROR: gas ahead of the shock is disturbed")
    status = 1

if makeplots:
    if not os.path.exists(simulation_directory + "/plots"):
        os.mkdir(simulation_directory + "/plots")
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    ax[0].plot(Radius, Density, ',', color='0.6', rasterized=True)
    ax[0].plot(rmid, profile, 'o-', ms=3, label='shell average')
    ax[0].axvline(R_shock, color='r', ls='--', label='Sedov-Taylor shock radius')
    ax[0].set_xlabel('radius'); ax[0].set_ylabel('density'); ax[0].legend()
    ax[1].plot(Radius, np.sqrt(np.sum(Vel**2, axis=1)), ',', color='0.6', rasterized=True)
    ax[1].axvline(R_shock, color='r', ls='--')
    ax[1].set_xlabel('radius'); ax[1].set_ylabel('speed')
    ax[2].semilogy(Radius, (gamma - 1.) * Density * Uthermal, ',', color='0.6', rasterized=True)
    ax[2].axvline(R_shock, color='r', ls='--')
    ax[2].set_xlabel('radius'); ax[2].set_ylabel('pressure')
    fig.suptitle('sedov_3d, t = %g' % time)
    fig.savefig(simulation_directory + "/plots/profiles.png", dpi=150)

if status == 0:
    print("normal exit")
sys.exit(status)
