""" check.py of polytrope_3d

Checks that the self-gravitating polytrope (see create.py and README.md) stays in hydrostatic equilibrium. In every
snapshot:

1. the total mass is conserved to a relative 1e-12,
2. the central density (mass over volume of the cells within 0.2 star radii of the box centre) stays within 10 per cent
   of its initial value,
3. the mass-weighted rms velocity of the gas within 0.8 star radii is below 10 per cent of the initial central sound
   speed.

The star sits on a grid of about 10 cells per radius, with softened gravity and with the tidal field of its periodic
images (1.6 per cent of its own gravity at the surface), so that it is not exactly in equilibrium initially.

usage: python3 check.py <simulation directory> [True|False (plots)]
"""

import sys
import os
import glob
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("polytrope_3d: checking simulation output in directory " + simulation_directory)

makeplots = True
if len(sys.argv) > 2:
    makeplots = sys.argv[2] == "True"

## parameters of the test (create.py)
Boxsize = 1.0
StarRadius = 0.2
Rscale = StarRadius / np.pi
K = Rscale**2 * 2.0 * np.pi
gamma = 2.0
csnd_0 = np.sqrt(gamma * K * 1.0)   ## central sound speed: P = K rho^2

MassTolerance = 1e-12
CentralDensityTolerance = 0.1
VelocityTolerance = 0.1

snapshots = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snapshots) < 2:
    print("ERROR: less than two snapshots found")
    sys.exit(1)

status = 0
ref = None
profiles = []
for snapname in snapshots:
    with h5py.File(snapname, "r") as snap:
        time = float(snap["Header"].attrs["Time"])
        g = snap["PartType0"]
        Pos = np.array(g["CenterOfMass"] if "CenterOfMass" in g else g["Coordinates"], dtype=np.float64)
        Mass = np.array(g["Masses"], dtype=np.float64)
        Vel = np.array(g["Velocities"], dtype=np.float64)
        Density = np.array(g["Density"], dtype=np.float64)
    Radius = np.sqrt(np.sum((Pos - 0.5 * Boxsize)**2, axis=1))
    centre = Radius < 0.2 * StarRadius
    rho_c = np.sum(Mass[centre]) / np.sum(Mass[centre] / Density[centre])
    star = Radius < 0.8 * StarRadius
    vrms = np.sqrt(np.sum(Mass[star] * np.sum(Vel[star]**2, axis=1)) / np.sum(Mass[star]))
    mass = np.sum(Mass)
    if ref is None:
        ref = (mass, rho_c)
    dmass = abs(mass - ref[0]) / ref[0]
    drho = abs(rho_c - ref[1]) / ref[1]
    print("polytrope_3d: %s  t=%g  mass change %g  central density %g (change %g, tolerance %g)  rms velocity / c_s %g (tolerance %g)" %
          (os.path.basename(snapname), time, dmass, rho_c, drho, CentralDensityTolerance, vrms / csnd_0, VelocityTolerance))
    if dmass > MassTolerance:
        print("\t ERROR: mass not conserved")
        status = 1
    if drho > CentralDensityTolerance:
        print("\t ERROR: central density changed")
        status = 1
    if vrms / csnd_0 > VelocityTolerance:
        print("\t ERROR: star not at rest")
        status = 1
    profiles.append((time, Radius, Density))

if makeplots:
    import matplotlib.pyplot as plt
    if not os.path.exists(simulation_directory + "/plots"):
        os.mkdir(simulation_directory + "/plots")
    fig, ax = plt.subplots(figsize=(5, 4))
    for time, Radius, Density in (profiles[0], profiles[-1]):
        ax.semilogy(Radius, Density, ',', label="t = %g" % time, rasterized=True)
    rr = np.linspace(1e-4, StarRadius, 200)
    ax.semilogy(rr, np.sinc(rr / Rscale / np.pi), 'k-', lw=0.8, label="polytrope")
    ax.set_xlim(0, 2 * StarRadius); ax.set_xlabel("radius"); ax.set_ylabel("density"); ax.legend()
    fig.tight_layout()
    fig.savefig(simulation_directory + "/plots/density.png", dpi=150)

if status == 0:
    print("normal exit")
sys.exit(status)
