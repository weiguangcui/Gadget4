""" Initial conditions of the cooling box (cooling_box_3d), GADGET-4 moving-mesh port, milestone M9.

Uniform gas at rest in a periodic box of 10 kpc, hydrogen density n_H = 0.1 cm^-3, temperature 1e6 K (fully ionized),
16^3 gas elements on a lattice with random offsets of 1e-3 lattice spacings (fixed seed), equal masses. Units: kpc,
1e10 Msun, km/s. The same file is used for the SPH and the mesh run. Also writes the list of output times (outputs.txt).

usage: python3 create.py <directory> [create_figures] [n]
"""
import sys
import numpy as np
import h5py

d = sys.argv[1]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 16

UnitLength, UnitMass, UnitVelocity = 3.085678e21, 1.989e43, 1e5
UnitDensity = UnitMass / UnitLength**3
UnitEnergy_per_mass = UnitVelocity**2
PROTONMASS, BOLTZMANN, X = 1.67262178e-24, 1.38065e-16, 0.76
gamma = 5.0 / 3.0

L = 10.0
nH, T0 = 0.1, 1e6
rho = nH * PROTONMASS / X / UnitDensity
mu = 4.0 / (8.0 - 5.0 * (1.0 - X))  # fully ionized
u0 = BOLTZMANN * T0 / (gamma - 1.0) / (mu * PROTONMASS) / UnitEnergy_per_mass

N = n**3
rng = np.random.default_rng(4321)
dx = L / n
g = (np.arange(n) + 0.5) * dx
xx, yy, zz = np.meshgrid(g, g, g, indexing="ij")
pos = np.stack([xx.ravel(), yy.ravel(), zz.ravel()], axis=1) + 1e-3 * dx * rng.uniform(-1, 1, (N, 3))

with h5py.File(d + "/IC.hdf5", "w") as f:
    h = f.create_group("Header")
    npart = np.array([N, 0, 0, 0, 0, 0], dtype=np.int32)
    h.attrs["NumPart_ThisFile"] = npart
    h.attrs["NumPart_Total"] = npart
    h.attrs["NumPart_Total_HighWord"] = np.zeros(6, dtype=np.int32)
    h.attrs["MassTable"] = np.zeros(6)
    h.attrs["Time"] = 0.0
    h.attrs["Redshift"] = 0.0
    h.attrs["BoxSize"] = L
    h.attrs["NumFilesPerSnapshot"] = 1
    p = f.create_group("PartType0")
    p["Coordinates"] = pos
    p["Velocities"] = np.zeros((N, 3))
    p["Masses"] = np.full(N, rho * L**3 / N)
    p["InternalEnergy"] = np.full(N, u0)
    p["ParticleIDs"] = np.arange(1, N + 1, dtype=np.uint64)
# output times (outputs.txt): every 0.003125 (3.06 Myr) from 0 to 0.05, and at every second step (0.000390625 = 0.38 Myr; the fixed
# timestep of the runs is 0.19 Myr, and GADGET-4 needs output spacings above it) from 0.015625 to 0.021875, where the runaway
# cooling through 1e5 K happens; all on the output grid
times = set(np.round(np.arange(0, 17) * 0.003125, 12)) | set(np.round(0.015625 + np.arange(0, 17) * 0.000390625, 12))
with open(d + "/outputs.txt", "w") as f:
    for t in sorted(times):
        f.write("%.12g\n" % t)

print("cooling_box_3d/create.py: %d gas elements, rho=%g, u=%g (code units), %d output times" % (N, rho, u0, len(times)))
