""" Initial conditions of lightcone_3d (GADGET-4 moving-mesh port, milestone M10): those of zeldovich_3d (the code below is
that of extra-examples/zeldovich_3d/create.py), with other output times and a light-cone definition file (end of file).
"""

import sys
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("extra-examples/lightcone_3d/create.py: creating ICs in directory " + simulation_directory)

FloatType = np.float64
IntType = np.int32

## units: Mpc/h, 1e10 Msun/h, km/s (as in param.txt); constants as in both codes
UnitLength_in_cm = 3.085678e24
UnitMass_in_g = 1.989e43
UnitVelocity_in_cm_per_s = 1e5
GRAVITY = 6.6738e-8
HUBBLE = 3.2407789e-18
BOLTZMANN = 1.38065e-16
PROTONMASS = 1.67262178e-24
UnitTime_in_s = UnitLength_in_cm / UnitVelocity_in_cm_per_s
G = GRAVITY / UnitLength_in_cm**3 * UnitMass_in_g * UnitTime_in_s**2
H0 = HUBBLE * UnitTime_in_s

Boxsize = FloatType(64.0)
CellsPerDimension = IntType(32)
if len(sys.argv) > 3:
    CellsPerDimension = IntType(sys.argv[3])   ## (resolution study; the test uses 32)
NumberOfCells = CellsPerDimension**3

a_i = 1.0 / 51.0          ## TimeBegin of param.txt (z = 50)
a_c = 0.5                 ## caustic at z = 1
T_i = 100.0               ## initial temperature at the mean density, in K
gamma = 5. / 3.
mu = 4.0 / (1 + 3 * 0.76) ## neutral gas, as the codes assume for MinGasTemp

rho_mean = 3 * H0**2 / (8 * np.pi * G)   ## Omega0 = OmegaBaryon = 1
k = 2 * np.pi / Boxsize
b_i = a_i / a_c

""" Lagrangian grid and Zel'dovich displacement along x """
dq = Boxsize / CellsPerDimension
g = (np.arange(CellsPerDimension) + 0.5) * dq
qx, qy, qz = np.meshgrid(g, g, g, indexing='ij')
qx, qy, qz = qx.ravel(), qy.ravel(), qz.ravel()

## The Lagrangian grid is perturbed by random offsets of 1e-3 cell sizes: on an exact lattice nearly every geometric test
## of the Delaunay construction is degenerate and needs exact arithmetic, which makes the mesh construction about ten
## times slower (y and z stay on the lattice for ever in this test). The offsets change the solution by about 1e-3.
rng = np.random.default_rng(42)
qx = qx + 1e-3 * dq * (rng.random(NumberOfCells) - 0.5)
qy = np.mod(qy + 1e-3 * dq * (rng.random(NumberOfCells) - 0.5), Boxsize)
qz = np.mod(qz + 1e-3 * dq * (rng.random(NumberOfCells) - 0.5), Boxsize)

Pos = np.zeros([NumberOfCells, 3], dtype=FloatType)
Pos[:, 0] = np.mod(qx - b_i * np.sin(k * qx) / k, Boxsize)
Pos[:, 1] = qy
Pos[:, 2] = qz

Velocity = np.zeros([NumberOfCells, 3], dtype=FloatType)
Velocity[:, 0] = -H0 * np.sin(k * qx) / (k * a_c)

Mass = np.full(NumberOfCells, rho_mean * Boxsize**3 / NumberOfCells, dtype=FloatType)

u_mean = BOLTZMANN * T_i / ((gamma - 1) * mu * PROTONMASS) / UnitVelocity_in_cm_per_s**2
Uthermal = u_mean * (1.0 / (1.0 - b_i * np.cos(k * qx)))**(gamma - 1)

""" write *.hdf5 file; minimum number of fields required by Arepo """
IC = h5py.File(simulation_directory + '/IC.hdf5', 'w')
header = IC.create_group("Header")
part0 = IC.create_group("PartType0")
NumPart = np.array([NumberOfCells, 0, 0, 0, 0, 0], dtype=IntType)
header.attrs.create("NumPart_ThisFile", NumPart)
header.attrs.create("NumPart_Total", NumPart)
header.attrs.create("NumPart_Total_HighWord", np.zeros(6, dtype=IntType))
header.attrs.create("MassTable", np.zeros(6, dtype=IntType))
header.attrs.create("Time", a_i)
header.attrs.create("Redshift", 1.0 / a_i - 1.0)
header.attrs.create("BoxSize", Boxsize)
header.attrs.create("NumFilesPerSnapshot", 1)
header.attrs.create("Omega0", 1.0)
header.attrs.create("OmegaB", 1.0)
header.attrs.create("OmegaLambda", 0.0)
header.attrs.create("HubbleParam", 0.5)
header.attrs.create("Flag_Sfr", 0)
header.attrs.create("Flag_Cooling", 0)
header.attrs.create("Flag_StellarAge", 0)
header.attrs.create("Flag_Metals", 0)
header.attrs.create("Flag_Feedback", 0)
header.attrs.create("Flag_DoublePrecision", 1)
part0.create_dataset("ParticleIDs", data=np.arange(1, NumberOfCells + 1))
part0.create_dataset("Coordinates", data=Pos)
part0.create_dataset("Masses", data=Mass)
part0.create_dataset("Velocities", data=Velocity)
part0.create_dataset("InternalEnergy", data=Uthermal)
IC.close()

""" lightcone_3d: output times at every top-level step of the last eight, n / 512 of the run in ln(a) for n = 505 ... 512
(a = 0.9477 ... 1), and the light-cone definition: an octant from a = 0.95 and the full sky from a = 0.966 to a = 1
(before a = 0.9669, where the outermost mass-map shell begins).
GADGET-4 refuses output lists spaced more finely than MaxSizeTimestep, while its top-level step is the largest power-of-two
subdivision of the run not above MaxSizeTimestep, and it moves each output time to the nearest multiple of that step. The
parameter file therefore sets MaxSizeTimestep 1e-6 above the step ln(a_max / a_i) / 512 (the step stays the same), and the
listed times, counted back from a_max, are spaced 2e-6 wider than the step; GADGET-4 moves them back onto the grid
(they are off by at most 1.4e-5 steps). """
a_max = 1.0
step = np.log(a_max / a_i) / 512.0
with open(simulation_directory + '/outputs.txt', 'w') as f:
    for n in range(505, 513):
        f.write("%.17g\n" % (a_max * np.exp(-(512 - n) * step * (1.0 + 2e-6))))
with open(simulation_directory + '/lightcones.txt', 'w') as f:
    f.write("1 0 0.95 1.0 0\n")
    f.write("0 0 0.966 1.0\n")
