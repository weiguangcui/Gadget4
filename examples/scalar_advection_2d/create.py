""" Initial conditions of the passive-scalar advection test (scalar_advection_2d).

Written for the GADGET-4 moving-mesh port (milestone M9); not part of AREPO. Same format as AREPO's 2D examples.

A periodic unit square with uniform density 1, pressure 1 (gamma = 5/3) and velocity (1, 0.5). The cells carry two
passive scalars (field PassiveScalars, per unit mass):
  scalar 0: 1 + 0.5 sin(2 pi (x + y)), a wave that must be carried with the gas;
  scalar 1: 1 everywhere, which must stay 1 in every cell.
After t = 2 the gas has moved by (2, 1) box lengths, so the wave is back at its initial place.

Cells: an n x n lattice (n = 64, or the third argument) with random offsets of 1e-3 cell sizes (a fixed seed), because an
exact lattice makes the Delaunay construction slow.

usage: python3 create.py <directory> [create_figures] [n]
"""
import sys
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
n = int(sys.argv[3]) if len(sys.argv) > 3 else 64

FloatType = np.float64
IntType = np.int32
Boxsize = FloatType(1.0)
gamma = 5.0 / 3.0

rng = np.random.default_rng(12345)
dx = Boxsize / n
ix, iy = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
Pos = np.zeros([n * n, 3], dtype=FloatType)
Pos[:, 0] = (ix.ravel() + 0.5) * dx + 1e-3 * dx * rng.uniform(-1, 1, n * n)
Pos[:, 1] = (iy.ravel() + 0.5) * dx + 1e-3 * dx * rng.uniform(-1, 1, n * n)
N = n * n

Density = np.full(N, 1.0, dtype=FloatType)
Vel = np.zeros([N, 3], dtype=FloatType)
Vel[:, 0] = 1.0
Vel[:, 1] = 0.5
Uthermal = np.full(N, 1.0 / (gamma - 1.0), dtype=FloatType)  # pressure 1

Scalars = np.zeros([N, 2], dtype=FloatType)
Scalars[:, 0] = 1.0 + 0.5 * np.sin(2.0 * np.pi * (Pos[:, 0] + Pos[:, 1]))
Scalars[:, 1] = 1.0

IC = h5py.File(simulation_directory + "/IC.hdf5", "w")
header = IC.create_group("Header")
part0 = IC.create_group("PartType0")
NumPart = np.array([N, 0, 0, 0, 0, 0], dtype=IntType)
header.attrs.create("NumPart_ThisFile", NumPart)
header.attrs.create("NumPart_Total", NumPart)
header.attrs.create("NumPart_Total_HighWord", np.zeros(6, dtype=IntType))
header.attrs.create("MassTable", np.zeros(6, dtype=IntType))
header.attrs.create("Time", 0.0)
header.attrs.create("Redshift", 0.0)
header.attrs.create("BoxSize", Boxsize)
header.attrs.create("NumFilesPerSnapshot", 1)
header.attrs.create("Omega0", 0.0)
header.attrs.create("OmegaB", 0.0)
header.attrs.create("OmegaLambda", 0.0)
header.attrs.create("HubbleParam", 1.0)
header.attrs.create("Flag_Sfr", 0)
header.attrs.create("Flag_Cooling", 0)
header.attrs.create("Flag_StellarAge", 0)
header.attrs.create("Flag_Metals", 0)
header.attrs.create("Flag_Feedback", 0)
header.attrs.create("Flag_DoublePrecision", 1)

part0.create_dataset("ParticleIDs", data=np.arange(1, N + 1))
part0.create_dataset("Coordinates", data=Pos)
part0.create_dataset("Masses", data=Density)  # read as density (READ_MASS_AS_DENSITY_IN_INPUT)
part0.create_dataset("Velocities", data=Vel)
part0.create_dataset("InternalEnergy", data=Uthermal)
part0.create_dataset("PassiveScalars", data=Scalars)
IC.close()
print("scalar_advection_2d/create.py: %d cells written to %s/IC.hdf5" % (N, simulation_directory))
