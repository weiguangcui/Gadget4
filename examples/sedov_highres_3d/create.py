""" create.py of sedov_highres_3d (GADGET-4 moving-mesh port, milestone M11)

Initial conditions of a point explosion in a periodic box with two resolutions, for REFINEMENT_HIGH_RES_GAS: the left half
of the box (x < 0.5) holds 16 x 32 x 32 cells of mass m = 1/32^3 on a lattice of spacing 1/32 ("high resolution"), the right
half 8 x 32 x 32 cells of mass 2 m on a lattice of spacing 1/16 in x and 1/32 in y and z ("low resolution"); the density is 1
everywhere. With ReferenceGasPartMass = m, only the light cells (below 1.2 m) may be refined and derefined. The explosion
(energy 1 in the 8 cells around (0.25, 0.5, 0.5)) is in the middle of the light half; its shock enters the heavy half at
about t = 0.02. Pressure 1e-6 elsewhere, gamma 5/3, as in sedov_3d. IDs 1 ... 16384: light cells, 16385 ... 24576: heavy
cells. AllowRefinement is written as 0 for all cells (both codes then set it to 1 for the light cells).

usage: python3 create.py <directory>
"""
import sys
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("extra-examples/sedov_highres_3d/create.py: creating ICs in directory " + simulation_directory)

FloatType = np.float64
IntType = np.int32

Boxsize = 1.0
N = 32
density_0 = 1.0
pressure_0 = 1.0e-6
energy_explosion = 1.0
gamma = 5. / 3.
utherm_0 = pressure_0 / (gamma - 1.0) / density_0

dy = Boxsize / N
yz = (np.arange(N) + 0.5) * dy

# light half: x spacing 1/32, 16 columns
xl = (np.arange(N // 2) + 0.5) * dy
X, Y, Z = np.meshgrid(xl, yz, yz, indexing="ij")
pos_l = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
mass_l = np.full(len(pos_l), density_0 * dy**3)

# heavy half: x spacing 1/16, 8 columns
dxh = 2 * dy
xh = 0.5 * Boxsize + (np.arange(N // 4) + 0.5) * dxh
X, Y, Z = np.meshgrid(xh, yz, yz, indexing="ij")
pos_h = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
mass_h = np.full(len(pos_h), density_0 * dxh * dy * dy)

Pos = np.concatenate([pos_l, pos_h]).astype(FloatType)
Mass = np.concatenate([mass_l, mass_h]).astype(FloatType)
NumberOfCells = len(Pos)
Velocity = np.zeros([NumberOfCells, 3], dtype=FloatType)
Uthermal = np.full(NumberOfCells, utherm_0, dtype=FloatType)

r = np.sqrt((Pos[:, 0] - 0.25)**2 + (Pos[:, 1] - 0.5)**2 + (Pos[:, 2] - 0.5)**2)
central, = np.where(r < 0.9 * dy)
if len(central) != 8:
    print("ERROR: expected 8 central cells, found %d" % len(central))
    sys.exit(1)
Uthermal[central] += energy_explosion / np.sum(Mass[central])

IC = h5py.File(simulation_directory + '/IC.hdf5', 'w')
header = IC.create_group("Header")
part0 = IC.create_group("PartType0")
NumPart = np.array([NumberOfCells, 0, 0, 0, 0, 0], dtype=IntType)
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
part0.create_dataset("ParticleIDs", data=np.arange(1, NumberOfCells + 1))
part0.create_dataset("Coordinates", data=Pos)
part0.create_dataset("Masses", data=Mass)
part0.create_dataset("Velocities", data=Velocity)
part0.create_dataset("InternalEnergy", data=Uthermal)
part0.create_dataset("AllowRefinement", data=np.zeros(NumberOfCells, dtype=IntType))
IC.close()
print("%d cells (%d light, %d heavy)" % (NumberOfCells, len(pos_l), len(pos_h)))
