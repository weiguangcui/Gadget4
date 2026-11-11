""" create.py of shocktube_double_1d

Periodic double shock tube: the Sod states of AREPO's examples/shocktube_1d, twice in a periodic box. Derived from
AREPO's examples/shocktube_1d/create.py (Rainer Weinberger, 19.02.2019); the changes are the box (40 instead of 20),
the number of cells (256 instead of 128, i.e. the same cell size) and the layout of the states:

    x in [ 0, 10): right state of shocktube_1d (rho=0.125, P=0.1)
    x in [10, 30): left state of shocktube_1d  (rho=1,     P=1)
    x in [30, 40): right state of shocktube_1d

At x=30 there is the Riemann problem of shocktube_1d, at x=10 its mirror image. Until the shocks meet at x=0=40
(t = 10 / 1.752 = 5.71) and the heads of the rarefactions meet at x=20 (t = 10 / 1.183 = 8.45), each half of the box
holds the exact solution of shocktube_1d. The run ends at t=5, as shocktube_1d.
"""

import sys
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("shocktube_double_1d/create.py: creating ICs in directory " + simulation_directory)

FloatType = np.float64
IntType = np.int32

Boxsize = FloatType(40.0)
NumberOfCells = IntType(256)

FilePath = simulation_directory + '/IC.hdf5'

## Riemann problem of shocktube_1d
density_0 = FloatType(1.0)
density_1 = FloatType(0.125)
velocity_0 = FloatType(0.0)
velocity_1 = FloatType(0.0)
pressure_0 = FloatType(1.0)
pressure_1 = FloatType(0.1)

gamma = FloatType(1.4)  ## note: this has to be consistent with GAMMA in Config.sh
gamma_minus1 = gamma - FloatType(1.0)
uthermal_0 = pressure_0 / gamma_minus1 / density_0
uthermal_1 = pressure_1 / gamma_minus1 / density_1

## uniform 1d grid
dx = Boxsize / FloatType(NumberOfCells)
pos_first, pos_last = FloatType(0.5) * dx, Boxsize - FloatType(0.5) * dx
Pos = np.zeros([NumberOfCells, 3], dtype=FloatType)
Pos[:, 0] = np.linspace(pos_first, pos_last, NumberOfCells, dtype=FloatType)
Volume = np.full(NumberOfCells, dx, dtype=FloatType)

## states
Density = np.full(Pos.shape[0], density_1, dtype=FloatType)
Velocity = np.zeros(Pos.shape, dtype=FloatType)
Velocity[:, 0] = velocity_1
Uthermal = np.full(Pos.shape[0], uthermal_1, dtype=FloatType)

i_high, = np.where((Pos[:, 0] > FloatType(10.0)) & (Pos[:, 0] < FloatType(30.0)))
Density[i_high] = density_0
Velocity[i_high, 0] = velocity_0
Uthermal[i_high] = uthermal_0

Mass = Density * Volume

## write *.hdf5 file; minimum number of fields required by Arepo
IC = h5py.File(FilePath, 'w')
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

IC.close()

sys.exit(0)
