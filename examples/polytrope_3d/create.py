""" @package extra-examples/polytrope_3d/create.py
Code that creates the initial conditions of a self-gravitating polytrope of index 1 in hydrostatic equilibrium, at the
centre of a periodic 3d box.

Not an example shipped with AREPO (see README.md). The star is that of AREPO's examples/polytrope_1d_spherical
(density rho_0 sin(r/a) / (r/a), pressure K rho^2 with K = 2 pi G a^2, gamma = 2), on a Cartesian grid.
"""

""" load libraries """
import sys    # system specific calls
import numpy as np    # scientific computing package
import h5py    # hdf5 format

simulation_directory = str(sys.argv[1])
print("extra-examples/polytrope_3d/create.py: creating ICs in directory " + simulation_directory)

""" initial condition parameters """
FilePath = simulation_directory + '/IC.hdf5'

FloatType = np.float64  # double precision: np.float64, for single use np.float32
IntType = np.int32

Boxsize = FloatType(1.0)
CellsPerDimension = IntType(48)
if len(sys.argv) > 3:
    CellsPerDimension = IntType(sys.argv[3])
NumberOfCells = CellsPerDimension * CellsPerDimension * CellsPerDimension

## the star
G = FloatType(1.0)
density_0 = FloatType(1.0)      ## central density
StarRadius = FloatType(0.2)     ## radius at which the density of the polytrope vanishes
Rscale = StarRadius / np.pi
gamma = FloatType(2.0)          ## note: this has to be consistent with GAMMA in Config.sh
K = Rscale**2 * FloatType(2.0) * np.pi * G
theta_min = FloatType(1.0e-4)   ## density floor, relative to the central density (a mesh code cannot hold a vacuum)

""" set up grid: cartesian 3d grid """
dx = Boxsize / FloatType(CellsPerDimension)
pos_first, pos_last = 0.5 * dx, Boxsize - 0.5 * dx
Grid1d = np.linspace(pos_first, pos_last, CellsPerDimension, dtype=FloatType)
xx, yy, zz = np.meshgrid(Grid1d, Grid1d, Grid1d)
Pos = np.zeros([NumberOfCells, 3], dtype=FloatType)
Pos[:,0] = xx.reshape(NumberOfCells)
Pos[:,1] = yy.reshape(NumberOfCells)
Pos[:,2] = zz.reshape(NumberOfCells)
Radius = np.sqrt( np.sum( (Pos - 0.5 * Boxsize)**2, axis=1 ) )

""" set up hydrodynamical quantitites """
theta = np.sinc(Radius / Rscale / np.pi)   ## np.sinc(x) = sin(pi x) / (pi x)
theta[Radius >= StarRadius] = 0.0
theta[theta < theta_min] = theta_min
Density = density_0 * theta
Velocity = np.zeros([NumberOfCells,3], dtype=FloatType)
Pressure = K * Density**gamma
Uthermal = Pressure / Density / (gamma - FloatType(1.0))

## density in mass field in input (READ_MASS_AS_DENSITY_IN_INPUT)
Mass = Density

""" write *.hdf5 file; minimum number of fields required by Arepo """
IC = h5py.File(simulation_directory+'/IC.hdf5', 'w')

## create hdf5 groups
header = IC.create_group("Header")
part0 = IC.create_group("PartType0")

## header entries
NumPart = np.array([NumberOfCells, 0, 0, 0, 0, 0], dtype=IntType)
header.attrs.create("NumPart_ThisFile", NumPart)
header.attrs.create("NumPart_Total", NumPart)
header.attrs.create("NumPart_Total_HighWord", np.zeros(6, dtype=IntType) )
header.attrs.create("MassTable", np.zeros(6, dtype=IntType) )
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

## copy datasets
part0.create_dataset("ParticleIDs", data=np.arange(1, NumberOfCells+1) )
part0.create_dataset("Coordinates", data=Pos)
part0.create_dataset("Masses", data=Mass)
part0.create_dataset("Velocities", data=Velocity)
part0.create_dataset("InternalEnergy", data=Uthermal)

## close file
IC.close()
