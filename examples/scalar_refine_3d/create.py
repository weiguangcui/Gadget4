""" @package extra-examples/scalar_refine_3d/create.py
Initial conditions of scalar_refine_3d (GADGET-4 moving-mesh port, milestone M9): those of sedov_refine_3d (the code below
is that of extra-examples/sedov_3d/create.py), plus two passive scalars per unit mass (field PassiveScalars):
  scalar 0: 1 in the cells within 0.15 of the centre of the box (where the explosion starts), 0 elsewhere (a dye);
  scalar 1: 1 everywhere.

Not an example shipped with AREPO: it replaces noh_3d, which needs inflow boundaries (see README.md).
Layout and HDF5 fields follow AREPO's examples/noh_3d/create.py.
"""

""" load libraries """
import sys    # system specific calls
import numpy as np    # scientific computing package
import h5py    # hdf5 format

simulation_directory = str(sys.argv[1])
print("extra-examples/scalar_refine_3d/create.py: creating ICs in directory " + simulation_directory)

""" initial condition parameters """
FilePath = simulation_directory + '/IC.hdf5'

FloatType = np.float64  # double precision: np.float64, for single use np.float32
IntType = np.int32

Boxsize = FloatType(1.0)
CellsPerDimension = IntType(32)
if len(sys.argv) > 3:
    CellsPerDimension = IntType(sys.argv[3])
NumberOfCells = CellsPerDimension * CellsPerDimension * CellsPerDimension

## initial state
density_0 = 1.0
pressure_0 = 1.0e-6
energy_explosion = 1.0    ## thermal energy put into the 8 cells around the centre of the box
gamma = 5./3.  ## note: this has to be consistent with the parameter settings for Arepo!
utherm_0 = pressure_0 / ( gamma - 1.0 ) / density_0

""" set up grid: cartesian 3d grid """
## spacing
dx = Boxsize / FloatType(CellsPerDimension)
## position of first and last cell
pos_first, pos_last = 0.5 * dx, Boxsize - 0.5 * dx

## set up grid
Grid1d = np.linspace(pos_first, pos_last, CellsPerDimension, dtype=FloatType)
xx, yy, zz = np.meshgrid(Grid1d, Grid1d, Grid1d)
Pos = np.zeros([NumberOfCells, 3], dtype=FloatType)
Pos[:,0] = xx.reshape(NumberOfCells)
Pos[:,1] = yy.reshape(NumberOfCells)
Pos[:,2] = zz.reshape(NumberOfCells)
## calculate distance from center
xPosFromCenter = (Pos[:,0] - 0.5 * Boxsize)
yPosFromCenter = (Pos[:,1] - 0.5 * Boxsize)
zPosFromCenter = (Pos[:,2] - 0.5 * Boxsize)
Radius = np.sqrt( xPosFromCenter**2 + yPosFromCenter**2 + zPosFromCenter**2 )

""" set up hydrodynamical quantitites """
## mass insetad of density
Mass = np.full(NumberOfCells, density_0*dx*dx*dx, dtype=FloatType)
## velocity
Velocity = np.zeros([NumberOfCells,3], dtype=FloatType)
## specific internal energy: background, plus the explosion energy in the 8 cells that touch the centre of the box
Uthermal = np.full(NumberOfCells, utherm_0, dtype=FloatType)
central, = np.where(Radius < 0.9 * dx)   ## distance of these cells from the centre: sqrt(3)/2 dx = 0.866 dx
if len(central) != 8:
    print("ERROR: expected 8 central cells, found %d (the number of cells per dimension must be even)" % len(central))
    sys.exit(1)
Uthermal[central] += energy_explosion / np.sum(Mass[central])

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
if Pos.dtype == np.float64:
    header.attrs.create("Flag_DoublePrecision", 1)
else:
    header.attrs.create("Flag_DoublePrecision", 0)

## copy datasets
part0.create_dataset("ParticleIDs", data=np.arange(1, NumberOfCells+1) )
part0.create_dataset("Coordinates", data=Pos)
part0.create_dataset("Masses", data=Mass)
part0.create_dataset("Velocities", data=Velocity)
part0.create_dataset("InternalEnergy", data=Uthermal)

## passive scalars (new in scalar_refine_3d)
Scalars = np.zeros([NumberOfCells, 2], dtype=FloatType)
Scalars[Radius < 0.15, 0] = 1.0
Scalars[:, 1] = 1.0
part0.create_dataset("PassiveScalars", data=Scalars)

## close file
IC.close()
