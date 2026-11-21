""" @package extra-examples/evrard_open_3d/create.py
Initial conditions of evrard_open_3d (GADGET-4 moving-mesh port, milestone M9): those of evrard_3d (the code below is that
of extra-examples/evrard_3d/create.py), moved by (-1, -1, -1) and wrapped, for a run with open gravity in the periodic box
of the cells (GRAVITY_NOT_PERIODIC).
"""

""" load libraries """
import sys    # system specific calls
import numpy as np    # scientific computing package
import h5py    # hdf5 format

simulation_directory = str(sys.argv[1])
print("extra-examples/evrard_open_3d/create.py: creating ICs in directory " + simulation_directory)

""" initial condition parameters """
FilePath = simulation_directory + '/IC.hdf5'

FloatType = np.float64  # double precision: np.float64, for single use np.float32
IntType = np.int32

Boxsize = FloatType(6.0)
Grid = 28                 ## grid from which the sphere is cut (about 11500 cells in the sphere)
if len(sys.argv) > 3:
    Grid = int(sys.argv[3])

## the sphere: M = R = G = 1, rho = M / (2 pi R^2 r), u = 0.05
Mtot = 1.0
utherm_sphere = 0.05
## the background
density_bg = 1.0e-5
utherm_bg = 0.05
spacing_shell = 0.125     ## background cells on a grid of this spacing for 1.05 < r < 1.6
spacing_far = 0.5         ## and on a grid of this spacing further out
r_inner, r_mid = 1.05, 1.6

""" the sphere: points of a Cartesian grid inside the unit sphere, moved from radius r to r^(3/2) """
xx = (np.arange(Grid) - (Grid / 2 - 0.5)) / (Grid / 2.0)
x, y, z = np.meshgrid(xx, xx, xx, indexing='ij')
x, y, z = x.flatten(), y.flatten(), z.flatten()
r = np.sqrt(x**2 + y**2 + z**2)
inside = r < 1.0
x, y, z, r = x[inside], y[inside], z[inside], r[inside]
stretch = np.sqrt(r)
PosSphere = np.stack([x * stretch, y * stretch, z * stretch], axis=1)
NumberSphere = PosSphere.shape[0]
MassSphere = np.full(NumberSphere, Mtot / NumberSphere, dtype=FloatType)

""" the background: two nested Cartesian grids, centred on the sphere """
def shell_grid(spacing, rmin, rmax_box):
    n = int(round(rmax_box / spacing))
    g = (np.arange(n) + 0.5) * spacing - 0.5 * rmax_box
    gx, gy, gz = np.meshgrid(g, g, g, indexing='ij')
    p = np.stack([gx.flatten(), gy.flatten(), gz.flatten()], axis=1)
    return p, np.sqrt(np.sum(p**2, axis=1))

p1, r1 = shell_grid(spacing_shell, r_inner, Boxsize)
sel1 = (r1 > r_inner) & (r1 <= r_mid)
p2, r2 = shell_grid(spacing_far, r_mid, Boxsize)
sel2 = r2 > r_mid
PosBg = np.concatenate([p1[sel1], p2[sel2]])
MassBg = np.concatenate([np.full(sel1.sum(), density_bg * spacing_shell**3), np.full(sel2.sum(), density_bg * spacing_far**3)])

Pos = np.concatenate([PosSphere, PosBg]).astype(FloatType) + 0.5 * Boxsize

## evrard_open_3d: the whole set-up is moved by (-1, -1, -1) and wrapped into the box, so that the sphere (centre at
## (2, 2, 2)) is off the centre of the box and many pairs of cells are farther apart than half the box: open and periodic
## gravity then differ clearly (both background grids stay intact: 1.0 is a multiple of both spacings)
Pos = np.mod(Pos - 1.0, Boxsize)
Mass = np.concatenate([MassSphere, MassBg]).astype(FloatType)
NumberOfCells = Pos.shape[0]
Velocity = np.zeros([NumberOfCells, 3], dtype=FloatType)
Uthermal = np.concatenate([np.full(NumberSphere, utherm_sphere), np.full(NumberOfCells - NumberSphere, utherm_bg)]).astype(FloatType)

print("extra-examples/evrard_open_3d/create.py: %d cells in the sphere, %d background cells" % (NumberSphere, NumberOfCells - NumberSphere))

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
