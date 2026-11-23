""" Initial conditions of mergertree_box_3d (GADGET-4 moving-mesh port, milestone M10): those of cosmo_box_adiabatic_3d (the
code below is that of extra-examples/cosmo_box_adiabatic_3d/create.py), plus ics_dm.hdf5, the dark matter alone (positions,
velocities and masses of the original L8n32 file), for the dark-matter-only run, and other output times (end of file).

Original description of cosmo_box_adiabatic_3d:

AREPO's L8n32 dark-matter initial conditions of cosmo_box_star_formation_3d (7.5 Mpc/h box, 32^3 particles, z = 127,
Planck-2015 cosmology), copied here as ics_L8n32_dm, with gas added exactly as GENERATE_GAS_IN_ICS does in both codes
(AREPO: read_ic.c; GADGET-4: init.cc): every dark-matter particle of mass m is split into a gas cell of mass m Ob/Om,
displaced by -0.5 (Om-Ob)/Om d along each axis, and a dark-matter particle of mass m (1 - Ob/Om), displaced by
+0.5 Ob/Om d, with d = (m / rho_m)^(1/3) the mean interparticle distance; both keep the velocity. Gas IDs are the dark-matter
IDs plus 32768. The gas gets the specific internal energy of T = 244.8095 K for neutral primordial gas (as InitGasTemp in
both codes). Written as one double-precision HDF5 file, ics.hdf5, read by both codes without GENERATE_GAS_IN_ICS. Also writes
the output list (output_list.txt): a = exp(ln(1/128) + n ln(128)/512) for n = 366, 396, 439, 469, 512 (z = 2.99, 2.00,
1.00, 0.50, 0), points of GADGET-4's output grid for MaxSizeTimestep 0.01, which AREPO then hits as well.

usage: python3 create.py <directory>
"""
import sys
import os
import struct
import numpy as np
import h5py

d = sys.argv[1]
for src in (os.path.join(os.path.dirname(os.path.abspath(__file__)), "ics_L8n32_dm"), os.path.join(d, "ics_L8n32_dm"),
            os.path.expanduser("~/mm-reference/extra-examples/mergertree_box_3d/ics_L8n32_dm"),
            os.path.expanduser("~/github/arepo/examples/cosmo_box_star_formation_3d/L8n32/ics")):
    if os.path.exists(src):
        break


def read_block(f):
    n = struct.unpack("i", f.read(4))[0]
    data = f.read(n)
    assert struct.unpack("i", f.read(4))[0] == n
    return data


with open(src, "rb") as f:
    h = read_block(f)
    npart = np.array(struct.unpack("6i", h[0:24]))
    masstab = np.array(struct.unpack("6d", h[24:72]))
    time = struct.unpack("d", h[72:80])[0]
    box = struct.unpack("d", h[128:136])[0]
    omega0, omegal, hubblep = struct.unpack("3d", h[136:160])
    N = npart[1]
    pos = np.frombuffer(read_block(f), dtype=np.float32).reshape(N, 3).astype(np.float64)
    vel = np.frombuffer(read_block(f), dtype=np.float32).reshape(N, 3).astype(np.float64)
    idb = read_block(f)
    ids = np.frombuffer(idb, dtype=np.uint32 if len(idb) == 4 * N else np.uint64).astype(np.uint64)

OmegaBaryon = 0.0486
UnitLength, UnitMass, UnitVelocity = 3.085678e21, 1.989e43, 1e5
GRAVITY, HUBBLE, BOLTZMANN, PROTONMASS, X = 6.6738e-8, 3.2407789e-18, 1.38065e-16, 1.67262178e-24, 0.76
UnitTime = UnitLength / UnitVelocity
G = GRAVITY / UnitLength**3 * UnitMass * UnitTime**2
H0 = HUBBLE * UnitTime
rho = omega0 * 3 * H0**2 / (8 * np.pi * G)
m = masstab[1]
fac = OmegaBaryon / omega0
dsep = (m / rho) ** (1.0 / 3)
a_off = 0.5 * fac * dsep
b_off = 0.5 * (omega0 - OmegaBaryon) / omega0 * dsep

pos_dm = np.mod(pos + a_off, box)
pos_gas = np.mod(pos - b_off, box)
mu = 4.0 / (1 + 3 * X)
u = 1.0 / (5.0 / 3.0 - 1.0) * BOLTZMANN / PROTONMASS * 244.8095 / mu * UnitMass / (UnitMass * UnitVelocity**2)

with h5py.File(os.path.join(d, "ics.hdf5"), "w") as out:
    hd = out.create_group("Header")
    np_new = np.array([N, N, 0, 0, 0, 0], dtype=np.int32)
    hd.attrs["NumPart_ThisFile"] = np_new
    hd.attrs["NumPart_Total"] = np_new
    hd.attrs["NumPart_Total_HighWord"] = np.zeros(6, dtype=np.int32)
    hd.attrs["MassTable"] = np.zeros(6)
    hd.attrs["Time"] = time
    hd.attrs["Redshift"] = 1.0 / time - 1.0
    hd.attrs["BoxSize"] = box
    hd.attrs["NumFilesPerSnapshot"] = 1
    hd.attrs["Omega0"] = omega0
    hd.attrs["OmegaLambda"] = omegal
    hd.attrs["OmegaBaryon"] = OmegaBaryon
    hd.attrs["HubbleParam"] = hubblep
    hd.attrs["Flag_Sfr"] = 0
    hd.attrs["Flag_Cooling"] = 0
    hd.attrs["Flag_StellarAge"] = 0
    hd.attrs["Flag_Metals"] = 0
    hd.attrs["Flag_Feedback"] = 0
    hd.attrs["Flag_DoublePrecision"] = 1
    g0 = out.create_group("PartType0")
    g0["Coordinates"] = pos_gas
    g0["Velocities"] = vel
    g0["Masses"] = np.full(N, m * fac)
    g0["ParticleIDs"] = ids + np.uint64(N)
    g0["InternalEnergy"] = np.full(N, u)
    g1 = out.create_group("PartType1")
    g1["Coordinates"] = pos_dm
    g1["Velocities"] = vel
    g1["Masses"] = np.full(N, m * (1 - fac))
    g1["ParticleIDs"] = ids

with h5py.File(os.path.join(d, "ics_dm.hdf5"), "w") as out:
    hd = out.create_group("Header")
    np_new = np.array([0, N, 0, 0, 0, 0], dtype=np.int32)
    hd.attrs["NumPart_ThisFile"] = np_new
    hd.attrs["NumPart_Total"] = np_new
    hd.attrs["NumPart_Total_HighWord"] = np.zeros(6, dtype=np.int32)
    hd.attrs["MassTable"] = np.zeros(6)
    hd.attrs["Time"] = time
    hd.attrs["Redshift"] = 1.0 / time - 1.0
    hd.attrs["BoxSize"] = box
    hd.attrs["NumFilesPerSnapshot"] = 1
    hd.attrs["Omega0"] = omega0
    hd.attrs["OmegaLambda"] = omegal
    hd.attrs["HubbleParam"] = hubblep
    hd.attrs["Flag_DoublePrecision"] = 1
    g1 = out.create_group("PartType1")
    g1["Coordinates"] = np.mod(pos, box)
    g1["Velocities"] = vel
    g1["Masses"] = np.full(N, m)
    g1["ParticleIDs"] = ids

# 16 outputs from a = 0.1 to 0.5, at n / 512 of ln(128) from a = 1/128 (GADGET-4's output grid for MaxSizeTimestep 0.01)
with open(os.path.join(d, "output_list.txt"), "w") as f:
    for n in np.round(np.linspace(269, 439, 16)).astype(int):
        f.write("%.12g\n" % np.exp(np.log(1.0 / 128) + n * np.log(128.0) / 512))
print("mergertree_box_3d/create.py: %d dark-matter particles and %d cells, box %g, a=%g, d=%g, u=%g" % (N, N, box, time, dsep, u))
