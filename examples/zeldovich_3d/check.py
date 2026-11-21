""" check.py of zeldovich_3d

Checks the Zel'dovich pancake (see create.py and README.md). In every snapshot the total mass is conserved to a
relative 1e-12. In the snapshots before the caustic (a < 0.9 a_c), the comoving density and the x-velocity of the cells
are compared with the analytic solution at their positions (centres of mass): the L1 errors
    sum |rho - rho_exact| / sum rho_exact,     sum |v_x - v_x,exact| / sum |v_x,exact|
must be below 0.05 each (set before the first run), except the density error closer to the caustic (a > 0.6 a_c, here
a = 0.398): there it must agree with the error of AREPO's run of the same test to 0.01 (decided by the user on
2026-11-21; both codes have 0.12 there, because they heat the cold gas in the core of the pancake, a known property of
Godunov schemes that public AREPO does not treat; documentation/moving_mesh_design.md, section 17, item 16). The error
of the internal energy is reported, not checked. The last snapshot (after the caustic) is only reported.

usage: python3 check.py <simulation directory> [True|False (plots)]
"""

import sys
import os
import glob
import numpy as np
import h5py

simulation_directory = str(sys.argv[1])
print("zeldovich_3d: checking simulation output in directory " + simulation_directory)

UnitLength_in_cm = 3.085678e24
UnitMass_in_g = 1.989e43
UnitVelocity_in_cm_per_s = 1e5
GRAVITY = 6.6738e-8
HUBBLE = 3.2407789e-18
UnitTime_in_s = UnitLength_in_cm / UnitVelocity_in_cm_per_s
G = GRAVITY / UnitLength_in_cm**3 * UnitMass_in_g * UnitTime_in_s**2
H0 = HUBBLE * UnitTime_in_s

Boxsize = 64.0
a_i = 1.0 / 51.0
a_c = 0.5
gamma = 5. / 3.
k = 2 * np.pi / Boxsize
rho_mean = 3 * H0**2 / (8 * np.pi * G)

MassTolerance = 1e-12
L1Tolerance = 0.05
L1DensityDifferenceTolerance = 0.01   ## difference to AREPO's density error close to the caustic (codes: 0.001)
b_comparison = 0.6                    ## from this fraction of the caustic amplitude on, the density error is compared

snapshots = sorted(glob.glob(os.path.join(simulation_directory, "output", "snap_*.hdf5")))
if len(snapshots) < 2:
    print("ERROR: less than two snapshots found")
    sys.exit(1)


def arepo_reference_run(simulation_directory, test):
    """AREPO's run of the same test and variant, for the comparison criterion (decision of the user of 2026-11-21,
    documentation/moving_mesh_design.md, section 17, decision 19): the directory in the environment variable
    AREPO_REFERENCE_RUN, else ~/mm-reference/arepo-351aa81/arepo/run/examples/<test> for a run directory named <test>,
    and ~/mm-reference/arepo-351aa81/arepo/run/variants/<name> for a run directory with another name (a variant such as
    <test>_static). Returns None if the checked run is that AREPO run itself."""
    ref = os.environ.get("AREPO_REFERENCE_RUN")
    if ref is None:
        name = os.path.basename(os.path.normpath(os.path.abspath(simulation_directory)))
        root = os.path.expanduser("~/mm-reference/arepo-351aa81/arepo/run")
        ref = os.path.join(root, "examples", test) if name == test else os.path.join(root, "variants", name)
    if os.path.realpath(ref) == os.path.realpath(simulation_directory):
        return None
    return ref


def lagrangian(x, b):
    """solves x = q - b sin(k q) / k for q (b < 1: unique), with Newton's method"""
    q = x.copy()
    for it in range(100):
        f = q - b * np.sin(k * q) / k - x
        q -= f / (1 - b * np.cos(k * q))
        if np.max(np.abs(f)) < 1e-13 * Boxsize:
            break
    return q


def density_l1(snapname, rho_mean_, u0_):
    """scale factor and L1 error of the density of a snapshot before the caustic"""
    with h5py.File(snapname, "r") as snap:
        a_ = float(snap["Header"].attrs["Time"])
        g = snap["PartType0"]
        pos = np.array(g["CenterOfMass"], dtype=np.float64)
        dens = np.array(g["Density"], dtype=np.float64)
    q_ = lagrangian(np.mod(pos[:, 0], Boxsize), a_ / a_c)
    rho_ex = rho_mean_ / (1 - a_ / a_c * np.cos(k * q_))
    return a_, np.sum(np.abs(dens - rho_ex)) / np.sum(rho_ex)


reference = arepo_reference_run(simulation_directory, "zeldovich_3d")
status = 0
mass0 = None
for snapname in snapshots:
    with h5py.File(snapname, "r") as snap:
        a = float(snap["Header"].attrs["Time"])
        g = snap["PartType0"]
        Pos = np.array(g["CenterOfMass"], dtype=np.float64)
        Mass = np.array(g["Masses"], dtype=np.float64)
        Vel = np.array(g["Velocities"], dtype=np.float64)
        Density = np.array(g["Density"], dtype=np.float64)
        Utherm = np.array(g["InternalEnergy"], dtype=np.float64)
    if mass0 is None:
        mass0 = Mass.sum()
        u0 = (Mass * Utherm).sum() / Mass.sum()   ## mean u at the mean density at a_i
    dmass = abs(Mass.sum() - mass0) / mass0
    line = "zeldovich_3d: %s  a=%.6g  cells=%d  relative change of mass %g" % (os.path.basename(snapname), a, len(Mass), dmass)
    if dmass > MassTolerance:
        line += "  ERROR: mass not conserved"
        status = 1
    print(line)
    b = a / a_c
    if b < 0.9 and a > a_i * 1.0001:
        x = np.mod(Pos[:, 0], Boxsize)
        q = lagrangian(x, b)
        rho_exact = rho_mean / (1 - b * np.cos(k * q))
        v_exact = -H0 * np.sin(k * q) / (k * a_c)
        u_exact = u0 * (a_i / a)**2 * (rho_exact / rho_mean)**(gamma - 1)
        l1_rho = np.sum(np.abs(Density - rho_exact)) / np.sum(rho_exact)
        l1_v = np.sum(np.abs(Vel[:, 0] - v_exact)) / np.sum(np.abs(v_exact))
        l1_u = np.sum(np.abs(Utherm - u_exact)) / np.sum(u_exact)
        vperp = np.max(np.abs(Vel[:, 1:])) / np.max(np.abs(v_exact))
        print("\t L1 error: density %.4g, x-velocity %.4g (tolerance %g); internal energy %.4g (not checked); largest |v_y|, |v_z| / max |v_x| %.3g" %
              (l1_rho, l1_v, L1Tolerance, l1_u, vperp))
        if l1_v > L1Tolerance or (b < b_comparison and l1_rho > L1Tolerance):
            print("\t ERROR: L1 error too large")
            status = 1
        if b >= b_comparison:
            if reference is None:
                print("\t this is AREPO's reference run: no comparison of the density error")
            else:
                refsnap = os.path.join(reference, "output", os.path.basename(snapname))
                if not os.path.exists(refsnap):
                    print("\t ERROR: %s not found in AREPO's run %s (set AREPO_REFERENCE_RUN)" % (os.path.basename(snapname), reference))
                    status = 1
                else:
                    a_ref, l1_ref = density_l1(refsnap, rho_mean, u0)
                    print("\t AREPO (%s, a=%.6g): density L1 error %.4g; difference %.3g (tolerance %g)" %
                          (reference, a_ref, l1_ref, abs(l1_rho - l1_ref), L1DensityDifferenceTolerance))
                    if abs(a_ref - a) > 1e-6 * a:
                        print("\t ERROR: AREPO's snapshot is at another time")
                        status = 1
                    elif abs(l1_rho - l1_ref) > L1DensityDifferenceTolerance:
                        print("\t ERROR: density error differs from AREPO's")
                        status = 1
    else:
        print("\t density: max %.4g, min %.4g (in units of the mean)" % (Density.max() / rho_mean, Density.min() / rho_mean))

if status == 0:
    print("normal exit")
sys.exit(status)
