""" cosmo_zoom_adiabatic_3d/check.py
Checks a cosmological zoom simulation with adiabatic gas (AREPO's cosmo_zoom_gravity_only_3d with gas
cells added) and writes the quantities that a second code has to reproduce.

Usage: check.py <run directory> [True|False]      (second argument: make plots, default True)

Written to <run directory>:
  summary_z0.txt    main-halo properties and global numbers at z = 0
  profiles_z0.txt   radial profiles of the main halo at z = 0
  plots/*.pdf       profiles and maps (optional)

Pass/fail consists of exact invariants (all outputs present, gas mass conserved, finite values) and
of sanity ranges, which are deliberately wide. They are not a precision test; the precision test is
the comparison of summary_z0.txt and profiles_z0.txt between two codes.
"""
import os
import sys

import h5py
import numpy as np

simulation_directory = str(sys.argv[1])
makeplots = not (len(sys.argv) > 2 and sys.argv[2] != "True")
print("cosmo_zoom_adiabatic_3d: checking simulation output in directory " + simulation_directory)

# ---- constants and units (code units: kpc/h, 1e10 Msun/h, km/s)
HubbleParam = 0.6774
Omega0 = 0.3089
OmegaBaryon = 0.0486
GAMMA = 5.0 / 3.0
HYDROGEN_MASSFRAC = 0.76
MU = 4.0 / (8.0 - 5.0 * (1.0 - HYDROGEN_MASSFRAC))  # fully ionised primordial gas
PROTONMASS = 1.67262178e-24  # g
BOLTZMANN = 1.38065e-16  # erg/K
KEV = 1.602176634e-9  # erg
MSUN = 1.989e33  # g
KPC = 3.085678e21  # cm
NSNAP = 7  # z = 50, 4, 3, 2, 1, 0.5, 0

# ---- sanity ranges
# The halo was selected for the ICs with 0.5e14 < M200c/Msun < 2e14 (create.py of cosmo_zoom_gravity_only_3d).
M200_RANGE = (0.5e14, 2.0e14)  # Msun
# Non-radiative clusters keep most of their baryons inside R200.
FGAS_RANGE = (0.7, 1.05)  # gas fraction inside R200c in units of OmegaBaryon/Omega0
GAS_MASS_TOLERANCE = 1e-10  # relative change of the total gas mass (no sources or sinks)

directory = os.path.join(simulation_directory, "output")
status = 0


def fail(message):
    global status
    status = 1
    print("ERROR: " + message)


def read_snapshot(num):
    """ returns a dictionary of arrays in code units, with dark-matter masses expanded from the header """
    fname = os.path.join(directory, "snap_%03d.hdf5" % num)
    try:
        f = h5py.File(fname, "r")
    except OSError:
        print("could not open " + fname)
        sys.exit(1)
    snap = {"Time": float(f["Header"].attrs["Time"]), "BoxSize": float(f["Header"].attrs["BoxSize"])}
    masstable = f["Header"].attrs["MassTable"]
    for ptype in (0, 1, 2):
        grp = "PartType%d" % ptype
        if grp not in f:
            continue
        snap["pos%d" % ptype] = np.array(f[grp]["Coordinates"], dtype=np.float64)
        if "Masses" in f[grp]:
            snap["mass%d" % ptype] = np.array(f[grp]["Masses"], dtype=np.float64)
        else:
            snap["mass%d" % ptype] = np.full(snap["pos%d" % ptype].shape[0], masstable[ptype], dtype=np.float64)
    snap["u"] = np.array(f["PartType0"]["InternalEnergy"], dtype=np.float64)
    snap["rho"] = np.array(f["PartType0"]["Density"], dtype=np.float64)
    f.close()
    return snap


def distance(pos, center, boxsize):
    d = pos - center
    d -= boxsize * np.round(d / boxsize)  # nearest periodic image
    return np.sqrt((d * d).sum(axis=1))


# ---- 1. all outputs exist; gas mass is conserved; values are finite
gas_mass = np.zeros(NSNAP)
num_cells = np.zeros(NSNAP, dtype=np.int64)
times = np.zeros(NSNAP)
for i in range(NSNAP):
    snap = read_snapshot(i)
    gas_mass[i] = snap["mass0"].sum()
    num_cells[i] = snap["mass0"].shape[0]
    times[i] = snap["Time"]
    for key in ("pos0", "mass0", "u", "rho"):
        if not np.all(np.isfinite(snap[key])):
            fail("non-finite values in %s of snapshot %d" % (key, i))
    if snap["mass0"].min() <= 0 or snap["rho"].min() <= 0 or snap["u"].min() < 0:
        fail("non-positive mass, density or negative internal energy in snapshot %d" % i)
    print("snap_%03d: a = %.4f, %d gas cells, total gas mass %.10e" % (i, times[i], num_cells[i], gas_mass[i]))

gas_mass_drift = np.abs(gas_mass / gas_mass[0] - 1.0).max()
print("largest relative change of the total gas mass: %.3e (tolerance %.1e)" % (gas_mass_drift, GAS_MASS_TOLERANCE))
if gas_mass_drift > GAS_MASS_TOLERANCE:
    fail("gas mass is not conserved")

# ---- 2. main halo at z = 0 from the group catalogue
fname = os.path.join(directory, "fof_subhalo_tab_%03d.hdf5" % (NSNAP - 1))
try:
    cat = h5py.File(fname, "r")
except OSError:
    print("could not open " + fname)
    sys.exit(1)
i_halo = int(np.argmax(np.array(cat["Group"]["Group_M_Crit200"])))
center = np.array(cat["Group"]["GroupPos"][i_halo], dtype=np.float64)
M200 = float(cat["Group"]["Group_M_Crit200"][i_halo])  # 1e10 Msun/h
R200 = float(cat["Group"]["Group_R_Crit200"][i_halo])  # kpc/h
cat.close()

boxsize = snap["BoxSize"]
r_gas = distance(snap["pos0"], center, boxsize)
r_dm = distance(snap["pos1"], center, boxsize)
r_low = distance(snap["pos2"], center, boxsize)

M200_msun = M200 * 1e10 / HubbleParam
R200_mpc = R200 / HubbleParam / 1000.0
print("main halo: M200c = %.4e Msun, R200c = %.4f Mpc, centre = (%.1f, %.1f, %.1f) kpc/h" % (M200_msun, R200_mpc, center[0], center[1], center[2]))
if not M200_RANGE[0] < M200_msun < M200_RANGE[1]:
    fail("M200c outside the sanity range %.1e to %.1e Msun" % M200_RANGE)

min_lowres = r_low.min()
print("closest low-resolution dark-matter particle: %.3f R200c" % (min_lowres / R200))
if min_lowres < R200:
    fail("low-resolution dark matter inside R200c")

m_gas_200 = snap["mass0"][r_gas < R200].sum()
m_dm_200 = snap["mass1"][r_dm < R200].sum()
fgas = m_gas_200 / (m_gas_200 + m_dm_200) / (OmegaBaryon / Omega0)
n_cells_200 = int((r_gas < R200).sum())
print("gas fraction inside R200c: %.4f of the cosmic baryon fraction (%d cells, %d dark-matter particles)" % (fgas, n_cells_200, int((r_dm < R200).sum())))
if not FGAS_RANGE[0] < fgas < FGAS_RANGE[1]:
    fail("gas fraction outside the sanity range %.2f to %.2f" % FGAS_RANGE)

# ---- 3. radial profiles at z = 0 (a = 1: comoving = physical)
temperature = (GAMMA - 1.0) * snap["u"] * 1e10 * MU * PROTONMASS / BOLTZMANN  # K, u in (km/s)^2
edges = np.logspace(np.log10(0.02), np.log10(3.0), 26) * R200
r_mid = np.sqrt(edges[1:] * edges[:-1])
volume = 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
m_gas_shell = np.histogram(r_gas, bins=edges, weights=snap["mass0"])[0]
m_dm_shell = np.histogram(r_dm, bins=edges, weights=snap["mass1"])[0] + np.histogram(r_low, bins=edges, weights=snap["mass2"])[0]
n_gas_shell = np.histogram(r_gas, bins=edges)[0]
mT_shell = np.histogram(r_gas, bins=edges, weights=snap["mass0"] * temperature)[0]
with np.errstate(invalid="ignore", divide="ignore"):
    T_shell = mT_shell / m_gas_shell  # mass-weighted temperature
rho_gas = m_gas_shell / volume  # 1e10 Msun/h / (kpc/h)^3
rho_dm = m_dm_shell / volume
to_cgs = 1e10 * MSUN / HubbleParam / (KPC / HubbleParam) ** 3
n_e = rho_gas * to_cgs * (1.0 + HYDROGEN_MASSFRAC) / (2.0 * PROTONMASS)  # cm^-3, fully ionised
with np.errstate(invalid="ignore", divide="ignore"):
    entropy = BOLTZMANN * T_shell / KEV / n_e ** (2.0 / 3.0)  # keV cm^2
m_gas_cum = np.array([snap["mass0"][r_gas < r].sum() for r in edges[1:]])
m_dm_cum = np.array([snap["mass1"][r_dm < r].sum() + snap["mass2"][r_low < r].sum() for r in edges[1:]])
fgas_cum = m_gas_cum / (m_gas_cum + m_dm_cum) / (OmegaBaryon / Omega0)

header = (
    "radial profiles of the main halo at z = 0; R200c = %.6e kpc/h, M200c = %.6e 1e10 Msun/h\n" % (R200, M200)
    + "r/R200c  rho_dm[Msun/kpc^3]  rho_gas[Msun/kpc^3]  T_massweighted[K]  entropy[keV cm^2]  "
    + "f_gas(<r_outer)/(Omega_b/Omega_m)  cells_in_shell"
)
to_msun_kpc3 = 1e10 / HubbleParam / (1.0 / HubbleParam) ** 3
table = np.array([r_mid / R200, rho_dm * to_msun_kpc3, rho_gas * to_msun_kpc3, T_shell, entropy, fgas_cum, n_gas_shell]).T
np.savetxt(os.path.join(simulation_directory, "profiles_z0.txt"), table, header=header, fmt="%.6e")

with open(os.path.join(simulation_directory, "summary_z0.txt"), "w") as f:
    f.write("M200c_Msun                 %.6e\n" % M200_msun)
    f.write("R200c_Mpc                  %.6e\n" % R200_mpc)
    f.write("centre_kpc_per_h           %.4f %.4f %.4f\n" % tuple(center))
    f.write("fgas_R200c_over_cosmic     %.6e\n" % fgas)
    f.write("cells_inside_R200c         %d\n" % n_cells_200)
    f.write("closest_lowres_dm_in_R200c %.6e\n" % (min_lowres / R200))
    f.write("gas_cells_total            %s\n" % " ".join("%d" % n for n in num_cells))
    f.write("gas_mass_max_rel_change    %.3e\n" % gas_mass_drift)
    f.write("T_massweighted_R200c_K     %.6e\n" % ((snap["mass0"] * temperature)[r_gas < R200].sum() / m_gas_200))

# ---- 4. plots
if makeplots:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(os.path.join(simulation_directory, "plots"), exist_ok=True)
    good = n_gas_shell > 0
    x = r_mid / R200

    fig, axes = plt.subplots(2, 2, figsize=(7.5, 6.5), sharex=True)
    axes[0, 0].loglog(x, rho_dm * to_msun_kpc3, "k-", label="dark matter")
    axes[0, 0].loglog(x[good], (rho_gas * to_msun_kpc3)[good], "r-", label="gas")
    axes[0, 0].set_ylabel(r"density [M$_\odot$ kpc$^{-3}$]")
    axes[0, 0].legend(frameon=False)
    axes[0, 1].loglog(x[good], T_shell[good], "r-")
    axes[0, 1].set_ylabel("mass-weighted temperature [K]")
    axes[1, 0].loglog(x[good], entropy[good], "r-")
    axes[1, 0].set_ylabel(r"entropy $k_{\rm B}T\,n_e^{-2/3}$ [keV cm$^2$]")
    axes[1, 1].semilogx(x, fgas_cum, "r-")
    axes[1, 1].axhline(1.0, color="k", lw=0.5, ls=":")
    axes[1, 1].set_ylabel(r"$f_{\rm gas}(<r)\,/\,(\Omega_{\rm b}/\Omega_{\rm m})$")
    for ax in axes[1]:
        ax.set_xlabel(r"$r/R_{200c}$")
    for ax in axes.flat:
        ax.axvline(1.0, color="k", lw=0.5, ls=":")
    fig.suptitle(r"main halo at $z=0$: $M_{200c}=%.3g\,{\rm M}_\odot$, $R_{200c}=%.3g$ Mpc" % (M200_msun, R200_mpc))
    fig.tight_layout()
    fig.savefig(os.path.join(simulation_directory, "plots", "profiles_z0.pdf"))
    plt.close(fig)

    # maps: gas cells in a slab of thickness R200c through the halo centre, 6 R200c on a side
    half = 3.0 * R200
    d = snap["pos0"] - center
    d -= boxsize * np.round(d / boxsize)
    sel = (np.abs(d[:, 0]) < half) & (np.abs(d[:, 1]) < half) & (np.abs(d[:, 2]) < 0.5 * R200)
    nbins = 200
    rng = [[-half / R200, half / R200]] * 2
    mass_map = np.histogram2d(d[sel, 0] / R200, d[sel, 1] / R200, bins=nbins, range=rng, weights=snap["mass0"][sel])[0]
    mT_map = np.histogram2d(d[sel, 0] / R200, d[sel, 1] / R200, bins=nbins, range=rng, weights=(snap["mass0"] * temperature)[sel])[0]
    pixel_area = (2.0 * half / nbins / HubbleParam) ** 2  # kpc^2
    with np.errstate(invalid="ignore", divide="ignore"):
        sigma = np.log10(mass_map * 1e10 / HubbleParam / pixel_area)
        tmap = np.log10(mT_map / mass_map)
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.3))
    extent = [-3, 3, -3, 3]
    im = axes[0].imshow(sigma.T, origin="lower", extent=extent, cmap="magma")
    fig.colorbar(im, ax=axes[0], label=r"$\log_{10}$ gas surface density [M$_\odot$ kpc$^{-2}$]")
    im = axes[1].imshow(tmap.T, origin="lower", extent=extent, cmap="inferno")
    fig.colorbar(im, ax=axes[1], label=r"$\log_{10}$ mass-weighted temperature [K]")
    for ax in axes:
        ax.add_artist(plt.Circle((0, 0), 1.0, ls="--", color="w", fill=False))
        ax.set_xlabel(r"$x/R_{200c}$")
        ax.set_ylabel(r"$y/R_{200c}$")
    fig.tight_layout()
    fig.savefig(os.path.join(simulation_directory, "plots", "maps_z0.pdf"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.5, 3.5))
    ax.plot(1.0 / times - 1.0, num_cells, "o-")
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlabel("redshift")
    ax.set_ylabel("number of gas cells")
    fig.tight_layout()
    fig.savefig(os.path.join(simulation_directory, "plots", "cell_number.pdf"))
    plt.close(fig)

if status == 0:
    print("normal exit")
sys.exit(status)
