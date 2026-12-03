""" compare_fields.py of cosmo_box_adiabatic_3d (GADGET-4 moving-mesh port, milestone M12; user request of 2026-12-03)

Consistency of the matter distribution of a run with AREPO's run of the same box, beyond the group catalogues of check.py:
projected density images, one-point density distributions of dark matter and gas, the gas thermal energy distribution,
halo and subhalo mass functions, and power spectra of dark matter, gas and all matter, at every output (z = 3, 2, 1, 0.5, 0).

Each statistic is compared with AREPO's 8-rank reference run (A8) and, for scale, AREPO's 6-rank run of the same box (A6), whose
difference to A8 is the scatter of AREPO itself (decision 27 of documentation/moving_mesh_design.md). Criteria, fixed before the
first run with RCUT=4.5 (2026-12-03): for every output and statistic, the metric d(run, A8) is at most max(2 d(A6, A8), floor):

  P_dm, P_gas, P_all  rms over the k-bins (bins of width k_fundamental centred up to the Nyquist frequency of the 32^3 particle
                      grid) of P_run/P_A8 - 1; floor 0.03 (cloud-in-cell on 128^3 cells, window deconvolved, Poisson shot noise
                      V sum m^2 / (sum m)^2 subtracted, an upper bound of the discreteness noise of the cells and the dark matter)
  pdf_dm              L1 distance of the volume-weighted distributions of log10(rho/mean) of the dark matter (cloud-in-cell on
                      64^3 cells, bins of 0.1 dex from -2 to 4; values outside the range, among them the empty cells, are counted
                      in the end bins); floor 0.03
  pdf_gas_vol, pdf_gas_mass   the same for the density of the cells, weighted with their volume / mass; floor 0.03
  pdf_u               L1 distance of the mass-weighted distributions of log10(InternalEnergy) of the cells; floor 0.03
  img_dm, img_gas     mean |log10(Sigma_run/Sigma_A8)| over the pixels of the surface density projected along z (cloud-in-cell on
                      128^2 pixels, Gaussian smoothing of 1.5 pixels); floor 0.05
  hmf_fof, hmf_m200, smf   largest deviation (over all M) of the cumulative numbers N(>M) of FoF groups (GroupMass), of groups by
                      M_Crit200 and of subhaloes (SubhaloMass), in units of sqrt(max(N_A8(>M), 1)); floor 2.0

Corrections after the review of 2026-12-03, before the run with RCUT=4.5 was evaluated (the statistics now match the definitions
above; the limits are unchanged): the mass functions are compared at the masses of both catalogues (before only at those of A8,
so that an excess of objects in the run was not seen); values outside the histogram range are kept in the end bins (before they
were dropped, so that pdf_dm described only the occupied part of the volume); the script stops if there are no snapshots.

usage: python3 compare_fields.py <run directory> [--ref DIR] [--scatter DIR] [--extra LABEL=DIR ...] [--plots DIR]
  defaults: --ref ~/mm-reference/arepo-351aa81/arepo/run/examples/cosmo_box_adiabatic_3d
            --scatter ~/mm-reference/arepo-351aa81/arepo/run/scatter/cosmo_box_adiabatic_3d_np6
            --plots <run directory>/plots_fields
  --extra adds further runs to the plots and tables (not tested).
Exit status 0 if all criteria hold.
"""
import os
import sys

import h5py
import numpy as np

FLOOR = {"P_dm": 0.03, "P_gas": 0.03, "P_all": 0.03, "pdf_dm": 0.03, "pdf_gas_vol": 0.03, "pdf_gas_mass": 0.03, "pdf_u": 0.03,
         "img_dm": 0.05, "img_gas": 0.05, "hmf_fof": 2.0, "hmf_m200": 2.0, "smf": 2.0}
FAC = 2.0
NGRID_PK, NGRID_PDF, NPIX = 128, 64, 128
NPART_1D = 32
PDF_BINS = np.arange(-2.0, 4.0001, 0.1)


def arg(flag, default=None, multi=False):
    vals = [sys.argv[i + 1] for i, a in enumerate(sys.argv[:-1]) if a == flag]
    return vals if multi else (vals[-1] if vals else default)


# ------------------------------------------------------------------------------------------------------------- data


def load_snap(directory, n):
    with h5py.File(os.path.join(directory, "output", "snap_%03d.hdf5" % n), "r") as f:
        h = f["Header"].attrs
        d = {"box": float(h["BoxSize"]), "time": float(h["Time"])}
        mt = np.array(h["MassTable"], dtype=float)
        for t, name in ((0, "gas"), (1, "dm")):
            g = f["PartType%d" % t]
            pos = np.array(g["Coordinates"], dtype=np.float64)
            m = np.array(g["Masses"], dtype=np.float64) if "Masses" in g else np.full(len(pos), mt[t])
            d[name] = {"pos": np.mod(pos, d["box"]), "m": m}
        g = f["PartType0"]
        d["gas"]["rho"] = np.array(g["Density"], dtype=np.float64)
        d["gas"]["u"] = np.array(g["InternalEnergy"], dtype=np.float64)
    return d


def load_cat(directory, n):
    with h5py.File(os.path.join(directory, "output", "fof_subhalo_tab_%03d.hdf5" % n), "r") as f:
        c = {}
        c["fof"] = np.array(f["Group/GroupMass"], dtype=np.float64) if "Group" in f and "GroupMass" in f["Group"] else np.zeros(0)
        c["m200"] = (np.array(f["Group/Group_M_Crit200"], dtype=np.float64) if "Group" in f and "Group_M_Crit200" in f["Group"]
                     else np.zeros(0))
        c["m200"] = c["m200"][c["m200"] > 0]
        c["sub"] = (np.array(f["Subhalo/SubhaloMass"], dtype=np.float64) if "Subhalo" in f and "SubhaloMass" in f["Subhalo"]
                    else np.zeros(0))
    return c


# -------------------------------------------------------------------------------------------------- mass assignment


def cic3d(pos, m, box, ng):
    """cloud-in-cell mass on a periodic ng^3 grid (cell centres at (i + 0.5) box/ng)"""
    x = pos / box * ng - 0.5
    i0 = np.floor(x).astype(np.int64)
    w1 = x - i0
    w0 = 1.0 - w1
    grid = np.zeros((ng, ng, ng))
    for dx in (0, 1):
        wx = w0[:, 0] if dx == 0 else w1[:, 0]
        ix = (i0[:, 0] + dx) % ng
        for dy in (0, 1):
            wy = w0[:, 1] if dy == 0 else w1[:, 1]
            iy = (i0[:, 1] + dy) % ng
            for dz in (0, 1):
                wz = w0[:, 2] if dz == 0 else w1[:, 2]
                iz = (i0[:, 2] + dz) % ng
                np.add.at(grid, (ix, iy, iz), m * wx * wy * wz)
    return grid


def cic2d(pos, m, box, ng):
    x = pos[:, :2] / box * ng - 0.5
    i0 = np.floor(x).astype(np.int64)
    w1 = x - i0
    w0 = 1.0 - w1
    grid = np.zeros((ng, ng))
    for dx in (0, 1):
        wx = w0[:, 0] if dx == 0 else w1[:, 0]
        ix = (i0[:, 0] + dx) % ng
        for dy in (0, 1):
            wy = w0[:, 1] if dy == 0 else w1[:, 1]
            iy = (i0[:, 1] + dy) % ng
            np.add.at(grid, (ix, iy), m * wx * wy)
    return grid


# ---------------------------------------------------------------------------------------------------------- statistics


def power_spectrum(parts, box):
    """P(k) in (box units)^3 of the mass-weighted density contrast of the given particle sets, CIC window deconvolved and the
    shot noise V sum(m^2)/(sum m)^2 subtracted; bins of width of the fundamental mode up to the particle Nyquist frequency"""
    pos = np.concatenate([p["pos"] for p in parts])
    m = np.concatenate([p["m"] for p in parts])
    ng = NGRID_PK
    rho = cic3d(pos, m, box, ng)
    delta = rho / rho.mean() - 1.0
    dk = np.fft.rfftn(delta) / ng**3
    kf = 2 * np.pi / box
    kx = np.fft.fftfreq(ng, d=1.0 / ng) * kf
    kz = np.fft.rfftfreq(ng, d=1.0 / ng) * kf
    KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
    k = np.sqrt(KX**2 + KY**2 + KZ**2)
    h = box / ng
    w = (np.sinc(KX * h / 2 / np.pi) * np.sinc(KY * h / 2 / np.pi) * np.sinc(KZ * h / 2 / np.pi))**2
    pk = box**3 * np.abs(dk / w)**2
    # rfft: the modes with kz > 0 (except the Nyquist plane) stand for two modes
    mult = np.full(k.shape, 2.0)
    mult[:, :, 0] = 1.0
    if ng % 2 == 0:
        mult[:, :, -1] = 1.0
    knyq_part = np.pi * NPART_1D / box
    edges = np.arange(0.5, knyq_part / kf + 1.0) * kf
    idx = np.digitize(k.ravel(), edges)
    nb = len(edges) - 1
    sum_p = np.bincount(idx, weights=(pk * mult).ravel(), minlength=nb + 2)[1:nb + 1]
    sum_k = np.bincount(idx, weights=(k * mult).ravel(), minlength=nb + 2)[1:nb + 1]
    cnt = np.bincount(idx, weights=mult.ravel(), minlength=nb + 2)[1:nb + 1]
    ok = cnt > 0
    shot = box**3 * np.sum(m**2) / np.sum(m)**2
    return sum_k[ok] / cnt[ok], sum_p[ok] / cnt[ok] - shot, dk


def cross_corr(dka, dkb, box):
    """r(k) = P_ab / sqrt(P_a P_b) of two density fields (no shot-noise correction; informative)"""
    ng = NGRID_PK
    kf = 2 * np.pi / box
    kx = np.fft.fftfreq(ng, d=1.0 / ng) * kf
    kz = np.fft.rfftfreq(ng, d=1.0 / ng) * kf
    KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
    k = np.sqrt(KX**2 + KY**2 + KZ**2)
    knyq_part = np.pi * NPART_1D / box
    edges = np.arange(0.5, knyq_part / kf + 1.0) * kf
    idx = np.digitize(k.ravel(), edges)
    nb = len(edges) - 1
    pab = np.bincount(idx, weights=np.real(dka * np.conj(dkb)).ravel(), minlength=nb + 2)[1:nb + 1]
    paa = np.bincount(idx, weights=(np.abs(dka)**2).ravel(), minlength=nb + 2)[1:nb + 1]
    pbb = np.bincount(idx, weights=(np.abs(dkb)**2).ravel(), minlength=nb + 2)[1:nb + 1]
    ok = (paa > 0) & (pbb > 0)
    return pab[ok] / np.sqrt(paa[ok] * pbb[ok])


def hist(x, w, bins):
    """normalized histogram; values outside the range are counted in the first or last bin, so that the whole volume or mass
    is kept (empty cells of the dark-matter grid end in the first bin)"""
    h, _ = np.histogram(np.clip(x, bins[0] + 1e-9, bins[-1] - 1e-9), bins=bins, weights=w)
    return h / max(h.sum(), 1e-300)


def statistics(d, cat, u_bins):
    box = d["box"]
    s = {}
    k, s["P_dm"], s["dk_dm"] = power_spectrum([d["dm"]], box)
    _, s["P_gas"], s["dk_gas"] = power_spectrum([d["gas"]], box)
    _, s["P_all"], s["dk_all"] = power_spectrum([d["dm"], d["gas"]], box)
    s["k"] = k
    rho_dm = cic3d(d["dm"]["pos"], d["dm"]["m"], box, NGRID_PDF)
    s["pdf_dm"] = hist(np.log10(np.maximum(rho_dm / rho_dm.mean(), 1e-30)).ravel(), None, PDF_BINS)
    g = d["gas"]
    mean_gas = g["m"].sum() / box**3
    lr = np.log10(g["rho"] / mean_gas)
    s["pdf_gas_vol"] = hist(lr, g["m"] / g["rho"], PDF_BINS)
    s["pdf_gas_mass"] = hist(lr, g["m"], PDF_BINS)
    s["pdf_u"] = hist(np.log10(g["u"]), g["m"], u_bins)
    from scipy.ndimage import gaussian_filter
    for name, p in (("img_dm", d["dm"]), ("img_gas", d["gas"])):
        sig = gaussian_filter(cic2d(p["pos"], p["m"], box, NPIX), 1.5, mode="wrap")
        s[name] = np.log10(np.maximum(sig / sig.mean(), 1e-6))
    for name in ("fof", "m200", "sub"):
        s["masses_" + name] = np.sort(cat[name])[::-1]
    return s


def cumulative(masses, grid):
    return np.array([(masses >= m).sum() for m in grid], dtype=float)


def metric(name, s, r):
    """d(run, reference) of statistic name"""
    if name.startswith("P_"):
        return float(np.sqrt(np.mean((s[name] / r[name] - 1.0)**2)))
    if name.startswith("pdf"):
        return float(np.abs(s[name] - r[name]).sum())
    if name.startswith("img"):
        return float(np.abs(s[name] - r[name]).mean())
    key = {"hmf_fof": "fof", "hmf_m200": "m200", "smf": "sub"}[name]
    mr = r["masses_" + key]
    ms = s["masses_" + key]
    # N(>M) of either catalogue changes only at its own masses: the largest deviation over all M is found on both lists
    grid = np.unique(np.concatenate([mr, ms]))
    if len(grid) == 0:
        return 0.0
    nr = cumulative(mr, grid)
    ns = cumulative(ms, grid)
    return float(np.max(np.abs(ns - nr) / np.sqrt(np.maximum(nr, 1.0))))


# --------------------------------------------------------------------------------------------------------------- plots


def plots(outdir, n, z, runs, stats):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    ref = stats["A8"]
    cols = {"A8": "k", "A6": "0.55"}
    palette = ["C3", "C0", "C2", "C1", "C4"]
    for i, lab in enumerate([l for l in runs if l not in cols]):
        cols[lab] = palette[i % len(palette)]

    fig, axs = plt.subplots(2, 3, figsize=(12, 6), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
    for j, name in enumerate(("P_dm", "P_gas", "P_all")):
        for lab in runs:
            s = stats[lab]
            axs[0, j].loglog(s["k"] * 1e3, s[name], color=cols[lab], label=lab)
            if lab != "A8":
                axs[1, j].semilogx(s["k"] * 1e3, s[name] / ref[name] - 1, color=cols[lab])
        axs[0, j].set_title("%s, z = %.2f" % (name, z))
        axs[1, j].axhline(0, color="k", lw=0.5)
        axs[1, j].set_xlabel("k [h/Mpc]")
        axs[1, j].set_ylabel("P / P_A8 - 1")
    axs[0, 0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "power_%03d.png" % n), dpi=110)
    plt.close(fig)

    fig, axs = plt.subplots(1, 4, figsize=(16, 3.6))
    centers = 0.5 * (PDF_BINS[1:] + PDF_BINS[:-1])
    for j, name in enumerate(("pdf_dm", "pdf_gas_vol", "pdf_gas_mass")):
        for lab in runs:
            axs[j].step(centers, stats[lab][name], where="mid", color=cols[lab], label=lab)
        axs[j].set_yscale("log")
        axs[j].set_xlabel("log10(rho / mean)")
        axs[j].set_title("%s, z = %.2f" % (name, z))
    ub = stats["A8"]["u_bins"]
    for lab in runs:
        axs[3].step(0.5 * (ub[1:] + ub[:-1]), stats[lab]["pdf_u"], where="mid", color=cols[lab], label=lab)
    axs[3].set_yscale("log")
    axs[3].set_xlabel("log10(u)")
    axs[3].set_title("pdf_u (mass-weighted), z = %.2f" % z)
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "pdf_%03d.png" % n), dpi=110)
    plt.close(fig)

    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    for j, (key, title) in enumerate((("fof", "FoF GroupMass"), ("m200", "Group_M_Crit200"), ("sub", "SubhaloMass"))):
        for lab in runs:
            m = stats[lab]["masses_" + key]
            if len(m):
                axs[j].step(m, np.arange(1, len(m) + 1), where="post", color=cols[lab], label=lab)
        axs[j].set_xscale("log")
        axs[j].set_yscale("log")
        axs[j].set_xlabel("M [1e10 Msun/h]")
        axs[j].set_ylabel("N(>M)")
        axs[j].set_title("%s, z = %.2f" % (title, z))
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "massfunction_%03d.png" % n), dpi=110)
    plt.close(fig)

    others = [l for l in runs if l != "A8"]
    fig, axs = plt.subplots(2, 2 + len(others), figsize=(3.6 * (2 + len(others)) + 1.0, 7.2), constrained_layout=True)
    for i, name in enumerate(("img_dm", "img_gas")):
        vmin, vmax = np.percentile(ref[name], [1, 99.8])
        axs[i, 0].imshow(ref[name].T, origin="lower", vmin=vmin, vmax=vmax, cmap="magma")
        axs[i, 0].set_title("%s A8, z = %.2f" % (name, z), fontsize=9)
        lab0 = [l for l in others if l != "A6"][0] if [l for l in others if l != "A6"] else "A6"
        axs[i, 1].imshow(stats[lab0][name].T, origin="lower", vmin=vmin, vmax=vmax, cmap="magma")
        axs[i, 1].set_title("%s %s" % (name, lab0), fontsize=9)
        for j, lab in enumerate(others):
            im = axs[i, 2 + j].imshow((stats[lab][name] - ref[name]).T, origin="lower", vmin=-0.5, vmax=0.5, cmap="RdBu_r")
            axs[i, 2 + j].set_title("log10(%s / A8)" % lab, fontsize=9)
        for a in axs[i]:
            a.set_xticks([])
            a.set_yticks([])
    fig.colorbar(im, ax=axs[:, 2:], shrink=0.6, label="log10 ratio")
    fig.savefig(os.path.join(outdir, "images_%03d.png" % n), dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------- main


def main():
    run = sys.argv[1]
    ref = os.path.expanduser(arg("--ref", "~/mm-reference/arepo-351aa81/arepo/run/examples/cosmo_box_adiabatic_3d"))
    sca = os.path.expanduser(arg("--scatter", "~/mm-reference/arepo-351aa81/arepo/run/scatter/cosmo_box_adiabatic_3d_np6"))
    outdir = arg("--plots", os.path.join(run, "plots_fields"))
    runs = {"A8": ref, "A6": sca, "run": run}
    for e in arg("--extra", multi=True):
        lab, d = e.split("=", 1)
        runs[lab] = d
    status = 0
    nout = 0
    while os.path.exists(os.path.join(ref, "output", "snap_%03d.hdf5" % nout)):
        nout += 1
    if nout == 0:
        print("compare_fields: no snapshots in", os.path.join(ref, "output"))
        sys.exit(1)
    os.makedirs(outdir, exist_ok=True)
    table = []
    for n in range(nout):
        snaps = {lab: load_snap(d, n) for lab, d in runs.items()}
        times = {lab: s["time"] for lab, s in snaps.items()}
        if max(times.values()) - min(times.values()) > 1e-6 * max(times.values()):
            print("output %d: the times differ: %s" % (n, times))
            status = 1
            continue
        z = 1.0 / times["A8"] - 1.0
        lu = np.log10(snaps["A8"]["gas"]["u"])
        u_bins = np.arange(np.floor(lu.min() * 10) / 10 - 1.0, np.ceil(lu.max() * 10) / 10 + 1.0001, 0.1)
        stats = {}
        for lab, d in runs.items():
            stats[lab] = statistics(snaps[lab], load_cat(d, n), u_bins)
            stats[lab]["u_bins"] = u_bins
        print("output %d, z = %.3f: cells %s; FoF groups %s" % (n, z, {l: len(s["gas"]["m"]) for l, s in snaps.items()},
                                                               {l: len(stats[l]["masses_fof"]) for l in runs}))
        for name in FLOOR:
            ds = metric(name, stats["A6"], stats["A8"])
            dr = metric(name, stats["run"], stats["A8"])
            lim = max(FAC * ds, FLOOR[name])
            ok = dr <= lim
            extra = "  ".join("%s %.4g" % (l, metric(name, stats[l], stats["A8"])) for l in runs if l not in ("A8", "A6", "run"))
            print("   %-13s run %.4g  A6 %.4g  limit %.4g  %s%s" % (name, dr, ds, lim, "ok" if ok else "FAIL",
                                                                   ("  (" + extra + ")") if extra else ""))
            table.append((n, z, name, dr, ds, lim, ok))
            if not ok:
                status = 1
        r_dm = cross_corr(stats["run"]["dk_dm"], stats["A8"]["dk_dm"], snaps["A8"]["box"])
        r_gas = cross_corr(stats["run"]["dk_gas"], stats["A8"]["dk_gas"], snaps["A8"]["box"])
        r6 = cross_corr(stats["A6"]["dk_dm"], stats["A8"]["dk_dm"], snaps["A8"]["box"])
        print("   cross-correlation with A8 (k = %.2f to %.2f h/Mpc): dark matter r = %.4f to %.4f (A6 %.4f to %.4f), gas %.4f to %.4f"
              % (stats["A8"]["k"][0] * 1e3, stats["A8"]["k"][-1] * 1e3, r_dm.min(), r_dm.max(), r6.min(), r6.max(),
                 r_gas.min(), r_gas.max()))
        plots(outdir, n, z, list(runs), stats)
    with open(os.path.join(outdir, "compare_fields.txt"), "w") as f:
        f.write("# output z statistic d(run,A8) d(A6,A8) limit ok\n")
        for row in table:
            f.write("%d %.4f %-13s %.6g %.6g %.6g %d\n" % row)
    print("plots and table in", outdir)
    print("compare_fields:", "PASS" if status == 0 else "FAIL")
    sys.exit(status)


if __name__ == "__main__":
    main()
