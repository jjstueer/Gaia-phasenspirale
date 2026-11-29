"""
Phase 5a - Gaia-Enceladus-Sausage (GES) search in a WIDE velocity-space view

Everything from 13 to 20 looked at a narrow window, vphi in (-360,-100) and
vR in (-110,110) km/s, built for Hercules/Arcturus. That window cannot
contain GES. GES is one of the three original targets of this project (see
10_query_gaia_allsky.py's docstring) and has not been looked at properly
until now.

Literature expectations (Helmi et al. 2018; Belokurov et al. 2018; Lancaster
et al. 2019, arXiv:1810.07779). Signs are FLIPPED to this project's
convention, where vphi is NEGATIVE for prograde rotation and the disk sits
near -230 km/s:
  - mean vphi close to zero, about 0 to -20 km/s here (very little net
    rotation);
  - very large vR spread, sigma_R ~ 150-180 km/s, with strongly radial
    orbits (beta ~ 0.86). That spread is the "sausage": a blob stretched
    along vR at low |vphi|;
  - large vertical spread as well, but much smaller than the vR spread
    (sigma_z ~ 60-80 km/s for beta ~ 0.85-0.9).

Method (same sample and weighting as 16-20, so the results are comparable):
  - r_cyl_sun_pc < 500pc local sample. Caveat: r_cyl_sun_pc is a CYLINDRICAL
    distance from the Sun, so this is a 500pc-radius cylinder with NO
    |z| limit. Some halo stars at |z| of 1-10 kpc are included. A
    sphere-like |z|<0.5kpc subset is printed as a robustness check.
  - completeness_weights() from _common (20-pc shells, innermost-shell
    reference).
  - A wide (vphi, vR) completeness-weighted, box-blurred, log-scaled density
    for the whole sample, plus the same map for kinematically selected halo
    stars only (classic Toomre cut |v - v_disk| > 210 km/s). In the
    full-sample map the disk takes up most of the colour scale.
  - A 1D vphi profile of high-|vR| stars. That selection does not depend
    on vphi, so it shows where a radially hot population sits in rotation
    without a vphi box that would define it in advance.
  - Anisotropy diagnostics:
      (a) weighted dispersions inside a low-rotation box
          (LOW_ROT_VPHI), compared with the disk (stars with
          |v - v_disk| < 210 and outside the box). sigma_vR and sigma_vz are
          NOT truncated by a vphi box. sigma_vphi IS truncated by the box, so
          it is reported only alongside the dispersion of a flat distribution
          across the box;
      (b) an anisotropy proxy beta_Rz = 1 - sigma_z^2 / sigma_R^2. Near the
          Sun at small |z|, vR ~ v_r(spherical) and vz ~ -v_theta, so this
          approximates the spherical beta when sigma_phi ~ sigma_theta.
          It is 0 for an isotropic halo and ~0.86 for GES;
      (c) an UNTRUNCATED sigma_vphi for the hot population. Fit
          Gaussian + exponential-background to the vphi profile of stars
          with |vR| > 200 km/s. That selection does not depend on vphi,
          and the disk barely reaches it. Combined with sigma_R and
          sigma_z from (a), this gives the full spherical-style
          beta = 1 - (s_phi^2 + s_z^2) / (2 s_R^2).
          beta is reported three ways: std-based (weighted), robust
          (sigma = 1.4826 * MAD of the unweighted box stars, sigma_phi still
          from the fit), and a bootstrap error on the std-based beta
          (resampling the box stars and the |vR|>200 stars, seeded).
          The curve_fit error bars on the weighted counts are not
          statistical, so they are not quoted for beta.
          Why not a GMM: full-sample 3D GMMs with K=5, 7 and 8 were tried
          during development (scratch runs, completeness-weighted 3M
          resample). Every extra component went to splitting the DISK into
          moving-group sub-clumps. In each case the halo ended up as ONE
          hot component that mixed GES with the prograde thick-disk /
          "Splash" tail: mean vphi = -67 / -138 / -112 km/s, beta =
          0.61 / 0.47 / 0.52. Those numbers describe the blend, not GES,
          so they are not used here.
  - Optional vz look: the (vphi, vz) density of halo stars, and the vz
    distribution of low-rotation stars compared with the disk.

Caveats:
  - A low-rotation box contains GES AND any other halo stars that happen
    to have low rotation (in situ halo, the "Splash" heated disk, which
    mostly sits at vphi ~ -50 to -150 here, and other debris). Kinematics
    alone cannot cleanly separate GES from these. The literature uses
    chemistry ([Fe/H], [alpha/Fe]), which this sample does not have.
  - Completeness weights correct only for distance-dependent completeness,
    not for velocity-dependent effects (see 16's caveats).
  - High-velocity stars have larger absolute velocity errors, but with
    parallax_over_error > 5 and rv_error < 5 km/s, errors of a few km/s are
    small compared with the ~100+ km/s dispersions measured here.

File numbering note: this script was first written as 21_..., but parallel
sessions took 21-24 at the same time. It was renumbered to 25 for both the script and
its output (25_ges_wide_velocity_space.png) to avoid ambiguous duplicate prefixes.

Run:
    python scripts/25_ges_wide_velocity_space.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

from _common import (LOCAL_RADIUS_PC, LOCAL_VCIRC, OUT_DIR, box_blur, completeness_weights,
                     load_local_sample, wmean, wpercentile, wstd)

RNG = np.random.default_rng(0)
N_BOOT = 200

# WIDE ranges, see docstring. 5 km/s bins.
VPHI_RANGE = (-450, 250)
VR_RANGE = (-450, 450)
VZ_RANGE = (-400, 400)
BIN_KMS = 5.0
DISPLAY_SMOOTH_RADIUS = 1
DISPLAY_SMOOTH_PASSES = 2

TOOMRE_HALO_CUT = 210.0       # |v - v_disk| > 210 km/s: standard kinematic halo selection
LOW_ROT_VPHI = (-70.0, 50.0)  # candidate GES box: centred on ~-10, +/-60 km/s
LOW_ROT_VARIANTS = [(-50.0, 30.0), (-90.0, 70.0), (-40.0, 20.0)]
HIGH_VR_CUT = 150.0           # |vR| > this for the vphi profile of radially hot stars
PROFILE_FIT_CUTS = [150.0, 200.0, 250.0]   # |vR| cuts for the sigma_vphi fit; 200 is the headline
PROFILE_FIT_RANGE = (-150.0, 200.0)        # vphi range of the Gaussian+background fit
FIT_CUT_HEADLINE = 200.0
FIT_BOOT_CUT = 200.0                       # |vR| cut resampled in the bootstrap


def dispersion_summary(label, vR, vphi, vz, w, vphi_box=None):
    sR, sphi, sz = wstd(vR, w), wstd(vphi, w), wstd(vz, w)
    beta_Rz = 1.0 - sz ** 2 / sR ** 2
    line = (f"  {label}: N={len(vR):,} (weighted {w.sum():,.0f}); "
            f"mean(vR,vphi,vz)=({wmean(vR, w):.1f}, {wmean(vphi, w):.1f}, {wmean(vz, w):.1f}); "
            f"sigma(vR,vphi,vz)=({sR:.1f}, {sphi:.1f}, {sz:.1f}); "
            f"sigma_R/sigma_z={sR/sz:.2f}; beta_Rz=1-sz^2/sR^2={beta_Rz:.2f}")
    if vphi_box is not None:
        flat = (vphi_box[1] - vphi_box[0]) / np.sqrt(12)
        line += f"  [sigma_vphi is box-truncated; a flat distribution over the box gives {flat:.1f}]"
    print(line)
    return dict(sR=sR, sphi=sphi, sz=sz, beta_Rz=beta_Rz, mean_vphi=wmean(vphi, w), mean_vR=wmean(vR, w))


def gauss_bg(x, A, mu, s, B, k):
    return A * np.exp(-0.5 * ((x - mu) / s) ** 2) + B * np.exp(-(x - PROFILE_FIT_RANGE[0]) / k)


FIT_PB = np.arange(PROFILE_FIT_RANGE[0], PROFILE_FIT_RANGE[1] + BIN_KMS, BIN_KMS)
FIT_PCEN = 0.5 * (FIT_PB[1:] + FIT_PB[:-1])


def fit_profile(vphi_sel, w_sel):
    """Gaussian + exponential-background fit to the weighted vphi histogram.
    Returns (popt, pcov). Raises RuntimeError if curve_fit does not converge."""
    c, _ = np.histogram(vphi_sel, bins=FIT_PB, weights=w_sel)
    return curve_fit(gauss_bg, FIT_PCEN, c, p0=[c.max(), 0.0, 50.0, max(c[0], 1.0), 50.0], maxfev=20000)


def mad_sigma(x):
    """Robust sigma: 1.4826 * median absolute deviation (unweighted)."""
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def main():
    df = load_local_sample(columns=("vR", "vphi", "vz", "z", "r_cyl_sun_pc"), radius_pc=LOCAL_RADIUS_PC)
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.\n")
    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    vz = df["vz"].to_numpy()
    zkpc = df["z"].to_numpy()
    r = df["r_cyl_sun_pc"].to_numpy()

    weight = completeness_weights(r, radius_pc=LOCAL_RADIUS_PC, verbose=True)
    total_weight = weight.sum()
    print(f"\nTotal completeness-corrected weight: {total_weight:,.0f}\n")

    v_rel = np.sqrt(vR ** 2 + (vphi - LOCAL_VCIRC) ** 2 + vz ** 2)
    is_halo = v_rel > TOOMRE_HALO_CUT
    in_box = (vphi > LOW_ROT_VPHI[0]) & (vphi < LOW_ROT_VPHI[1])
    is_disk = ~is_halo & ~in_box          # disk reference excludes the low-rotation box
    print(f"Toomre-halo stars (|v - v_disk| > {TOOMRE_HALO_CUT:.0f}): {is_halo.sum():,} "
          f"({100*is_halo.mean():.2f}% raw, {100*weight[is_halo].sum()/total_weight:.2f}% weighted)")
    print(f"Low-rotation box vphi in {LOW_ROT_VPHI}: {in_box.sum():,} stars "
          f"(weighted {weight[in_box].sum():,.0f}); fraction already Toomre-halo: "
          f"{(in_box & is_halo).sum()/max(in_box.sum(),1):.3f}")
    print(f"Disk reference (|v - v_disk| < {TOOMRE_HALO_CUT:.0f} and outside box): {is_disk.sum():,} stars")

    # ---------------- (a)/(b) box dispersion diagnostics ----------------
    print("\nDispersion / anisotropy diagnostics (completeness-weighted):")
    disk_stats = dispersion_summary("DISK reference (|v-v_disk|<210, outside box)", vR[is_disk], vphi[is_disk], vz[is_disk], weight[is_disk])
    box_stats = dispersion_summary(f"LOW-ROT box {LOW_ROT_VPHI}", vR[in_box], vphi[in_box], vz[in_box], weight[in_box], LOW_ROT_VPHI)
    variant_stats = {}
    for vb in LOW_ROT_VARIANTS:
        m = (vphi > vb[0]) & (vphi < vb[1])
        variant_stats[vb] = dispersion_summary(f"  variant box {vb}", vR[m], vphi[m], vz[m], weight[m], vb)
    thin_core = np.abs(vphi - LOCAL_VCIRC) < 30
    dispersion_summary("  disk core |vphi+230|<30 (sR, sz only meaningful)", vR[thin_core], vphi[thin_core], vz[thin_core], weight[thin_core])
    # Robustness: near-plane subset (removes the high-|z| tail the cylinder admits).
    m = in_box & (np.abs(zkpc) < 0.5)
    dispersion_summary("  LOW-ROT box, |z|<0.5kpc only", vR[m], vphi[m], vz[m], weight[m], LOW_ROT_VPHI)
    m = in_box & (np.abs(zkpc) >= 0.5)
    dispersion_summary("  LOW-ROT box, |z|>=0.5kpc only", vR[m], vphi[m], vz[m], weight[m], LOW_ROT_VPHI)
    # Comparison halo populations OUTSIDE the box.
    retro = is_halo & (vphi > 100)
    dispersion_summary("  strongly retrograde halo (vphi>+100)", vR[retro], vphi[retro], vz[retro], weight[retro])
    prog = is_halo & (vphi < -100)
    dispersion_summary("  prograde halo-cut stars (vphi<-100)", vR[prog], vphi[prog], vz[prog], weight[prog])

    vR_q = wpercentile(vR[in_box], weight[in_box], [5, 16, 50, 84, 95])
    vz_q = wpercentile(vz[in_box], weight[in_box], [5, 16, 50, 84, 95])
    print(f"\n  LOW-ROT box vR percentiles (5,16,50,84,95): {np.round(vR_q,0)}")
    print(f"  LOW-ROT box vz percentiles (5,16,50,84,95): {np.round(vz_q,0)}")
    # Excess kurtosis of vR: a Gaussian gives 0. A flat-topped or double-lobed "sausage" gives <0.
    xb = vR[in_box] - wmean(vR[in_box], weight[in_box])
    kurt = np.sum(weight[in_box] * xb ** 4) / weight[in_box].sum() / box_stats["sR"] ** 4 - 3
    print(f"  LOW-ROT box vR excess kurtosis: {kurt:.2f} (Gaussian=0; <0 = flat-topped/bimodal)")

    # ---------------- (c) untruncated sigma_vphi from the |vR|-selected profile ----------------
    print("\nGaussian + exponential-background fit to the vphi profile of radially hot stars "
          "(selection independent of vphi):")
    prof_fits = {}
    prof_popt = {}
    for cut in PROFILE_FIT_CUTS:
        m = np.abs(vR) > cut
        popt, pcov = fit_profile(vphi[m], weight[m])
        perr = np.sqrt(np.diag(pcov))
        prof_fits[cut] = (popt[1], perr[1], abs(popt[2]), perr[2])
        prof_popt[cut] = popt
        print(f"  |vR|>{cut:.0f} (N={m.sum():,}): peak vphi={popt[1]:.1f}+-{perr[1]:.1f}, "
              f"sigma_vphi={abs(popt[2]):.1f}+-{perr[2]:.1f} km/s")
    ges_mu_phi, _, ges_sphi, _ = prof_fits[FIT_CUT_HEADLINE]
    m = (np.abs(vR) > 200) & (np.abs(vphi - ges_mu_phi) < 60)
    sz_hot = wstd(vz[m], weight[m])
    print(f"  sigma_vz of |vR|>200 stars within 60 km/s of the peak: {sz_hot:.1f} (N={m.sum():,})")

    # beta, std-based (headline), with the narrow-box variant
    beta_full = 1 - (ges_sphi ** 2 + box_stats["sz"] ** 2) / (2 * box_stats["sR"] ** 2)
    nb = variant_stats[(-40.0, 20.0)]   # narrowest box: least thick-disk/Splash contamination
    beta_narrow = 1 - (ges_sphi ** 2 + nb["sz"] ** 2) / (2 * nb["sR"] ** 2)

    # robust cross-check: sigma = 1.4826*MAD of the unweighted box stars (sigma_phi still from the fit)
    sR_mad = mad_sigma(vR[in_box])
    sz_mad = mad_sigma(vz[in_box])
    beta_mad = 1 - (ges_sphi ** 2 + sz_mad ** 2) / (2 * sR_mad ** 2)

    # bootstrap error on the std-based beta: resample box stars (sR, sz) and |vR|>200 stars (profile fit)
    idx_box = np.flatnonzero(in_box)
    idx_hot = np.flatnonzero(np.abs(vR) > FIT_BOOT_CUT)
    boot_beta = []
    n_fail = 0
    for _ in range(N_BOOT):
        ib = RNG.choice(idx_box, size=idx_box.size, replace=True)
        sR_b = wstd(vR[ib], weight[ib])
        sz_b = wstd(vz[ib], weight[ib])
        ih = RNG.choice(idx_hot, size=idx_hot.size, replace=True)
        try:
            popt_b, _ = fit_profile(vphi[ih], weight[ih])
        except (RuntimeError, ValueError):
            n_fail += 1
            continue
        boot_beta.append(1 - (abs(popt_b[2]) ** 2 + sz_b ** 2) / (2 * sR_b ** 2))
    boot_beta = np.asarray(boot_beta)
    boot_err = float(boot_beta.std())

    print(f"  => beta = 1-(sphi^2+sz^2)/(2 sR^2) with sphi={ges_sphi:.1f} (fit), sR={box_stats['sR']:.1f}, "
          f"sz={box_stats['sz']:.1f} (main box), std-based: {beta_full:.2f}; "
          f"with the narrow (-40,20) box's sR={nb['sR']:.1f}/sz={nb['sz']:.1f}: {beta_narrow:.2f}")
    print(f"  => robust cross-check (sigma = 1.4826*MAD of unweighted box stars, same sphi): "
          f"sR_MAD={sR_mad:.1f}, sz_MAD={sz_mad:.1f}, beta_MAD={beta_mad:.2f}")
    print(f"  => bootstrap of std-based beta: {beta_full:.3f} +/- {boot_err:.3f} "
          f"({len(boot_beta)} resamples, {n_fail} failed fits)")

    # ---------------- vR asymmetry of the low-rotation population ----------------
    print("\nvR sign asymmetry in the low-rotation box (raw counts):")
    for lo, hi in [(100, 200), (200, 300), (300, 450)]:
        npos = int((in_box & (vR > lo) & (vR < hi)).sum())
        nneg = int((in_box & (vR < -lo) & (vR > -hi)).sum())
        print(f"  |vR| in [{lo},{hi}]: vR>0: {npos:,}  vR<0: {nneg:,}  "
              f"(difference {(nneg-npos)/np.sqrt(npos+nneg):.1f} Poisson sigma)")

    # ---------------- Retrograde / Helmi-stream quick counts ----------------
    hs = (vphi > -230) & (vphi < -120)
    for lo in (200, 250):
        print(f"\nHelmi-stream-like (vphi in (-230,-120)): vz<-{lo}: {(hs & (vz < -lo)).sum()}, "
              f"vz>+{lo}: {(hs & (vz > lo)).sum()}", end="")
    clump = (vphi > -200) & (vphi < -140) & (vz < -240) & (vz > -320)
    mirror = (vphi > -200) & (vphi < -140) & (vz > 240) & (vz < 320)
    print(f"\nCompact clump vphi(-200,-140) x vz(-320,-240): N={clump.sum()} vs mirror vz(+240,+320): N={mirror.sum()}")
    print(f"Retrograde stars vphi>0: {(vphi > 0).sum():,}; vphi>+100: {(vphi > 100).sum():,}; "
          f"vphi>+200: {(vphi > 200).sum():,}")

    # ---------------- Figure ----------------
    nb_phi = int((VPHI_RANGE[1] - VPHI_RANGE[0]) / BIN_KMS)
    nb_R = int((VR_RANGE[1] - VR_RANGE[0]) / BIN_KMS)
    nb_z = int((VZ_RANGE[1] - VZ_RANGE[0]) / BIN_KMS)

    def dens(ax, x, y, w, rng_x, rng_y, nbx, nby, cmap, title):
        H, xe, ye = np.histogram2d(x, y, bins=[nbx, nby], range=[rng_x, rng_y], weights=w)
        Hs = box_blur(H, radius=DISPLAY_SMOOTH_RADIUS, passes=DISPLAY_SMOOTH_PASSES)
        im = ax.imshow(np.log1p(Hs.T), origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]],
                       aspect="auto", cmap=cmap)
        ax.set_title(title, fontsize=10)
        return im

    def guides(ax, yspan):
        ax.axvline(LOCAL_VCIRC, color="cyan", ls=":", lw=1, alpha=0.8)
        ax.axvspan(*LOW_ROT_VPHI, color="lime", alpha=0.10)
        for xv in LOW_ROT_VPHI:
            ax.axvline(xv, color="lime", ls="--", lw=1)
        ax.axvline(0, color="white", ls="-", lw=0.6, alpha=0.5)

    fig = plt.figure(figsize=(18, 15))
    gs = fig.add_gridspec(3, 3, hspace=0.35, wspace=0.25)

    ax = fig.add_subplot(gs[0, 0])
    im = dens(ax, vphi, vR, weight, VPHI_RANGE, VR_RANGE, nb_phi, nb_R, "magma",
              f"(a) ALL local stars, N={n:,}\nweighted log density")
    guides(ax, VR_RANGE)
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(LOCAL_VCIRC + TOOMRE_HALO_CUT * np.cos(t), TOOMRE_HALO_CUT * np.sin(t),
            color="white", ls="--", lw=0.9, alpha=0.8)
    ax.text(LOCAL_VCIRC, TOOMRE_HALO_CUT + 10, "|v-v_disk|=210 (vz=0 slice)", color="white", fontsize=7, ha="center")
    ax.set_xlabel("$v_\\phi$ [km/s]  (negative = prograde)")
    ax.set_ylabel("$v_R$ [km/s]")
    fig.colorbar(im, ax=ax, label="log(1+weighted count)")

    ax = fig.add_subplot(gs[0, 1])
    im = dens(ax, vphi[is_halo], vR[is_halo], weight[is_halo], VPHI_RANGE, VR_RANGE, nb_phi, nb_R, "magma",
              f"(b) Toomre-halo stars only (|v-v_disk|>{TOOMRE_HALO_CUT:.0f}, 3D), N={is_halo.sum():,}")
    guides(ax, VR_RANGE)
    ax.add_patch(plt.matplotlib.patches.Ellipse(
        (ges_mu_phi, box_stats["mean_vR"]), 2 * 2 * ges_sphi, 2 * 2 * box_stats["sR"],
        fill=False, edgecolor="deepskyblue", lw=1.5, ls="-"))
    ax.text(ges_mu_phi, box_stats["mean_vR"] + 2 * box_stats["sR"] + 12, "measured GES-like 2σ", color="deepskyblue",
            fontsize=8, ha="center")
    ax.set_xlabel("$v_\\phi$ [km/s]")
    ax.set_ylabel("$v_R$ [km/s]")
    fig.colorbar(im, ax=ax, label="log(1+weighted count)")

    ax = fig.add_subplot(gs[0, 2])
    im = dens(ax, vphi[is_halo], vz[is_halo], weight[is_halo], VPHI_RANGE, VZ_RANGE, nb_phi, nb_z, "magma",
              "(c) Toomre-halo stars: $v_z$ vs $v_\\phi$")
    guides(ax, VZ_RANGE)
    ax.add_patch(plt.matplotlib.patches.Rectangle((-200, -320), 60, 80, fill=False, edgecolor="deepskyblue", lw=1.2))
    ax.text(-170, -335, f"Helmi-streams-like clump\nN={clump.sum()} (mirror vz>0: {mirror.sum()})",
            color="deepskyblue", fontsize=7, ha="center", va="top")
    ax.set_xlabel("$v_\\phi$ [km/s]")
    ax.set_ylabel("$v_z$ [km/s]")
    fig.colorbar(im, ax=ax, label="log(1+weighted count)")

    # (d) vphi profile of radially hot stars
    ax = fig.add_subplot(gs[1, :])
    pb = np.arange(VPHI_RANGE[0], VPHI_RANGE[1] + BIN_KMS, BIN_KMS)
    pc = 0.5 * (pb[:-1] + pb[1:])
    for cut, col in [(HIGH_VR_CUT, "black"), (200.0, "crimson"), (100.0, "gray")]:
        m = np.abs(vR) > cut
        c, _ = np.histogram(vphi[m], bins=pb, weights=weight[m])
        cs = box_blur(c[None, :].astype(float), radius=1, passes=2)[0]
        ax.plot(pc, cs, color=col, lw=1.6 if cut == HIGH_VR_CUT else 1.1,
                label=f"|vR| > {cut:.0f} km/s (N={m.sum():,})")
    popt = prof_popt[FIT_CUT_HEADLINE]
    ax.plot(FIT_PCEN, popt[0] * np.exp(-0.5 * ((FIT_PCEN - popt[1]) / popt[2]) ** 2), color="crimson", ls="--", lw=1,
            label=f"Gaussian part of fit to |vR|>200: μ={popt[1]:.0f}, σ={abs(popt[2]):.0f} (per 5 km/s)")
    ax.set_yscale("log")
    ax.set_ylim(1e-1, None)
    ax.axvline(LOCAL_VCIRC, color="darkorange", ls=":", lw=1)
    ax.axvspan(*LOW_ROT_VPHI, color="lime", alpha=0.15, label=f"low-rotation box {LOW_ROT_VPHI}")
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("$v_\\phi$ [km/s]  (negative = prograde; disk at -230)")
    ax.set_ylabel("weighted count per 5 km/s")
    ax.set_title("(d) Rotation profile of RADIALLY HOT stars (selection independent of vphi): "
                 "a GES-like population appears as a separate peak near vphi~0", fontsize=10)
    ax.legend(fontsize=8, loc="upper left")
    ax.set_xlim(VPHI_RANGE)

    # (e) vR distribution: box vs disk
    ax = fig.add_subplot(gs[2, 0])
    rb = np.arange(-450, 455, 10)
    for m, col, lab in [(in_box, "green", f"low-rot box (N={in_box.sum():,})"),
                        (is_disk, "gray", f"disk ref (N={is_disk.sum():,})")]:
        c, _ = np.histogram(vR[m], bins=rb, weights=weight[m])
        ax.step(0.5 * (rb[:-1] + rb[1:]), c / c.sum() / 10, where="mid", color=col, label=lab)
    s = box_stats["sR"]; mu = box_stats["mean_vR"]
    xx = np.linspace(-450, 450, 400)
    ax.plot(xx, np.exp(-0.5 * ((xx - mu) / s) ** 2) / (s * np.sqrt(2 * np.pi)), "g--", lw=0.9,
            label=f"Gaussian σ={s:.0f}")
    ax.set_yscale("log"); ax.set_ylim(1e-6, 0.03)
    ax.set_xlabel("$v_R$ [km/s]"); ax.set_ylabel("normalised density")
    ax.set_title(f"(e) $v_R$: σ_R box={box_stats['sR']:.0f} vs disk={disk_stats['sR']:.0f} km/s", fontsize=10)
    ax.legend(fontsize=7)

    # (f) vz distribution: box vs disk
    ax = fig.add_subplot(gs[2, 1])
    for m, col, lab in [(in_box, "green", "low-rot box"), (is_disk, "gray", "disk ref")]:
        c, _ = np.histogram(vz[m], bins=rb, weights=weight[m])
        ax.step(0.5 * (rb[:-1] + rb[1:]), c / c.sum() / 10, where="mid", color=col, label=lab)
    ax.set_yscale("log"); ax.set_ylim(1e-6, 0.05)
    ax.set_xlabel("$v_z$ [km/s]"); ax.set_ylabel("normalised density")
    ax.set_title(f"(f) $v_z$: σ_z box={box_stats['sz']:.0f} vs disk={disk_stats['sz']:.0f} km/s", fontsize=10)
    ax.legend(fontsize=7)

    # (g) summary text
    ax = fig.add_subplot(gs[2, 2]); ax.axis("off")
    txt = (
        "Anisotropy summary (completeness-weighted)\n\n"
        f"Low-rot box vphi∈{LOW_ROT_VPHI}: N={in_box.sum():,}\n"
        f"  mean vphi={box_stats['mean_vphi']:.0f}, mean vR={box_stats['mean_vR']:.0f}\n"
        f"  σ_R={box_stats['sR']:.0f}, σ_z={box_stats['sz']:.0f}  →  σ_R/σ_z={box_stats['sR']/box_stats['sz']:.2f}\n"
        f"  β_Rz=1-σz²/σR² = {box_stats['beta_Rz']:.2f}\n\n"
        f"Disk ref (|v-v_disk|<210, outside box): σ_R={disk_stats['sR']:.0f}, σ_φ={disk_stats['sphi']:.0f}, σ_z={disk_stats['sz']:.0f}\n"
        f"  σ_R/σ_z={disk_stats['sR']/disk_stats['sz']:.2f}, β_Rz={disk_stats['beta_Rz']:.2f}\n\n"
        "Untruncated σ_φ (fit to vphi profile of |vR|>200):\n"
        f"  peak vphi={ges_mu_phi:.0f}, σ_φ={ges_sphi:.0f}\n"
        f"  β=1-(σφ²+σz²)/(2σR²) = {beta_full:.2f} ± {boot_err:.2f} (boot; main box σR,σz)\n"
        f"                       = {beta_narrow:.2f} (narrow box)\n"
        f"  robust (MAD) β = {beta_mad:.2f}\n\n"
        "NB disk's own β_Rz is similar (epicyclic):\n"
        "  the GES signature is σ_R~4x disk at ~0 rotation.\n\n"
        "Literature GES: vphi≈0 to -20 (this sign conv.),\n"
        "  σ_R≈150-180, β≈0.86 (Lancaster+2019).\n"
        "Isotropic halo would give β≈0, σ_R/σ_z≈1."
    )
    ax.text(0.0, 1.0, txt, va="top", ha="left", fontsize=9, family="monospace")

    fig.suptitle(
        "Wide velocity-space search for Gaia-Enceladus-Sausage -- r_cyl<500pc local sample, "
        "completeness-weighted (same weighting as 16-20)\n"
        "Green band = candidate low-rotation box; cyan dotted = disk (vphi=-230); vphi<0 is PROGRADE in this project",
        fontsize=11,
    )
    out_path = os.path.join(OUT_DIR, "25_ges_wide_velocity_space.png")
    fig.savefig(out_path, dpi=130, bbox_inches="tight")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
