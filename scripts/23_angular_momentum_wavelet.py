"""
Phase 6 - Moving groups in ANGULAR-MOMENTUM space over a wide galactocentric
volume (after Kushniruk & Bensby 2019, A&A 631, A47; arXiv:1909.04949)

Motivation
  Scripts 13-19 all worked on the r_cyl_sun_pc < 500pc local sample in raw
  (vphi, vR). All four background methods found Hercules but never the
  Arcturus group at (vphi, vR) ~ (-130, 0). Kushniruk & Bensby (KB19) did
  recover Arcturus with an a trous wavelet transform over 5.8M Gaia DR2
  stars out to 5 kpc from the Sun, in velocity, angular-momentum and action
  planes. This script tests whether the two big differences -- (a) volume and
  (b) Lz = R*vphi instead of vphi -- change our null result.

What KB19 actually did (from the paper; recorded here so divergences are explicit)
  - Sample: Gaia DR2 RVS stars, McMillan (2018) distances, RUWE<1.4,
    sigma_U, sigma_V <= 20 km/s, d_sun < 5 kpc -> 5,844,487 stars. No R or
    |z| cut on the full sample; analysis also in 65 spatial boxes.
  - Planes: U-V; V-sqrt(U^2+2V^2); Lz-L_perp; Lz-sqrt(J_R) (actions from
    galpy MWPotential2014). Their preferred Arcturus identification is in
    Lz-sqrt(J_R): V ~ -127 km/s (heliocentric), Lz ~ 840 kpc km/s; in the
    V-sqrt(U^2+2V^2) plane it is at V ~ -91, Lz ~ 1125. They note the
    identifications are not fully consistent between planes.
  - Wavelet: a trous (MR software), scales J=2,3 used (s_J = 2^J * bin,
    1 km/s bins -> ~4 and ~8 km/s); significance = peak persistence over
    100 Monte-Carlo resamplings of the observational errors, not a fixed
    sigma threshold.
  - They found Arcturus is thick-disk-like in chemistry and extends to
    |z| ~ 2 kpc, while Hercules is confined to |z| < ~0.7-1 kpc.

Our implementation (wavelet machinery reused from script 19 verbatim:
B3-spline starlet, exact Poisson-noise propagation per plane, S_j > 4,
c_j >= 25, connected regions)
  1. Sample: galactocentric R in [7.5, 8.7] kpc (R0 = 8.122 kpc +/- ~0.6),
     |z| < 1.0 kpc for the MAIN sample. This is wide in azimuth (stars up to
     several kpc from the Sun along the solar circle). The |z| cut is looser
     than "a few hundred pc" ON PURPOSE: KB19 show Arcturus extends to
     |z|~2 kpc and is thick-disk-like, so a thin-disk-only cut would throw
     away exactly the stars that carry it. A z-ladder is also run:
     |z|<0.3 (thin-disk dominated), 0.5<|z|<2.0 (thick-disk weighted), plus
     a stricter parallax_over_error>10 variant, a wider R in [7.0, 9.2]
     variant, and the old 500pc local sphere as a control.
  2. Lz = R * vphi, R in kpc, vphi in km/s -> kpc km/s. Sign convention
     follows the project: prograde Lz is NEGATIVE (Sun ~ -1995 kpc km/s).
  3. Two decompositions: (i) 1D wavelet of the star-count density in Lz
     (marginalised over vR -- Arcturus is broad in vR, so marginalising
     concentrates its signal), 10 kpc km/s bins; (ii) 2D wavelet in
     (Lz, vR), 10 kpc km/s x 1.222 km/s bins (10 kpc km/s ~ 1.23 km/s in
     vphi at R0, i.e. the same resolution as script 19). Detection scales
     j = 2..5 (~40..320 kpc km/s ~ 5..40 km/s in vphi); j=2 is added
     relative to script 19 to cover KB19's smallest scale.

Completeness treatment -- DESIGN DECISION: unweighted counts (weight = 1)
  Script 16's correction re-weights 20pc heliocentric shells inside a 500pc
  sphere. Here the volume is an annulus in R that extends to several kpc
  from the Sun, where the Gaia RVS completeness falls by orders of
  magnitude; a 1/completeness weight would be enormous for distant stars
  (and the shell model -- area ~ r^2 -- is wrong for an R-annulus x |z| slab
  geometry anyway). Inflating a handful of distant, large-error stars by
  factors of 10-100 would destroy the Poisson S/N and amplify their
  velocity errors. Crucially, the Gaia selection (G_RVS magnitude, colour,
  parallax S/N, RUWE) depends on POSITION and brightness, not on velocity,
  to first order. A position-dependent weight can therefore only reshape
  the Lz distribution smoothly (through the mix of R and of populations
  with different asymmetric drift); it cannot create or erase a narrow
  feature. The wavelet planes w_j (scales << the disk's Lz width) are
  insensitive to such smooth reshaping, and no absolute density is
  interpreted here. Remaining caveat: the parallax_over_error>5 cut is
  mildly velocity-dependent through distance errors, and the stellar-
  population mix is distance-dependent (the far sample is dominated by
  luminous giants, which are older and kinematically hotter); the
  parallax_over_error>10 and |z| variants are the robustness checks.

Literature markers (approximate, in THIS project's frame: R0=8.122 kpc,
astropy v_sun_phi=245.6 km/s, so vphi = -(245.6 + V_helio)):
  - project markers at R0: Hercules vphi=-185 -> Lz=-1503; Arcturus
    vphi=-130 -> Lz=-1056.
  - KB19 heliocentric V converted the same way: Arcturus V in [-127, -91]
    -> Lz in [-1256, -963]; Hercules main peak V ~ -49 -> Lz ~ -1597.
    (KB19's own tabulated Lz values use a different R0/vc, so their Lz
    numbers are not compared directly.)

Result of the first run (2026-10-23; full numbers in the console output)
  - Arcturus at the project's position (vphi=-130 -> Lz=-1056) is STILL not
    detected: 1D S_2 ~ -0.4 there, S_j<0 at j>=3 (convex wing), and no
    positive 2D region in any sample, including 0.5<|z|<2 kpc.
  - A new positive (Lz, vR) feature at Lz = -1257 kpc km/s, vR ~ 0
    (vphi ~ -155 at R0, V_helio ~ -91): +8.2 sigma at j=3 in the main sample,
    +8.4 (poe>10), +8.9 (d_sun<1 kpc), +7.7 (|z|<0.3), +6.8 even in the old
    500pc sphere when binned in Lz -- but only +2.0 when that same sphere is
    binned in vphi*R0, so working in Lz is what sharpens it. It sits at
    constant Lz across R bins and is strongest at small R (+9.7 for
    7.5<R<7.9). Position matches KB19's V~-91 'Arcturus' (their
    V-sqrt(U^2+2V^2) plane) and AF06 (V -80..-94), ~25 km/s from the
    classical/project Arcturus marker.
  - Hercules (Lz~-1595, KB19 V=-49 -> -1597), HR1614-like (-1467, vR~0),
    Hyades/Pleiades (-1825), Sirius-like (-2045) are recovered in 1D and 2D.

Run:
    python scripts/23_angular_momentum_wavelet.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pyarrow.dataset as pads
from scipy import ndimage

from _common import (OUT_DIR, PROCESSED_DIR, R0_KPC, V_SUN, a_trous, cumulative_1d_kernels,
                     dilated_b3, wavelet_pad, wavelet_variance)

R0 = R0_KPC           # kpc (_common; GALCEN_DISTANCE in scripts/11_transform_allsky.py)
V_SUN_PHI = V_SUN[1]  # km/s, solar V (_common)

# ---- samples -----------------------------------------------------------------
MAIN = "main"
SAMPLES = {
    # name: (R range kpc, |z| range kpc, parallax_over_error min, local500 flag)
    MAIN:            ((7.5, 8.7), (0.0, 1.0), 5.0, False),
    "thin |z|<0.3":  ((7.5, 8.7), (0.0, 0.3), 5.0, False),
    "thick 0.5-2":   ((7.5, 8.7), (0.5, 2.0), 5.0, False),
    "poe>10":        ((7.5, 8.7), (0.0, 1.0), 10.0, False),
    "wide R 7-9.2":  ((7.0, 9.2), (0.0, 1.0), 5.0, False),
    "local 500pc":   ((0.0, 99.0), (0.0, 99.0), 5.0, True),
}

# ---- wavelet parameters (script 19) ------------------------------------------
J_MAX = 6
DETECT_SCALES = (2, 3, 4, 5)
SIGMA_THRESHOLD = 4.0
MIN_MODEL = 25
MIN_REGION_BINS = 20        # 2D
MIN_REGION_BINS_1D = 4      # 1D: 4 contiguous 10 kpc km/s bins = 40 kpc km/s
# 1D grid
DLZ = 10.0
LZ1_RANGE = (-4500.0, 1500.0)
LZ_DISPLAY = (-2925.0, -500.0)
# 2D grid: display window + EXTRA_BINS on every side (as script 19)
LZ2_RANGE = LZ_DISPLAY
VR_RANGE = (-110.0, 110.0)
BINS_VR = 180
DVR = (VR_RANGE[1] - VR_RANGE[0]) / BINS_VR
BINS_LZ = int(round((LZ2_RANGE[1] - LZ2_RANGE[0]) / DLZ))
EXTRA_BINS = 100


def vphi_from_V(V):
    return -(V_SUN_PHI + V)


LIT_LZ = {   # label: (Lz, vR, label y-offset in points)
    "Hercules (KB19 V=-49)": (R0 * vphi_from_V(-49.0), 0.0, 14),
    "Hercules (proj. -185)": (R0 * -185.0, 0.0, -14),
    "KB19 'Arcturus' g1 / AF06 (V=-91)": (R0 * vphi_from_V(-91.0), 0.0, -26),
    "Arcturus (proj. vphi=-130)": (R0 * -130.0, 0.0, -14),
}
KB_ARCTURUS_LZ = (R0 * vphi_from_V(-91.0), R0 * vphi_from_V(-127.0))   # (-1256, -963)
ARC_WINDOW = (min(KB_ARCTURUS_LZ) - 50, max(KB_ARCTURUS_LZ) + 50)      # generous post-hoc window


# ---- a trous machinery -------------------------------------------------------
# 2D planes use _common (a_trous, wavelet_variance: identical to script 19). _common's
# separable smoothing is 2D-only, so the 1D Lz planes use the 1D analogues below.
def smooth_1d(x, k):
    return ndimage.convolve1d(x, k, mode="constant", cval=0.0)


def a_trous_1d(x, J):
    c = [x]
    for j in range(1, J + 1):
        c.append(smooth_1d(c[-1], dilated_b3(j)))
    w = [None] + [c[j - 1] - c[j] for j in range(1, J + 1)]
    return c, w


def wavelet_variance_1d(V, kernels, j):
    a, b = kernels[j - 1], kernels[j]
    return smooth_1d(V, a * a) - 2.0 * smooth_1d(V, a * b) + smooth_1d(V, b * b)


def snr_planes(H, V, transform, variance):
    pad = wavelet_pad(J_MAX)
    Hp, Vp = np.pad(H, pad), np.pad(V, pad)
    c, w = transform(Hp, J_MAX)
    assert np.isclose(c[J_MAX].sum(), Hp.sum(), rtol=1e-10), "flux not conserved"
    kernels = cumulative_1d_kernels(J_MAX)
    crop = tuple(slice(pad, pad + n) for n in H.shape)
    out = {}
    for j in range(1, J_MAX + 1):
        var = variance(Vp, kernels, j)[crop]
        cj = c[j][crop]
        with np.errstate(divide="ignore", invalid="ignore"):
            s = w[j][crop] / np.sqrt(var)
        valid = (cj >= MIN_MODEL) & np.isfinite(s)
        out[j] = (np.where(valid, s, np.nan), valid, cj)
    return out


def find_regions(snr, valid, sign, min_bins):
    mask = ((sign * np.nan_to_num(snr, nan=0.0)) > SIGMA_THRESHOLD) & valid
    labels, n = ndimage.label(mask)
    regs = []
    for rid in range(1, n + 1):
        m = labels == rid
        if m.sum() < min_bins:
            continue
        vals = np.where(m, sign * snr, -np.inf)
        pk = np.unravel_index(np.argmax(vals), vals.shape)
        regs.append({"mask": m, "peak": pk, "peak_sigma": float(sign * snr[pk]), "area": int(m.sum())})
    regs.sort(key=lambda r: -r["peak_sigma"])
    return regs


# ---- data ---------------------------------------------------------------------
def load_all():
    cols = ["R", "z", "vR", "vphi", "r_cyl_sun_pc", "parallax", "parallax_error"]
    tb = pads.dataset(PROCESSED_DIR, format="parquet").to_table(columns=cols)
    d = {c: tb[c].to_numpy() for c in cols}
    d["poe"] = d["parallax"] / d["parallax_error"]
    d["Lz"] = d["R"] * d["vphi"]          # kpc * km/s
    return d


def select(d, spec):
    (rlo, rhi), (zlo, zhi), poe_min, local = spec
    if local:
        m = d["r_cyl_sun_pc"] < 500.0
    else:
        az = np.abs(d["z"])
        m = (d["R"] >= rlo) & (d["R"] < rhi) & (az >= zlo) & (az < zhi)
    return m & (d["poe"] > poe_min)


def analyse_1d(Lz):
    nb = int(round((LZ1_RANGE[1] - LZ1_RANGE[0]) / DLZ))
    H, edges = np.histogram(Lz, bins=nb, range=LZ1_RANGE)
    H = H.astype(float)
    xc = 0.5 * (edges[:-1] + edges[1:])
    planes = snr_planes(H, H.copy(), a_trous_1d, wavelet_variance_1d)     # unweighted: V = H
    regs = {}
    for j in DETECT_SCALES:
        s, v, _ = planes[j]
        regs[j] = (find_regions(s, v, +1, MIN_REGION_BINS_1D), find_regions(s, v, -1, MIN_REGION_BINS_1D))
    return H, xc, planes, regs


def analyse_2d(Lz, vR):
    nx, ny = BINS_LZ + 2 * EXTRA_BINS, BINS_VR + 2 * EXTRA_BINS
    rng = [(LZ2_RANGE[0] - EXTRA_BINS * DLZ, LZ2_RANGE[1] + EXTRA_BINS * DLZ),
           (VR_RANGE[0] - EXTRA_BINS * DVR, VR_RANGE[1] + EXTRA_BINS * DVR)]
    H, xe, ye = np.histogram2d(Lz, vR, bins=[nx, ny], range=rng)
    planes = snr_planes(H, H.copy(), a_trous, wavelet_variance)
    win =(slice(EXTRA_BINS, EXTRA_BINS + BINS_LZ), slice(EXTRA_BINS, EXTRA_BINS + BINS_VR))
    xc = 0.5 * (xe[:-1] + xe[1:])[win[0]]
    yc = 0.5 * (ye[:-1] + ye[1:])[win[1]]
    out = {}
    for j in DETECT_SCALES:
        s, v, _ = planes[j]
        s, v = s[win], v[win]
        out[j] = (s, v, find_regions(s, v, +1, MIN_REGION_BINS), find_regions(s, v, -1, MIN_REGION_BINS))
    return H[win], xc, yc, out


def describe_1d(name, n, H, xc, planes, regs):
    print(f"\n##### 1D Lz wavelet: sample '{name}' (N={n:,}) #####")
    pk = xc[np.argmax(H)]
    print(f"  Lz histogram peak at {pk:.0f} kpc km/s (= vphi {pk/R0:.0f} km/s at R0)")
    for j in DETECT_SCALES:
        pos, neg = regs[j]
        print(f"  j={j} (~{2**j*DLZ:.0f} kpc km/s): {len(pos)} positive, {len(neg)} negative")
        for tag, rr in (("+", pos), ("-", neg)):
            for r in rr:
                i = r["peak"][0]
                lo, hi = xc[r["mask"]].min() - DLZ / 2, xc[r["mask"]].max() + DLZ / 2
                print(f"     {tag} peak {r['peak_sigma']:6.1f} sigma at Lz={xc[i]:6.0f} "
                      f"(vphi@R0 {xc[i]/R0:5.0f}), span [{lo:.0f},{hi:.0f}]")
    # post-hoc Arcturus window readout + local maxima of S_j (bump-on-a-wing test)
    box = (xc >= ARC_WINDOW[0]) & (xc <= ARC_WINDOW[1])
    print(f"  post-hoc Arcturus window Lz in [{ARC_WINDOW[0]:.0f},{ARC_WINDOW[1]:.0f}]: N={H[box].sum():,.0f}")
    for j in range(2, J_MAX + 1):
        s = planes[j][0]
        sb = s[box]
        locmax = [k for k in np.where(box)[0][1:-1] if np.isfinite(s[k]) and s[k] > s[k - 1] and s[k] > s[k + 1]]
        lm = ", ".join(f"{xc[k]:.0f}:{s[k]:+.1f}" for k in locmax) or "none"
        print(f"    j={j}: S range [{np.nanmin(sb):+.1f}, {np.nanmax(sb):+.1f}]; local maxima of S (Lz:S) {lm}")


def main():
    d = load_all()
    print(f"Full all-sky sample: {len(d['R']):,} stars")
    print(f"Conversions at R0={R0}: Arcturus vphi=-130 -> Lz={R0*-130:.0f}; Hercules vphi=-185 -> Lz={R0*-185:.0f}; "
          f"KB19 Arcturus V in [-127,-91] -> Lz in [{min(KB_ARCTURUS_LZ):.0f},{max(KB_ARCTURUS_LZ):.0f}]; "
          f"KB19 Hercules V=-49 -> Lz={R0*vphi_from_V(-49):.0f}; Sun Lz={-R0*V_SUN_PHI:.0f}")

    results1d, results2d = {}, {}
    for name, spec in SAMPLES.items():
        m = select(d, spec)
        n = int(m.sum())
        Lz, vR = d["Lz"][m], d["vR"][m]
        dsun = d["r_cyl_sun_pc"][m]
        print(f"\n=== sample '{name}': N={n:,}; d_sun median {np.median(dsun):.0f} pc, 90% {np.percentile(dsun,90):.0f} pc; "
              f"R median {np.median(d['R'][m]):.3f} kpc ===")
        results1d[name] = (n,) + analyse_1d(Lz)
        describe_1d(name, *results1d[name])
        if name in (MAIN, "thick 0.5-2", "local 500pc"):
            H2, xc2, yc2, out2 = analyse_2d(Lz, vR)
            results2d[name] = (n, H2, xc2, yc2, out2)
            print(f"  --- 2D (Lz, vR) wavelet, display window Lz {LZ_DISPLAY}, vR {VR_RANGE} ---")
            for j in DETECT_SCALES:
                s, v, pos, neg = out2[j]
                print(f"   j={j}: {len(pos)} positive, {len(neg)} negative (max S {np.nanmax(s):.1f}, min {np.nanmin(s):.1f})")
                for tag, rr in (("+", pos), ("-", neg)):
                    for r in rr:
                        ix, iy = r["peak"]
                        mx, my = np.where(r["mask"])
                        print(f"     {tag} {r['peak_sigma']:6.1f} sigma at (Lz={xc2[ix]:.0f}, vR={yc2[iy]:.0f}); "
                              f"Lz span [{xc2[mx].min():.0f},{xc2[mx].max():.0f}], vR span "
                              f"[{yc2[my].min():.0f},{yc2[my].max():.0f}], {r['area']} bins")
            Xg, Yg = np.meshgrid(xc2, yc2, indexing="ij")
            box = (Xg >= ARC_WINDOW[0]) & (Xg <= ARC_WINDOW[1]) & (np.abs(Yg) <= 30)
            parts = []
            for j in DETECT_SCALES:
                s, v = out2[j][0], out2[j][1]
                vals = s[box & v]
                parts.append(f"j={j}: " + (f"[{vals.min():+.1f},{vals.max():+.1f}]" if vals.size else "masked"))
            print("   post-hoc 2D Arcturus box (Lz window, |vR|<=30): S " + "; ".join(parts))

    # ---------------- plot ----------------
    plot_scales = (3, 4, 5)
    fig = plt.figure(figsize=(22, 15))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 0.85])

    def lit_marks(ax, twod):
        ax.axvspan(min(KB_ARCTURUS_LZ), max(KB_ARCTURUS_LZ), color="darkorange", alpha=0.10, lw=0)
        for label, (mx, my, dy) in LIT_LZ.items():
            if twod:
                ax.plot(mx, my, marker="x", color="darkorange", ms=9, mew=2)
                ax.annotate(label, (mx, my), color="saddlebrown", fontsize=7, xytext=(3, dy),
                            textcoords="offset points", ha="left")
            else:
                ax.axvline(mx, color="darkorange", ls=":", lw=1.2)
                ax.text(mx, 0.98, label, color="darkorange", fontsize=7, rotation=90, va="top", ha="right",
                        transform=ax.get_xaxis_transform())

    for row, name in enumerate((MAIN, "thick 0.5-2")):
        n, H2, xc2, yc2, out2 = results2d[name]
        ext = [xc2[0] - DLZ / 2, xc2[-1] + DLZ / 2, yc2[0] - DVR / 2, yc2[-1] + DVR / 2]
        for col, j in enumerate(plot_scales):
            ax = fig.add_subplot(gs[row, col])
            s, v, pos, neg = out2[j]
            ax.imshow(np.log1p(H2.T), origin="lower", extent=ext, aspect="auto", cmap="Greys")
            ax.contour(xc2, yc2, v.T.astype(float), levels=[0.5], colors=["0.45"], linewidths=0.8, linestyles="--")
            for i, r in enumerate(pos, 1):
                ax.contour(xc2, yc2, r["mask"].T.astype(float), levels=[0.5], colors=["red"], linewidths=1.5)
                ax.contourf(xc2, yc2, r["mask"].T.astype(float), levels=[0.5, 1.5], colors=["red"], alpha=0.25)
                ax.annotate(f"+{r['peak_sigma']:.0f}σ", (xc2[r["peak"][0]], yc2[r["peak"][1]]),
                            color="darkred", fontsize=7, fontweight="bold", ha="center", va="bottom")
            for i, r in enumerate(neg, 1):   # outline only: the disk's convex wings are one huge negative region
                ax.contour(xc2, yc2, r["mask"].T.astype(float), levels=[0.5], colors=["blue"], linewidths=0.9)
            lit_marks(ax, True)
            ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
            ax.set_xlabel("$L_z = R\\,v_\\phi$ [kpc km/s]  (prograde < 0)")
            ax.set_ylabel("$v_R$ [km/s]")
            ax.set_title(f"'{name}' N={n:,}: (Lz,vR) plane j={j} (~{2**j*DLZ:.0f} kpc km/s): "
                         f"{len(pos)} pos / {len(neg)} neg", fontsize=9)

    # bottom row: 1D Lz profiles
    ax1 = fig.add_subplot(gs[2, 0])
    for name in SAMPLES:
        n, H, xc, planes, regs = results1d[name]
        sel = (xc >= LZ_DISPLAY[0]) & (xc <= LZ_DISPLAY[1])
        ax1.plot(xc[sel], H[sel] / H[sel].max(), lw=1, label=f"{name} (N={n/1e6:.2f}M)")
    ax1.set_yscale("log"); ax1.set_ylim(1e-4, 1.5)
    lit_marks(ax1, False)
    ax1.set_xlabel("$L_z$ [kpc km/s]"); ax1.set_ylabel("normalised counts per 10 kpc km/s")
    ax1.legend(fontsize=7, loc="lower right"); ax1.set_title("1D Lz star-count density (log)", fontsize=9)

    for k, name in enumerate((MAIN, "thick 0.5-2")):
        ax = fig.add_subplot(gs[2, 1 + k])
        n, H, xc, planes, regs = results1d[name]
        sel = (xc >= LZ_DISPLAY[0]) & (xc <= LZ_DISPLAY[1])
        for j in DETECT_SCALES:
            s = planes[j][0]
            ax.plot(xc[sel], s[sel], lw=1, label=f"j={j} (~{2**j*DLZ:.0f})")
            for r in regs[j][0]:
                mm = r["mask"] & sel
                ax.fill_between(xc, SIGMA_THRESHOLD, np.where(mm, s, np.nan), color="red", alpha=0.25)
        ax.axhline(SIGMA_THRESHOLD, color="red", lw=0.8, ls="--"); ax.axhline(-SIGMA_THRESHOLD, color="blue", lw=0.8, ls="--")
        ax.set_yscale("symlog", linthresh=10)
        lit_marks(ax, False)
        ax.set_xlim(*LZ_DISPLAY)
        ax.set_xlabel("$L_z$ [kpc km/s]"); ax.set_ylabel("$S_j = w_j/\\sigma_j$ (symlog)")
        ax.legend(fontsize=7, loc="lower left")
        ax.set_title(f"1D Lz wavelet S/N, '{name}' (red fill = >4σ positive regions)", fontsize=9)

    fig.suptitle(
        "Angular-momentum-space à trous wavelet (after Kushniruk & Bensby 2019).  main: 7.5<R<8.7 kpc, |z|<1 kpc; "
        "thick: 7.5<R<8.7, 0.5<|z|<2 kpc; unweighted counts.\n"
        "Red = >4σ positive (overdensity at that scale), blue = <-4σ; dashed grey = c_j≥25 validity; "
        "orange band = KB19 Arcturus V∈[-127,-91] converted to Lz at R0; orange x/lines = literature markers at R0",
        fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_path = os.path.join(OUT_DIR, "23_angular_momentum_wavelet.png")
    fig.savefig(out_path, dpi=110)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
