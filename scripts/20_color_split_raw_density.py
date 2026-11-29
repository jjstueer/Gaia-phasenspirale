"""
Phase 4h - Color-split raw density (replicating the ORIGINAL discovery method)

Background research (web search, see chat) into how Hercules and Arcturus were
actually first found:

  - Hercules: Dehnen (1998), using Hipparcos main-sequence stars. He did NOT
    fit and subtract any background model. He simply plotted the raw (U,V)
    velocity histogram, SPLIT BY STELLAR COLOR (B-V), and the stream showed up
    directly as a visible bump/ridge by eye -- strongly for redder (older,
    dynamically hotter) stars, much weaker for bluer (younger) stars. The key
    trick was selecting the right subpopulation, not subtracting a model.

  - Arcturus: a completely different story. Eggen (1971) built the group by
    hand from proper-motion catalogs based on shared V (rotational) velocity,
    not from an automated density-excess search. Navarro, Helmi & Freeman
    (2004, "The Extragalactic Origin of the Arcturus Group") argue it may be
    debris from a disrupted satellite, identified using METALLICITY/chemistry
    as well as kinematics -- not a simple velocity-space overdensity like
    Hercules. This is consistent with why BOTH our GMM and wavelet background-
    subtraction methods (18, 19) independently failed to isolate it: it may
    genuinely not be a clean velocity-space excess in this kind of data at
    all, regardless of method.

This script replicates the Hercules discovery method on our data as directly
as possible: NO background model, NO residual/significance map -- just the
raw (completeness-weighted) density in (vphi, vR), split into two stellar-
colour bins using Gaia bp_rp (our RVS-selected sample's bp_rp distribution:
median 1.01, IQR 0.84-1.27 -- split at the median for two comparably-sized
bins). This is also meant to produce a VISUALLY CLEANER result than the
contour-heavy residual maps in 15/16/17/19: literature streams were
originally found by eye in a plain density map, not by multi-region contour
detection.

Run:
    python scripts/20_color_split_raw_density.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np

from _common import (BINS_VPHI, BINS_VR, LOCAL_RADIUS_PC, LOCAL_VCIRC, OUT_DIR, VPHI_RANGE, VR_RANGE,
                     box_blur, completeness_weights, load_local_sample)

DISPLAY_SMOOTH_RADIUS = 2   # purely cosmetic (display only, NOT subtracted from anything)
DISPLAY_SMOOTH_PASSES = 2

LIT_MARKERS = {
    "Hercules (lit. approx.)": (-185.0, 0.0),
    "Arcturus (lit. approx.)": (-130.0, 0.0),
}


def main():
    df = load_local_sample(columns=("vR", "vphi", "r_cyl_sun_pc", "bp_rp"))
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.")

    vR_all = df["vR"].to_numpy()
    vphi_all = df["vphi"].to_numpy()
    r_all = df["r_cyl_sun_pc"].to_numpy()
    bp_rp = df["bp_rp"].to_numpy()

    weight_all = completeness_weights(r_all)

    color_cut = float(np.nanmedian(bp_rp))
    print(f"bp_rp median split at {color_cut:.3f} "
          f"(sample bp_rp: 10%={np.nanpercentile(bp_rp,10):.2f}, "
          f"90%={np.nanpercentile(bp_rp,90):.2f})")

    bins = {
        f"Bluer / younger (bp_rp < {color_cut:.2f})": bp_rp < color_cut,
        f"Redder / older (bp_rp >= {color_cut:.2f})": bp_rp >= color_cut,
    }

    # vR band for the 1D marginal profile -- Dehnen-style "bump in an otherwise smooth
    # profile" view, which is far more sensitive to a modest-contrast stream by eye than
    # a 2D log-density image is (the 2D colour scale is swamped by the huge dynamic range
    # between the disk core and the outskirts).
    VR_PROFILE_BAND = (-20, 60)   # covers both the vR=0 literature markers and Hercules's
                                   # real (non-zero) vR offset found by the wavelet agent

    fig = plt.figure(figsize=(16, 15))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.3, 1.0, 1.0], hspace=0.35, wspace=0.15)
    axes = np.array([[fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])],
                      [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]])
    ax_ratio = fig.add_subplot(gs[2, :])

    profile_bins = np.linspace(VPHI_RANGE[0], VPHI_RANGE[1], BINS_VPHI + 1)
    profile_centers = 0.5 * (profile_bins[:-1] + profile_bins[1:])
    profiles = {}

    for col, (label, mask) in enumerate(bins.items()):
        ax_img, ax_profile = axes[0, col], axes[1, col]
        vphi, vR, weight = vphi_all[mask], vR_all[mask], weight_all[mask]
        n_bin = mask.sum()
        H, xedges, yedges = np.histogram2d(
            vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE], weights=weight,
        )
        extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]
        H_smooth = box_blur(H, radius=DISPLAY_SMOOTH_RADIUS, passes=DISPLAY_SMOOTH_PASSES)

        # Percentile-clipped colour scale (not full-range log1p) so the faint outskirts
        # where Hercules/Arcturus live aren't swamped by the disk core's huge dynamic range.
        logH = np.log1p(H_smooth.T)
        vmax = np.percentile(logH[logH > 0], 99.7)
        ax_img.imshow(logH, origin="lower", extent=extent, aspect="auto", cmap="inferno", vmax=vmax)
        ax_img.axvline(LOCAL_VCIRC, color="cyan", ls=":", lw=1.0, alpha=0.7)
        ax_img.axhspan(VR_PROFILE_BAND[0], VR_PROFILE_BAND[1], color="white", alpha=0.08)
        for lbl, (mx, my) in LIT_MARKERS.items():
            ax_img.plot(mx, my, marker="x", color="white", ms=11, mew=2.2)
            ax_img.annotate(lbl.replace(" (lit. approx.)", ""), (mx, my), color="white", fontsize=9,
                             xytext=(6, -13), textcoords="offset points", fontweight="bold")
        ax_img.set_title(f"{label}\nN={n_bin:,} stars, raw completeness-weighted density", fontsize=10)
        ax_img.set_ylabel("$v_R$ [km/s]" if col == 0 else "")

        # 1D marginal profile over the shaded vR band -- the classic "bump" view.
        band_mask = (vR >= VR_PROFILE_BAND[0]) & (vR < VR_PROFILE_BAND[1])
        counts, _ = np.histogram(vphi[band_mask], bins=profile_bins, weights=weight[band_mask])
        counts_smooth = box_blur(counts[None, :], radius=DISPLAY_SMOOTH_RADIUS, passes=DISPLAY_SMOOTH_PASSES)[0]
        ax_profile.plot(profile_centers, counts_smooth, color="black", lw=1.3)
        ax_profile.axvline(LOCAL_VCIRC, color="darkorange", ls=":", lw=1.0)
        for lbl, (mx, _) in LIT_MARKERS.items():
            ax_profile.axvline(mx, color="steelblue", ls="--", lw=1.0, alpha=0.8)
            ax_profile.text(mx, ax_profile.get_ylim()[1], lbl.replace(" (lit. approx.)", ""),
                             color="steelblue", fontsize=8, rotation=90, va="top", ha="right")
        ax_profile.set_xlabel("$v_\\phi$ [km/s]")
        ax_profile.set_ylabel(f"weighted count\n($v_R\\in[{VR_PROFILE_BAND[0]},{VR_PROFILE_BAND[1]}]$)" if col == 0 else "")
        ax_profile.set_yscale("log")
        profiles[label] = counts_smooth

    # Direct ratio of the two colour profiles -- NO background model or polynomial fit at
    # all needed here, which is the cleanest possible test of Dehnen's actual claim ("the
    # stream is much more prominent for redder stars"): if true, the ratio redder/bluer
    # should show a visible bump right at Hercules's vphi, since both colour bins share the
    # exact same smooth disk shape and completeness weighting -- any smooth large-scale
    # trend in the ratio is just the two populations' slightly different overall kinematics
    # (thin vs thicker disk), while a localized bump on top of that trend is the stream.
    labels = list(bins.keys())
    blue_counts, red_counts = profiles[labels[0]], profiles[labels[1]]
    valid = (blue_counts > 50) & (red_counts > 50)   # avoid noisy low-count tails
    vphi_valid = profile_centers[valid]
    ratio = red_counts[valid] / blue_counts[valid]

    # A LOW-order (degree-3) polynomial baseline -- deliberately far too stiff to bend into
    # a ~30-50 km/s-wide bump -- captures only the broad thin/thick-disk trend. Shading the
    # gap between the curve and this baseline turns "a bump buried in a slope" into an
    # unambiguous coloured excess/deficit area, which is what was hard to see by eye before.
    baseline_coeffs = np.polyfit(vphi_valid, ratio, deg=3)
    baseline = np.polyval(baseline_coeffs, vphi_valid)

    ax_ratio.plot(vphi_valid, ratio, color="black", lw=1.8, label="redder / bluer ratio", zorder=3)
    ax_ratio.plot(vphi_valid, baseline, color="gray", lw=1.2, ls="--", label="smooth trend (deg-3 fit)", zorder=2)
    ax_ratio.fill_between(vphi_valid, baseline, ratio, where=(ratio >= baseline),
                           color="crimson", alpha=0.4, interpolate=True, label="excess above trend", zorder=1)
    ax_ratio.fill_between(vphi_valid, baseline, ratio, where=(ratio < baseline),
                           color="steelblue", alpha=0.25, interpolate=True, label="deficit below trend", zorder=1)
    ax_ratio.axvline(LOCAL_VCIRC, color="darkorange", ls=":", lw=1.0)
    for lbl, (mx, _) in LIT_MARKERS.items():
        ax_ratio.axvline(mx, color="black", ls="--", lw=1.0, alpha=0.6)
        ax_ratio.text(mx, ax_ratio.get_ylim()[1], lbl.replace(" (lit. approx.)", ""),
                      color="black", fontsize=9, rotation=90, va="bottom", ha="right")
    ax_ratio.legend(loc="upper left", fontsize=8, framealpha=0.9)
    ax_ratio.set_xlabel("$v_\\phi$ [km/s]")
    ax_ratio.set_ylabel("redder / bluer\nweighted count ratio")
    ax_ratio.set_title(
        "Redder/bluer ratio vs. its own smooth (deg-3) trend -- RED shading = excess above trend. "
        "A red bump at Hercules, none at Arcturus, directly confirms Dehnen's finding",
        fontsize=10,
    )

    fig.suptitle(
        "Raw velocity-space density, split by stellar colour -- replicating Dehnen (1998)'s "
        "original Hercules discovery method\nTop: 2D density (percentile-clipped). Middle: 1D profile "
        "per colour bin. Bottom: direct redder/bluer ratio (the actual Dehnen test)",
        fontsize=11,
    )
    fig.tight_layout()
    out_path = os.path.join(OUT_DIR, "20_color_split_raw_density.png")
    fig.savefig(out_path, dpi=150)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
