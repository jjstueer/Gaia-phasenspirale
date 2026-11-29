"""
Phase 6 - Chemodynamical overlay: kinematics + chemistry, simultaneously

Everything in scripts 24/26/29/30 tested chemistry SEQUENTIALLY: define a
kinematic box first (from the density/wavelet maps), then check whether the
stars inside that box have distinctive [M/H] / [alpha/Fe]. That is the right
way to test one specific hypothesis, but it cannot show whether chemistry
and kinematics vary TOGETHER across the whole (vphi, vR) plane in a way that
isn't already locked into the boxes we chose. This script does the other
direction: for every star that has GSP-Spec chemistry, plot its position in
(vphi, vR) colored directly by [M/H] (and by [alpha/Fe]), with no box drawn
first. Real chemodynamical structure should show up as a spatially coherent
colour patch that lines up with (or conspicuously fails to line up with) the
density features already found, without requiring us to have pre-selected
its location.

This is NOT full chemical tagging (no orbital actions/energy, no multi-
dimensional abundance space as in H3/Naidu+2020) - it is the simplest
possible version: 2 kinematic dimensions x 1 chemistry dimension, binned
and colour-mapped. Treat it as a visual cross-check of the sequential
findings, not a new detection method.

Sample, join, and quality cuts come from _common: merge_chem(calibrated=True)
applies the DPAC calibration (Recio-Blanco et al. 2023) and quality_mask() is the
shared GSP-Spec flag cut. Only bins with >=MIN_N stars
get a colour; emptier bins are left blank (grey density backdrop shows
through) so the colour map isn't extrapolated into noise.

Run:
    python scripts/31_chemodynamical_overlay.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _common import (LOCAL_RADIUS_PC, LOCAL_VCIRC, OUT_DIR, box_blur, load_local_sample, merge_chem,
                     quality_mask)

VPHI_RANGE = (-360, -100)
VR_RANGE = (-110, 110)
BINS_VPHI = 110   # coarser than 16's 220: chemistry subsample is much smaller
BINS_VR = 90
MIN_N = 30        # minimum stars/bin to show a chemistry colour
DENSITY_SMOOTH = 2

LIT_MARKERS = {
    "Hercules": (-185.0, 0.0),
    "Arcturus (classical)": (-130.0, 0.0),
    "GES box": (-180.0, -40.0),   # centre of 25/26's (-70,50) vphi box in disk-lag frame is near here visually; see caveat in text
}


def load() -> pd.DataFrame:
    """Local r<500pc sample left-joined to DPAC-calibrated GSP-Spec chemistry."""
    kin = load_local_sample(columns=("source_id", "vR", "vphi"), radius_pc=LOCAL_RADIUS_PC)
    return merge_chem(kin, calibrated=True)


def binned_mean(vphi, vR, values, bins_vphi, bins_vr, vphi_range, vr_range, min_n):
    count, xe, ye = np.histogram2d(vphi, vR, bins=[bins_vphi, bins_vr], range=[vphi_range, vr_range])
    total, _, _ = np.histogram2d(vphi, vR, bins=[bins_vphi, bins_vr], range=[vphi_range, vr_range], weights=values)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = total / count
    mean[count < min_n] = np.nan
    return mean.T, count.T, [vphi_range[0], vphi_range[1], vr_range[0], vr_range[1]]


def main():
    print("Loading local sample and joining GSP-Spec chemistry...")
    df = load()
    good = quality_mask(df)
    print(f"Local sample: {len(df):,} stars; with usable GSP-Spec chemistry: {good.sum():,} "
          f"({100 * good.sum() / len(df):.2f}%)")

    vphi_all = df["vphi"].to_numpy()
    vR_all = df["vR"].to_numpy()

    # grey density backdrop from the FULL kinematic sample (same as 15/16/20)
    density, _, _ = np.histogram2d(vphi_all, vR_all, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE])
    density = box_blur(density, radius=DENSITY_SMOOTH, passes=2).T

    vphi_g = df.loc[good, "vphi"].to_numpy()
    vR_g = df.loc[good, "vR"].to_numpy()
    mh_g = df.loc[good, "mh_gspspec"].to_numpy()
    af_g = df.loc[good, "alphafe_gspspec"].to_numpy()

    mh_map, count_map, extent = binned_mean(vphi_g, vR_g, mh_g, BINS_VPHI, BINS_VR, VPHI_RANGE, VR_RANGE, MIN_N)
    af_map, _, _ = binned_mean(vphi_g, vR_g, af_g, BINS_VPHI, BINS_VR, VPHI_RANGE, VR_RANGE, MIN_N)

    fig, axes = plt.subplots(1, 2, figsize=(15, 6.5), sharex=True, sharey=True)

    for ax, cmap_data, title, cmap, vlim, label in [
        (axes[0], mh_map, "[M/H]", "RdYlBu_r", (-0.8, 0.4), "[M/H] (dex)"),
        (axes[1], af_map, r"[$\alpha$/Fe]", "RdYlBu_r", (-0.05, 0.25), r"[$\alpha$/Fe] (dex)"),
    ]:
        ax.imshow(np.log10(density + 1), origin="lower", extent=extent, aspect="auto",
                  cmap="Greys", alpha=0.9)
        im = ax.imshow(cmap_data, origin="lower", extent=extent, aspect="auto",
                        cmap=cmap, vmin=vlim[0], vmax=vlim[1], alpha=0.85)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(label, fontsize=9)
        ax.axvline(LOCAL_VCIRC, color="darkorange", lw=1, ls="--", alpha=0.6)
        for name, (x, y) in LIT_MARKERS.items():
            ax.plot(x, y, "+", color="black", ms=10, mew=1.5)
            ax.annotate(name, (x, y), textcoords="offset points", xytext=(5, 5), fontsize=7)
        ax.set_xlabel(r"$v_\phi$ [km/s]")
        ax.set_title(f"{title}, binned mean over bins with" + f" N>={MIN_N} chemistry stars",
                     fontsize=10)
        ax.set_xlim(*VPHI_RANGE)
        ax.set_ylim(*VR_RANGE)
    axes[0].set_ylabel(r"$v_R$ [km/s]")

    fig.suptitle(
        "Chemodynamical overlay: kinematics (vphi,vR) coloured by chemistry\n"
        f"(grey = stellar density, all {len(df):,} local stars; colour = binned mean chemistry, "
        f"{good.sum():,} stars with GSP-Spec; blank bins = too few chemistry stars)",
        fontsize=11,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    out_path = os.path.join(OUT_DIR, "31_chemodynamical_overlay.png")
    fig.savefig(out_path, dpi=150)
    print(f"Saved {out_path}")

    # quick numeric cross-check: does the Hercules region actually stand out
    # in this binned map, without having been pre-selected as a box?
    herc_mask = (vphi_g > -200) & (vphi_g < -170) & (np.abs(vR_g) < 30)
    disk_mask = (vphi_g > -245) & (vphi_g < -215) & (np.abs(vR_g) < 30)
    if herc_mask.sum() >= 10 and disk_mask.sum() >= 10:
        print(f"\nHercules strip (vphi in [-200,-170], |vR|<30): N={herc_mask.sum()}, "
              f"median [M/H]={np.median(mh_g[herc_mask]):.3f}, median [a/Fe]={np.median(af_g[herc_mask]):.3f}")
        print(f"Disk core  strip (vphi in [-245,-215], |vR|<30): N={disk_mask.sum()}, "
              f"median [M/H]={np.median(mh_g[disk_mask]):.3f}, median [a/Fe]={np.median(af_g[disk_mask]):.3f}")

    plt.close(fig)


if __name__ == "__main__":
    main()
