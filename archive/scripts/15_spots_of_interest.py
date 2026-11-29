"""
Phase 4e - Spots of interest (fixes 14_velocity_substructure_gmm.py's noise)

14_velocity_substructure_gmm.py fixed the earlier blur-subtraction method's
fundamental bug (see that script's docstring) by fitting an actual tilted
2-Gaussian model and subtracting THAT. The physics checked out (a 70/30
thin/thick disk split with textbook sigma_vphi/sigma_vR values fell out of
the fit on its own). But its residual plot had a second, smaller problem
that is fixed here:

  MISTAKE: the residual was raw_histogram - model, with NO smoothing of the
  raw histogram. At ~220x180 bins over 3.7M stars, most bins hold order-100
  counts, so plain Poisson shot noise (~10% bin-to-bin scatter) alone
  produces a speckled field of small, random "patches" that are easy to
  mistake for real structure by eye -- there was no way to tell a genuine
  multi-bin stream from a one-bin noise fluctuation just by looking.

  FIX: (1) lightly smooth the raw histogram before differencing (a small
  box-blur, radius chosen to be much narrower than any real stream's
  ~15-30 km/s width -- this suppresses single-bin shot noise without
  erasing genuine features); (2) stop relying on "look at the heatmap and
  guess" -- instead, explicitly threshold the significance map at
  SIGMA_THRESHOLD and keep only CONNECTED regions (scipy.ndimage.label)
  above MIN_REGION_BINS in area. A real stream shows up as a sizeable
  contiguous blob; leftover shot noise does not survive both the area and
  connectivity requirement. Each surviving blob is reported with its peak
  significance and (vphi, vR) location -- an objective list, not a visual
  impression.

This produces ONE plot meant to directly answer "where are the spots of
interest": the smoothed local density as a backdrop, auto-detected regions
outlined and labelled with their peak significance, and (separately,
visually distinct) the rough literature positions of Hercules/Arcturus for
comparison -- so it's clear which markers are data-driven detections and
which are literature expectations being checked against them.

Caveats carried over from 13/14 (still apply in full):
  - r_cyl_sun_pc<500pc local cut, RVS-selection effects, 2-Gaussian model
    is a simplification, sqrt(model) is a Poisson proxy not a calibrated
    test. A detected "spot" here is a statistically interesting lead, not
    a confirmed, named stream, unless it lines up with a known published
    feature.

Run:
    python scripts/15_spots_of_interest.py
"""
import glob
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage
from sklearn.mixture import GaussianMixture

from _common import box_blur

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")
os.makedirs(OUT_DIR, exist_ok=True)

LOCAL_RADIUS_PC = 500.0

VPHI_RANGE = (-360, -100)
VR_RANGE = (-110, 110)
BINS_VPHI = 220
BINS_VR = 180

N_COMPONENTS = 2
DENOISE_RADIUS = 4      # bins -- light shot-noise suppression only, see docstring
DENOISE_PASSES = 2
MIN_MODEL = 25
SIGMA_THRESHOLD = 4.0    # |significance| needed to even be considered a "spot"
MIN_REGION_BINS = 20     # connected-area floor -- filters single/few-bin noise blobs
RNG_SEED = 0

LOCAL_VCIRC = -230.0
# Rough literature positions for comparison only (see 12/13/14 for sourcing/caveats).
LIT_MARKERS = {
    "Hercules (lit. approx.)": (-185.0, 0.0),
    "Arcturus (lit. approx.)": (-130.0, 0.0),
}


def load_local_sample() -> pd.DataFrame:
    chunk_paths = sorted(glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")))
    if not chunk_paths:
        raise SystemExit(f"No transformed chunks in {PROCESSED_DIR} - run 11_transform_allsky.py first.")
    df = pd.read_parquet(PROCESSED_DIR, columns=["vR", "vphi", "r_cyl_sun_pc"])
    return df[df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC]


def find_spots(residual: np.ndarray, sign: int, xc: np.ndarray, yc: np.ndarray):
    """sign=+1 for excess (overdensity), -1 for deficit (underdensity).
    Returns a list of dicts: peak sigma, peak (vphi,vR), centroid (vphi,vR), area in bins."""
    mask = (sign * residual) > SIGMA_THRESHOLD
    mask = np.nan_to_num(mask, nan=0.0).astype(bool)
    labels, n_labels = ndimage.label(mask)
    spots = []
    for region_id in range(1, n_labels + 1):
        region_mask = labels == region_id
        area = int(region_mask.sum())
        if area < MIN_REGION_BINS:
            continue
        region_vals = np.where(region_mask, sign * residual, -np.inf)
        peak_idx = np.unravel_index(np.argmax(region_vals), region_vals.shape)
        peak_sigma = sign * residual[peak_idx]
        ix, iy = np.where(region_mask)  # axis0=vphi (xc), axis1=vR (yc) -- matches histogram2d's layout
        centroid_x = xc[ix].mean()
        centroid_y = yc[iy].mean()
        spots.append({
            "sign": sign,
            "area_bins": area,
            "peak_sigma": float(peak_sigma),
            "peak_vphi": float(xc[peak_idx[0]]),
            "peak_vR": float(yc[peak_idx[1]]),
            "centroid_vphi": float(centroid_x),
            "centroid_vR": float(centroid_y),
            "mask": region_mask,
        })
    spots.sort(key=lambda s: -s["peak_sigma"])
    return spots


def main():
    df = load_local_sample()
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.")

    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    X = np.column_stack([vphi, vR])

    print(f"Fitting a {N_COMPONENTS}-component Gaussian mixture (full covariance)...")
    gmm = GaussianMixture(
        n_components=N_COMPONENTS, covariance_type="full",
        max_iter=200, n_init=3, random_state=RNG_SEED,
    )
    gmm.fit(X)

    H, xedges, yedges = np.histogram2d(
        vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE]
    )
    extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]
    bin_area = (xedges[1] - xedges[0]) * (yedges[1] - yedges[0])
    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])

    H_denoised = box_blur(H, radius=DENOISE_RADIUS, passes=DENOISE_PASSES)

    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")
    grid_points = np.column_stack([Xg.ravel(), Yg.ravel()])
    log_dens = gmm.score_samples(grid_points)
    M = (np.exp(log_dens).reshape(Xg.shape)) * n * bin_area

    with np.errstate(divide="ignore", invalid="ignore"):
        residual = (H_denoised - M) / np.sqrt(M)
    residual[M < MIN_MODEL] = np.nan

    excess_spots = find_spots(residual, +1, xc, yc)
    deficit_spots = find_spots(residual, -1, xc, yc)

    print(f"\nFound {len(excess_spots)} excess (overdensity) spot(s) and "
          f"{len(deficit_spots)} deficit (underdensity) spot(s) "
          f"(>{SIGMA_THRESHOLD}-sigma, >={MIN_REGION_BINS} connected bins):")
    for i, s in enumerate(excess_spots, 1):
        print(f"  EXCESS #{i}: peak {s['peak_sigma']:.1f}-sigma at "
              f"(vphi={s['peak_vphi']:.0f}, vR={s['peak_vR']:.0f}) km/s, "
              f"centroid ({s['centroid_vphi']:.0f}, {s['centroid_vR']:.0f}), area={s['area_bins']} bins")
    for i, s in enumerate(deficit_spots, 1):
        print(f"  DEFICIT #{i}: peak {s['peak_sigma']:.1f}-sigma at "
              f"(vphi={s['peak_vphi']:.0f}, vR={s['peak_vR']:.0f}) km/s, "
              f"centroid ({s['centroid_vphi']:.0f}, {s['centroid_vR']:.0f}), area={s['area_bins']} bins")

    fig, ax = plt.subplots(figsize=(11, 9))
    ax.imshow(np.log1p(H_denoised.T), origin="lower", extent=extent, aspect="auto", cmap="Greys")

    cmap_excess = plt.cm.Reds
    cmap_deficit = plt.cm.Blues
    for i, s in enumerate(excess_spots, 1):
        ax.contour(s["mask"].T.astype(float), levels=[0.5], extent=extent, colors=["red"], linewidths=1.8)
        ax.contourf(s["mask"].T.astype(float), levels=[0.5, 1.5], extent=extent, colors=["red"], alpha=0.25)
        ax.annotate(
            f"#{i} +{s['peak_sigma']:.0f}σ",
            (s["peak_vphi"], s["peak_vR"]), color="darkred", fontsize=9, fontweight="bold",
            ha="center", va="bottom",
        )
    for i, s in enumerate(deficit_spots, 1):
        ax.contour(s["mask"].T.astype(float), levels=[0.5], extent=extent, colors=["blue"], linewidths=1.8)
        ax.contourf(s["mask"].T.astype(float), levels=[0.5, 1.5], extent=extent, colors=["blue"], alpha=0.25)
        ax.annotate(
            f"#{i} {s['peak_sigma']:.0f}σ",
            (s["peak_vphi"], s["peak_vR"]), color="darkblue", fontsize=9, fontweight="bold",
            ha="center", va="top",
        )

    ax.axvline(LOCAL_VCIRC, color="darkorange", ls=":", lw=1.2)
    ax.text(LOCAL_VCIRC + 3, VR_RANGE[1] - 8, "disk", color="darkorange", fontsize=8, va="top")
    for label, (mx, my) in LIT_MARKERS.items():
        ax.plot(mx, my, marker="x", color="darkorange", ms=10, mew=2)
        ax.annotate(label, (mx, my), color="darkorange", fontsize=8, xytext=(5, -12),
                    textcoords="offset points")

    ax.set_xlabel("$v_\\phi$ [km/s]  (galactocentric rotation)")
    ax.set_ylabel("$v_R$ [km/s]  (galactocentric radial)")
    ax.set_title(
        f"Spots of interest: auto-detected residual regions (>{SIGMA_THRESHOLD}σ, "
        f"≥{MIN_REGION_BINS} bins)\nred=excess, blue=deficit, orange X = literature expectation "
        f"(not a detection)\nN={n:,} stars, r<{LOCAL_RADIUS_PC:.0f}pc",
        fontsize=10,
    )

    out_path = os.path.join(OUT_DIR, "13_spots_of_interest.png")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
