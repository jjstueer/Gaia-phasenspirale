"""
Phase 4g - Spots of interest, with a fractional-deviation floor to kill
core-adjacent model-mismatch artifacts

16_spots_of_interest_weighted.py's completeness-corrected residual map still
flagged several VERY strong (7-15 sigma) spots sitting immediately next to
the disk's own peak (EXCESS #1, DEFICIT #1/#2). These are not credible
substructure candidates -- they are a known artifact of using a sigma
threshold (|H-M|/sqrt(M)) alone as the detection statistic.

WHY near-peak artifacts get inflated sigma: close to the mode of the
distribution, the bin counts M are huge (the 2-Gaussian model is never a
perfect analytic match to the true, not-exactly-elliptical disk core, so
there's always SOME residual shape mismatch there). Because the Poisson
significance scales as |H-M|/sqrt(M), a merely modest FRACTIONAL mismatch
(a few percent, from the model shape just not being perfectly right at the
steepest part of the density) still produces a huge absolute sigma once M
is in the thousands -- sqrt(M) does not grow nearly as fast as M itself.
Meanwhile genuine substructure (streams) sits in the lower-count wings,
where the same sigma threshold requires a much LARGER fractional excess to
be reached.

This script adds a second, independent requirement alongside the existing
sigma threshold: the FRACTIONAL deviation |H-M|/M must also exceed
FRAC_THRESHOLD. A bin only counts as a candidate "spot" pixel if it is both
statistically significant (Poisson sense) AND a substantial relative
departure from the model (not just "high-count region, tiny % mismatch").
Checked after the fact: the previous near-core artifacts (EXCESS #1,
DEFICIT #1/#2 in script 16's output) have fractional deviations of
roughly 8-12%, while Hercules (EXCESS #2) and the Arcturus-region deficit
sit at 40-70%+ -- so this one extra criterion should cleanly separate them
without touching the physically interesting regions.

Everything else (completeness weighting, 2-component GMM background,
denoising, connected-region detection) is unchanged from script 16 -- see
that file's docstring for the full methodology and caveats, all of which
still apply.

Run:
    python scripts/17_spots_of_interest_filtered.py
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
SHELL_WIDTH_PC = 20.0

VPHI_RANGE = (-360, -100)
VR_RANGE = (-110, 110)
BINS_VPHI = 220
BINS_VR = 180

N_COMPONENTS = 2
DENOISE_RADIUS = 4
DENOISE_PASSES = 2
MIN_MODEL = 25
SIGMA_THRESHOLD = 4.0
FRAC_THRESHOLD = 0.15   # NEW: minimum |H-M|/M to count as a candidate pixel
MIN_REGION_BINS = 20
RNG_SEED = 0
RESAMPLE_SIZE = 3_000_000

LOCAL_VCIRC = -230.0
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


def compute_completeness_weights(r: np.ndarray) -> np.ndarray:
    edges = np.arange(0, LOCAL_RADIUS_PC + SHELL_WIDTH_PC, SHELL_WIDTH_PC)
    shell_idx = np.clip(np.digitize(r, edges) - 1, 0, len(edges) - 2)
    counts = np.bincount(shell_idx, minlength=len(edges) - 1).astype(float)
    shell_area = edges[1:] ** 2 - edges[:-1] ** 2
    density = counts / shell_area
    reference_density = density[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        shell_weight = reference_density / density
    shell_weight = np.nan_to_num(shell_weight, nan=1.0, posinf=1.0)
    return shell_weight[shell_idx]


def find_spots(residual: np.ndarray, frac_dev: np.ndarray, sign: int, xc: np.ndarray, yc: np.ndarray):
    mask = (sign * residual > SIGMA_THRESHOLD) & (sign * frac_dev > FRAC_THRESHOLD)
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
        peak_frac = sign * frac_dev[peak_idx]
        ix, iy = np.where(region_mask)
        spots.append({
            "sign": sign, "area_bins": area, "peak_sigma": float(peak_sigma),
            "peak_frac": float(peak_frac),
            "peak_vphi": float(xc[peak_idx[0]]), "peak_vR": float(yc[peak_idx[1]]),
            "centroid_vphi": float(xc[ix].mean()), "centroid_vR": float(yc[iy].mean()),
            "mask": region_mask,
        })
    spots.sort(key=lambda s: -s["peak_sigma"])
    return spots


def main():
    df = load_local_sample()
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.\n")

    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    r = df["r_cyl_sun_pc"].to_numpy()

    weight = compute_completeness_weights(r)
    total_weight = weight.sum()
    print(f"Total completeness-corrected weight: {total_weight:,.0f} "
          f"(vs {n:,} raw stars, effective upweighting factor {total_weight/n:.2f}x)\n")

    H, xedges, yedges = np.histogram2d(
        vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE], weights=weight,
    )
    extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]
    bin_area = (xedges[1] - xedges[0]) * (yedges[1] - yedges[0])
    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])

    rng = np.random.default_rng(RNG_SEED)
    p = weight / weight.sum()
    resample_idx = rng.choice(len(vphi), size=RESAMPLE_SIZE, replace=True, p=p)
    X_resampled = np.column_stack([vphi[resample_idx], vR[resample_idx]])

    print(f"Fitting a {N_COMPONENTS}-component Gaussian mixture on a {RESAMPLE_SIZE:,}-star "
          f"completeness-weighted resample...")
    # tol=1e-7 (vs sklearn's default 1e-3): a performance-research subagent found the
    # default stops after ~16 EM iterations, well short of convergence, and the fitted
    # component weights are seed-dependent as a result (0.24/0.30/0.37 across seeds).
    # With tol=1e-7 (~115 iterations) every seed converges to the same answer.
    gmm = GaussianMixture(
        n_components=N_COMPONENTS, covariance_type="full",
        max_iter=500, n_init=3, tol=1e-7, random_state=RNG_SEED,
    )
    gmm.fit(X_resampled)
    for k in range(N_COMPONENTS):
        mean, cov, w = gmm.means_[k], gmm.covariances_[k], gmm.weights_[k]
        print(f"  component {k}: weight={w:.3f}, mean(vphi,vR)=({mean[0]:.1f}, {mean[1]:.1f}), "
              f"sigma_vphi={np.sqrt(cov[0,0]):.1f}, sigma_vR={np.sqrt(cov[1,1]):.1f}")

    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")
    grid_points = np.column_stack([Xg.ravel(), Yg.ravel()])
    log_dens = gmm.score_samples(grid_points)
    M = np.exp(log_dens).reshape(Xg.shape) * total_weight * bin_area

    H_denoised = box_blur(H, radius=DENOISE_RADIUS, passes=DENOISE_PASSES)
    with np.errstate(divide="ignore", invalid="ignore"):
        residual = (H_denoised - M) / np.sqrt(M)
        frac_dev = (H_denoised - M) / M
    residual[M < MIN_MODEL] = np.nan
    frac_dev[M < MIN_MODEL] = np.nan

    excess_spots = find_spots(residual, frac_dev, +1, xc, yc)
    deficit_spots = find_spots(residual, frac_dev, -1, xc, yc)

    print(f"\nFound {len(excess_spots)} excess spot(s) and {len(deficit_spots)} deficit spot(s) "
          f"(>{SIGMA_THRESHOLD}-sigma AND >{FRAC_THRESHOLD*100:.0f}% fractional deviation, "
          f">={MIN_REGION_BINS} connected bins):")
    for i, s in enumerate(excess_spots, 1):
        print(f"  EXCESS #{i}: peak {s['peak_sigma']:.1f}-sigma ({s['peak_frac']*100:.0f}% frac) at "
              f"(vphi={s['peak_vphi']:.0f}, vR={s['peak_vR']:.0f}) km/s, area={s['area_bins']} bins")
    for i, s in enumerate(deficit_spots, 1):
        print(f"  DEFICIT #{i}: peak {s['peak_sigma']:.1f}-sigma ({s['peak_frac']*100:.0f}% frac) at "
              f"(vphi={s['peak_vphi']:.0f}, vR={s['peak_vR']:.0f}) km/s, area={s['area_bins']} bins")

    fig, ax = plt.subplots(figsize=(11, 9))
    ax.imshow(np.log1p(H_denoised.T), origin="lower", extent=extent, aspect="auto", cmap="Greys")
    for i, s in enumerate(excess_spots, 1):
        ax.contour(s["mask"].T.astype(float), levels=[0.5], extent=extent, colors=["red"], linewidths=1.8)
        ax.contourf(s["mask"].T.astype(float), levels=[0.5, 1.5], extent=extent, colors=["red"], alpha=0.25)
        ax.annotate(f"#{i} +{s['peak_sigma']:.0f}σ", (s["peak_vphi"], s["peak_vR"]),
                    color="darkred", fontsize=9, fontweight="bold", ha="center", va="bottom")
    for i, s in enumerate(deficit_spots, 1):
        ax.contour(s["mask"].T.astype(float), levels=[0.5], extent=extent, colors=["blue"], linewidths=1.8)
        ax.contourf(s["mask"].T.astype(float), levels=[0.5, 1.5], extent=extent, colors=["blue"], alpha=0.25)
        ax.annotate(f"#{i} {s['peak_sigma']:.0f}σ", (s["peak_vphi"], s["peak_vR"]),
                    color="darkblue", fontsize=9, fontweight="bold", ha="center", va="top")
    ax.axvline(LOCAL_VCIRC, color="darkorange", ls=":", lw=1.2)
    ax.text(LOCAL_VCIRC + 3, VR_RANGE[1] - 8, "disk", color="darkorange", fontsize=8, va="top")
    for label, (mx, my) in LIT_MARKERS.items():
        ax.plot(mx, my, marker="x", color="darkorange", ms=10, mew=2)
        ax.annotate(label, (mx, my), color="darkorange", fontsize=8, xytext=(5, -12), textcoords="offset points")
    ax.set_xlabel("$v_\\phi$ [km/s]")
    ax.set_ylabel("$v_R$ [km/s]")
    ax.set_title(
        f"Spots of interest, filtered (>{SIGMA_THRESHOLD}σ AND >{FRAC_THRESHOLD*100:.0f}% frac. deviation, "
        f"≥{MIN_REGION_BINS} bins)\nN={n:,} stars (weighted total {total_weight:,.0f}), r<{LOCAL_RADIUS_PC:.0f}pc",
        fontsize=10,
    )
    out_path = os.path.join(OUT_DIR, "15_spots_of_interest_filtered.png")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
