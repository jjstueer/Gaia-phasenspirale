"""
Phase 4f - Spots of interest, completeness-weighted

15_spots_of_interest.py (and its k=3/4/5 variants) fit the GMM and build
the histogram directly on RAW star counts. That implicitly assumes every
star within r_cyl_sun_pc<500pc was equally likely to be detected and pass
the RVS+quality cuts -- which is false. A direct check of this sample
found shell density (count / shell-area-proxy) falling steadily from 34.8
at 0-50pc to 10.1 at 450-500pc: a real ~3.4x completeness falloff, as
expected for a magnitude-limited survey (fainter stars drop out first as
distance grows). A separate check found the Arcturus-region stars'
distance distribution is NOT skewed relative to the whole sample (median
296pc vs 306pc overall) -- so this falloff does not specifically explain
the Arcturus non-detection. But it still biases the fit in general: every
star is currently weighted "1", so the fit is dominated by the
over-represented near shells rather than reflecting the true (completeness
-corrected) local velocity distribution. That is worth fixing regardless
of whether it moves the Arcturus result.

Completeness weighting:
  1. Measure shell density in narrow (20pc) r_cyl_sun_pc shells:
     density(shell) = count(shell) / (r_outer^2 - r_inner^2)
     (the r^2 term is the shell-area proxy used throughout this project
     for a cylindrical cut, consistent with the diagnostic check above).
  2. Take the innermost, most-complete shell as the reference (completeness
     ~1 there is an assumption, not a measurement -- even the innermost
     shell is not perfectly complete, but it's the best achievable
     reference without a full luminosity-function model; see caveats).
  3. weight(star) = density(reference shell) / density(star's shell).
     Stars in thinner-sampled (farther) shells get up-weighted to
     compensate; this is the standard 1/completeness correction used for
     magnitude-limited samples (cf. the 1/Vmax method in luminosity
     function work).
  4. Use these weights in the histogram (np.histogram2d(..., weights=...))
     AND in the background model fit. sklearn's GaussianMixture has no
     native per-sample weight argument, so the model is instead fit on an
     IMPORTANCE-RESAMPLED set: stars are redrawn with replacement, with
     probability proportional to their weight, to the same total size.
     This approximates fitting the weighted distribution with an
     unweighted tool.

Caveats (in addition to all of 13/14/15's):
  - The "innermost shell = fully complete" assumption is a simplification;
    if the true completeness is still <1 even at 0-50pc, every weight here
    is systematically too small by a constant factor, which does not
    change the SHAPE of the corrected distribution (only an overall
    normalization that cancels out in the significance calculation), so
    this does not undermine the correction's qualitative effect.
  - This corrects for DISTANCE-dependent completeness only. It cannot
    correct for completeness effects that depend on velocity itself (e.g.
    if fast-moving stars are disproportionately cut by ruwe<1.4 because
    high proper motion can degrade the astrometric solution) -- that
    remains an open, unquantified caveat for this whole analysis.

Run:
    python scripts/16_spots_of_interest_weighted.py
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

N_COMPONENTS = 2   # keep at 2 for this comparison -- isolates the effect of
                    # weighting alone, see 15/15_k3/k4/k5 for the component-count trade-off
DENOISE_RADIUS = 4
DENOISE_PASSES = 2
MIN_MODEL = 25
SIGMA_THRESHOLD = 4.0
MIN_REGION_BINS = 20
RNG_SEED = 0
RESAMPLE_SIZE = 3_000_000  # importance-resample size for the weighted GMM fit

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
    reference_density = density[0]  # innermost shell, see docstring
    with np.errstate(divide="ignore", invalid="ignore"):
        shell_weight = reference_density / density
    shell_weight = np.nan_to_num(shell_weight, nan=1.0, posinf=1.0)
    print("Completeness weights by shell (reference = innermost shell):")
    for i in range(len(edges) - 1):
        print(f"  {edges[i]:.0f}-{edges[i+1]:.0f}pc: N={int(counts[i]):,}, "
              f"density={density[i]:.3f}, weight={shell_weight[i]:.2f}")
    return shell_weight[shell_idx]


def find_spots(residual: np.ndarray, sign: int, xc: np.ndarray, yc: np.ndarray):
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
        spots.append({
            "sign": sign, "area_bins": area, "peak_sigma": float(peak_sigma),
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
    print(f"\nTotal completeness-corrected weight: {total_weight:,.0f} "
          f"(vs {n:,} raw stars, effective upweighting factor {total_weight/n:.2f}x)\n")

    # Weighted histogram -- the completeness-corrected observed density.
    H, xedges, yedges = np.histogram2d(
        vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE], weights=weight,
    )
    extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]
    bin_area = (xedges[1] - xedges[0]) * (yedges[1] - yedges[0])
    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])

    # Importance-resample for the GMM fit (sklearn has no sample_weight for GaussianMixture.fit).
    rng = np.random.default_rng(RNG_SEED)
    p = weight / weight.sum()
    resample_idx = rng.choice(len(vphi), size=RESAMPLE_SIZE, replace=True, p=p)
    X_resampled = np.column_stack([vphi[resample_idx], vR[resample_idx]])

    print(f"Fitting a {N_COMPONENTS}-component Gaussian mixture on a {RESAMPLE_SIZE:,}-star "
          f"completeness-weighted resample...")
    gmm = GaussianMixture(
        n_components=N_COMPONENTS, covariance_type="full",
        max_iter=200, n_init=3, random_state=RNG_SEED,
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
    residual[M < MIN_MODEL] = np.nan

    excess_spots = find_spots(residual, +1, xc, yc)
    deficit_spots = find_spots(residual, -1, xc, yc)

    print(f"\nFound {len(excess_spots)} excess spot(s) and {len(deficit_spots)} deficit spot(s) "
          f"(>{SIGMA_THRESHOLD}-sigma, >={MIN_REGION_BINS} connected bins):")
    for i, s in enumerate(excess_spots, 1):
        print(f"  EXCESS #{i}: peak {s['peak_sigma']:.1f}-sigma at "
              f"(vphi={s['peak_vphi']:.0f}, vR={s['peak_vR']:.0f}) km/s, area={s['area_bins']} bins")
    for i, s in enumerate(deficit_spots, 1):
        print(f"  DEFICIT #{i}: peak {s['peak_sigma']:.1f}-sigma at "
              f"(vphi={s['peak_vphi']:.0f}, vR={s['peak_vR']:.0f}) km/s, area={s['area_bins']} bins")

    # Specifically re-check the Arcturus strip with the corrected weighting.
    arc_mask = (Xg > -150) & (Xg < -110)
    print(f"\nArcturus strip (vphi in [-150,-110]) after completeness correction: "
          f"weighted raw={H[arc_mask].sum():,.0f}, model={M[arc_mask].sum():,.0f}, "
          f"max significance={np.nanmax(np.where(M[arc_mask]>=MIN_MODEL, residual[arc_mask], np.nan)):.2f}")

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
        f"Spots of interest, completeness-weighted (>{SIGMA_THRESHOLD}σ, ≥{MIN_REGION_BINS} bins)\n"
        f"N={n:,} stars (weighted total {total_weight:,.0f}), r<{LOCAL_RADIUS_PC:.0f}pc",
        fontsize=10,
    )
    out_path = os.path.join(OUT_DIR, "14_spots_of_interest_weighted.png")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
