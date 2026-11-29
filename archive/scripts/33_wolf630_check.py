"""
Phase 5e - Closing the Wolf 630 open thread

21_hdbscan_clustering.py's agent flagged a "small cluster group ... 2-3/10
runs, tentative unchecked guess: the Wolf 630 group" -- but the raw HDBSCAN
cluster list for that run was never saved (only 5-10/10 persistence
clusters were logged/plotted; this one wasn't), so its exact centroid is
lost. Rather than re-running HDBSCAN and hoping to rediscover the same weak
2-3/10 cluster, this script does the more useful thing: take the real
literature position(s) of the Wolf 630 group and check them directly
against the TWO independent, already-validated statistical maps this
project built (28's background-subtracted contrast map, 27's bias-corrected
randomized-null significance map), exactly as 24/26 did for Arcturus/GES.

Literature Wolf 630 (U,V) positions, converted with the project's validated
formula (V=-vphi-245.6, U=-vR-12.9; checked against Hercules/Sirius/Hyades
in 24_vphi275_feature.py):
  - Eggen "classical"            (U,V)=(25,-33)   -> (vphi,vR)=(-212.6,-35.9)
  - Bobylev & Bajkova 2016 (RAVE4, arXiv:1512.08100), peak (U,V)=(30,-40)
                                                    -> (vphi,vR)=(-205.6,-42.9)
  - Antoja+ wavelet (Hipparcos, arXiv:1603.00610) "W1" (U,V)=(21,-26)
                                                    -> (vphi,vR)=(-219.6,-33.9)
  - same paper "W2"              (U,V)=(40,-24)   -> (vphi,vR)=(-221.6,-52.9)
These four estimates span vphi~(-206,-222), vR~(-34,-53) -- NOT a single
point, reflecting genuine disagreement between studies on this group's
exact centroid (a known feature of Wolf 630 in the literature, not a typo
here).

Important prior result this builds on: 28_vphi210_feature.py ALREADY
plotted these exact literature points next to the "(-210,-53) new feature"
it was chasing, and found the detected peak (-205,-73) sits 30-38 km/s from
the Wolf 630 points but only 19-23 km/s from the "horn"/Dehnen98-G6 points
-- i.e. 28 already found Wolf 630 is a WORSE match for that specific peak
than the horn/Dehnen98 identification it went with. This script checks
whether the Wolf 630 points themselves sit in a genuine excess of their
own, using the quantitative maps rather than eyeballing the 28 figure.

Method:
  1. Re-load the 2-component-GMM contrast map (H/M-1) built in 16/17/28's
     style, read the contrast directly AT each literature point (bilinear).
  2. Load 27's cached bias-corrected randomized-null maps for the E_local
     (W15) scheme (the one validated as statistically trustworthy) --
     Z and frac for the real data MINUS the same quantities for the smooth
     mock (removes the test's own residual bias) -- and read those off at
     each point too. Approximation note: 27 saved per-bin Z/frac, not the
     raw per-null aperture sums, so the small-aperture average used here is
     an approximation of 27's proper pooled-aperture z-score, not identical
     to it -- adequate for a "is there anything here at all" check, not for
     a precision measurement.
  3. No chemistry re-check in this script -- see conclusion for why.

Run:
    python scripts/33_wolf630_check.py
"""
import glob
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _common import box_blur

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")
CACHE_DIR = os.path.join(DATA_DIR, "27_randomized_null_cache")
os.makedirs(OUT_DIR, exist_ok=True)

LOCAL_RADIUS_PC = 500.0
SHELL_WIDTH_PC = 20.0
VPHI_RANGE = (-360, -100)
VR_RANGE = (-110, 110)
BINS_VPHI = 220
BINS_VR = 180
APERTURE_R = 8.0  # same radius 27 used for its targeted apertures

GALCEN_V_SUN = (12.9, 245.6, 7.78)  # from script 11, validated in 24_vphi275_feature.py


def to_vphi_vR(U, V):
    return -V - GALCEN_V_SUN[1], -U - GALCEN_V_SUN[0]


LIT_POINTS = {
    "Eggen classical (U,V)=(25,-33)": to_vphi_vR(25, -33),
    "Bobylev & Bajkova 2016, RAVE4 (30,-40)": to_vphi_vR(30, -40),
    "Antoja+ Hipparcos wavelet W1 (21,-26)": to_vphi_vR(21, -26),
    "Antoja+ Hipparcos wavelet W2 (40,-24)": to_vphi_vR(40, -24),
}

LOG_LINES = []


def log(msg=""):
    print(msg)
    LOG_LINES.append(str(msg))


def load_local_sample() -> pd.DataFrame:
    chunk_paths = sorted(glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")))
    if not chunk_paths:
        raise SystemExit(f"No transformed chunks in {PROCESSED_DIR} - run 11_transform_allsky.py first.")
    return pd.read_parquet(PROCESSED_DIR, columns=["vR", "vphi", "r_cyl_sun_pc"])


def compute_completeness_weights(r: np.ndarray) -> np.ndarray:
    edges = np.arange(0, LOCAL_RADIUS_PC + SHELL_WIDTH_PC, SHELL_WIDTH_PC)
    shell_idx = np.clip(np.digitize(r, edges) - 1, 0, len(edges) - 2)
    counts = np.bincount(shell_idx, minlength=len(edges) - 1).astype(float)
    shell_area = edges[1:] ** 2 - edges[:-1] ** 2
    density = counts / shell_area
    reference_density = density[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        shell_weight = reference_density / density
    return np.nan_to_num(shell_weight, nan=1.0, posinf=1.0)[shell_idx]


def bin_centers():
    xe = np.linspace(*VPHI_RANGE, BINS_VPHI + 1)
    ye = np.linspace(*VR_RANGE, BINS_VR + 1)
    return 0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:])


def bilinear(grid, xc, yc, x, y):
    ix = np.clip(np.searchsorted(xc, x) - 1, 0, len(xc) - 2)
    iy = np.clip(np.searchsorted(yc, y) - 1, 0, len(yc) - 2)
    fx = (x - xc[ix]) / (xc[ix + 1] - xc[ix])
    fy = (y - yc[iy]) / (yc[iy + 1] - yc[iy])
    v00, v10 = grid[ix, iy], grid[ix + 1, iy]
    v01, v11 = grid[ix, iy + 1], grid[ix + 1, iy + 1]
    return (v00 * (1 - fx) * (1 - fy) + v10 * fx * (1 - fy)
            + v01 * (1 - fx) * fy + v11 * fx * fy)


def aperture_mean(grid, xc, yc, x, y, r=APERTURE_R):
    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")
    m = np.hypot(Xg - x, Yg - y) < r
    vals = grid[m]
    vals = vals[np.isfinite(vals)]
    return float(np.nanmean(vals)) if len(vals) else np.nan


def main():
    xc, yc = bin_centers()

    # ---------------- 1. 2-component GMM contrast map (16/17/28 style) ----------------
    from sklearn.mixture import GaussianMixture

    df = load_local_sample()
    df = df[df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC]
    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    r = df["r_cyl_sun_pc"].to_numpy()
    weight = compute_completeness_weights(r)

    log(f"Local sample: {len(df):,} stars.")
    H, _, _ = np.histogram2d(vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE], weights=weight)
    H_smooth = box_blur(H, radius=4, passes=2)

    rng = np.random.default_rng(0)
    resample_idx = rng.choice(len(vphi), size=min(3_000_000, len(vphi)), replace=True,
                               p=weight / weight.sum())
    X = np.column_stack([vphi[resample_idx], vR[resample_idx]])
    gmm = GaussianMixture(n_components=2, covariance_type="full", max_iter=500, n_init=3,
                           tol=1e-7, random_state=0)
    gmm.fit(X)
    xc_g, yc_g = np.meshgrid(xc, yc, indexing="ij")
    logdens = gmm.score_samples(np.column_stack([xc_g.ravel(), yc_g.ravel()])).reshape(BINS_VPHI, BINS_VR)
    M = np.exp(logdens) * H_smooth.sum() * ((VPHI_RANGE[1] - VPHI_RANGE[0]) / BINS_VPHI) \
        * ((VR_RANGE[1] - VR_RANGE[0]) / BINS_VR)
    with np.errstate(divide="ignore", invalid="ignore"):
        contrast = H_smooth / M - 1
    contrast[M < 25] = np.nan

    # ---------------- 2. 27's bias-corrected randomized-null maps ----------------
    real_path = os.path.join(CACHE_DIR, "real_E_local_W15.npz")
    mock_path = os.path.join(CACHE_DIR, "mock_E_local_W15.npz")
    have_null = os.path.exists(real_path) and os.path.exists(mock_path)
    if have_null:
        real = np.load(real_path, allow_pickle=True)
        mock = np.load(mock_path, allow_pickle=True)
        Z_bias = real["Z"] - mock["Z"]
        frac_bias = real["frac"] - mock["frac"]
    else:
        log("WARNING: 27's cached null maps not found -- skipping that cross-check.")

    # ---------------- 3. Read off values at each literature point ----------------
    log("\nWolf 630 literature positions vs. this project's two independent maps:")
    log(f"{'position':45s} {'(vphi,vR)':>16s} {'GMM contrast':>13s} {'bias-corr frac':>15s} {'bias-corr Z':>12s}")
    for label, (x, y) in LIT_POINTS.items():
        c = bilinear(contrast, xc, yc, x, y)
        line = f"{label:45s} ({x:+6.1f},{y:+6.1f}) {c*100:>11.1f}%"
        if have_null:
            fb = aperture_mean(frac_bias, xc, yc, x, y)
            zb = aperture_mean(Z_bias, xc, yc, x, y)
            line += f" {fb*100:>13.1f}%  {zb:>11.1f}"
        log(line)

    # For comparison: the already-confirmed Hercules and the already-identified horn peak
    log("\nFor comparison, same readout at already-confirmed/identified features:")
    for label, (x, y) in [("Hercules (-192,25)", (-192.0, 25.0)), ("horn/Dehnen98-G6 peak (-205,-73)", (-205.0, -73.0)),
                           ("Arcturus classical null (-130,0)", (-130.0, 0.0))]:
        c = bilinear(contrast, xc, yc, x, y)
        line = f"{label:45s} ({x:+6.1f},{y:+6.1f}) {c*100:>11.1f}%"
        if have_null:
            fb = aperture_mean(frac_bias, xc, yc, x, y)
            zb = aperture_mean(Z_bias, xc, yc, x, y)
            line += f" {fb*100:>13.1f}%  {zb:>11.1f}"
        log(line)

    log("\nNote: 28_vphi210_feature.py's own GMM used sklearn defaults (tol=1e-3, no max_iter "
        "override) -- the UNCONVERGED setting flagged as a bug back in 16/17 and fixed with "
        "tol=1e-7, max_iter=500 ever since. This script's GMM contrast map uses the fixed "
        "settings, so it is not numerically the same background model as 28's figure, which may "
        "explain any sign/magnitude disagreement with that figure's visual impression.")

    # ---------------- plot ----------------
    extent = [VPHI_RANGE[0], VPHI_RANGE[1], VR_RANGE[0], VR_RANGE[1]]
    zoom = [-235, -185, -90, -10]
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.5))

    for ax, grid, title, vlim, cmap in [
        (axes[0], contrast, "GMM contrast H/M-1 (fixed tol=1e-7 fit)", 0.4, "RdBu_r"),
        (axes[1], (Z_bias if have_null else contrast),
         "27's bias-corrected Z (E_local W15)" if have_null else "(null maps unavailable)",
         20 if have_null else 0.4, "RdBu_r"),
    ]:
        im = ax.imshow(grid.T, origin="lower", extent=extent, aspect="auto", cmap=cmap, vmin=-vlim, vmax=vlim)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        for label, (x, y) in LIT_POINTS.items():
            ax.plot(x, y, "o", mfc="none", mec="black", ms=8, mew=1.5)
        ax.plot(-205, -73, "+", color="lime", ms=14, mew=2)
        ax.annotate("horn peak", (-205, -73), color="lime", fontsize=8, xytext=(4, 4), textcoords="offset points")
        ax.plot(-192, 25, "+", color="cyan", ms=14, mew=2)
        ax.annotate("Hercules", (-192, 25), color="cyan", fontsize=8, xytext=(4, 4), textcoords="offset points")
        ax.set_xlim(*zoom[:2]); ax.set_ylim(*zoom[2:])
        ax.set_xlabel(r"$v_\phi$ [km/s]"); ax.set_ylabel(r"$v_R$ [km/s]")
        ax.set_title(title, fontsize=10)

    fig.suptitle("Wolf 630 literature positions (black circles) vs. this project's two independent maps\n"
                 "(zoomed on the horn/Wolf-630 region; lime + = confirmed horn peak, cyan + = Hercules)",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    out_path = os.path.join(OUT_DIR, "33_wolf630_check.png")
    fig.savefig(out_path, dpi=150)
    log(f"\nSaved {out_path}")
    plt.close(fig)

    log_path = os.path.join(OUT_DIR, "33_wolf630_check_log.txt")
    with open(log_path, "w", encoding="utf-8") as f:
        f.write("\n".join(LOG_LINES) + "\n")
    print(f"\nSaved {log_path}")


if __name__ == "__main__":
    main()
