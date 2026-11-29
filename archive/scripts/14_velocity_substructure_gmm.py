"""
Phase 4d - Local velocity substructure via a fitted smooth background model

13_velocity_substructure_residual.py tried removing the "background" with a
box-blur (both a single wide blur, and then a Difference-of-Gaussians
band-pass). Both failed the same way: a huge, implausible (>15 to >50
sigma) "detection" sitting right on top of the main disk peak, growing
WORSE with a wider smoothing radius. That is the signature of a method
bug, not a tuning problem: the real local velocity distribution is a
SINGLE smooth, continuously-curved, TILTED blob (disk stars have a known
"vertex deviation" -- their vR-vphi velocity ellipsoid is not aligned with
the vR/vphi axes), and no isotropic, axis-aligned blur of any radius can
match that shape. Subtracting a mismatched blur just re-detects the peak's
own real shape as a fake "stream".

The fix used here is the standard one from the actual stream-detection
literature (Dehnen 1998; Famaey et al. 2005; and the general approach
behind most Hercules/Arcturus work): fit an explicit smooth PARAMETRIC
model -- a Gaussian mixture, allowed full (tilted) covariance per
component -- to the (vR, vphi) distribution, and subtract THAT. Unlike a
blur, a fitted tilted Gaussian mixture can actually match the disk
population's real elongated, tilted shape, so what is left over should be
the genuine non-Gaussian structure (streams, moving groups) instead of
just the fit's own shape-mismatch error.

Why only 2 components (thin + thick disk), not more: adding components
until the fit looks "good" would let the model start eating the very
features we're trying to detect (Hercules/Arcturus are a few percent of
the local sample each -- a GMM with enough components WILL find them if
asked to). Two components is the minimal, standard choice for "the smooth
disk population" and is fit on a star-by-star basis (not on the binned
histogram), via sklearn's GaussianMixture (EM algorithm).

Caveats:
  - Same local-sample (r_cyl_sun_pc<500pc) and RVS-selection caveats as
    13_velocity_substructure_residual.py.
  - A 2-Gaussian fit is still a simplification; the thick disk in
    particular is not perfectly Gaussian (it has its own asymmetric drift
    and a non-trivial tail toward GES). Any residual feature should be
    checked against what's known to be real (Hercules has been
    independently confirmed many times since Dehnen 1998; treat anything
    NOT matching a known, published feature with real suspicion first).
  - This is still a significance PROXY (Poisson sqrt(model), not a proper
    likelihood-ratio test), so treat sigma-like values as indicative, not
    a calibrated detection threshold.

Run:
    python scripts/14_velocity_substructure_gmm.py
"""
import glob
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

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

N_COMPONENTS = 2       # thin disk + thick disk -- see docstring for why not more
MIN_MODEL = 25          # mask bins where the fitted model predicts too few stars to trust
RNG_SEED = 0

LOCAL_VCIRC = -230.0


def load_local_sample() -> pd.DataFrame:
    chunk_paths = sorted(glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")))
    if not chunk_paths:
        raise SystemExit(f"No transformed chunks in {PROCESSED_DIR} - run 11_transform_allsky.py first.")
    df = pd.read_parquet(PROCESSED_DIR, columns=["vR", "vphi", "r_cyl_sun_pc"])
    return df[df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC]


def add_guides(ax):
    ax.axvline(LOCAL_VCIRC, color="cyan", ls=":", lw=1, alpha=0.7)
    ax.text(LOCAL_VCIRC + 3, VR_RANGE[1] - 8, "disk", color="cyan", fontsize=8, va="top")

    ax.plot([LOCAL_VCIRC + 50, LOCAL_VCIRC + 80], [-20, 20], color="black", ls="--", lw=1.3)
    ax.text(LOCAL_VCIRC + 85, 25, "Hercules\n(approx.)", color="black", fontsize=8)

    ax.plot(LOCAL_VCIRC + 100, 0, marker="o", mfc="none", mec="black", ms=16, mew=1.3)
    ax.text(LOCAL_VCIRC + 100, -18, "Arcturus\n(approx.)", color="black", fontsize=8, ha="center")


def main():
    df = load_local_sample()
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.")

    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    X = np.column_stack([vphi, vR])  # (N, 2), fit in (vphi, vR) order to match plot axes

    print(f"Fitting a {N_COMPONENTS}-component Gaussian mixture (full covariance) "
          f"to {n:,} stars (EM, may take a minute)...")
    gmm = GaussianMixture(
        n_components=N_COMPONENTS, covariance_type="full",
        max_iter=200, n_init=3, random_state=RNG_SEED,
    )
    gmm.fit(X)
    for k in range(N_COMPONENTS):
        mean = gmm.means_[k]
        cov = gmm.covariances_[k]
        weight = gmm.weights_[k]
        print(f"  component {k}: weight={weight:.3f}, mean(vphi,vR)=({mean[0]:.1f}, {mean[1]:.1f}), "
              f"sigma_vphi={np.sqrt(cov[0,0]):.1f}, sigma_vR={np.sqrt(cov[1,1]):.1f}, "
              f"cov(vphi,vR)={cov[0,1]:.1f}")

    H, xedges, yedges = np.histogram2d(
        vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE]
    )
    extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]
    bin_area = (xedges[1] - xedges[0]) * (yedges[1] - yedges[0])

    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])
    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")
    grid_points = np.column_stack([Xg.ravel(), Yg.ravel()])

    log_dens = gmm.score_samples(grid_points)  # log probability density
    model_density = np.exp(log_dens).reshape(Xg.shape)
    M = model_density * n * bin_area  # expected COUNT per bin under the fitted model

    with np.errstate(divide="ignore", invalid="ignore"):
        residual = (H - M) / np.sqrt(M)
    residual[M < MIN_MODEL] = np.nan

    fig, axes = plt.subplots(1, 3, figsize=(21, 7))

    img0 = axes[0].imshow(np.log1p(H.T), origin="lower", extent=extent, aspect="auto", cmap="magma")
    axes[0].set_title(f"Raw local density (N={n:,}, r<{LOCAL_RADIUS_PC:.0f}pc)")
    fig.colorbar(img0, ax=axes[0], label="log(1 + count)")

    img1 = axes[1].imshow(np.log1p(M.T), origin="lower", extent=extent, aspect="auto", cmap="magma")
    axes[1].set_title(f"Fitted {N_COMPONENTS}-Gaussian model (tilted, EM-fit)")
    fig.colorbar(img1, ax=axes[1], label="log(1 + expected count)")

    vmax = np.nanpercentile(np.abs(residual), 99.5)
    img2 = axes[2].imshow(
        residual.T, origin="lower", extent=extent, aspect="auto",
        cmap="RdBu_r", vmin=-vmax, vmax=vmax,
    )
    axes[2].set_title("Residual significance (raw - model) / sqrt(model)")
    fig.colorbar(img2, ax=axes[2], label="sigma-like")
    add_guides(axes[2])

    for ax in axes:
        ax.set_xlabel("$v_\\phi$ [km/s]")
    axes[0].set_ylabel("$v_R$ [km/s]")

    fig.suptitle(
        f"Local ({LOCAL_RADIUS_PC:.0f}pc) velocity substructure via fitted {N_COMPONENTS}-Gaussian "
        "background subtraction -- see script docstring for method and caveats",
        fontsize=10,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])

    out_path = os.path.join(OUT_DIR, "12_velocity_substructure_gmm.png")
    fig.savefig(out_path, dpi=150)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
