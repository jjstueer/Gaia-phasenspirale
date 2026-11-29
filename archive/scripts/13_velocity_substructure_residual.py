"""
Phase 4c - Local velocity substructure via smooth-background subtraction

12_toomre_diagram.py's raw log-density map could plausibly show the broad
Gaia-Enceladus-Sausage "sausage" shape, but could NOT resolve finer
features like the Hercules or Arcturus streams: those are small (tens of
km/s wide) overdensities sitting on top of a much larger smooth velocity
ellipsoid, and they get smeared out by (a) averaging over stars at very
different distances/directions (the all-sky sample's median distance is
~1.3kpc, where differential Galactic rotation already shifts the apparent
local velocity field) and (b) simply being faint relative to the huge
central peak on a plain density plot.

This script fixes both problems the standard way local-stream studies do
(e.g. Dehnen 1998; Antoja et al. 2008; the general approach behind most
"Hercules stream" detections):

  1. Restrict to a genuinely LOCAL subsample (r_cyl_sun_pc < 500pc) so the
     velocity field isn't a blend of stars from very different Galactic
     radii/azimuths -- same spirit as the project's earlier 200pc cylinder
     cut for the phase-spiral analysis, just a wider radius since we need
     enough stars for this much higher-resolution 2D histogram.
  2. Band-pass, not high-pass: a first version of this script tried
     residual = raw - blur(raw, one radius). That is a HIGH-pass filter --
     it keeps power at every scale below the blur radius, including the
     main disk peak's own smooth curvature, so it unavoidably paints the
     peak's core as a huge "detection" (tested: >15 sigma at radius~17km/s,
     >50 sigma at radius~48km/s -- it got WORSE with a bigger radius,
     which is the signature of this being a method bug, not a tuning
     problem). The fix is a proper band-pass: Difference-of-Gaussians,
     i.e. a LIGHTLY blurred version minus a HEAVILY blurred version of the
     same histogram (both via box_blur from _common.py). That isolates
     structure whose scale sits between the two blur radii -- tuned here
     to roughly the 10-60 km/s band streams like Hercules/Arcturus
     actually occupy -- while cancelling both pixel noise (removed by the
     light blur) and the disk's own broad smooth shape (removed because
     it is present, and therefore cancels, in both the light and heavy
     blur alike).
  3. residual = (fine - coarse) / sqrt(coarse), a Poisson-style
     significance proxy. Narrow real overdensities (streams) show up as
     localized positive residual patches; narrow underdensities (gaps
     between streams) as negative patches. Bins with too few background
     counts are masked -- the significance formula is meaningless there.

Caveats (read before over-interpreting the residual map):
  - This is a crude significance proxy, not a proper statistical test
    (sqrt(smooth) is only a reasonable Poisson-noise estimate where counts
    are reasonably large; it understates true uncertainty wherever the
    smoothing itself is still picking up real large-scale structure, like
    the edge of the GES sausage, which can leak into the residual as a
    false "stream").
  - The smoothing radius is a free choice that trades resolution against
    noise -- a different radius can make a real feature more or less
    visible, or manufacture an artifact at the "wrong" scale. Treat any
    one feature here as a lead, not a detection, until checked against a
    different radius / published figures.
  - Same RVS-completeness selection caveat as every other script in this
    project: parallax_over_error>5 and ruwe<1.4 bias toward brighter,
    "easier" astrometric solutions, which is not perfectly uniform across
    velocity space (fast-moving stars can have messier astrometry).

Run:
    python scripts/13_velocity_substructure_residual.py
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
os.makedirs(OUT_DIR, exist_ok=True)

LOCAL_RADIUS_PC = 500.0  # "genuinely local" cut, see module docstring

# Zoomed around the disk peak (~-230 km/s in this project's sign convention,
# see 12_toomre_diagram.py), wide enough to comfortably fit Hercules/Arcturus.
VPHI_RANGE = (-360, -100)
VR_RANGE = (-110, 110)
BINS_VPHI = 220
BINS_VR = 180

# Difference-of-Gaussians band-pass (see docstring): FINE removes pixel
# noise only, COARSE defines the "smooth disk" being subtracted away. The
# gap between them sets which physical scales can show up as a "feature".
FINE_RADIUS = 3     # ~1 bin-width * 2*3+1 box, light noise suppression only
COARSE_RADIUS = 38  # the actual background scale being removed
SMOOTH_PASSES = 3
MIN_BACKGROUND = 25  # mask bins where the smooth background is too thin to trust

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

    ax.plot([LOCAL_VCIRC + 50, LOCAL_VCIRC + 80], [-20, 20], color="white", ls="--", lw=1.3)
    ax.text(LOCAL_VCIRC + 85, 25, "Hercules\n(approx.)", color="white", fontsize=8)

    ax.plot(LOCAL_VCIRC + 100, 0, marker="o", mfc="none", mec="white", ms=16, mew=1.3)
    ax.text(LOCAL_VCIRC + 100, -18, "Arcturus\n(approx.)", color="white", fontsize=8, ha="center")


def main():
    df = load_local_sample()
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.")
    if n < 100_000:
        print("NOTE: fairly small sample for this bin resolution -- residuals may be noisy. "
              "Re-run once the all-sky download finishes for more stars.")

    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()

    H, xedges, yedges = np.histogram2d(
        vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE]
    )
    extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]

    H_fine = box_blur(H, radius=FINE_RADIUS, passes=SMOOTH_PASSES)
    H_coarse = box_blur(H, radius=COARSE_RADIUS, passes=SMOOTH_PASSES)

    with np.errstate(divide="ignore", invalid="ignore"):
        residual = (H_fine - H_coarse) / np.sqrt(H_coarse)
    residual[H_coarse < MIN_BACKGROUND] = np.nan

    fig, axes = plt.subplots(1, 3, figsize=(21, 7))

    img0 = axes[0].imshow(np.log1p(H_fine.T), origin="lower", extent=extent, aspect="auto", cmap="magma")
    axes[0].set_title(f"Lightly-smoothed density (N={n:,}, r<{LOCAL_RADIUS_PC:.0f}pc, r={FINE_RADIUS})")
    fig.colorbar(img0, ax=axes[0], label="log(1 + count)")

    img1 = axes[1].imshow(np.log1p(H_coarse.T), origin="lower", extent=extent, aspect="auto", cmap="magma")
    axes[1].set_title(f"Smooth background being removed (box-blur r={COARSE_RADIUS})")
    fig.colorbar(img1, ax=axes[1], label="log(1 + count)")

    vmax = np.nanpercentile(np.abs(residual), 99)
    img2 = axes[2].imshow(
        residual.T, origin="lower", extent=extent, aspect="auto",
        cmap="RdBu_r", vmin=-vmax, vmax=vmax,
    )
    axes[2].set_title("Residual significance (raw - smooth) / sqrt(smooth)")
    fig.colorbar(img2, ax=axes[2], label="sigma-like")
    add_guides(axes[2])

    for ax in axes:
        ax.set_xlabel("$v_\\phi$ [km/s]")
    axes[0].set_ylabel("$v_R$ [km/s]")

    fig.suptitle(
        f"Local ({LOCAL_RADIUS_PC:.0f}pc) velocity substructure via background subtraction -- "
        "see script docstring for method and caveats",
        fontsize=10,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])

    out_path = os.path.join(OUT_DIR, "11_velocity_substructure_residual.png")
    fig.savefig(out_path, dpi=150)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
