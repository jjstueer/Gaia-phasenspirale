"""
Phase 3 - Visualization

Plots the raw (z, v_z) stellar density and the density-residual map that
reveals the phase-space spiral, using the all-sky Gaia DR3 table written by
11_transform_allsky.py (read through _common.load_local_sample).

Large-N friendly by design:
  - we bin into a 2D histogram instead of scattering every point (a raw
    scatter of hundreds of thousands to millions of points is slow to
    render and slow to open as an image), and
  - the smooth background density is estimated with a vectorized box
    blur via cumulative sums: O(pixels) per pass, independent of the
    blur radius (unlike a direct convolution, which is O(pixels * radius^2)).

The residual map uses point-antisymmetrization, the technique actually used
in the phase-spiral discovery papers: an UNDISTURBED vertical orbit is
symmetric under (z, v_z) -> (-z, -v_z) (a star's orbit is a closed loop
through the origin, so the smooth equilibrium population looks the same
rotated 180 degrees in this plane). A coherent one-sided kick breaks that
symmetry. So instead of guessing a smoothing scale for "the background"
(comparing the data to a blurred version of itself just reproduces the
peaked disk profile as a false signal -- tried that first, didn't work),
we isolate the part of the density that is NOT point-symmetric:

    A(z, v_z) = [rho(z, v_z) - rho(-z, -v_z)] / [rho(z, v_z) + rho(-z, -v_z)]

Any purely symmetric equilibrium structure cancels out exactly; what's left
is (to first order) the signature of the perturbation. Bins with too few
stars for this ratio to be statistically meaningful are masked out rather
than left to saturate the color scale with noise.

Local sample: the r_cyl_sun_pc < 500 pc cylinder (no |z| cut), the same
selection as 04/08/09. A cylinder rather than a sphere around the Sun, because
a sphere self-truncates at different |z| depending on direction (see
04_compare_selection_bias.py).

Run:
    python scripts/03_visualize.py
"""
import os

import numpy as np
import matplotlib.pyplot as plt

from _common import LOCAL_RADIUS_PC, OUT_DIR, asymmetry_map, load_local_sample

Z_RANGE_PC = 450     # plot window: +/- pc around the midplane (sample itself is r_cyl<500pc; scaled
                     # up from the original 180pc/200pc-sample ratio)
VZ_RANGE_KMS = 150   # most of the sample's v_z sits within this; wider was mostly empty-bin noise
                     # (scaled up from the original 80km/s/200pc-sample ratio)
BINS_Z = 120
BINS_VZ = 90

SMOOTH_RADIUS = 3       # light smoothing before the antisymmetric split, just to tame shot noise
MIN_PAIR_COUNT = 40     # below this many (rho + rho_flipped) stars, the ratio is too noisy to trust


def main():
    df = load_local_sample(columns=("z", "vz"))   # r_cyl_sun_pc < LOCAL_RADIUS_PC, only z and vz read

    z_pc = df["z"].to_numpy() * 1000.0
    vz = df["vz"].to_numpy()

    H, _, _ = np.histogram2d(
        z_pc, vz, bins=[BINS_Z, BINS_VZ],
        range=[[-Z_RANGE_PC, Z_RANGE_PC], [-VZ_RANGE_KMS, VZ_RANGE_KMS]],
    )
    n = int(H.sum())   # stars actually inside the plot window
    print(f"Plotting {n:,} stars in the plot window (r_cyl_sun < {LOCAL_RADIUS_PC:.0f}pc cylinder; "
          f"{len(df):,} in the sample)")
    print(f"Average stars/bin: {H.mean():.1f} (grid {BINS_Z}x{BINS_VZ})")

    fig, ax = plt.subplots(figsize=(6, 5))
    im = ax.imshow(H.T, origin="lower", aspect="auto", cmap="viridis",
                    extent=[-Z_RANGE_PC, Z_RANGE_PC, -VZ_RANGE_KMS, VZ_RANGE_KMS])
    ax.set_xlabel("z [pc]")
    ax.set_ylabel("v_z [km/s]")
    ax.set_title(f"Raw stellar density, N = {n:,}\n(Gaia DR3, r_cyl < {LOCAL_RADIUS_PC:.0f} pc, full 6D sample)")
    fig.colorbar(im, label="stars / bin")
    fig.tight_layout()
    raw_path = os.path.join(OUT_DIR, "03_raw_density.png")
    fig.savefig(raw_path, dpi=170)
    plt.close(fig)
    print(f"Wrote {raw_path}")

    _, asym, extent = asymmetry_map(
        z_pc, vz,
        z_range_pc=Z_RANGE_PC, vz_range_kms=VZ_RANGE_KMS,
        bins_z=BINS_Z, bins_vz=BINS_VZ,
        smooth_radius=SMOOTH_RADIUS, min_pair_count=MIN_PAIR_COUNT,
    )

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(color="#dddddd")  # low-count bins: gray instead of a noisy color

    # scale the colorbar to the actual spread of trustworthy residuals, not
    # to whatever extreme value shot noise produced in a single bin
    valid = asym[np.isfinite(asym)]
    vlim = np.nanpercentile(np.abs(valid), 98) if valid.size else 1.0

    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    im = ax.imshow(asym.T, origin="lower", aspect="auto", cmap=cmap,
                    vmin=-vlim, vmax=vlim, extent=extent)
    ax.set_xlabel("z [pc]")
    ax.set_ylabel("v_z [km/s]")
    ax.set_title("Phase-space asymmetry: [rho(z,vz) - rho(-z,-vz)] / [rho(z,vz) + rho(-z,-vz)]\n"
                 f"real Gaia DR3 data, N = {n:,} stars (gray = too few stars to trust)",
                 fontsize=9.5)
    fig.colorbar(im, label="asymmetry")
    fig.tight_layout()
    resid_path = os.path.join(OUT_DIR, "03_residual_spiral.png")
    fig.savefig(resid_path, dpi=170)
    plt.close(fig)
    print(f"Wrote {resid_path}")


if __name__ == "__main__":
    main()
