"""
Phase 3b - Selection-Effect Check

The Sun sits ~20.8pc above the Galactic midplane. A plain "distance < 200pc"
cut selects a SPHERE around the SUN, not around the midplane -- that sphere
self-truncates at a different |z| depending on whether you look toward z>0
or z<0, which can fake a (z, v_z) asymmetry that has nothing to do with real
disk dynamics. A CYLINDER (same 200pc radius projected onto the plane, but
unlimited in z) doesn't have that bias: every z is sampled equally regardless
of direction.

This script takes the same local sample 03_visualize.py uses and
builds the asymmetry map twice -- once with the old sphere cut, once with
the corrected cylinder cut (using r_cyl_sun_pc, computed in
11_transform_allsky.py) -- side by side, so the two can be compared directly.
Both panels share one colour scale. If the broad left/right split shrinks
under the cylinder cut while the curved spiral-like boundary persists, that's
evidence the split was (at least partly) a selection artifact while the curved
structure is real.

Data: the all-sky table written by 11_transform_allsky.py, read through
_common.load_processed (only z, vz, parallax, r_cyl_sun_pc are loaded).

Run:
    python scripts/04_compare_selection_bias.py
"""
import os

import numpy as np
import matplotlib.pyplot as plt

from _common import LOCAL_RADIUS_PC, OUT_DIR, asymmetry_map, load_processed

RADIUS_PC = LOCAL_RADIUS_PC   # same radius for both the sphere and the cylinder cut

Z_RANGE_PC = 450
VZ_RANGE_KMS = 150
BINS_Z = 120
BINS_VZ = 90
SMOOTH_RADIUS = 3
MIN_PAIR_COUNT = 40


def _plot_panel(ax, asym, extent, title, n, vlim):
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(color="#dddddd")
    im = ax.imshow(asym.T, origin="lower", aspect="auto", cmap=cmap,
                    vmin=-vlim, vmax=vlim, extent=extent)
    ax.set_xlabel("z [pc]")
    ax.set_ylabel("v_z [km/s]")
    ax.set_title(f"{title}\nN = {n:,}", fontsize=9.5)
    return im


def main():
    # all-sky table is 19.3M rows -- only pull the columns this script needs
    df = load_processed(["z", "vz", "parallax", "r_cyl_sun_pc"])
    distance_pc = 1000.0 / df["parallax"].to_numpy()

    sphere = df[distance_pc < RADIUS_PC]
    cylinder = df[df["r_cyl_sun_pc"].to_numpy() < RADIUS_PC]

    print(f"Sphere cut (d < {RADIUS_PC}pc):   {len(sphere):,} stars")
    print(f"Cylinder cut (r_cyl < {RADIUS_PC}pc): {len(cylinder):,} stars")

    H_sph, asym_sphere, extent = asymmetry_map(
        sphere["z"].to_numpy() * 1000.0, sphere["vz"].to_numpy(),
        z_range_pc=Z_RANGE_PC, vz_range_kms=VZ_RANGE_KMS,
        bins_z=BINS_Z, bins_vz=BINS_VZ,
        smooth_radius=SMOOTH_RADIUS, min_pair_count=MIN_PAIR_COUNT,
    )
    H_cyl, asym_cyl, _ = asymmetry_map(
        cylinder["z"].to_numpy() * 1000.0, cylinder["vz"].to_numpy(),
        z_range_pc=Z_RANGE_PC, vz_range_kms=VZ_RANGE_KMS,
        bins_z=BINS_Z, bins_vz=BINS_VZ,
        smooth_radius=SMOOTH_RADIUS, min_pair_count=MIN_PAIR_COUNT,
    )
    n_sph = int(H_sph.sum())   # stars inside the plotted window
    n_cyl = int(H_cyl.sum())

    # one colour scale for both panels: 98th percentile of |asym| over both together
    both = np.concatenate([asym_sphere[np.isfinite(asym_sphere)], asym_cyl[np.isfinite(asym_cyl)]])
    vlim = np.nanpercentile(np.abs(both), 98) if both.size else 1.0

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
    im0 = _plot_panel(axes[0], asym_sphere, extent,
                       f"SPHERE cut, d < {RADIUS_PC}pc\n(biased: asymmetric about the Sun, not the midplane)",
                       n_sph, vlim)
    im1 = _plot_panel(axes[1], asym_cyl, extent,
                       f"CYLINDER cut, r_cyl < {RADIUS_PC}pc\n(corrected: every z sampled equally)",
                       n_cyl, vlim)
    fig.colorbar(im0, ax=axes[0], label="asymmetry")
    fig.colorbar(im1, ax=axes[1], label="asymmetry")
    fig.suptitle("Selection-effect check: sphere vs. cylinder cut around the Sun\n"
                 "[rho(z,vz) - rho(-z,-vz)] / [rho(z,vz) + rho(-z,-vz)]  (gray = too few stars)",
                 fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.92])

    out_path = os.path.join(OUT_DIR, "04_selection_bias_comparison.png")
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
