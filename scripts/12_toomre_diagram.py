"""
Phase 4b - Velocity-space substructure hunting (Toomre-diagram analogue)

Looks for known Milky Way merger/accretion debris in the all-sky RVS
sample using galactocentric cylindrical velocities (vR, vphi, vz) computed
by 11_transform_allsky.py. This is the galactocentric analogue of the
classic heliocentric "Toomre diagram" (sqrt(U^2+W^2) vs V in the Local
Standard of Rest): instead of a flat local U,V,W approximation -- which
only holds a few hundred pc from the Sun -- we use the exact galactocentric
velocity components already computed for every star, which stays correct
out to the few-kpc distances this all-sky sample actually reaches.

What we're looking for (literature-approximate, NOT precisely calibrated
against this specific sample -- these are rough centroids/shapes to guide
the eye, not a fit):
  - The bulk thin/thick disk: a tight, roughly Gaussian clump near
    vR~0, vphi~ the local circular speed (~220-240 km/s).
  - Gaia-Enceladus-Sausage (GES): the debris of a ~1:5 merger ~8-10 Gyr
    ago (Helmi et al. 2018, Belokurov et al. 2018). Famous for its
    "sausage" shape: very large |vR| spread (highly radial, eccentric
    orbits) at low-to-moderate vphi (weakly prograde to retrograde,
    i.e. well below the disk's rotation speed). This is the dominant
    halo substructure in the solar neighbourhood by star count.
  - Hercules stream: linked to the Galactic bar's outer Lindblad
    resonance (not an accretion event). Shows as a clump/overdensity
    offset to LOWER vphi than the disk by roughly 40-50 km/s, with a
    visible vR-vphi correlation (a tilted streak rather than a round
    blob).
  - Arcturus stream: debris (possibly a disrupted satellite or a
    resonance feature -- still debated) offset to lower vphi than the
    disk by roughly 100 km/s, forming a smaller, more compact clump
    than GES.
These reference numbers are deliberately drawn as wide, dashed guide
regions, not sharp boxes -- the point is to see whether this sample's
density map has corresponding real features at roughly the right place,
not to claim a precise measurement.

Caveats (same spirit as the rest of this project -- report what's
actually seen, not what the plan expects to find):
  - This script may run on a PARTIAL sample if 10_query_gaia_allsky.py's
    download is still in progress -- check the printed row count against
    the full expected ~19.3M and re-run later for the complete picture.
  - The RVS selection (radial_velocity IS NOT NULL) combined with
    parallax_over_error>5 biases toward brighter, closer, or kinematically
    "easier" stars (fast-moving halo stars can have larger proper-motion
    uncertainties). This is a real, unquantified selection effect on top
    of the astrophysical signal.
  - No binary/multiplicity, extinction, or quality cut beyond what
    10_query_gaia_allsky.py already applies (ruwe<1.4, radial_velocity_error<5).

Run:
    python scripts/12_toomre_diagram.py
"""
import os

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np

from _common import LOCAL_VCIRC, OUT_DIR, load_processed

EXPECTED_TOTAL_ROWS = 19_320_674  # measured via a live TAP COUNT, see 10_query_gaia_allsky.py docstring

# Plot ranges
VPHI_RANGE = (-400, 400)
VR_RANGE = (-250, 250)
VZ_RANGE = (-200, 200)
BINS = 300

# Rough literature guide regions (km/s) -- see module docstring for sources/caveats.
#
# Sign convention note: astropy's Galactocentric frame (used by
# 11_transform_allsky.py) has the Milky Way rotating CLOCKWISE as seen from
# the north Galactic pole, so Lz = x*vy - y*vx (and therefore our vphi) is
# NEGATIVE for ordinary prograde disk rotation -- confirmed by this
# project's own earlier 300pc-sample run, which measured a mean vphi of
# about -223 km/s for disk stars near the Sun. This is the OPPOSITE sign
# from the traditional heliocentric "V" used in most Toomre-diagram papers
# (where the disk sits at V~+220-240). All guide markers below are placed
# in OUR sign convention (mirrored from the literature's). LOCAL_VCIRC
# (-230 km/s, from _common) is the adopted local circular speed in this convention.


def density_hist2d(ax, x, y, xrange, yrange, bins, xlabel, ylabel, title):
    """Log-scaled 2D density panel. Returns (image, number of stars inside the plotted range)."""
    h, xedges, yedges = np.histogram2d(x, y, bins=bins, range=[xrange, yrange])
    # log1p so the huge disk peak doesn't swamp the much sparser substructure
    img = ax.imshow(
        np.log1p(h.T),
        origin="lower",
        extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
        aspect="auto",
        cmap="magma",
    )
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    return img, int(h.sum())


def main():
    df = load_processed(["vR", "vphi", "vz", "r_cyl_sun_pc"])
    n = len(df)
    frac = n / EXPECTED_TOTAL_ROWS
    print(f"Loaded {n:,} stars from the all-sky table "
          f"({frac*100:.1f}% of the expected full all-sky sample of {EXPECTED_TOTAL_ROWS:,}).")
    if frac < 0.999:
        print("NOTE: this is a PARTIAL sample -- the all-sky download may still be running. "
              "Re-run this script later for the complete picture.")

    median_dist_pc = df["r_cyl_sun_pc"].median()
    print(f"Median heliocentric cylindrical distance: {median_dist_pc:.0f} pc "
          f"(sanity check on how 'local' this RVS-selected sample actually is).")

    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    vz = df["vz"].to_numpy()

    fig, axes = plt.subplots(1, 2, figsize=(16, 7.5))

    img0, n_a = density_hist2d(
        axes[0], vphi, vR, VPHI_RANGE, VR_RANGE, BINS,
        "$v_\\phi$ [km/s]  (galactocentric rotation)",
        "$v_R$ [km/s]  (galactocentric radial)",
        "Galactocentric Toomre-analogue: $v_R$ vs $v_\\phi$",
    )
    fig.colorbar(img0, ax=axes[0], label="log(1 + count)")

    # Guide regions (dashed ellipses / boxes) -- rough literature centroids, see docstring.
    axes[0].axvline(LOCAL_VCIRC, color="cyan", ls=":", lw=1, alpha=0.6)
    axes[0].text(LOCAL_VCIRC + 5, VR_RANGE[1] - 20, "disk\n(~v_circ)", color="cyan", fontsize=8, va="top")

    ges_ellipse = Ellipse(
        (-20, 0), width=260, height=380, fill=False, edgecolor="lime", ls="--", lw=1.5)
    axes[0].add_patch(ges_ellipse)
    axes[0].text(-20, 190, "Gaia-Enceladus-\nSausage (approx.)", color="lime", fontsize=8, ha="center")

    axes[0].plot([LOCAL_VCIRC + 50, LOCAL_VCIRC + 80], [-40, 40], color="orange", ls="--", lw=1.5)
    axes[0].text(LOCAL_VCIRC + 95, 50, "Hercules\n(approx.)", color="orange", fontsize=8, ha="center")

    axes[0].plot(LOCAL_VCIRC + 100, 0, marker="o", mfc="none", mec="yellow", ms=18, mew=1.5)
    axes[0].text(LOCAL_VCIRC + 100, -25, "Arcturus\n(approx.)", color="yellow", fontsize=8, ha="center")

    img1, n_b = density_hist2d(
        axes[1], vphi, vz, VPHI_RANGE, VZ_RANGE, BINS,
        "$v_\\phi$ [km/s]  (galactocentric rotation)",
        "$v_z$ [km/s]  (galactocentric vertical)",
        "$v_z$ vs $v_\\phi$",
    )
    fig.colorbar(img1, ax=axes[1], label="log(1 + count)")
    axes[1].axvline(LOCAL_VCIRC, color="cyan", ls=":", lw=1, alpha=0.6)

    fig.suptitle(
        f"All-sky RVS sample ({frac*100:.0f}% of full download): N={n_a:,} stars in the vR-vphi panel, "
        f"N={n_b:,} in the vz-vphi panel -- guide regions are rough literature approximations, "
        "not fits (see script docstring)",
        fontsize=10,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])

    out_path = os.path.join(OUT_DIR, "12_toomre_diagram_allsky.png")
    fig.savefig(out_path, dpi=150)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
