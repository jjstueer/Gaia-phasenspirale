"""
Phase 4a - Population Splitting (young/thin-disk vs. old/thick-disk)

The project plan's "Advanced Extensions" step: split the sample by stellar
population and compare how strongly each responds to the perturbation.
Younger (thin-disk) stars are dynamically "colder" (smaller velocity
dispersion) and were born more recently, so if the phase spiral really is
the ringing echo of a fairly recent (few hundred Myr) impulsive kick, the
younger population should show a CLEARER, less phase-mixed spiral than the
older population (which has had many more vertical oscillation periods to
smear the same kick out).

We don't have ages or metallicities in this sample, so we use Gaia's
bp_rp color as a standard proxy: it's not a rigorous isochrone age, but
splitting the sample at its median bp_rp gives two halves with very
different typical masses/lifetimes -- the bluer half is dominated by
higher-mass, shorter-lived (hence necessarily younger) stars, the redder
half by longer-lived, on-average-older stars. This is the same kind of
proxy used in the literature for this exact comparison (e.g. Laporte et
al. 2019, Darling & Widrow 2019).

Uses the CYLINDER-selected subsample (r_cyl_sun_pc < 500pc) rather than
the plain sphere cut, since 04_compare_selection_bias.py already showed
the sphere cut carries a real geometric selection bias that inflates the
apparent asymmetry. Both halves share one colour scale.

Data: the all-sky table written by 11_transform_allsky.py, read through
_common.load_local_sample.

Run:
    python scripts/08_population_split.py
"""
import os

import numpy as np
import matplotlib.pyplot as plt

from _common import LOCAL_RADIUS_PC, OUT_DIR, asymmetry_map, load_local_sample

RADIUS_PC = LOCAL_RADIUS_PC  # cylinder cut radius, same as 04_compare_selection_bias.py

Z_RANGE_PC = 450
VZ_RANGE_KMS = 150
BINS_Z = 100
BINS_VZ = 76
SMOOTH_RADIUS = 4       # a bit more than 03/04: each half has ~half the stars, needs more smoothing
MIN_PAIR_COUNT = 30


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
    df = load_local_sample(columns=("z", "vz", "bp_rp"), radius_pc=RADIUS_PC)
    df = df.dropna(subset=["bp_rp"])
    median_bp_rp = df["bp_rp"].median()

    young = df[df["bp_rp"] < median_bp_rp]   # bluer half -- on average younger/more massive
    old = df[df["bp_rp"] >= median_bp_rp]    # redder half -- on average older/less massive

    print(f"Cylinder sample (r_cyl < {RADIUS_PC}pc), split at median bp_rp = {median_bp_rp:.3f} mag")
    print(f"  'young/blue' half: {len(young):,} stars, bp_rp in [{young['bp_rp'].min():.2f}, {median_bp_rp:.2f})")
    print(f"  'old/red' half:    {len(old):,} stars, bp_rp in [{median_bp_rp:.2f}, {old['bp_rp'].max():.2f}]")

    H_young, asym_young, extent = asymmetry_map(
        young["z"].to_numpy() * 1000.0, young["vz"].to_numpy(),
        z_range_pc=Z_RANGE_PC, vz_range_kms=VZ_RANGE_KMS,
        bins_z=BINS_Z, bins_vz=BINS_VZ,
        smooth_radius=SMOOTH_RADIUS, min_pair_count=MIN_PAIR_COUNT,
    )
    H_old, asym_old, _ = asymmetry_map(
        old["z"].to_numpy() * 1000.0, old["vz"].to_numpy(),
        z_range_pc=Z_RANGE_PC, vz_range_kms=VZ_RANGE_KMS,
        bins_z=BINS_Z, bins_vz=BINS_VZ,
        smooth_radius=SMOOTH_RADIUS, min_pair_count=MIN_PAIR_COUNT,
    )
    n_young = int(H_young.sum())   # stars inside the plotted window
    n_old = int(H_old.sum())

    # one colour scale for both halves: 98th percentile of |asym| over both together
    both = np.concatenate([asym_young[np.isfinite(asym_young)], asym_old[np.isfinite(asym_old)]])
    vlim = np.nanpercentile(np.abs(both), 98) if both.size else 1.0

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
    im0 = _plot_panel(axes[0], asym_young, extent,
                       f"'Jung/blau' (bp_rp < {median_bp_rp:.2f}, massereicher, kurzlebiger)",
                       n_young, vlim)
    im1 = _plot_panel(axes[1], asym_old, extent,
                       f"'Alt/rot' (bp_rp >= {median_bp_rp:.2f}, massearm, langlebiger)",
                       n_old, vlim)
    fig.colorbar(im0, ax=axes[0], label="asymmetry")
    fig.colorbar(im1, ax=axes[1], label="asymmetry")
    fig.suptitle("Phase 4: Populationstrennung nach bp_rp-Farbe (Alters-Proxy)\n"
                 "Erwartung: jüngere Population zeigt schärferes/weniger verwaschenes Spiralmuster",
                 fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.92])

    out_path = os.path.join(OUT_DIR, "08_population_split.png")
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
