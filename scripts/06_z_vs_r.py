"""
Phase 2c - z vs. R (disk thickness / flaring check)

Plots height above the Galactic plane (z) against galactocentric radius
(R) as a density "point cloud" (a 2D histogram, not a literal scatter --
see note below), with the running mean(z) and +/-1 sigma(z) in bins of R
overlaid. This is the standard disk-thickness diagnostic: a flat mean
near 0 with roughly constant sigma means the local disk is (locally)
untilted and not obviously flaring over this tiny R-range; a sloped mean
would indicate a warp, a trend in sigma would indicate flaring.

Why a 2D histogram instead of a literal scatter: the local sample has
millions of stars. A real scatter plot of that many points is both slow
to render and, more importantly, uninterpretable -- the points overplot
into a solid blob and you can no longer see where the density actually is
(exactly the same efficiency/legibility argument as the box-blur density
maps in 03_visualize.py). A binned density image shows the true shape of
the distribution instead of just "a lot of ink."

Streaming, two-pass, chunk-by-chunk (bounded memory -- never loads the full
multi-million-row sample into one DataFrame):
  pass 1: scan R, z chunk-by-chunk to find the actual data range.
  pass 2: accumulate a 2D histogram (for the density image) AND, per
          R-bin, running sums of count / sum(z) / sum(z^2) -- the
          standard streaming formula for a binned mean and variance,
          since sum(z) and sum(z^2) are additive across chunks.

Data: the all-sky chunk files written by 11_transform_allsky.py. The local
cut r_cyl_sun_pc < 500 pc is applied explicitly, because the all-sky table
has no built-in spatial limit (R spans the whole galaxy for halo/far-disk
stars caught by the quality cuts). Without it this would be a whole-galaxy
diagnostic instead of a local one.

Run:
    python scripts/06_z_vs_r.py
"""
import glob
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from _common import LOCAL_RADIUS_PC, OUT_DIR, PROCESSED_DIR, R0_KPC, require_chunks

R_BINS_IMG = 150    # 2D histogram resolution (R axis)
Z_BINS_IMG = 150    # 2D histogram resolution (z axis)
R_BINS_STATS = 40   # coarser R binning for the mean/sigma curve (needs enough stars per bin)

# r_cyl_sun_pc<500pc has NO z limit -- a handful of halo stars with huge
# vertical excursions (|z| up to several kpc) can pass this cut while
# still being "local" in projected R. Those are real stars, but letting
# them set the z-axis range squashes the actual local-disk structure this
# plot exists to show into a few central pixels. Clip to a percentile
# window instead (same technique 07_vz_vs_r.py already uses for v_z).
Z_PERCENTILE_CLIP = 99.5


def main():
    require_chunks()
    chunk_paths = sorted(glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")))

    # --- pass 1: find the R range and a robust (percentile-clipped) z range ---
    r_min, r_max = np.inf, -np.inf
    z_abs_samples = []
    for chunk_path in chunk_paths:
        df = pd.read_parquet(chunk_path, columns=["R", "z", "r_cyl_sun_pc"])
        df = df[df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC]
        if df.empty:
            continue
        r_min = min(r_min, df["R"].min())
        r_max = max(r_max, df["R"].max())
        z_abs_samples.append(np.abs(df["z"].to_numpy()))
    z_abs_all = np.concatenate(z_abs_samples)
    z_clip = np.percentile(z_abs_all, Z_PERCENTILE_CLIP)
    n_outliers = int((z_abs_all >= z_clip).sum())
    del z_abs_samples, z_abs_all
    print(f"Local cut: r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc")
    print(f"R range: [{r_min:.4f}, {r_max:.4f}] kpc   "
          f"z plot/stats range: [{-z_clip*1000:.0f}, {z_clip*1000:.0f}] pc "
          f"({Z_PERCENTILE_CLIP}th percentile, excludes {n_outliers:,} far-|z| outliers)")

    r_edges_img = np.linspace(r_min, r_max, R_BINS_IMG + 1)
    z_edges_img = np.linspace(-z_clip, z_clip, Z_BINS_IMG + 1)
    r_edges_stats = np.linspace(r_min, r_max, R_BINS_STATS + 1)
    r_centers_stats = 0.5 * (r_edges_stats[:-1] + r_edges_stats[1:])

    H = np.zeros((R_BINS_IMG, Z_BINS_IMG))
    count = np.zeros(R_BINS_STATS)
    sum_z = np.zeros(R_BINS_STATS)
    sum_z2 = np.zeros(R_BINS_STATS)

    # --- pass 2: accumulate density image + per-R-bin streaming mean/var ---
    # (same z_clip cut applied here, so the far-|z| outliers excluded from the
    # plot range don't also inflate the per-R-bin mean/sigma via a few
    # extreme values landing in an otherwise well-populated bin)
    for chunk_path in chunk_paths:
        df = pd.read_parquet(chunk_path, columns=["R", "z", "r_cyl_sun_pc"])
        df = df[(df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC) & (df["z"].abs() < z_clip)]
        if df.empty:
            continue
        R = df["R"].to_numpy()
        z = df["z"].to_numpy()

        h, _, _ = np.histogram2d(R, z, bins=[r_edges_img, z_edges_img])
        H += h

        bin_idx = np.clip(np.searchsorted(r_edges_stats, R, side="right") - 1, 0, R_BINS_STATS - 1)
        count += np.bincount(bin_idx, minlength=R_BINS_STATS)
        sum_z += np.bincount(bin_idx, weights=z, minlength=R_BINS_STATS)
        sum_z2 += np.bincount(bin_idx, weights=z ** 2, minlength=R_BINS_STATS)

    n = int(H.sum())   # stars actually inside the plotted image

    mean_z = np.divide(sum_z, count, out=np.full_like(sum_z, np.nan), where=count > 0)
    var_z = np.divide(sum_z2, count, out=np.full_like(sum_z2, np.nan), where=count > 0) - mean_z ** 2
    std_z = np.sqrt(np.clip(var_z, 0, None))

    MIN_COUNT = 50  # bins with fewer stars than this: mean/sigma too noisy to trust
    valid = count >= MIN_COUNT

    # convert z to pc for a more readable axis (R stays in kpc -- the two
    # axes have very different natural scales here: ~0.6 kpc in R vs
    # ~300 pc in z)
    z_edges_img_pc = z_edges_img * 1000.0
    mean_z_pc = mean_z * 1000.0
    std_z_pc = std_z * 1000.0

    fig, ax = plt.subplots(figsize=(8, 6))
    Hm = np.ma.masked_where(H.T == 0, H.T)
    im = ax.imshow(Hm, origin="lower", aspect="auto", cmap="Greys",
                    extent=[r_edges_img[0], r_edges_img[-1], z_edges_img_pc[0], z_edges_img_pc[-1]])
    fig.colorbar(im, ax=ax, label="Sterne / Bin")

    ax.plot(r_centers_stats[valid], mean_z_pc[valid], color="#d62728", linewidth=1.8,
            label="Mittelwert z(R)")
    ax.fill_between(r_centers_stats[valid],
                     mean_z_pc[valid] - std_z_pc[valid],
                     mean_z_pc[valid] + std_z_pc[valid],
                     color="#d62728", alpha=0.2, label=r"$\pm 1\sigma$")

    ax.axvline(R0_KPC, color="#1f77b4", linestyle=":", linewidth=1, label=f"R_Sonne = {R0_KPC} kpc")
    ax.axhline(0, color="black", linewidth=0.6)
    ax.set_xlabel("R [kpc] (galaktozentrisch)")
    ax.set_ylabel("z [pc] (Höhe über galaktischer Ebene)")
    ax.set_title(f"z vs. R, N = {n:,}\nDichte-Punktwolke + Mittelwert/Sigma in R-Bins "
                 f"(Bins mit < {MIN_COUNT} Sternen ausgeblendet)", fontsize=10)
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()

    out_path = os.path.join(OUT_DIR, "06_z_vs_r.png")
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    print(f"Wrote {out_path}")

    print("Mean/sigma summary (z in pc) over R bins with enough stars:")
    for r_c, m, s, c in zip(r_centers_stats[valid], mean_z_pc[valid], std_z_pc[valid], count[valid]):
        print(f"  R={r_c:.3f} kpc: mean_z={m:7.2f} pc, sigma_z={s:6.2f} pc, N={int(c):,}")


if __name__ == "__main__":
    main()
