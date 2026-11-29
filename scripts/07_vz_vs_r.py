"""
Phase 2d - v_z vs. R

Same diagnostic as 06_z_vs_r.py, but for the vertical velocity v_z
instead of the height z: density "point cloud" (2D histogram) of v_z
against galactocentric radius R, with the running mean(v_z) and
+/-1 sigma(v_z) in bins of R overlaid. A flat mean near 0 km/s with
roughly constant sigma is the "boring" baseline (no streaming motion
correlated with R over this tiny range); a sloped mean here is a
different diagnostic than a sloped mean in z vs. R -- it would point to
a bulk vertical streaming motion (e.g. a breathing mode) rather than a
spatial warp.

Same streaming, two-pass, chunk-by-chunk approach as 06_z_vs_r.py (see
that script's docstring for the full rationale): never loads the whole
multi-million-row sample into one DataFrame, and uses the standard
sum(v_z) / sum(v_z^2) streaming formula for a binned mean and variance.

Data: the all-sky chunk files written by 11_transform_allsky.py, with the
explicit r_cyl_sun_pc < 500 pc local cut (see 06_z_vs_r.py for why).

Run:
    python scripts/07_vz_vs_r.py
"""
import glob
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from _common import LOCAL_RADIUS_PC, OUT_DIR, PROCESSED_DIR, R0_KPC, require_chunks

R_BINS_IMG = 150     # 2D histogram resolution (R axis)
VZ_BINS_IMG = 150    # 2D histogram resolution (v_z axis)
R_BINS_STATS = 40    # coarser R binning for the mean/sigma curve (needs enough stars per bin)

# v_z has a long tail from a relatively small number of fast-moving stars;
# clip the histogram/stats range to a percentile window so a few outliers
# don't blow up the bin width and wash out the bulk of the distribution
# (z did not need this -- it's naturally bounded by the local selection).
VZ_PERCENTILE_CLIP = 99.5


def main():
    require_chunks()
    chunk_paths = sorted(glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")))

    # --- pass 1: find the R range, and a robust (percentile-clipped) v_z range ---
    r_min, r_max = np.inf, -np.inf
    vz_abs_samples = []
    for chunk_path in chunk_paths:
        df = pd.read_parquet(chunk_path, columns=["R", "vz", "r_cyl_sun_pc"])
        df = df[df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC]
        if df.empty:
            continue
        r_min = min(r_min, df["R"].min())
        r_max = max(r_max, df["R"].max())
        vz_abs_samples.append(np.abs(df["vz"].to_numpy()))
    vz_abs_all = np.concatenate(vz_abs_samples)
    vz_clip = np.percentile(vz_abs_all, VZ_PERCENTILE_CLIP)
    del vz_abs_samples, vz_abs_all
    print(f"Local cut: r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc")
    print(f"R range: [{r_min:.4f}, {r_max:.4f}] kpc   "
          f"v_z plot range: [{-vz_clip:.2f}, {vz_clip:.2f}] km/s "
          f"({VZ_PERCENTILE_CLIP}th percentile)")

    r_edges_img = np.linspace(r_min, r_max, R_BINS_IMG + 1)
    vz_edges_img = np.linspace(-vz_clip, vz_clip, VZ_BINS_IMG + 1)
    r_edges_stats = np.linspace(r_min, r_max, R_BINS_STATS + 1)
    r_centers_stats = 0.5 * (r_edges_stats[:-1] + r_edges_stats[1:])

    H = np.zeros((R_BINS_IMG, VZ_BINS_IMG))
    count = np.zeros(R_BINS_STATS)
    sum_vz = np.zeros(R_BINS_STATS)
    sum_vz2 = np.zeros(R_BINS_STATS)

    # --- pass 2: accumulate density image + per-R-bin streaming mean/var ---
    # The |vz| < vz_clip cut is applied here as well as to the image (as 06 does
    # for z): the per-R mean/sigma then describe the same stars that are plotted,
    # so the far-tail stars clipped from the histogram do not inflate sigma_vz.
    for chunk_path in chunk_paths:
        df = pd.read_parquet(chunk_path, columns=["R", "vz", "r_cyl_sun_pc"])
        df = df[(df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC) & (df["vz"].abs() < vz_clip)]
        if df.empty:
            continue
        R = df["R"].to_numpy()
        vz = df["vz"].to_numpy()

        h, _, _ = np.histogram2d(R, vz, bins=[r_edges_img, vz_edges_img])
        H += h

        bin_idx = np.clip(np.searchsorted(r_edges_stats, R, side="right") - 1, 0, R_BINS_STATS - 1)
        count += np.bincount(bin_idx, minlength=R_BINS_STATS)
        sum_vz += np.bincount(bin_idx, weights=vz, minlength=R_BINS_STATS)
        sum_vz2 += np.bincount(bin_idx, weights=vz ** 2, minlength=R_BINS_STATS)

    n = int(H.sum())   # stars actually inside the plotted image

    mean_vz = np.divide(sum_vz, count, out=np.full_like(sum_vz, np.nan), where=count > 0)
    var_vz = np.divide(sum_vz2, count, out=np.full_like(sum_vz2, np.nan), where=count > 0) - mean_vz ** 2
    std_vz = np.sqrt(np.clip(var_vz, 0, None))

    MIN_COUNT = 50  # bins with fewer stars than this: mean/sigma too noisy to trust
    valid = count >= MIN_COUNT

    fig, ax = plt.subplots(figsize=(8, 6))
    Hm = np.ma.masked_where(H.T == 0, H.T)
    im = ax.imshow(Hm, origin="lower", aspect="auto", cmap="Greys",
                    extent=[r_edges_img[0], r_edges_img[-1], vz_edges_img[0], vz_edges_img[-1]])
    fig.colorbar(im, ax=ax, label="Sterne / Bin")

    ax.plot(r_centers_stats[valid], mean_vz[valid], color="#1f77b4", linewidth=1.8,
            label=r"Mittelwert $v_z$(R)")
    ax.fill_between(r_centers_stats[valid],
                     mean_vz[valid] - std_vz[valid],
                     mean_vz[valid] + std_vz[valid],
                     color="#1f77b4", alpha=0.2, label=r"$\pm 1\sigma$")

    ax.axvline(R0_KPC, color="#d62728", linestyle=":", linewidth=1, label=f"R_Sonne = {R0_KPC} kpc")
    ax.axhline(0, color="black", linewidth=0.6)
    ax.set_xlabel("R [kpc] (galaktozentrisch)")
    ax.set_ylabel(r"$v_z$ [km/s]")
    ax.set_title(f"$v_z$ vs. R, N = {n:,}\nDichte-Punktwolke + Mittelwert/Sigma in R-Bins "
                 f"(Bins mit < {MIN_COUNT} Sternen ausgeblendet)", fontsize=10)
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()

    out_path = os.path.join(OUT_DIR, "07_vz_vs_r.png")
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    print(f"Wrote {out_path}")

    print("Mean/sigma summary (v_z in km/s) over R bins with enough stars:")
    for r_c, m, s, c in zip(r_centers_stats[valid], mean_vz[valid], std_vz[valid], count[valid]):
        print(f"  R={r_c:.3f} kpc: mean_vz={m:7.3f} km/s, sigma_vz={s:6.3f} km/s, N={int(c):,}")


if __name__ == "__main__":
    main()
