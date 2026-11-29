"""
Phase 5 - Density-based clustering (HDBSCAN) of the local velocity plane,
with NO background model at all.

Every previous substructure search in this project (13-20) used a
"fit a smooth background, inspect the residual" paradigm, whose structural
weakness is that a background flexible enough to follow the true disk shape
can also absorb real substructure. This script sidesteps that entirely:
HDBSCAN (Campello+2013; the clustering engine behind e.g. Lovdal+2022's
comoving-group significance framework) builds the hierarchical tree of
density level sets directly from the star-level (vphi, vR) data via
mutual-reachability distances and reports over-dense, saddle-separated
clumps. There is no assumed background shape.

Implementation notes / trade-offs:
  - Library: the `hdbscan` package (McInnes+2017), NOT sklearn.cluster.HDBSCAN.
    sklearn 1.9's implementation builds the MST with an O(N^2) Prim's
    algorithm (no Boruvka/dual-tree), which is intractable beyond ~1e5
    points; `hdbscan`'s boruvka_kdtree runs ~1e6 2D points in ~1.5-2 min.
  - Neither implementation accepts per-sample weights, so -- exactly as in
    16 -- the completeness-weighted distribution is represented by an
    IMPORTANCE RESAMPLE (with replacement, p ~ completeness weight) of
    N_RESAMPLE stars. Each draw gets a tiny Gaussian jitter (JITTER_KMS,
    well below Gaia RVS velocity errors) so that repeated draws of the same
    star do not create exact-duplicate points, which HDBSCAN would see as
    artificial zero-distance micro-clumps.
  - Cluster-selection mode: with the default 'eom' selection the WHOLE disk
    peak comes out as one giant cluster (the substructure sits as bumps on
    one continuous mountain, and EOM prefers the big parent). We therefore
    use 'leaf' selection (the finest-grained stable clusters = the
    individual density peaks), and as a cross-check 'eom' with
    max_cluster_size, which forbids the disk-sized parent and forces EOM to
    choose among its children.
  - Membership: HDBSCAN only assigns the dense CAP of each peak (the part
    above the saddle that separates it from its neighbours); the group's
    wings, which overlap the smooth disk, are labeled noise. Member counts
    are therefore lower bounds on the groups' true sizes, and footprints
    (a few km/s) are smaller than the groups' full 10-40 km/s extent.
  - Robustness: we run several (min_cluster_size, min_samples, selection)
    settings and independent resample seeds, then match clusters across
    runs by centroid proximity (MATCH_RADIUS_KMS) and report each feature's
    PERSISTENCE (fraction of runs in which it appears). Real structure
    should persist; Poisson fluctuations on the flat top of the disk
    should not.
  - Dimensionality: run in 2D (vphi, vR) as the rest of the project, plus
    a 3D (vphi, vR, vz) comparison run (printed only).

Run:
    python scripts/21_hdbscan_clustering.py
"""
import glob
import os
import time

import hdbscan
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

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
DENOISE_RADIUS = 4
DENOISE_PASSES = 2

N_RESAMPLE = 1_000_000
JITTER_KMS = 0.5
N_JOBS = 10
MATCH_RADIUS_KMS = 6.0

# (label, selection, min_cluster_size as fraction of N_RESAMPLE, min_samples, max_cluster_size frac, seed)
PRIMARY = ("leaf mcs=0.2% ms=50", "leaf", 0.002, 50, 0.0, 0)
SETTINGS = [
    PRIMARY,
    ("leaf mcs=0.2% ms=50 seed1", "leaf", 0.002, 50, 0.0, 1),
    ("leaf mcs=0.2% ms=50 seed2", "leaf", 0.002, 50, 0.0, 2),
    ("leaf mcs=0.1% ms=50", "leaf", 0.001, 50, 0.0, 0),
    ("leaf mcs=0.1% ms=50 seed1", "leaf", 0.001, 50, 0.0, 1),
    ("leaf mcs=0.1% ms=50 seed2", "leaf", 0.001, 50, 0.0, 2),
    ("leaf mcs=0.2% ms=20", "leaf", 0.002, 20, 0.0, 0),
    ("leaf mcs=0.2% ms=150", "leaf", 0.002, 150, 0.0, 0),
    ("leaf mcs=0.5% ms=50", "leaf", 0.005, 50, 0.0, 0),
    ("eom mcs=0.2% ms=50 max=10%", "eom", 0.002, 50, 0.10, 0),
]
RUN_3D = ("3D leaf mcs=0.2% ms=50", "leaf", 0.002, 50, 0.0, 0)

LIT_MARKERS = {
    "Hercules (lit.)": (-185.0, 0.0),
    "Arcturus (lit.)": (-130.0, 0.0),
    "Sirius (lit.)": (-248.0, -24.0),
    "Hyades-Pleiades (lit.)": (-228.0, 25.0),
}
# Features found by the four background-subtraction methods (13-20), for matching.
PRIOR_FEATURES = {
    "Hercules": (-192.0, 25.0),
    "Sirius": (-248.0, -24.0),
    "Hyades-Pleiades": (-228.0, 25.0),
    "Arcturus": (-130.0, 0.0),
}


def load_local_sample() -> pd.DataFrame:
    chunk_paths = sorted(glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")))
    if not chunk_paths:
        raise SystemExit(f"No transformed chunks in {PROCESSED_DIR} - run 11_transform_allsky.py first.")
    df = pd.read_parquet(PROCESSED_DIR, columns=["vR", "vphi", "vz", "r_cyl_sun_pc"])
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


def resample(V: np.ndarray, weight: np.ndarray, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(V), size=N_RESAMPLE, replace=True, p=weight / weight.sum())
    return V[idx] + rng.normal(0.0, JITTER_KMS, size=(N_RESAMPLE, V.shape[1]))


def run_hdbscan(X: np.ndarray, sel: str, mcs_frac: float, ms: int, max_frac: float):
    t0 = time.time()
    clusterer = hdbscan.HDBSCAN(
        min_cluster_size=int(mcs_frac * len(X)), min_samples=ms,
        cluster_selection_method=sel, max_cluster_size=int(max_frac * len(X)),
        core_dist_n_jobs=N_JOBS,
    ).fit(X)
    return clusterer.labels_, time.time() - t0


def summarize(X: np.ndarray, labels: np.ndarray, weight_per_draw: float):
    out = []
    for k in range(labels.max() + 1):
        m = labels == k
        out.append({
            "vphi": float(np.median(X[m, 0])), "vR": float(np.median(X[m, 1])),
            "sd_vphi": float(X[m, 0].std()), "sd_vR": float(X[m, 1].std()),
            "n": int(m.sum()), "n_weighted": float(m.sum() * weight_per_draw),
            "frac": float(m.mean()), "mask": m,
        })
    out.sort(key=lambda c: c["vphi"])
    return out


def nearest_prior(c):
    best, best_d = None, np.inf
    for name, (px, py) in PRIOR_FEATURES.items():
        d = np.hypot(c["vphi"] - px, c["vR"] - py)
        if d < best_d:
            best, best_d = name, d
    return best, best_d


def main():
    df = load_local_sample()
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.\n")
    vR, vphi, vz = df["vR"].to_numpy(), df["vphi"].to_numpy(), df["vz"].to_numpy()
    weight = compute_completeness_weights(df["r_cyl_sun_pc"].to_numpy())
    total_weight = weight.sum()
    weight_per_draw = total_weight / N_RESAMPLE
    print(f"\nTotal completeness-corrected weight: {total_weight:,.0f}; each of the "
          f"{N_RESAMPLE:,} resampled draws represents {weight_per_draw:.2f} weighted stars.\n")

    V2 = np.column_stack([vphi, vR])
    resamples = {}
    runs = []
    for label, sel, mcs_frac, ms, max_frac, seed in SETTINGS:
        if seed not in resamples:
            resamples[seed] = resample(V2, weight, seed)
        X = resamples[seed]
        labels, dt = run_hdbscan(X, sel, mcs_frac, ms, max_frac)
        clusters = summarize(X, labels, weight_per_draw)
        runs.append({"label": label, "clusters": clusters, "X": X, "labels": labels})
        print(f"=== {label}: {len(clusters)} clusters, noise fraction {np.mean(labels < 0):.2f}, "
              f"runtime {dt:.0f}s")
        for c in clusters:
            name, d = nearest_prior(c)
            print(f"   ({c['vphi']:7.1f}, {c['vR']:6.1f})  sd=({c['sd_vphi']:.1f},{c['sd_vR']:.1f})  "
                  f"n={c['n']:6d} ({100*c['frac']:.2f}%)  n_w={c['n_weighted']:9,.0f}   "
                  f"nearest prior feature: {name} at {d:.0f} km/s")

    # ---- 3D comparison run (printed only) ----
    label, sel, mcs_frac, ms, max_frac, seed = RUN_3D
    X3 = resample(np.column_stack([vphi, vR, vz]), weight, seed)
    labels3, dt = run_hdbscan(X3, sel, mcs_frac, ms, max_frac)
    clusters3 = summarize(X3, labels3, weight_per_draw)
    print(f"=== {label}: {len(clusters3)} clusters, noise fraction {np.mean(labels3 < 0):.2f}, "
          f"runtime {dt:.0f}s  (vz medians shown last)")
    for c in clusters3:
        print(f"   ({c['vphi']:7.1f}, {c['vR']:6.1f}, vz={np.median(X3[c['mask'], 2]):5.1f})  "
              f"sd=({c['sd_vphi']:.1f},{c['sd_vR']:.1f},{X3[c['mask'], 2].std():.1f})  "
              f"n={c['n']:6d} ({100*c['frac']:.2f}%)")
    del X3, labels3

    # ---- Persistence of each primary-run cluster across all 2D runs ----
    primary = runs[0]
    n_runs = len(runs)
    for c in primary["clusters"]:
        hits = []
        for run in runs:
            hits.append(any(np.hypot(c["vphi"] - o["vphi"], c["vR"] - o["vR"]) < MATCH_RADIUS_KMS
                            for o in run["clusters"]))
        c["persist"] = int(sum(hits))
    # Clusters in OTHER runs with no counterpart in the primary run.
    orphans = []
    for run in runs[1:]:
        for o in run["clusters"]:
            if not any(np.hypot(o["vphi"] - c["vphi"], o["vR"] - c["vR"]) < MATCH_RADIUS_KMS
                       for c in primary["clusters"]):
                orphans.append((run["label"], o))

    print(f"\n=== PRIMARY ({primary['label']}) clusters with persistence across {n_runs} 2D runs "
          f"(match radius {MATCH_RADIUS_KMS:.0f} km/s):")
    for i, c in enumerate(primary["clusters"], 1):
        name, d = nearest_prior(c)
        print(f"  #{i:2d} ({c['vphi']:7.1f}, {c['vR']:6.1f})  n_w={c['n_weighted']:9,.0f} "
              f"({100*c['frac']:.2f}%)  persist={c['persist']}/{n_runs}  nearest: {name} ({d:.0f} km/s)")
    print(f"\nClusters in non-primary runs with no primary counterpart ({len(orphans)}):")
    for lab, o in orphans:
        print(f"  [{lab}] ({o['vphi']:7.1f}, {o['vR']:6.1f}) n={o['n']} ({100*o['frac']:.2f}%)")

    # Arcturus check: any cluster in ANY run within 25 km/s of (-130, 0)?
    arc = [(run["label"], o) for run in runs for o in run["clusters"]
           if np.hypot(o["vphi"] + 130.0, o["vR"]) < 25.0]
    print(f"\nClusters within 25 km/s of Arcturus (-130,0) in any 2D run: {len(arc)}")
    for lab, o in arc:
        print(f"  [{lab}] ({o['vphi']:.1f}, {o['vR']:.1f}) n={o['n']}")

    # ---- Plot ----
    H, xedges, yedges = np.histogram2d(
        vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE], weights=weight,
    )
    extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]
    H_denoised = box_blur(H, radius=DENOISE_RADIUS, passes=DENOISE_PASSES)

    from matplotlib.patches import Patch, Rectangle
    fig, (ax, axz) = plt.subplots(1, 2, figsize=(17, 8.5), gridspec_kw={"width_ratios": [1, 1]})
    cmap = plt.get_cmap("tab20")
    Xp = primary["X"]
    masks = []
    for c in primary["clusters"]:
        Hc, _, _ = np.histogram2d(Xp[c["mask"], 0], Xp[c["mask"], 1],
                                  bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE])
        masks.append(box_blur((Hc > 0).astype(float), radius=1, passes=1))
    handles = []
    for a, zoom in ((ax, False), (axz, True)):
        a.imshow(np.log1p(H_denoised.T), origin="lower", extent=extent, aspect="auto", cmap="Greys")
        for i, (c, Hc) in enumerate(zip(primary["clusters"], masks), 1):
            col = cmap((i - 1) % 20)
            a.contourf(Hc.T, levels=[0.3, 10], extent=extent, colors=[col], alpha=0.5)
            a.contour(Hc.T, levels=[0.3], extent=extent, colors=[col], linewidths=1.5)
            if zoom:
                a.text(c["vphi"], c["vR"], f"{i}", color="black", fontsize=8, fontweight="bold",
                       ha="center", va="center", zorder=6,
                       bbox=dict(boxstyle="circle,pad=0.12", fc="white", alpha=0.8, lw=0))
                handles.append(Patch(fc=col, ec=col, alpha=0.7,
                                     label=f"#{i} ({c['vphi']:.0f},{c['vR']:+.0f})  N$_w$={c['n_weighted']/1e3:.0f}k"
                                           f"  [{c['persist']}/{n_runs}]"))
        for label, (mx, my) in LIT_MARKERS.items():
            a.plot(mx, my, marker="x", color="darkorange", ms=10, mew=2.2, zorder=7)
            a.annotate(label, (mx, my), color="darkorange", fontsize=8, fontweight="bold",
                       xytext=(6, -13), textcoords="offset points", zorder=7, clip_on=True)
        a.set_xlabel("$v_\\phi$ [km/s]")
        a.set_ylabel("$v_R$ [km/s]")
    ax.set_xlim(VPHI_RANGE)
    ax.set_ylim(VR_RANGE)
    ZX, ZY = (-262, -175), (-55, 45)
    ax.add_patch(Rectangle((ZX[0], ZY[0]), ZX[1] - ZX[0], ZY[1] - ZY[0], fill=False, ec="royalblue", lw=1.2, ls="--"))
    ax.set_title("Full view (dashed box = zoom at right)", fontsize=9)
    axz.set_xlim(ZX)
    axz.set_ylim(ZY)
    axz.legend(handles=handles, loc="lower right", fontsize=7, framealpha=0.85,
               title="cluster: median (vphi,vR), weighted cap members, [persistence]", title_fontsize=7)
    axz.set_title("Zoom on the disk peak", fontsize=9)
    fig.suptitle(
        f"HDBSCAN density-based clusters, no background model ({primary['label']}, "
        f"{N_RESAMPLE/1e6:.0f}M completeness-weighted resample of N={n:,} stars, r<{LOCAL_RADIUS_PC:.0f}pc)\n"
        f"Members = dense cap above the separating saddle only; persistence = # of {n_runs} param/seed runs "
        f"with a cluster within {MATCH_RADIUS_KMS:.0f} km/s. Orange X = literature positions (not data-driven).",
        fontsize=9.5,
    )
    out_path = os.path.join(OUT_DIR, "19_hdbscan_clustering.png")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
