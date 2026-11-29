"""
Phase 4 follow-up - the vphi ~ -275 km/s excess (fast-rotation side)

Lightweight check (not a full background-subtraction pipeline):
  1. Print the Sun's own (vR, vphi) in this project's astropy Galactocentric
     frame, which fixes the vphi -> heliocentric V conversion:
         V = -vphi - v_sun_y,   U = -vR - v_sun_x   (near the Sun, x ~ -R0)
  2. Completeness-weighted (compute_completeness_weights from script 16)
     2D histogram of the r_cyl_sun_pc<500pc sample, zoomed on the
     fast-rotation side, divided by a heavily smoothed version of itself
     (unsharp-mask ratio) to isolate small-scale overdensities.
  3. Report the peak/centroid of the excess in vphi in [-300,-250] and its
     extent, in both (vphi, vR) and heliocentric (U, V).

Run:
    python scripts/24_vphi275_feature.py
"""
import glob
import os

import astropy.coordinates as coord
import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")

LOCAL_RADIUS_PC = 500.0
SHELL_WIDTH_PC = 20.0
VPHI_RANGE = (-330, -150)
VR_RANGE = (-100, 100)
BIN = 2.0  # km/s
SMALL_SIGMA = 1.5   # bins (~3 km/s) light denoise
LARGE_SIGMA = 10.0  # bins (~20 km/s) smooth "background"
WINDOW = (-300, -250)


def compute_completeness_weights(r):
    # identical to scripts/16_spots_of_interest_weighted.py
    edges = np.arange(0, LOCAL_RADIUS_PC + SHELL_WIDTH_PC, SHELL_WIDTH_PC)
    shell_idx = np.clip(np.digitize(r, edges) - 1, 0, len(edges) - 2)
    counts = np.bincount(shell_idx, minlength=len(edges) - 1).astype(float)
    density = counts / (edges[1:] ** 2 - edges[:-1] ** 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = density[0] / density
    return np.nan_to_num(w, nan=1.0, posinf=1.0)[shell_idx]


def main():
    gc = coord.Galactocentric(galcen_distance=8.122 * u.kpc, z_sun=20.8 * u.pc)
    vsun = gc.galcen_v_sun.xyz.to(u.km / u.s).value
    print(f"galcen_v_sun (vx, vy, vz) = {vsun} km/s")
    sun_vphi, sun_vR = -vsun[1], -vsun[0]
    print(f"Sun in project frame: vphi={sun_vphi:.1f}, vR={sun_vR:.1f}")

    def to_UV(vphi, vR):
        return -vR - vsun[0], -vphi - vsun[1]

    for name, (vp, vr) in {"disk peak": (-230, 0), "Hercules": (-190, 0),
                           "Sirius-like": (-248, -24), "Hyades-Pleiades": (-228, 25),
                           "new feature": (-275, 0)}.items():
        U, V = to_UV(vp, vr)
        print(f"  {name:16s} (vphi,vR)=({vp},{vr}) -> (U,V)=({U:+.1f},{V:+.1f})")

    df = pd.read_parquet(PROCESSED_DIR, columns=["vR", "vphi", "r_cyl_sun_pc"])
    df = df[df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC]
    w = compute_completeness_weights(df["r_cyl_sun_pc"].to_numpy())
    vphi, vR = df["vphi"].to_numpy(), df["vR"].to_numpy()
    print(f"\nLocal sample: {len(df):,} stars")

    nx = int((VPHI_RANGE[1] - VPHI_RANGE[0]) / BIN)
    ny = int((VR_RANGE[1] - VR_RANGE[0]) / BIN)
    H, xe, ye = np.histogram2d(vphi, vR, bins=[nx, ny], range=[VPHI_RANGE, VR_RANGE], weights=w)
    xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
    Hs = ndimage.gaussian_filter(H, SMALL_SIGMA)
    # Smooth background = 2-component GMM fit to a completeness-weighted
    # importance resample (same model family as script 16, which flagged the
    # feature). A plain large-kernel blur was tried first but its ratio is
    # dominated by the curvature of the disk peak, not by substructure.
    from sklearn.mixture import GaussianMixture
    rng = np.random.default_rng(0)
    idx = rng.choice(len(vphi), size=1_500_000, replace=True, p=w / w.sum())
    gmm = GaussianMixture(2, covariance_type="full", n_init=2, random_state=0,
                          tol=1e-7, max_iter=500)
    gmm.fit(np.column_stack([vphi[idx], vR[idx]]))
    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")
    Hl = np.exp(gmm.score_samples(np.column_stack([Xg.ravel(), Yg.ravel()]))).reshape(Xg.shape)
    Hl *= w.sum() * BIN * BIN
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = Hs / Hl - 1.0
    ratio[Hl < 0.002 * Hl.max()] = np.nan

    # peak in window
    X, Y = np.meshgrid(xc, yc, indexing="ij")
    win = (X >= WINDOW[0]) & (X <= -260) & (np.abs(Y) <= 60)  # stay clear of Sirius at vphi~-250
    r_win = np.where(win, ratio, np.nan)
    i, j = np.unravel_index(np.nanargmax(r_win), r_win.shape)
    print(f"\nPeak excess in window: vphi={xc[i]:.0f}, vR={yc[j]:.0f}, ratio-1={ratio[i, j]:+.3f}")
    # connected region above half the peak excess
    thr = 0.5 * ratio[i, j]
    lab, _ = ndimage.label(np.nan_to_num(r_win) > thr)
    reg = lab == lab[i, j]
    wts = np.clip(ratio[reg], 0, None) * Hs[reg]
    cphi = np.average(X[reg], weights=wts)
    cR = np.average(Y[reg], weights=wts)
    print(f"Half-max region: {reg.sum()} bins; weighted centroid vphi={cphi:.1f}, vR={cR:.1f}; "
          f"vphi span [{X[reg].min():.0f},{X[reg].max():.0f}], vR span [{Y[reg].min():.0f},{Y[reg].max():.0f}]")
    U, V = to_UV(cphi, cR)
    print(f"  -> heliocentric (U,V) = ({U:+.1f},{V:+.1f}) km/s")

    # 1D vR-integrated profile check along vphi (|vR|<40)
    band = np.abs(yc) < 40
    prof_s, prof_l = Hs[:, band].sum(1), Hl[:, band].sum(1)
    print("\nvphi profile (|vR|<40), ratio-1:")
    for k in range(0, nx, 5):
        print(f"  vphi={xc[k]:6.0f}: {prof_s[k] / prof_l[k] - 1:+.3f}")

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    ext = [xe[0], xe[-1], ye[0], ye[-1]]
    axes[0].imshow(np.log1p(Hs.T), origin="lower", extent=ext, aspect="auto", cmap="Greys")
    axes[0].set_title("Completeness-weighted density (log), r<500pc")
    im = axes[1].imshow(ratio.T, origin="lower", extent=ext, aspect="auto", cmap="RdBu_r", vmin=-0.3, vmax=0.3)
    axes[1].contour(X, Y, reg.astype(float), levels=[0.5], colors="k", linewidths=1.2)
    axes[1].set_title("Contrast vs 2-comp. GMM background:  H / M - 1")
    fig.colorbar(im, ax=axes[1])
    for ax in axes:
        ax.axvline(-230, color="orange", ls=":")
        ax.plot(cphi, cR, "x", color="lime", ms=12, mew=2)
        for lbl, (vp, vr) in {"Herc": (-190, 0), "Sirius": (-248, -24), "Hy-Pl": (-228, 25)}.items():
            ax.annotate(lbl, (vp, vr), color="darkorange", fontsize=8)
        ax.set_xlabel("$v_\\phi$ [km/s]")
        ax.set_ylabel("$v_R$ [km/s]")
    fig.suptitle(f"vphi~-275 feature: centroid (vphi,vR)=({cphi:.0f},{cR:.0f}) -> (U,V)=({U:+.0f},{V:+.0f})")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "24_vphi275_feature.png")
    fig.savefig(out, dpi=130)
    print(f"\nSaved {out}")


if __name__ == "__main__":
    main()
