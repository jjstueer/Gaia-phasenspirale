"""
Phase 4 follow-up - the (vphi, vR) ~ (-210, -53) excess flagged by script 27

Lightweight identification check (same recipe as script 24):
  1. Sign conversion fixed by astropy's galcen_v_sun (validated in script 24):
         U = -vR - 12.9,   V = -vphi - 245.6   (heliocentric, U toward GC)
     with a Hercules sanity check.
  2. Completeness-weighted (compute_completeness_weights, script 16) 2D
     histogram of the r_cyl_sun_pc<500pc sample, contrast against the same
     2-component GMM background used in script 24, zoomed on
     vphi in [-230,-190], vR in [-90,-20].
  3. Peak / half-max centroid / extent of the excess, in (vphi,vR) and (U,V),
     with literature candidates over-plotted (converted to this frame):
       - Monari et al. 2019 (arXiv:1812.04151) Gaia DR2 'horn' features at
         (U,V) ~ (40,-40) [most prominent] and (50,-25)
       - Ramos+2018 (arXiv:1805.09790) G6 Dehnen98-14 (VR,Vphi)=(-54,-227) and
         arch A6; their frame: Vphi_sun = -(240+12.24), VR_sun = -11.1
       - Wolf 630: Bobylev & Bajkova 2016 sub-feature (U,V)=(30,-40),
         classical Eggen/Skuljan ~(23,-33)

Run:
    python scripts/28_vphi210_feature.py
"""
import os

import astropy.coordinates as coord
import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage
from sklearn.mixture import GaussianMixture

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")

LOCAL_RADIUS_PC = 500.0
SHELL_WIDTH_PC = 20.0
VPHI_RANGE = (-330, -130)   # fit/histogram range (wide, so the GMM sees the whole disk)
VR_RANGE = (-120, 120)
ZOOM_PHI = (-230, -190)
ZOOM_R = (-90, -20)
BIN = 2.0
SMALL_SIGMA = 1.5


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

    def to_UV(vphi, vR):
        return -vR - vsun[0], -vphi - vsun[1]

    def from_UV(U, V):
        return -V - vsun[1], -U - vsun[0]   # -> (vphi, vR)

    for name, (vp, vr) in {"Hercules (check)": (-192, 25), "new feature": (-210, -53)}.items():
        U, V = to_UV(vp, vr)
        print(f"  {name:18s} (vphi,vR)=({vp},{vr}) -> (U,V)=({U:+.1f},{V:+.1f})")

    # literature candidates in this project's (vphi, vR)
    ramos = lambda VR, Vp: from_UV(-VR - 11.1, -Vp - 252.24)
    lit = {
        "horn (M19) 40,-40": from_UV(40, -40),
        "horn (M19) 50,-25": from_UV(50, -25),
        "Dehnen98-14 (R18 G6)": ramos(-54.0, -227.0),
        "Wolf630 (BB16) 30,-40": from_UV(30, -40),
        "Wolf630 classical": from_UV(23, -33),
    }
    for k, (vp, vr) in lit.items():
        print(f"  lit {k:24s} -> (vphi,vR)=({vp:.1f},{vr:.1f})")
    a6 = np.linspace(-75, -50, 30)  # Ramos A6 parabola, their frame, through its 3 tabulated points
    A6c = np.polyfit([-53.0, -73.5, 0.0], [-228.0, -222.0, -200.4], 2)
    a6_phi, a6_R = ramos(a6, np.polyval(A6c, a6))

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

    rng = np.random.default_rng(0)
    idx = rng.choice(len(vphi), size=1_500_000, replace=True, p=w / w.sum())
    gmm = GaussianMixture(2, covariance_type="full", n_init=2, random_state=0,
                          tol=1e-7, max_iter=500)
    gmm.fit(np.column_stack([vphi[idx], vR[idx]]))
    X, Y = np.meshgrid(xc, yc, indexing="ij")
    Hl = np.exp(gmm.score_samples(np.column_stack([X.ravel(), Y.ravel()]))).reshape(X.shape)
    Hl *= w.sum() * BIN * BIN
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = Hs / Hl - 1.0
    ratio[Hl < 0.002 * Hl.max()] = np.nan

    win = (X >= ZOOM_PHI[0]) & (X <= ZOOM_PHI[1]) & (Y >= ZOOM_R[0]) & (Y <= ZOOM_R[1])
    r_win = np.where(win, ratio, np.nan)
    i, j = np.unravel_index(np.nanargmax(r_win), r_win.shape)
    print(f"\nPeak excess in zoom: vphi={xc[i]:.0f}, vR={yc[j]:.0f}, ratio-1={ratio[i, j]:+.3f}")
    thr = 0.5 * ratio[i, j]
    lab, _ = ndimage.label(np.nan_to_num(r_win) > thr)
    reg = lab == lab[i, j]
    wts = np.clip(ratio[reg], 0, None) * Hs[reg]
    cphi, cR = np.average(X[reg], weights=wts), np.average(Y[reg], weights=wts)
    print(f"Half-max region: {reg.sum()} bins; centroid vphi={cphi:.1f}, vR={cR:.1f}; "
          f"vphi span [{X[reg].min():.0f},{X[reg].max():.0f}], vR span [{Y[reg].min():.0f},{Y[reg].max():.0f}]"
          f"{'  (touches zoom edge)' if (X[reg].min() <= ZOOM_PHI[0] + BIN or X[reg].max() >= ZOOM_PHI[1] - BIN or Y[reg].min() <= ZOOM_R[0] + BIN or Y[reg].max() >= ZOOM_R[1] - BIN) else ''}")
    Up, Vp = to_UV(xc[i], yc[j])
    U, V = to_UV(cphi, cR)
    print(f"  peak -> (U,V) = ({Up:+.1f},{Vp:+.1f});  centroid -> (U,V) = ({U:+.1f},{V:+.1f})")
    for k, (vp, vr) in lit.items():
        print(f"  distance peak-to-{k:24s}: {np.hypot(vp - xc[i], vr - yc[j]):5.1f} km/s")
    # ridge orientation: excess-weighted principal axis of the half-max region
    d = np.column_stack([X[reg] - cphi, Y[reg] - cR])
    evals, evecs = np.linalg.eigh(np.cov(d.T, aweights=wts))
    ax_major = evecs[:, -1]
    print(f"  major-axis direction (dvphi,dvR)=({ax_major[0]:+.2f},{ax_major[1]:+.2f}), "
          f"sigma major/minor = {np.sqrt(evals[-1]):.1f}/{np.sqrt(evals[0]):.1f} km/s")

    fig, axes = plt.subplots(1, 3, figsize=(19, 6))
    ext = [xe[0], xe[-1], ye[0], ye[-1]]
    axes[0].imshow(ratio.T, origin="lower", extent=ext, aspect="auto", cmap="RdBu_r", vmin=-0.4, vmax=0.4)
    axes[0].add_patch(plt.Rectangle((ZOOM_PHI[0], ZOOM_R[0]), ZOOM_PHI[1] - ZOOM_PHI[0],
                                    ZOOM_R[1] - ZOOM_R[0], fill=False, ec="k", lw=1.2))
    axes[0].set_title("Contrast H/M - 1 (2-comp GMM bkg), r<500pc, full plane")
    zx = (xc >= ZOOM_PHI[0]) & (xc <= ZOOM_PHI[1])
    zy = (yc >= ZOOM_R[0]) & (yc <= ZOOM_R[1])
    zext = [xe[zx.argmax()], xe[np.where(zx)[0][-1] + 1], ye[zy.argmax()], ye[np.where(zy)[0][-1] + 1]]
    axes[1].imshow(np.log10(Hs[np.ix_(zx, zy)].T), origin="lower", extent=zext, aspect="auto", cmap="Greys")
    axes[1].set_title("Completeness-weighted density (log10), zoom")
    im = axes[2].imshow(ratio[np.ix_(zx, zy)].T, origin="lower", extent=zext, aspect="auto",
                        cmap="RdBu_r", vmin=-0.4, vmax=0.4)
    fig.colorbar(im, ax=axes[2])
    axes[2].contour(X[np.ix_(zx, zy)], Y[np.ix_(zx, zy)], reg[np.ix_(zx, zy)].astype(float),
                    levels=[0.5], colors="k", linewidths=1.2)
    axes[2].set_title("Contrast H/M - 1, zoom (black = half-max region)")
    cols = ["lime", "green", "magenta", "orange", "gold"]
    for ax in axes[1:]:
        ax.set_xlim(ZOOM_PHI)
        ax.set_ylim(ZOOM_R)
    for ax in axes:
        ax.plot(cphi, cR, "x", color="cyan", ms=12, mew=2)
        ax.plot(a6_phi, a6_R, "-", color="magenta", lw=1, alpha=0.8)
        for (k, (vp, vr)), c in zip(lit.items(), cols):
            ax.plot(vp, vr, "o", mfc="none", mec=c, ms=9, mew=1.8, label=k)
        ax.set_xlabel("$v_\\phi$ [km/s]")
        ax.set_ylabel("$v_R$ [km/s]")
    axes[0].legend(fontsize=7, loc="upper left")
    fig.suptitle(f"(vphi,vR)~(-210,-53) feature: peak ({xc[i]:.0f},{yc[j]:.0f}) -> (U,V)=({Up:+.0f},{Vp:+.0f}); "
                 f"centroid ({cphi:.0f},{cR:.0f}) -> ({U:+.0f},{V:+.0f})  |  magenta line = Ramos+18 arch A6")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "28_vphi210_feature.png")
    fig.savefig(out, dpi=130)
    print(f"\nSaved {out}")


if __name__ == "__main__":
    main()
