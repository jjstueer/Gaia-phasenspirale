"""Selection map C for the phase-spiral mocks (docs/dr4_preregistration.md, section 4), from the archive
counts of script 48: C(pixel, G bin) = n_rv / n_all per HEALPix level-5 pixel (nested, equatorial, as in
source_id) and 0.5-mag G bin (G < 17.5). If 48 wrote n_new (confirmation release), the numerator is n_new
instead of n_rv (section 4: "Neusterne / alle"); the npz stores which one in `numerator`.

Sparse cells: if n_all < N_MIN in a level-5 cell, the ratio of the parent pixel at level 3, then 1, then 0
(same G bin) is used. G >= 17.5 has C = 0. This fallback rule belongs to the frozen recipe (section 9).

Run:  py scripts/49_selection_map.py
Out:  data/spiral/selection_<release>/C_map.npz, outputs/49_selection_map[_<release>].png
"""
import os

import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix

from _common import OUT_DIR, release_suffix, read_selection_counts
from spiral import SPIRAL_DIR, REL

SEL_DIR = os.path.join(SPIRAL_DIR, f"selection_{REL}")
NPIX = 12 * 4 ** 5
NGB = 35                      # G bins 0..34 -> G in [0, 17.5)
N_MIN = 50


def read_counts():
    """Rows of sealed pixel blocks only; an unsealed (cut) block leaves its pixel not done, so the map is
    provisional and 50 refuses it for the confirmation set."""
    c, bad = read_selection_counts(SEL_DIR)
    if bad:
        print(f"WARNING: {len(bad)} unsealed pixel blocks ignored (rerun 48 to refetch): {bad[:10]}")
    if c.empty:
        raise SystemExit(f"{SEL_DIR}: no sealed counts; run 48")
    return c


def build(c, num):
    sealed = c.attrs["sealed"]
    c = c[(c.gb >= 0) & (c.gb < NGB)]
    n_all = np.zeros((NPIX, NGB)); n_rv = np.zeros((NPIX, NGB))
    np.add.at(n_all, (c.pix.to_numpy(), c.gb.to_numpy()), c.n_all.to_numpy())
    np.add.at(n_rv, (c.pix.to_numpy(), c.gb.to_numpy()), c[num].to_numpy())
    done = np.zeros(NPIX, bool); done[sealed] = True
    C = np.full((NPIX, NGB), np.nan); level = np.full((NPIX, NGB), -1, np.int8)
    for lev, shift in ((5, 0), (3, 4), (1, 8), (0, 10)):
        par = np.arange(NPIX) >> shift
        A = np.zeros((par.max() + 1, NGB)); B = np.zeros_like(A)
        np.add.at(A, par, n_all); np.add.at(B, par, n_rv)
        ok = (A[par] >= N_MIN) & np.isnan(C)
        C[ok] = (B[par] / np.maximum(A[par], 1))[ok]
        level[ok] = lev
    C[np.isnan(C)] = 0.0
    return C, n_all, n_rv, level, done


def main():
    c = read_counts()
    num = "n_new" if "n_new" in c else "n_rv"
    if REL != "dr3" and num != "n_new":       # the confirmation release needs the n_new numerator (section 4)
        raise SystemExit(f"{SEL_DIR}: no n_new column; 48 for {REL} must count new stars")
    C, n_all, n_rv, level, done = build(c, num)
    print(f"{done.sum()} of {NPIX} pixels counted; {int(n_all.sum()):,} stars with G < 17.5, "
          f"{int(n_rv.sum()):,} in the numerator ({num})")
    for lev in (5, 3, 1, 0):
        print(f"  cells at level {lev}: {np.mean(level == lev) * 100:.1f} %")
    np.savez_compressed(os.path.join(SEL_DIR, "C_map.npz"), C=C.astype(np.float32), n_all=n_all, n_rv=n_rv, numerator=num,
                        level=level, done=done, N_MIN=N_MIN)
    if not done.all():
        print("WARNING: counts incomplete; map is provisional")

    hp = HEALPix(nside=32, order="nested")
    ra, dec = hp.healpix_to_lonlat(np.arange(NPIX))
    g = SkyCoord(ra=ra, dec=dec, frame="icrs").galactic
    lw = -np.radians(((g.l.deg + 180) % 360) - 180); bw = g.b.radian
    fig = plt.figure(figsize=(15, 9))
    for k, gb in enumerate((24, 26, 28)):
        ax = fig.add_subplot(2, 2, k + 1, projection="mollweide")
        sc = ax.scatter(lw, bw, c=C[:, gb], s=2.5, cmap="viridis", vmin=0, vmax=1)
        ax.set_title(f"C bei G = {gb/2:.1f}–{gb/2+0.5:.1f}", fontsize=10)
        ax.set_xticklabels([]); ax.grid(alpha=0.3)
        fig.colorbar(sc, ax=ax, shrink=0.6)
    ax = fig.add_subplot(2, 2, 4)
    G = np.arange(NGB) / 2 + 0.25
    tot = n_rv.sum(0) / np.maximum(n_all.sum(0), 1)
    q = np.nanpercentile(np.where(n_all >= N_MIN, n_rv / np.maximum(n_all, 1), np.nan), [10, 50, 90], axis=0)
    ax.plot(G, tot, "k-", label="ganzer Himmel")
    ax.plot(G, q[1], "C0-", label="Median über Pixel (n ≥ 50)")
    ax.fill_between(G, q[0], q[2], color="C0", alpha=0.25, label="10–90 % der Pixel")
    ax.set_xlabel("G [mag]"); ax.set_ylabel(f"C = {num} / n_all"); ax.set_xlim(4, 17.5); ax.legend(fontsize=8)
    ax.set_title(("Anteil Neusterne" if num == "n_new" else "Anteil") + " mit RV, RUWE < 1,4, σ_RV ≤ 5 km/s")
    fig.suptitle(f"49: Empirische RVS-Auswahl {REL.upper()} je HEALPix-5-Pixel und 0,5-mag-G-Bin"
                 + ("" if done.all() else " (VORLÄUFIG, Zählung unvollständig)"), fontsize=12)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"49_selection_map{release_suffix(REL)}.png")
    fig.savefig(out, dpi=120)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
