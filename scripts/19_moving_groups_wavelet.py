"""
Phase 5 - Moving-group detection with the a trous (starlet) wavelet transform

Scripts 13-17 detect substructure as residuals against ONE parametric smooth
background (a Gaussian mixture). That forces a single global choice of what
counts as "background": a flexible model fits the non-Gaussian disk core but
also absorbs real streams. This script instead uses the standard multiscale
method from the Gaia moving-group literature (Antoja et al. 2008; Ramos,
Antoja & Figueras 2018, A&A 619, A72), built on the a trous / starlet
transform of Starck & Murtagh. No background model is fitted and no stream
location is assumed anywhere in the detection.

Method
  1. H(vphi, vR): completeness-weighted 2D histogram, same weights
     (compute_completeness_weights, copied verbatim from script 16) and the
     same bin size as 16/17 (260/220 = 1.18 km/s in vphi, 220/180 = 1.22 km/s
     in vR). DEVIATION: the histogram is built on a WIDER grid than 16/17's
     display window (100 extra bins on every side) and then zero-padded, so
     the dilated kernels never touch an artificial edge. In particular
     16/17's window ends at vphi = -100, only 30 km/s from the literature
     Arcturus position -- at scale j=5 (kernel half-width ~76 km/s) a
     window-edge boundary condition would directly contaminate that region.
     Detections are reported inside 16/17's display window.
  2. A trous: c_0 = H; c_j = c_{j-1} convolved (separably, both axes) with
     the B3 spline [1,4,6,4,1]/16 dilated by 2^(j-1) (2^(j-1)-1 zeros between
     taps); w_j = c_{j-1} - c_j, j = 1..J; c_J is the smooth continuum and is
     never subtracted or tested.
  3. Noise: each star lands in exactly one bin, so the variance of a weighted
     bin count is V = sum(weight^2) over its stars (the standard variance of
     a weighted sum of independent Poisson draws). w_j is a linear filter of
     H with kernel psi_j = phi_{j-1} - phi_j (phi_j = cumulative scaling
     kernel, separable: phi_j = k_j (x) k_j), so
         Var(w_j) = (psi_j^2) * V
     and psi_j^2 = k_{j-1}^2(x)k_{j-1}^2 - 2 (k_{j-1}k_j)(x)(k_{j-1}k_j)
     + k_j^2(x)k_j^2 -- three separable convolutions, exact (no Monte Carlo).
     Because psi_j^2 spans hundreds of bins at the scales used, the plug-in
     V is effectively averaged over a large neighbourhood, so the
     zero-count-bin underestimate of a per-bin plug-in is not an issue.
     S_j = w_j / sqrt(Var(w_j)).
  4. Detection: pixels with S_j > SIGMA_THRESHOLD (= 4.0, the threshold used
     throughout 15-17), restricted to where the local smoothed density c_j
     >= MIN_MODEL (= 25 weighted stars/bin, the same validity floor as 16/17
     so the Gaussian approximation to the noise holds), connected with
     scipy.ndimage.label and kept if >= MIN_REGION_BINS (= 20, as 16/17).
     Negative regions (S_j < -4) are also listed: they are gaps/troughs, not
     moving groups.

Scale choice (fixed before looking at the result, from the bin size):
  The starlet plane w_j responds to structures of characteristic size
  ~2^j pixels. With ~1.2 km/s bins: j=3 -> ~9.6 km/s, j=4 -> ~19 km/s,
  j=5 -> ~38 km/s, which brackets the 10-40 km/s width of known streams.
  j=1,2 (~2.4, ~4.8 km/s) are dominated by Poisson noise / velocity errors
  and j=6 (~77 km/s) is the scale of the disk itself; they are computed and
  summarised but not used for detection. J=6, so c_6 is the continuum.

Important interpretive caveat (true of the method in general, not a bug):
  w_j is essentially a difference of Gaussians, i.e. ~ -(scale^2) x the
  local Laplacian of the density at scale j. The smooth disk peak is itself
  a local maximum, so it is ALWAYS a strong positive detection at every
  scale (in the literature that core region is where Hyades/Pleiades/Sirius/
  Coma Berenices live). Conversely, the convex outer wings of a smooth
  falling distribution give NEGATIVE w_j, so a weak bump on a steep convex
  wing must first overcome that before it can show up as positive.

Run:
    python scripts/19_moving_groups_wavelet.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage

from _common import (BINS_VPHI, BINS_VR, LOCAL_RADIUS_PC, LOCAL_VCIRC, OUT_DIR, VPHI_RANGE, VR_RANGE,
                     a_trous, completeness_weights, cumulative_1d_kernels, load_local_sample,
                     wavelet_pad, wavelet_variance)

# Display / reporting window and bin size: identical to scripts 16/17 (from _common).
DX = (VPHI_RANGE[1] - VPHI_RANGE[0]) / BINS_VPHI
DY = (VR_RANGE[1] - VR_RANGE[0]) / BINS_VR
EXTRA_BINS = 100   # analysis grid extends this many bins beyond the window on each side

J_MAX = 6
DETECT_SCALES = (3, 4, 5)
SIGMA_THRESHOLD = 4.0
MIN_MODEL = 25
MIN_REGION_BINS = 20

LIT_MARKERS = {
    "Hercules (lit. approx.)": (-185.0, 0.0),
    "Arcturus (lit. approx.)": (-130.0, 0.0),
}


def find_spots(snr: np.ndarray, valid: np.ndarray, sign: int, xc: np.ndarray, yc: np.ndarray):
    mask = ((sign * snr) > SIGMA_THRESHOLD) & valid
    labels, n_labels = ndimage.label(mask)
    spots = []
    for region_id in range(1, n_labels + 1):
        region_mask = labels == region_id
        area = int(region_mask.sum())
        if area < MIN_REGION_BINS:
            continue
        region_vals = np.where(region_mask, sign * snr, -np.inf)
        peak_idx = np.unravel_index(np.argmax(region_vals), region_vals.shape)
        peak_sigma = sign * snr[peak_idx]
        ix, iy = np.where(region_mask)  # axis0=vphi (xc), axis1=vR (yc)
        spots.append({
            "sign": sign, "area_bins": area, "peak_sigma": float(peak_sigma),
            "peak_vphi": float(xc[peak_idx[0]]), "peak_vR": float(yc[peak_idx[1]]),
            "centroid_vphi": float(xc[ix].mean()), "centroid_vR": float(yc[iy].mean()),
            "vphi_span": (float(xc[ix].min() - DX / 2), float(xc[ix].max() + DX / 2)),
            "vR_span": (float(yc[iy].min() - DY / 2), float(yc[iy].max() + DY / 2)),
            "mask": region_mask,
        })
    spots.sort(key=lambda s: -s["peak_sigma"])
    return spots


def main():
    df = load_local_sample(columns=("vR", "vphi", "r_cyl_sun_pc"))
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.\n")

    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    r = df["r_cyl_sun_pc"].to_numpy()

    weight = completeness_weights(r, verbose=True)
    total_weight = weight.sum()
    print(f"\nTotal completeness-corrected weight: {total_weight:,.0f} "
          f"(vs {n:,} raw stars, effective upweighting factor {total_weight/n:.2f}x)\n")

    # Wide analysis grid with exactly the 16/17 bin edges inside the display window.
    nx = BINS_VPHI + 2 * EXTRA_BINS
    ny = BINS_VR + 2 * EXTRA_BINS
    a_range = [(VPHI_RANGE[0] - EXTRA_BINS * DX, VPHI_RANGE[1] + EXTRA_BINS * DX),
               (VR_RANGE[0] - EXTRA_BINS * DY, VR_RANGE[1] + EXTRA_BINS * DY)]
    H, xedges, yedges = np.histogram2d(vphi, vR, bins=[nx, ny], range=a_range, weights=weight)
    V, _, _ = np.histogram2d(vphi, vR, bins=[nx, ny], range=a_range, weights=weight ** 2)
    print(f"Analysis grid: vphi [{a_range[0][0]:.1f}, {a_range[0][1]:.1f}], "
          f"vR [{a_range[1][0]:.1f}, {a_range[1][1]:.1f}] km/s, {nx}x{ny} bins of "
          f"{DX:.3f} x {DY:.3f} km/s; contains {H.sum()/total_weight*100:.2f}% of the weight.")

    pad = wavelet_pad(J_MAX)
    Hp = np.pad(H, pad)
    Vp = np.pad(V, pad)
    c, w = a_trous(Hp, J_MAX)
    kernels = cumulative_1d_kernels(J_MAX)
    crop = (slice(pad, pad + nx), slice(pad, pad + ny))
    assert np.isclose(c[J_MAX].sum(), Hp.sum(), rtol=1e-10), "flux not conserved: padding too small"

    # Display window inside the analysis grid
    win = (slice(EXTRA_BINS, EXTRA_BINS + BINS_VPHI), slice(EXTRA_BINS, EXTRA_BINS + BINS_VR))
    xc_all = 0.5 * (xedges[:-1] + xedges[1:])
    yc_all = 0.5 * (yedges[:-1] + yedges[1:])
    xc, yc = xc_all[win[0]], yc_all[win[1]]
    extent = [xc[0] - DX / 2, xc[-1] + DX / 2, yc[0] - DY / 2, yc[-1] + DY / 2]
    H_win = H[win]

    print("\nScale summary (characteristic size ~2^j bins):")
    results = {}
    for j in range(1, J_MAX + 1):
        wj = w[j][crop]
        varj = wavelet_variance(Vp, kernels, j)[crop]
        cj = c[j][crop]
        with np.errstate(divide="ignore", invalid="ignore"):
            snr = wj / np.sqrt(varj)
        valid = (cj >= MIN_MODEL) & np.isfinite(snr)
        snr = np.where(valid, snr, np.nan)
        size_kms = 2 ** j * 0.5 * (DX + DY)
        snr_w, valid_w = snr[win], valid[win]
        tag = "DETECT" if j in DETECT_SCALES else "info  "
        print(f"  [{tag}] j={j}: ~{size_kms:5.1f} km/s, max S={np.nanmax(snr_w):7.1f}, "
              f"min S={np.nanmin(snr_w):7.1f}, valid bins in window={valid_w.sum():,}")
        results[j] = (snr_w, valid_w, size_kms)

    # Detection per scale
    all_spots = {}
    for j in DETECT_SCALES:
        snr_w, valid_w, size_kms = results[j]
        excess = find_spots(snr_w, valid_w, +1, xc, yc)
        deficit = find_spots(snr_w, valid_w, -1, xc, yc)
        all_spots[j] = (excess, deficit)
        print(f"\n=== Scale j={j} (~{size_kms:.0f} km/s): {len(excess)} positive feature(s), "
              f"{len(deficit)} negative feature(s) (|S|>{SIGMA_THRESHOLD}, >={MIN_REGION_BINS} bins, "
              f"c_j>={MIN_MODEL}) ===")
        for i, s in enumerate(excess, 1):
            print(f"  POSITIVE #{i}: peak {s['peak_sigma']:.1f}-sigma at (vphi={s['peak_vphi']:.0f}, "
                  f"vR={s['peak_vR']:.0f}), centroid ({s['centroid_vphi']:.0f}, {s['centroid_vR']:.0f}), "
                  f"area={s['area_bins']} bins ({s['area_bins']*DX*DY:.0f} km^2/s^2), "
                  f"vphi span [{s['vphi_span'][0]:.0f},{s['vphi_span'][1]:.0f}], "
                  f"vR span [{s['vR_span'][0]:.0f},{s['vR_span'][1]:.0f}]")
        for i, s in enumerate(deficit, 1):
            print(f"  NEGATIVE #{i}: peak {s['peak_sigma']:.1f}-sigma at (vphi={s['peak_vphi']:.0f}, "
                  f"vR={s['peak_vR']:.0f}), centroid ({s['centroid_vphi']:.0f}, {s['centroid_vR']:.0f}), "
                  f"area={s['area_bins']} bins ({s['area_bins']*DX*DY:.0f} km^2/s^2), "
                  f"vphi span [{s['vphi_span'][0]:.0f},{s['vphi_span'][1]:.0f}], "
                  f"vR span [{s['vR_span'][0]:.0f},{s['vR_span'][1]:.0f}]")

    # Post-hoc look at the literature positions (reporting only; NOT used in detection).
    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")
    print("\nPost-hoc readout at literature positions (+/-10 km/s box; not used for detection):")
    for label, (mx, my) in LIT_MARKERS.items():
        box = (np.abs(Xg - mx) <= 10) & (np.abs(Yg - my) <= 10)
        parts = []
        for j in range(1, J_MAX + 1):
            snr_w, valid_w, _ = results[j]
            vals = snr_w[box & valid_w]
            if vals.size:
                parts.append(f"j={j}: S in [{vals.min():.1f}, {vals.max():.1f}]")
            else:
                parts.append(f"j={j}: masked")
        print(f"  {label}: " + "; ".join(parts))
    arc_strip = (Xg > -150) & (Xg < -110)
    print(f"  Arcturus strip vphi in [-150,-110]: weighted counts={H_win[arc_strip].sum():,.0f}, "
          f"max c_0 per bin={H_win[arc_strip].max():.1f}")
    for j in DETECT_SCALES:
        snr_w, valid_w, _ = results[j]
        vals = snr_w[arc_strip & valid_w]
        if vals.size:
            k = np.nanargmax(np.where(arc_strip & valid_w, snr_w, -np.inf))
            ki = np.unravel_index(k, snr_w.shape)
            print(f"    j={j}: valid bins={vals.size}, max S={np.nanmax(vals):.2f} at "
                  f"(vphi={xc[ki[0]]:.0f}, vR={yc[ki[1]]:.0f}), min S={np.nanmin(vals):.2f}")
        else:
            print(f"    j={j}: no valid bins (c_j < {MIN_MODEL} everywhere)")

    # Plot: one panel per detection scale, 16/17 visual style.
    fig, axes = plt.subplots(1, len(DETECT_SCALES), figsize=(7.2 * len(DETECT_SCALES), 7.6), sharey=True)
    backdrop = np.log1p(H_win.T)
    for ax, j in zip(axes, DETECT_SCALES):
        excess, deficit = all_spots[j]
        snr_w, valid_w, size_kms = results[j]
        ax.imshow(backdrop, origin="lower", extent=extent, aspect="auto", cmap="Greys")
        ax.contour(xc, yc, valid_w.T.astype(float), levels=[0.5], colors=["0.45"],
                   linewidths=0.8, linestyles="--")
        for i, s in enumerate(excess, 1):
            ax.contour(xc, yc, s["mask"].T.astype(float), levels=[0.5], colors=["red"], linewidths=1.8)
            ax.contourf(xc, yc, s["mask"].T.astype(float), levels=[0.5, 1.5], colors=["red"], alpha=0.25)
            ax.annotate(f"#{i} +{s['peak_sigma']:.0f}σ", (s["peak_vphi"], s["peak_vR"]),
                        color="darkred", fontsize=9, fontweight="bold", ha="center", va="bottom")
        for i, s in enumerate(deficit, 1):
            ax.contour(xc, yc, s["mask"].T.astype(float), levels=[0.5], colors=["blue"], linewidths=1.8)
            ax.contourf(xc, yc, s["mask"].T.astype(float), levels=[0.5, 1.5], colors=["blue"], alpha=0.25)
            ax.annotate(f"#{i} {s['peak_sigma']:.0f}σ", (s["peak_vphi"], s["peak_vR"]),
                        color="darkblue", fontsize=9, fontweight="bold", ha="center", va="top")
        ax.axvline(LOCAL_VCIRC, color="darkorange", ls=":", lw=1.2)
        ax.text(LOCAL_VCIRC + 3, VR_RANGE[1] - 8, "disk", color="darkorange", fontsize=8, va="top")
        for label, (mx, my) in LIT_MARKERS.items():
            ax.plot(mx, my, marker="x", color="darkorange", ms=10, mew=2)
            ax.annotate(label, (mx, my), color="darkorange", fontsize=8, xytext=(5, -12),
                        textcoords="offset points")
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
        ax.set_xlabel("$v_\\phi$ [km/s]")
        ax.set_title(f"wavelet plane j={j} (~{size_kms:.0f} km/s): "
                     f"{len(excess)} positive, {len(deficit)} negative", fontsize=10)
    axes[0].set_ylabel("$v_R$ [km/s]")
    fig.suptitle(
        f"Moving groups, à trous B3-starlet wavelet (|w_j/σ_j|>{SIGMA_THRESHOLD}σ, ≥{MIN_REGION_BINS} bins; "
        f"dashed grey = c_j≥{MIN_MODEL} validity region)\n"
        f"N={n:,} stars (completeness-weighted total {total_weight:,.0f}), r<{LOCAL_RADIUS_PC:.0f}pc; "
        f"red = positive (overdensity at that scale), blue = negative (gap/trough)",
        fontsize=10,
    )
    out_path = os.path.join(OUT_DIR, "19_moving_groups_wavelet.png")
    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
