"""
Phase 4h - Spots of interest with a WIDTH-REGULARIZED Gaussian mixture background

Motivation (see 15_spots_of_interest_k3/k4/k5 and 16/17): an unconstrained
GMM background faces a trade-off. Few components (k=2) cannot match the
non-Gaussian shape of the disk core, leaving strong spurious residuals next
to the peak. More components (k=3..5) fit the core better, but EM is free to
park a dedicated narrow component on top of real substructure (Hercules
shrinks and vanishes by k=5).

This script removes that freedom: every component's 2x2 covariance matrix
must have BOTH principal-axis dispersions >= SIGMA_FLOOR. sklearn's
GaussianMixture cannot do this (reg_covar only adds a tiny jitter to the
diagonal), so a small weighted EM loop is implemented in numpy:

  E-step: standard responsibilities r_ik, multiplied by the per-star
          completeness weight w_i.
  M-step: standard weighted updates of mixing fractions, means and scatter
          matrices S_k. Then S_k is eigendecomposed, every eigenvalue below
          SIGMA_FLOOR^2 is raised to SIGMA_FLOOR^2, and Sigma_k is rebuilt.
          For a fixed mean this eigenvalue clipping is the exact maximizer
          of the Gaussian likelihood subject to lambda_min >= floor^2
          (Ingrassia 2004), so the algorithm is still a monotone EM and the
          log-likelihood can be used as a convergence criterion.

Because we own the EM loop, completeness weights enter the fit DIRECTLY as
per-sample weights, so the importance-resampling trick of scripts 16/17 is
no longer needed (it was only a workaround for sklearn's missing
sample_weight); the fit uses every star in the 500pc sample with its exact
weight, with no resampling noise.

Convergence: same criterion as sklearn (change of the weighted mean
log-likelihood per star) with tol=1e-7, max_iter=500 -- see script 17's
comment for why the sklearn default tol=1e-3 was not converged on this data.
Several k-means initializations are run and the highest-likelihood one is
kept; the script prints whether each init converged and its final
log-likelihood so seed-dependence is visible.

Completeness weighting (compute_completeness_weights), denoising, the
residual / fractional-deviation definitions and find_spots are copied
unchanged from scripts 16/17; all caveats in those docstrings still apply.

OUTCOME (k=2..6 x floor 0/15/17.5/20/25 explored; final default k=4, floor=20):
  The width floor did NOT solve the problem. Floors <=15 km/s are inactive
  or nearly so (k=2/3 fits are identical to unconstrained). Floors >=20
  km/s force the thin-disk core (true sigma_vphi ~11-16 km/s in the
  unconstrained k=4/5 fits) to be too wide, so the core residuals get
  WORSE (15-23 sigma instead of ~8-11), and Hercules gets weaker, not
  stronger. Hercules is absorbed at k>=5 by a broad (~35x63 km/s)
  component centred near it, or at k=6/floor=20 by a floor-pinned
  (20x41 km/s) component -- a width floor cannot prevent either.
  Arcturus is never an excess; its region is a mild deficit or masked by
  MIN_MODEL. The validation fit (floor=0) reproduces sklearn's
  GaussianMixture to 1e-8 in log-likelihood.

Run:
    python scripts/18_spots_of_interest_width_regularized.py [--k 4] [--floor 20]
"""
import argparse
import os
import time

import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage
from sklearn.cluster import KMeans

from _common import (BINS_VPHI, BINS_VR, LOCAL_RADIUS_PC, LOCAL_VCIRC, OUT_DIR, VPHI_RANGE, VR_RANGE,
                     box_blur, completeness_weights, load_local_sample)

N_COMPONENTS = 4        # final chosen configuration (see OUTCOME in docstring / --k to override)
SIGMA_FLOOR = 20.0      # km/s, minimum dispersion along BOTH principal axes of every component
EM_TOL = 1e-7           # see script 17: sklearn default 1e-3 is NOT converged on this data
EM_MAX_ITER = 500
N_INIT = 5
BIN_CELL = 0.5          # km/s, fine cells for the fast multi-start search (see bin_fine)
DENOISE_RADIUS = 4
DENOISE_PASSES = 2
MIN_MODEL = 25
SIGMA_THRESHOLD = 4.0
FRAC_THRESHOLD = 0.15
MIN_REGION_BINS = 20
RNG_SEED = 0

LIT_MARKERS = {
    "Hercules (lit. approx.)": (-185.0, 0.0),
    "Arcturus (lit. approx.)": (-130.0, 0.0),
}


# ---------------------------------------------------------------------------
# Width-floored weighted EM for a 2D Gaussian mixture
# ---------------------------------------------------------------------------
def _floor_covariance(S: np.ndarray, floor_var: float) -> np.ndarray:
    evals, evecs = np.linalg.eigh(S)
    evals = np.maximum(evals, floor_var)
    return (evecs * evals) @ evecs.T


def _component_logpdf(X: np.ndarray, mean: np.ndarray, cov: np.ndarray) -> np.ndarray:
    a, b, c = cov[0, 0], cov[0, 1], cov[1, 1]
    det = a * c - b * b
    dx = X[:, 0] - mean[0]
    dy = X[:, 1] - mean[1]
    maha = (c * dx * dx - 2.0 * b * dx * dy + a * dy * dy) / det
    return -np.log(2.0 * np.pi) - 0.5 * np.log(det) - 0.5 * maha


def _log_resp(X, weights_k, means, covs):
    K = len(weights_k)
    logp = np.empty((len(X), K))
    for k in range(K):
        logp[:, k] = np.log(weights_k[k]) + _component_logpdf(X, means[k], covs[k])
    mx = logp.max(axis=1, keepdims=True)
    lse = mx[:, 0] + np.log(np.exp(logp - mx).sum(axis=1))
    return logp, lse


def _m_step(X, R, floor_var):
    Nk = R.sum(axis=0) + 1e-300
    pis = Nk / Nk.sum()
    means = (R.T @ X) / Nk[:, None]
    covs = []
    for k in range(R.shape[1]):
        d = X - means[k]
        S = (R[:, k, None] * d).T @ d / Nk[k]
        S = 0.5 * (S + S.T) + 1e-6 * np.eye(2)
        covs.append(_floor_covariance(S, floor_var))
    return pis, means, np.array(covs)


def bin_fine(X, w, cell=BIN_CELL):
    """Aggregate stars into fine (cell x cell km/s) velocity cells: returns cell-centre
    coordinates and summed completeness weights. Used only to make the multi-start EM
    search ~20x cheaper; the binning adds cell^2/12 = 0.02 km^2 of variance, negligible
    next to the >=400 km^2 floor. The final answer is re-converged on the unbinned stars."""
    q = np.floor(X / cell).astype(np.int64)
    key = (q[:, 0] - q[:, 0].min()) * (q[:, 1].max() - q[:, 1].min() + 1) + (q[:, 1] - q[:, 1].min())
    uniq, inv = np.unique(key, return_inverse=True)
    wb = np.bincount(inv, weights=w)
    first = np.zeros(len(uniq), dtype=np.int64)
    first[inv] = np.arange(len(X))
    centres = (q[first] + 0.5) * cell
    return centres, wb


def fit_width_floored_gmm(X, w, n_components, sigma_floor, tol=EM_TOL, max_iter=EM_MAX_ITER,
                          n_init=N_INIT, seed=RNG_SEED, verbose=True, init_model=None):
    """Weighted EM with lambda_min(Sigma_k) >= sigma_floor^2 for every component.
    If init_model is given, runs a single EM from those parameters instead of k-means starts.
    Returns dict(weights, means, covs, loglik, n_iter, converged)."""
    w = w / w.mean()
    wsum = w.sum()
    floor_var = sigma_floor ** 2
    rng = np.random.default_rng(seed)
    best = None
    for init in range(1 if init_model is not None else n_init):
        t0 = time.time()
        if init_model is not None:
            pis, means, covs = (init_model["weights"].copy(), init_model["means"].copy(),
                                init_model["covs"].copy())
        else:
            # k-means initialization on a weighted subsample (same spirit as sklearn's init_params="kmeans")
            sub = rng.choice(len(X), size=min(300_000, len(X)), replace=True, p=w / wsum)
            km = KMeans(n_clusters=n_components, n_init=1, random_state=seed + init).fit(X[sub])
            lab = km.predict(X)
            R = np.zeros((len(X), n_components))
            R[np.arange(len(X)), lab] = 1.0
            R *= w[:, None]
            pis, means, covs = _m_step(X, R, floor_var)
        prev_ll = -np.inf
        converged = False
        for it in range(1, max_iter + 1):
            logp, lse = _log_resp(X, pis, means, covs)
            ll = float((w * lse).sum() / wsum)
            if abs(ll - prev_ll) < tol:
                converged = True
                break
            if ll < prev_ll - 1e-9:
                print(f"    WARNING: log-likelihood decreased at iter {it} ({prev_ll:.8f} -> {ll:.8f})")
            prev_ll = ll
            R = np.exp(logp - lse[:, None]) * w[:, None]
            pis, means, covs = _m_step(X, R, floor_var)
        if verbose:
            print(f"    init {init}: loglik/star={ll:.7f}, iters={it}, converged={converged}, "
                  f"{time.time()-t0:.0f}s")
        if best is None or ll > best["loglik"]:
            best = dict(weights=pis, means=means, covs=covs, loglik=ll, n_iter=it, converged=converged)
    order = np.argsort(-best["weights"])
    best["weights"], best["means"], best["covs"] = best["weights"][order], best["means"][order], best["covs"][order]
    return best


def mixture_density(points, model):
    _, lse = _log_resp(points, model["weights"], model["means"], model["covs"])
    return np.exp(lse)


def describe_model(model, sigma_floor):
    lines = []
    for k in range(len(model["weights"])):
        m, C, wk = model["means"][k], model["covs"][k], model["weights"][k]
        evals, evecs = np.linalg.eigh(C)
        ang = np.degrees(np.arctan2(evecs[1, 1], evecs[0, 1]))
        pinned = [f"{np.sqrt(e):.1f}{'*' if np.isclose(e, sigma_floor**2, rtol=1e-4) else ''}" for e in evals]
        lines.append(f"  component {k}: weight={wk:.3f}, mean(vphi,vR)=({m[0]:.1f}, {m[1]:.1f}), "
                     f"sigma_vphi={np.sqrt(C[0,0]):.1f}, sigma_vR={np.sqrt(C[1,1]):.1f}, "
                     f"principal sigmas=({pinned[0]}, {pinned[1]}) km/s, major-axis angle={ang:.0f} deg")
    lines.append("  (* = principal sigma pinned at the floor)")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
def find_spots(residual: np.ndarray, frac_dev: np.ndarray, sign: int, xc: np.ndarray, yc: np.ndarray,
               frac_threshold: float = FRAC_THRESHOLD):
    mask = (sign * residual > SIGMA_THRESHOLD) & (sign * frac_dev > frac_threshold)
    mask = np.nan_to_num(mask, nan=0.0).astype(bool)
    labels, n_labels = ndimage.label(mask)
    spots = []
    for region_id in range(1, n_labels + 1):
        region_mask = labels == region_id
        area = int(region_mask.sum())
        if area < MIN_REGION_BINS:
            continue
        region_vals = np.where(region_mask, sign * residual, -np.inf)
        peak_idx = np.unravel_index(np.argmax(region_vals), region_vals.shape)
        peak_sigma = sign * residual[peak_idx]
        peak_frac = sign * frac_dev[peak_idx]
        ix, iy = np.where(region_mask)
        spots.append({
            "sign": sign, "area_bins": area, "peak_sigma": float(peak_sigma),
            "peak_frac": float(peak_frac),
            "peak_vphi": float(xc[peak_idx[0]]), "peak_vR": float(yc[peak_idx[1]]),
            "centroid_vphi": float(xc[ix].mean()), "centroid_vR": float(yc[iy].mean()),
            "mask": region_mask,
        })
    spots.sort(key=lambda s: -s["peak_sigma"])
    return spots


def print_spots(excess_spots, deficit_spots, frac_threshold):
    crit = f">{SIGMA_THRESHOLD}-sigma" + (f" AND >{frac_threshold*100:.0f}% fractional deviation"
                                           if frac_threshold > 0 else " (no fractional floor)")
    print(f"\nFound {len(excess_spots)} excess spot(s) and {len(deficit_spots)} deficit spot(s) "
          f"({crit}, >={MIN_REGION_BINS} connected bins):")
    for i, s in enumerate(excess_spots, 1):
        print(f"  EXCESS #{i}: peak {s['peak_sigma']:.1f}-sigma ({s['peak_frac']*100:.0f}% frac) at "
              f"(vphi={s['peak_vphi']:.0f}, vR={s['peak_vR']:.0f}) km/s, "
              f"centroid=({s['centroid_vphi']:.0f}, {s['centroid_vR']:.0f}), area={s['area_bins']} bins")
    # find_spots stores deficit peaks as positive magnitudes; print them with their sign.
    for i, s in enumerate(deficit_spots, 1):
        print(f"  DEFICIT #{i}: peak {-s['peak_sigma']:.1f}-sigma ({-s['peak_frac']*100:.0f}% frac) at "
              f"(vphi={s['peak_vphi']:.0f}, vR={s['peak_vR']:.0f}) km/s, "
              f"centroid=({s['centroid_vphi']:.0f}, {s['centroid_vR']:.0f}), area={s['area_bins']} bins")


def draw_spots(ax, H_denoised, extent, xc, yc, excess_spots, deficit_spots, title):
    # Contours use the bin-centre coordinates (xc, yc) so they align with the imshow extent.
    ax.imshow(np.log1p(H_denoised.T), origin="lower", extent=extent, aspect="auto", cmap="Greys")
    for i, s in enumerate(excess_spots, 1):
        ax.contour(xc, yc, s["mask"].T.astype(float), levels=[0.5], colors=["red"], linewidths=1.8)
        ax.contourf(xc, yc, s["mask"].T.astype(float), levels=[0.5, 1.5], colors=["red"], alpha=0.25)
        ax.annotate(f"#{i} +{s['peak_sigma']:.0f}σ", (s["peak_vphi"], s["peak_vR"]),
                    color="darkred", fontsize=9, fontweight="bold", ha="center", va="bottom")
    for i, s in enumerate(deficit_spots, 1):
        ax.contour(xc, yc, s["mask"].T.astype(float), levels=[0.5], colors=["blue"], linewidths=1.8)
        ax.contourf(xc, yc, s["mask"].T.astype(float), levels=[0.5, 1.5], colors=["blue"], alpha=0.25)
        ax.annotate(f"#{i} {-s['peak_sigma']:.0f}σ", (s["peak_vphi"], s["peak_vR"]),
                    color="darkblue", fontsize=9, fontweight="bold", ha="center", va="top")
    ax.axvline(LOCAL_VCIRC, color="darkorange", ls=":", lw=1.2)
    ax.text(LOCAL_VCIRC + 3, VR_RANGE[1] - 8, "disk", color="darkorange", fontsize=8, va="top")
    for label, (mx, my) in LIT_MARKERS.items():
        ax.plot(mx, my, marker="x", color="darkorange", ms=10, mew=2)
        ax.annotate(label, (mx, my), color="darkorange", fontsize=8, xytext=(5, -12), textcoords="offset points")
    ax.set_xlabel("$v_\\phi$ [km/s]")
    ax.set_ylabel("$v_R$ [km/s]")
    ax.set_title(title, fontsize=10)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=N_COMPONENTS)
    ap.add_argument("--floor", type=float, default=SIGMA_FLOOR)
    ap.add_argument("--n-init", type=int, default=N_INIT)
    ap.add_argument("--out", default=os.path.join(OUT_DIR, "18_spots_of_interest_width_regularized.png"))
    args = ap.parse_args()

    df = load_local_sample(columns=("vR", "vphi", "r_cyl_sun_pc"))
    n = len(df)
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars.\n")

    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    r = df["r_cyl_sun_pc"].to_numpy()

    weight = completeness_weights(r)
    total_weight = weight.sum()
    print(f"Total completeness-corrected weight: {total_weight:,.0f} "
          f"(vs {n:,} raw stars, effective upweighting factor {total_weight/n:.2f}x)\n")

    H, xedges, yedges = np.histogram2d(
        vphi, vR, bins=[BINS_VPHI, BINS_VR], range=[VPHI_RANGE, VR_RANGE], weights=weight,
    )
    extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]
    bin_area = (xedges[1] - xedges[0]) * (yedges[1] - yedges[0])
    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])

    X = np.column_stack([vphi, vR])
    print(f"Fitting a {args.k}-component width-floored Gaussian mixture (sigma >= {args.floor:.0f} km/s "
          f"on both principal axes) on all {n:,} stars with completeness weights "
          f"(tol={EM_TOL:g}, max_iter={EM_MAX_ITER}, n_init={args.n_init})...")
    Xb, wb = bin_fine(X, weight)
    print(f"  stage 1: multi-start search on {len(Xb):,} non-empty {BIN_CELL} km/s cells")
    model = fit_width_floored_gmm(Xb, wb, args.k, args.floor, n_init=args.n_init)
    print(f"  stage 2: re-converging best start on all {n:,} unbinned stars")
    model = fit_width_floored_gmm(X, weight, args.k, args.floor, init_model=model)
    print(f"  final: loglik/star={model['loglik']:.7f}, iters={model['n_iter']}, converged={model['converged']}")
    print(describe_model(model, args.floor))

    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")
    grid_points = np.column_stack([Xg.ravel(), Yg.ravel()])
    M = mixture_density(grid_points, model).reshape(Xg.shape) * total_weight * bin_area

    # Data and model are smoothed with the same kernel, otherwise the smoothing itself flattens
    # the peaked core relative to the unsmoothed model and leaves artificial core residuals.
    # sqrt(M_s) as noise is conservative: smoothing reduces the Poisson noise of H_denoised.
    H_denoised = box_blur(H, radius=DENOISE_RADIUS, passes=DENOISE_PASSES)
    M_raw = M
    M = box_blur(M_raw, radius=DENOISE_RADIUS, passes=DENOISE_PASSES)
    with np.errstate(divide="ignore", invalid="ignore"):
        residual = (H_denoised - M) / np.sqrt(M)
        frac_dev = (H_denoised - M) / M
    residual[M < MIN_MODEL] = np.nan
    frac_dev[M < MIN_MODEL] = np.nan

    # Sigma-only detection (as script 16) -- the honest test of whether the model itself removed
    # the near-core artifacts, without help from the fractional floor.
    exc0 = find_spots(residual, frac_dev, +1, xc, yc, frac_threshold=0.0)
    def0 = find_spots(residual, frac_dev, -1, xc, yc, frac_threshold=0.0)
    print_spots(exc0, def0, 0.0)
    # Sigma + fractional floor (as script 17).
    exc = find_spots(residual, frac_dev, +1, xc, yc)
    dfc = find_spots(residual, frac_dev, -1, xc, yc)
    print_spots(exc, dfc, FRAC_THRESHOLD)

    # Profile along vphi at vR~0 (|vR|<20) to show whether Hercules/Arcturus are separate peaks.
    band = np.abs(yc) < 20
    prof_sig = np.nanmean(np.where(M[:, band] >= MIN_MODEL, residual[:, band], np.nan), axis=1)
    prof_frac = np.nanmean(np.where(M[:, band] >= MIN_MODEL, frac_dev[:, band], np.nan), axis=1)
    print("\nResidual profile along vphi, averaged over |vR|<20 km/s (sigma / frac):")
    for v in sorted(set(range(-250, -99, 10)) | {-185}):   # -185: Hercules marker, added for reporting
        i = np.argmin(np.abs(xc - v))
        print(f"  vphi={xc[i]:6.0f}: {prof_sig[i]:7.2f} sigma, {prof_frac[i]*100:6.1f}%")

    fig, axes = plt.subplots(1, 2, figsize=(20, 9))
    hdr = (f"Width-regularized GMM background: k={args.k}, all principal sigmas ≥ {args.floor:.0f} km/s\n"
           f"N={n:,} stars (weighted total {total_weight:,.0f}), r<{LOCAL_RADIUS_PC:.0f}pc")
    draw_spots(axes[0], H_denoised, extent, xc, yc, exc0, def0,
               f"{hdr}\n>{SIGMA_THRESHOLD}σ only, ≥{MIN_REGION_BINS} bins")
    draw_spots(axes[1], H_denoised, extent, xc, yc, exc, dfc,
               f"{hdr}\n>{SIGMA_THRESHOLD}σ AND >{FRAC_THRESHOLD*100:.0f}% frac. deviation, ≥{MIN_REGION_BINS} bins")
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"\nSaved {args.out}")


if __name__ == "__main__":
    main()
