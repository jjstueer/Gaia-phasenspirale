"""
Phase 5 - Randomized-null (permutation) significance test for (vphi, vR)
substructure -- NO parametric background model.

Every substructure search before this one (scripts 13-21, 23-24) used
(observed - model)/sqrt(model) against a FITTED smooth background (GMM,
smoothed self, cubic trend...). That statistic has two documented failure
modes (FINDINGS_LOG.md): a flexible background absorbs real substructure,
and a stiff one produces inflated sigma next to the disk peak. The
literature fix (Lovdal et al. 2022 and similar) is a randomized null:
build many synthetic datasets in which real 2D clumps are destroyed but
the 1D marginals are kept, and ask how extreme the REAL data are relative
to the DISTRIBUTION of the synthetic ones, bin by bin and region by region.

Randomization schemes (all permute vR among stars; vphi and the star's
completeness weight stay attached.  Independently shuffling BOTH vphi and vR
is distributionally identical to shuffling only one of them -- only the
pairing matters -- so this IS the "shuffle vphi and vR independently" null):

  A "global"   : permute vR across all 3.85M local stars.  Preserves the
                 weighted vphi marginal exactly; preserves the vR marginal
                 exactly in raw counts but only approximately once weighted
                 (vR travels to a star with a different completeness weight).
  B "shell"    : permute vR only among stars in the same 20 pc completeness
                 shell.  The weight is constant within a shell, so BOTH
                 weighted marginals are preserved exactly, shell by shell
                 (and so overall), and any distance-dependent change of the
                 marginals (selection effects) is preserved too.  PRIMARY
                 version of the requested test.
  C "shell+vz" : permute within (shell x |vz|-octile) strata.  Motivation:
                 the smooth disk is NOT a separable f(vphi)g(vR) -- it is a
                 superposition of populations of different age/heat (hot
                 stars lag more AND have broader vR: asymmetric drift), and a
                 mixture of separable pieces is not separable.  A pure
                 marginal-shuffle null therefore "detects" the disk's own
                 non-separability.  |vz| is a heat/age proxy: conditioning
                 on it lets the null carry the age-velocity-dispersion
                 relation, while moving groups (not separated in vz -- see
                 HDBSCAN 3D result in the log) are still destroyed.
  D "shell+vz, eigenframe": as C, but in each stratum the velocities are
                 rotated into the principal axes of that stratum's
                 (vphi, vR) velocity ellipsoid before shuffling and rotated
                 back afterwards, so the null also carries each stratum's
                 vertex deviation (ellipsoid tilt).  Cost: marginals are now
                 preserved along the ellipsoid axes, not exactly along
                 vphi/vR.
  E "local, scale s": (added after A-D turned out to reject the null over
                 ~90% of the map -- the smooth disk itself is wildly
                 non-separable at N=3.85M).  Exact within-shell permutation
                 of vR among stars whose vphi agree to within ~s (Gaussian
                 kernel via jittered-rank micro-blocks, see local_permute),
                 then of vphi among stars whose vR agree to within ~s.  Keeps
                 both weighted marginals exactly AND the joint distribution on
                 scales >~s; destroys clumps narrower than ~s.  This is a
                 "is there 2D structure on scales < s" test.  s = 10/15/25
                 km/s (15 = main).  NOTE: a hard-slice version (fixed-width
                 slices with random phase) was tried first and rejected: the
                 slice-phase randomness inflated sigma_null ~10x and made the
                 test nearly blind.

Validation modes (env vars): MOCK=1 (negative control: velocities replaced
by a smooth 2-component GMM draw) and INJECT=f (positive control: synthetic
sigma=4 km/s clump at the classical Arcturus position) -- see main().

Per-bin statistic: the real weighted histogram and every null histogram are
smoothed identically (box_blur radius 4, 2 passes, as scripts 15-17), then
    Z = (S_real - mean_null) / std_null
per bin (std from the nulls, so it includes correlated-noise from the blur
and the permutation's own sampling noise -- no Poisson assumption).  Also an
empirical one-sided p = (1 + #{null >= real}) / (N_NULL + 1), which saturates
at 1/(N_NULL+1); Z is the Gaussian-extrapolated version beyond that.

Look-elsewhere calibration: each null map is itself scored against the null
ensemble, giving the null distribution of max-Z and of the largest connected
>Z_THRESHOLD region -- a family-wise check that detections exceed what
"marginals only" produce anywhere in the map.

Targeted apertures: for each literature/previously-found feature, the summed
smoothed count in a fixed circular aperture vs the null distribution of that
same sum (z and empirical p).

RESULTS (2026-10-24 run: 1000 nulls B, 400 A/C/D/E15, 200 E10/E25; 45 min;
mock 200 nulls; full log in outputs/27_randomized_null_significance_log.txt):
  - Null-vs-null calibration is clean for every scheme: max |Z| anywhere in a
    null map ~3.3 (max 5.1), largest >4 sigma region in a null <=42 bins.
  - A-D (marginal shuffles) reject the null over ~90% of the map (39% of bins
    >+4 sigma, 53% <-4 sigma).  The smooth 2-GMM MOCK does the same (35%/58%,
    Hercules aperture +45 sigma, Sirius +51 sigma) -> at N=3.85M these nulls
    detect the disk's own non-separability, not moving groups.
  - E (local, s=15) on the mock still gives |Z| up to ~15 at 2-14% fractional
    level: curvature bias of the local null.  Significance is SYSTEMATICS-
    limited (bias ~ few %), not noise-limited (sigma_null ~ 0.1-1%).
  - Bias-corrected aperture excess (real - mock, scheme E15): Sirius +16%,
    Hyades-Pleiades +15%, arch -275 +20% (robust, all schemes/scales);
    Hercules +2% (not distinguishable from method bias at the r=8 aperture,
    although E flags a broad +27% region at vR~+60 on its outer side);
    Arcturus classical -0.1% (null), g1/AF06 +6% vs a -14% mock bias
    (inconclusive, sign depends on the mock).
  - INJECT=0.05 test: a 5% sigma=4 km/s clump at classical Arcturus moves the
    E15 aperture by only +2% frac / +1.4 z -> only clumps >~15-20% of the
    local density would clear the bias floor here.

Run:
    python scripts/27_randomized_null_significance.py  [N_NULL_PRIMARY] [N_NULL_OTHER] [N_NULL_E] [N_NULL_E_CHECK]
    MOCK=1 SCHEMES=B,E E_MAIN_ONLY=1 python ... 200 200 200     (negative control; run before the plot)
    PLOT_ONLY=1 python ...                                       (re-plot from data/27_randomized_null_cache)
"""
import os
import sys
import time

import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage

from _common import box_blur, completeness_weights, load_local_sample, shell_index

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")
CACHE_DIR = os.path.join(DATA_DIR, "27_randomized_null_cache")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

LOCAL_RADIUS_PC = 500.0
SHELL_WIDTH_PC = 20.0

VPHI_RANGE = (-360, -100)
VR_RANGE = (-110, 110)
BINS_VPHI = 220
BINS_VR = 180

DENOISE_RADIUS = 4
DENOISE_PASSES = 2
MIN_NULL_MEAN = 25       # analogous to MIN_MODEL in 15-17
Z_THRESHOLD = 4.0
MIN_REGION_BINS = 20
N_VZ_STRATA = 8
APERTURE_R = 8.0         # km/s radius of targeted apertures
RNG_SEED = 27

N_NULL_PRIMARY = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
N_NULL_OTHER = int(sys.argv[2]) if len(sys.argv) > 2 else 400
E_WIDTHS = (10.0, 15.0, 25.0)   # km/s kernel scales s for scheme E
E_MAIN_W = 15.0
N_NULL_E = int(sys.argv[3]) if len(sys.argv) > 3 else 400
N_NULL_E_CHECK = int(sys.argv[4]) if len(sys.argv) > 4 else 200

LOCAL_VCIRC = -230.0
# Positions in this project's (vphi, vR) frame, as logged in FINDINGS_LOG.md.
FEATURES = {
    "Hercules": (-192.0, 25.0),
    "Hercules inner (HDBSCAN)": (-204.0, 15.0),
    "Sirius": (-248.0, -24.0),
    "Hyades-Pleiades": (-228.0, 25.0),
    "arch -275": (-273.0, 25.0),
    "Arcturus classical": (-130.0, 0.0),
    "Arcturus g1/AF06": (-155.0, 0.0),
}


DX = (VPHI_RANGE[1] - VPHI_RANGE[0]) / BINS_VPHI
DY = (VR_RANGE[1] - VR_RANGE[0]) / BINS_VR


def bin_idx(v, lo, d, nb):
    i = np.floor((v - lo) / d).astype(np.int64)
    i[(i < 0) | (i >= nb)] = -1
    return i


def weighted_hist(ix, iy, w):
    ok = (ix >= 0) & (iy >= 0)
    flat = ix[ok] * BINS_VR + iy[ok]
    return np.bincount(flat, weights=w[ok], minlength=BINS_VPHI * BINS_VR).reshape(BINS_VPHI, BINS_VR)


def smooth(H):
    return box_blur(H, radius=DENOISE_RADIUS, passes=DENOISE_PASSES)


def find_spots(zmap, sign, xc, yc, thr=Z_THRESHOLD):
    mask = np.nan_to_num((sign * zmap) > thr, nan=0.0).astype(bool)
    labels, n_labels = ndimage.label(mask)
    spots = []
    for region_id in range(1, n_labels + 1):
        region_mask = labels == region_id
        area = int(region_mask.sum())
        if area < MIN_REGION_BINS:
            continue
        region_vals = np.where(region_mask, sign * zmap, -np.inf)
        peak_idx = np.unravel_index(np.argmax(region_vals), region_vals.shape)
        ix, iy = np.where(region_mask)
        spots.append({
            "sign": sign, "area_bins": area, "peak_sigma": float(sign * zmap[peak_idx]),
            "peak_vphi": float(xc[peak_idx[0]]), "peak_vR": float(yc[peak_idx[1]]),
            "centroid_vphi": float(xc[ix].mean()), "centroid_vR": float(yc[iy].mean()),
            "mask": region_mask,
        })
    spots.sort(key=lambda s: -s["peak_sigma"])
    return spots


def max_region_area(zmap, thr=Z_THRESHOLD):
    mask = np.nan_to_num(zmap > thr, nan=0.0).astype(bool)
    labels, n = ndimage.label(mask)
    if n == 0:
        return 0
    return int(np.bincount(labels.ravel())[1:].max())


class Stratifier:
    """Pre-sorts stars by stratum so each null is a cheap per-slice shuffle."""

    def __init__(self, groups, vphi, vR, w, eigenframe=False):
        order = np.argsort(groups, kind="stable")
        self.vphi = vphi[order]
        self.vR = vR[order]
        self.w = w[order]
        g = groups[order]
        cuts = np.flatnonzero(np.diff(g)) + 1
        self.bounds = list(zip(np.r_[0, cuts], np.r_[cuts, len(g)]))
        self.eigenframe = eigenframe
        self.ix_fixed = bin_idx(self.vphi, VPHI_RANGE[0], DX, BINS_VPHI)
        if eigenframe:
            # rotate each stratum into its velocity-ellipsoid principal axes;
            # ellipsoid estimated from disk-like stars (|v - disk| < 100) to
            # keep halo outliers from dominating the covariance.
            self.a = np.empty_like(self.vphi)
            self.b = np.empty_like(self.vphi)
            self.rot = []
            self.tilts = []
            for lo, hi in self.bounds:
                X = np.column_stack([self.vphi[lo:hi], self.vR[lo:hi]])
                core = np.hypot(X[:, 0] - LOCAL_VCIRC, X[:, 1]) < 100
                mu = X[core].mean(axis=0)
                C = np.cov((X[core] - mu).T)
                evals, evecs = np.linalg.eigh(C)
                E = evecs[:, ::-1]  # major axis first
                P = (X - mu) @ E
                self.a[lo:hi], self.b[lo:hi] = P[:, 0], P[:, 1]
                self.rot.append((mu, E))
                self.tilts.append(np.degrees(np.arctan2(E[1, 0], E[0, 0])))

    def null_hist(self, rng):
        if not self.eigenframe:
            vR_null = self.vR.copy()
            for lo, hi in self.bounds:
                vR_null[lo:hi] = vR_null[lo:hi][rng.permutation(hi - lo)]
            iy = bin_idx(vR_null, VR_RANGE[0], DY, BINS_VR)
            return weighted_hist(self.ix_fixed, iy, self.w)
        vphi_n = np.empty_like(self.vphi)
        vR_n = np.empty_like(self.vR)
        for (lo, hi), (mu, E) in zip(self.bounds, self.rot):
            b = self.b[lo:hi][rng.permutation(hi - lo)]
            V = np.column_stack([self.a[lo:hi], b]) @ E.T + mu
            vphi_n[lo:hi], vR_n[lo:hi] = V[:, 0], V[:, 1]
        return weighted_hist(bin_idx(vphi_n, VPHI_RANGE[0], DX, BINS_VPHI),
                             bin_idx(vR_n, VR_RANGE[0], DY, BINS_VR), self.w)


BLOCK = 16  # stars per micro-block in the jittered-rank local permutation


def local_permute(shell, key_var, values, sigma_j, rng):
    """Permute `values` among stars of the same shell whose `key_var` are
    close: sort by (shell, key_var + N(0, sigma_j)), cut into consecutive
    micro-blocks of BLOCK stars (never straddling shells), permute inside
    each block.  Two stars sharing a block differ in key_var by
    ~N(0, sqrt(2)*sigma_j), so the result is an exact within-shell
    permutation whose effect is a smooth Gaussian kernel (no hard slice
    edges, no slice-phase variance)."""
    n = len(values)
    key = shell * 1e6 + key_var + rng.normal(0.0, sigma_j, n)
    o = np.argsort(key)
    sh_sorted = shell[o]
    first = np.searchsorted(sh_sorted, sh_sorted, side="left")
    block = sh_sorted * 1e7 + (np.arange(n) - first) // BLOCK
    o2 = np.argsort(block + rng.random(n))   # random order inside each block
    out = np.empty_like(values)
    out[o] = values[o[o2]]
    return out


class LocalShuffler:
    """Scheme E: scale-s conditional ("local") shuffle.  Step 1: vR permuted
    among same-shell stars with vphi within ~s (Gaussian kernel, s=sqrt2*sigma_j);
    step 2: vphi permuted among same-shell stars with (step-1) vR within ~s.
    Null keeps BOTH weighted marginals exactly and the joint (vphi, vR)
    distribution on scales >~s (incl. the disk's large-scale
    non-separability that swamps schemes A-D at N=3.85M), and destroys any
    clump narrower than ~s."""

    def __init__(self, shell, vphi, vR, w, width):
        self.shell = shell.astype(np.float64)
        self.vphi, self.vR, self.w = vphi, vR, w
        self.sigma_j = width / np.sqrt(2.0)

    def null_hist(self, rng):
        vR_n = local_permute(self.shell, self.vphi, self.vR, self.sigma_j, rng)
        vphi_n = local_permute(self.shell, vR_n, self.vphi, self.sigma_j, rng)
        return weighted_hist(bin_idx(vphi_n, VPHI_RANGE[0], DX, BINS_VPHI),
                             bin_idx(vR_n, VR_RANGE[0], DY, BINS_VR), self.w)


def run_scheme(name, strat, n_null, S_real, rng):
    t0 = time.time()
    nulls = np.empty((n_null, BINS_VPHI, BINS_VR), dtype=np.float32)
    for k in range(n_null):
        nulls[k] = smooth(strat.null_hist(rng))
        if (k + 1) % 100 == 0:
            print(f"    [{name}] {k+1}/{n_null} nulls, {time.time()-t0:.0f}s")
    dt = time.time() - t0
    print(f"  [{name}] {n_null} nulls in {dt:.0f}s ({dt/n_null:.2f}s each)")
    return nulls, dt


def zmap_from(nulls, S_real, n=None):
    sub = nulls if n is None else nulls[:n]
    mu = sub.mean(axis=0, dtype=np.float64)
    sd = sub.std(axis=0, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        Z = (S_real - mu) / sd
    Z[(mu < MIN_NULL_MEAN) | (sd <= 0)] = np.nan
    return Z, mu, sd


def main():
    t_start = time.time()
    df = load_local_sample(columns=("vR", "vphi", "vz", "r_cyl_sun_pc"), radius_pc=LOCAL_RADIUS_PC)
    n = len(df)
    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    vz = df["vz"].to_numpy()
    r = df["r_cyl_sun_pc"].to_numpy()
    del df
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {n:,} stars "
          f"(loaded in {time.time()-t_start:.0f}s)")

    w = completeness_weights(r, radius_pc=LOCAL_RADIUS_PC, width_pc=SHELL_WIDTH_PC)
    shell = shell_index(r, radius_pc=LOCAL_RADIUS_PC, width_pc=SHELL_WIDTH_PC)
    vz_edges = np.quantile(np.abs(vz), np.linspace(0, 1, N_VZ_STRATA + 1)[1:-1])
    vz_strat = np.digitize(np.abs(vz), vz_edges)
    print(f"|vz| octile edges: {np.round(vz_edges, 1)} km/s")

    # --- Validation modes (no plot is written in these modes) ---
    # MOCK=1   : negative control. Replace every star's (vphi, vR) by a draw from a
    #            smooth 2-component GMM fitted to the weighted data (same shells and
    #            weights). A smooth-but-non-separable mock: any detection here is
    #            a property of the null scheme, not real substructure.
    # INJECT=f : positive control. Add a Gaussian clump (sigma 4 km/s) at the
    #            classical Arcturus position holding a fraction f of the real
    #            weighted count already inside the r=APERTURE_R aperture.
    validation = False
    if os.environ.get("MOCK"):
        from sklearn.mixture import GaussianMixture
        vrng = np.random.default_rng(1)
        idx = vrng.choice(n, size=500_000, replace=True, p=w / w.sum())
        g = GaussianMixture(2, covariance_type="full", tol=1e-7, max_iter=500, n_init=2, random_state=0)
        g.fit(np.column_stack([vphi[idx], vR[idx]]))
        Xm, _ = g.sample(n)
        Xm = Xm[vrng.permutation(n)]
        vphi, vR = Xm[:, 0].copy(), Xm[:, 1].copy()
        print("MOCK mode: velocities replaced by a smooth 2-comp GMM sample "
              f"(means {np.round(g.means_, 1).tolist()})")
        validation = True
    inj = float(os.environ.get("INJECT", "0"))
    if inj > 0:
        fx, fy = FEATURES["Arcturus classical"]
        in_ap = np.hypot(vphi - fx, vR - fy) < APERTURE_R
        target_w = inj * w[in_ap].sum()
        vrng = np.random.default_rng(2)
        k = int(round(target_w / w.mean() / 0.86))  # ~86% of a sigma=4 Gaussian lands inside r=8
        pick = vrng.integers(0, n, k)
        vphi = np.r_[vphi, vrng.normal(fx, 4.0, k)]
        vR = np.r_[vR, vrng.normal(fy, 4.0, k)]
        w, shell, vz_strat = np.r_[w, w[pick]], np.r_[shell, shell[pick]], np.r_[vz_strat, vz_strat[pick]]
        n = len(vphi)
        print(f"INJECT mode: added {k:,} clump stars at Arcturus classical (target {inj*100:.1f}% of "
              f"aperture weighted count {w[:len(in_ap)][in_ap].sum():,.0f})")
        validation = True

    H_real = weighted_hist(bin_idx(vphi, VPHI_RANGE[0], DX, BINS_VPHI),
                           bin_idx(vR, VR_RANGE[0], DY, BINS_VR), w)
    S_real = smooth(H_real)
    xedges = np.linspace(*VPHI_RANGE, BINS_VPHI + 1)
    yedges = np.linspace(*VR_RANGE, BINS_VR + 1)
    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])
    extent = [xedges[0], xedges[-1], yedges[0], yedges[-1]]
    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")

    sv = shell * N_VZ_STRATA + vz_strat
    schemes = {
        "A_global": (lambda: Stratifier(np.zeros(n, dtype=np.int64), vphi, vR, w), N_NULL_OTHER),
        "B_shell": (lambda: Stratifier(shell, vphi, vR, w), N_NULL_PRIMARY),
        "C_shell_vz": (lambda: Stratifier(sv, vphi, vR, w), N_NULL_OTHER),
        "D_shell_vz_eig": (lambda: Stratifier(sv, vphi, vR, w, eigenframe=True), N_NULL_OTHER),
    }
    for W in (E_WIDTHS if not os.environ.get("E_MAIN_ONLY") else (E_MAIN_W,)):
        schemes[f"E_local_W{W:.0f}"] = (lambda W=W: LocalShuffler(shell, vphi, vR, w, W),
                                        N_NULL_E if W == E_MAIN_W else N_NULL_E_CHECK)
    only = os.environ.get("SCHEMES")
    if only:
        schemes = {k: v for k, v in schemes.items() if k.split("_")[0] in only.split(",")}
    tag = "mock" if os.environ.get("MOCK") else (f"inject{inj:g}" if inj > 0 else "real")
    if os.environ.get("PLOT_ONLY"):
        schemes = {}
    rng = np.random.default_rng(RNG_SEED)
    results = {}
    for name, (factory, n_null) in schemes.items():
        print(f"\n=== Scheme {name}: {n_null} nulls ===")
        strat = factory()
        eig = getattr(strat, "eigenframe", False)
        if eig:
            t = np.array(strat.tilts)
            print(f"  ellipsoid tilt per stratum (deg, major axis vs vphi axis): "
                  f"median {np.median(t):.1f}, 10-90% [{np.percentile(t,10):.1f}, {np.percentile(t,90):.1f}]")
        nulls, dt = run_scheme(name, strat, n_null, S_real, rng)
        del strat
        Z, mu, sd = zmap_from(nulls, S_real)
        p_emp = (1 + (nulls >= S_real[None].astype(np.float32)).sum(axis=0)) / (n_null + 1)

        # Look-elsewhere: score each null against the ensemble (leave-in; bias ~1/N).
        null_maxZ, null_maxA = [], []
        for k in range(min(n_null, 200)):
            with np.errstate(divide="ignore", invalid="ignore"):
                Zk = (nulls[k] - mu) / sd
            Zk[(mu < MIN_NULL_MEAN) | (sd <= 0)] = np.nan
            null_maxZ.append(np.nanmax(Zk))
            null_maxA.append(max_region_area(Zk))
        null_maxZ, null_maxA = np.array(null_maxZ), np.array(null_maxA)

        spots_pos = find_spots(Z, +1, xc, yc)
        spots_neg = find_spots(Z, -1, xc, yc)
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = (S_real - mu) / mu

        # Targeted apertures
        ap = {}
        for fname, (fx, fy) in FEATURES.items():
            m = np.hypot(Xg - fx, Yg - fy) < APERTURE_R
            obs = S_real[m].sum()
            nd = nulls[:, m].sum(axis=1, dtype=np.float64)
            zap = (obs - nd.mean()) / nd.std()
            pe = (1 + (nd >= obs).sum()) / (n_null + 1)
            ap[fname] = {"obs": obs, "null_mean": nd.mean(), "z": zap, "p_emp": pe,
                         "frac": obs / nd.mean() - 1, "maxZ_bin": np.nanmax(np.where(m, Z, np.nan))}

        # Convergence: Z map from first 200 vs all
        conv = None
        if n_null >= 400:
            Z200, _, _ = zmap_from(nulls, S_real, 200)
            ok = np.isfinite(Z) & np.isfinite(Z200)
            d = Z200[ok] - Z[ok]
            spots200 = find_spots(Z200, +1, xc, yc)
            conv = {"corr": np.corrcoef(Z[ok], Z200[ok])[0, 1],
                    "med_abs_dZ": np.median(np.abs(d)), "p99_abs_dZ": np.percentile(np.abs(d), 99),
                    "n_spots_200": len(spots200), "n_spots_all": len(spots_pos),
                    "aperture_z_200": {}}
            for fname, (fx, fy) in FEATURES.items():
                m = np.hypot(Xg - fx, Yg - fy) < APERTURE_R
                nd = nulls[:200, m].sum(axis=1, dtype=np.float64)
                conv["aperture_z_200"][fname] = (S_real[m].sum() - nd.mean()) / nd.std()

        results[name] = dict(Z=Z, mu=mu, sd=sd, p_emp=p_emp, frac=frac, spots_pos=spots_pos,
                             spots_neg=spots_neg, ap=ap, conv=conv, dt=dt, n_null=n_null,
                             null_maxZ=null_maxZ, null_maxA=null_maxA)
        np.savez_compressed(os.path.join(CACHE_DIR, f"{tag}_{name}.npz"), Z=Z, mu=mu, sd=sd, frac=frac,
                            S_real=S_real, n_null=n_null, dt=dt, null_maxZ=null_maxZ, null_maxA=null_maxA,
                            ap=np.array([ap], dtype=object))
        del nulls

        # ---- report
        print(f"  null-vs-null look-elsewhere: max-Z over map median {np.median(null_maxZ):.2f}, "
              f"max {null_maxZ.max():.2f}; largest >{Z_THRESHOLD}σ region in a null: "
              f"median {np.median(null_maxA)}, max {null_maxA.max()} bins")
        # real map vs look-elsewhere null distribution (same statistics, same threshold)
        real_maxZ = float(np.nanmax(Z)) if np.isfinite(Z).any() else float("nan")
        real_maxA = max_region_area(Z)
        print(f"  look-elsewhere check [{name}]: real max Z = {real_maxZ:.2f} "
              f"(null max-Z 95th/99th pct = {np.percentile(null_maxZ, 95):.2f}/{np.percentile(null_maxZ, 99):.2f}, "
              f"fraction of nulls >= real: {np.mean(null_maxZ >= real_maxZ):.3f}); "
              f"real largest >{Z_THRESHOLD}σ region = {real_maxA} bins "
              f"(null 95th/99th pct = {np.percentile(null_maxA, 95):.0f}/{np.percentile(null_maxA, 99):.0f}, "
              f"fraction of nulls >= real: {np.mean(null_maxA >= real_maxA):.3f})")
        fin = np.isfinite(Z)
        print(f"  real map: {np.mean(Z[fin] > Z_THRESHOLD)*100:.1f}% of valid bins >+{Z_THRESHOLD}σ, "
              f"{np.mean(Z[fin] < -Z_THRESHOLD)*100:.1f}% < -{Z_THRESHOLD}σ; "
              f"min p_emp={p_emp.min():.4f}")
        print(f"  {len(spots_pos)} positive / {len(spots_neg)} negative regions (>{Z_THRESHOLD}σ, >={MIN_REGION_BINS} bins):")
        for i, s in enumerate(spots_pos, 1):
            fr = frac[np.unravel_index(np.argmax(np.where(s['mask'], Z, -np.inf)), Z.shape)]
            print(f"    POS #{i}: peak {s['peak_sigma']:.1f}σ at ({s['peak_vphi']:.0f},{s['peak_vR']:.0f}), "
                  f"centroid ({s['centroid_vphi']:.0f},{s['centroid_vR']:.0f}), area {s['area_bins']} bins, "
                  f"peak frac excess {fr*100:+.0f}%")
        for i, s in enumerate(spots_neg[:8], 1):
            print(f"    NEG #{i}: peak -{s['peak_sigma']:.1f}σ at ({s['peak_vphi']:.0f},{s['peak_vR']:.0f}), "
                  f"area {s['area_bins']} bins")
        print(f"  targeted apertures (r={APERTURE_R:.0f} km/s):")
        for fname, a in ap.items():
            print(f"    {fname:26s} z={a['z']:+7.1f}  frac={a['frac']*100:+6.1f}%  p_emp={a['p_emp']:.4f}  "
                  f"max bin Z={a['maxZ_bin']:+.1f}")
        if conv:
            print(f"  convergence 200 vs {n_null}: corr={conv['corr']:.4f}, median|dZ|={conv['med_abs_dZ']:.3f}, "
                  f"99%|dZ|={conv['p99_abs_dZ']:.3f}, regions {conv['n_spots_200']} vs {conv['n_spots_all']}")
            print("    aperture z @200: " + ", ".join(f"{k}={v:+.1f}" for k, v in conv["aperture_z_200"].items()))

    if validation:
        print(f"\nValidation run ({tag}): plot not written. Total runtime {time.time()-t_start:.0f}s")
        return
    make_plot(n, extent, Xg, Yg, xc, yc)
    print(f"Total runtime {time.time()-t_start:.0f}s")


def load_cache(tag, name):
    path = os.path.join(CACHE_DIR, f"{tag}_{name}.npz")
    if not os.path.exists(path):
        return None
    d = np.load(path, allow_pickle=True)
    out = {k: d[k] for k in d.files}
    out["ap"] = d["ap"][0]
    return out


LABEL_OFFSETS = {"Hercules": (6, -14), "Sirius": (6, -12), "Hyades-Pleiades": (6, 9),
                 "arch -275": (-6, 8), "Arcturus classical": (-4, 8), "Arcturus g1/AF06": (-4, -14)}


def make_plot(n, extent, Xg, Yg, xc, yc):
    emain = f"E_local_W{E_MAIN_W:.0f}"
    rows = [("real", "B_shell", "(B) REAL data, full marginal shuffle (vR permuted within completeness shells)"),
            ("real", emain, f"(E) REAL data, local shuffle on scale s={E_MAIN_W:.0f} km/s"),
            ("mock", emain, f"(E) NEGATIVE CONTROL: smooth 2-comp GMM mock, same local shuffle s={E_MAIN_W:.0f} km/s")]
    rows = [(t, nm, ti, load_cache(t, nm)) for t, nm, ti in rows]
    rows = [r for r in rows if r[3] is not None]
    if not rows:
        print("No cached results to plot.")
        return
    mock_ap = {nm: (load_cache("mock", nm) or {}).get("ap") for nm in ("B_shell", emain)}
    print("\nAperture fractional excess, real vs smooth-mock bias floor (real - mock = bias-corrected):")
    for nm in ("B_shell", emain):
        R = load_cache("real", nm)
        if R is None or mock_ap[nm] is None:
            continue
        for f, a in R["ap"].items():
            m = mock_ap[nm][f]
            print(f"  {nm:12s} {f:26s} real {a['frac']*100:+6.1f}% (z{a['z']:+7.1f})  mock {m['frac']*100:+6.1f}% "
                  f"(z{m['z']:+7.1f})  real-mock {(a['frac']-m['frac'])*100:+6.1f}%")

    fig, axes = plt.subplots(len(rows), 2, figsize=(17, 6.3 * len(rows)), squeeze=False)
    for row, (tag, name, title, R) in enumerate(rows):
        axZ, axS = axes[row]
        Z = R["Z"]
        im = axZ.imshow(np.clip(Z, -30, 30).T, origin="lower", extent=extent, aspect="auto",
                        cmap="RdBu_r", vmin=-30, vmax=30)
        axZ.contour(Xg, Yg, np.nan_to_num(Z), levels=[-Z_THRESHOLD, Z_THRESHOLD], colors=["navy", "darkred"],
                    linewidths=0.6)
        fig.colorbar(im, ax=axZ, label="Z = (data − ⟨null⟩)/σ_null  (clipped ±30)")
        axZ.set_title(f"{title}\nper-bin Z map, N_null={int(R['n_null'])}; null-vs-null max|Z|≈"
                      f"{np.median(R['null_maxZ']):.1f}", fontsize=9.5)
        axS.imshow(np.log1p(R["S_real"].T), origin="lower", extent=extent, aspect="auto", cmap="Greys")
        sp = find_spots(Z, +1, xc, yc)
        sn = find_spots(Z, -1, xc, yc)
        for i, s in enumerate(sp, 1):
            axS.contour(s["mask"].T.astype(float), levels=[0.5], extent=extent, colors=["red"], linewidths=1.6)
            axS.contourf(s["mask"].T.astype(float), levels=[0.5, 1.5], extent=extent, colors=["red"], alpha=0.22)
            pk = np.unravel_index(np.argmax(np.where(s["mask"], Z, -np.inf)), Z.shape)
            axS.annotate(f"#{i} +{s['peak_sigma']:.0f}σ ({R['frac'][pk]*100:+.0f}%)", (s["peak_vphi"], s["peak_vR"]),
                         color="darkred", fontsize=8, fontweight="bold", ha="center", va="bottom")
        for s in sn:
            axS.contour(s["mask"].T.astype(float), levels=[0.5], extent=extent, colors=["blue"], linewidths=1.0)
        axS.set_title(f"{title}\n>+{Z_THRESHOLD:.0f}σ regions (red, ≥{MIN_REGION_BINS} bins, peak σ and frac. excess); "
                      f"<−{Z_THRESHOLD:.0f}σ outlined blue", fontsize=9.5)
        for a in (axZ, axS):
            a.axvline(LOCAL_VCIRC, color="darkorange", ls=":", lw=1.2)
            for fname, (mx, my) in FEATURES.items():
                if "inner" in fname:
                    continue
                ap = R["ap"][fname]
                a.plot(mx, my, marker="x", color="darkorange", ms=9, mew=2)
                a.annotate(f"{fname}: {ap['z']:+.0f}σ, {ap['frac']*100:+.0f}%", (mx, my), color="darkorange",
                           fontsize=7.5, fontweight="bold", xytext=LABEL_OFFSETS.get(fname, (5, -12)),
                           textcoords="offset points", ha="right" if LABEL_OFFSETS.get(fname, (1,))[0] < 0 else "left")
            a.set_xlabel("$v_\\phi$ [km/s]")
            a.set_ylabel("$v_R$ [km/s]")
            a.set_xlim(VPHI_RANGE)
            a.set_ylim(VR_RANGE)
    fig.suptitle(f"Randomized-null significance, no parametric background: N={n:,} stars, r<{LOCAL_RADIUS_PC:.0f}pc, "
                 f"completeness-weighted.  Orange = r={APERTURE_R:.0f} km/s aperture z and fractional excess vs null.\n"
                 f"Row 3 shows what each null produces on a featureless smooth mock: |Z| there is method bias, "
                 f"not substructure.", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    out_path = os.path.join(OUT_DIR, "27_randomized_null_significance.png")
    fig.savefig(out_path, dpi=120)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
