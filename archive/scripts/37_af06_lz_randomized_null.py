"""
Phase 9 follow-up - AF06/g1 ("Arcturus g1"), a proper randomized-null test
IN THE SPACE AND VOLUME WHERE IT WAS ACTUALLY FOUND

Why this script exists
  23_angular_momentum_wavelet.py found a +8.2 sigma (Lz, vR) feature at
  Lz=-1257 kpc km/s, vR~0 (vphi~-155 at R0) in a WIDE sample (galactocentric
  R in [7.5,8.7] kpc, |z|<1.0 kpc -- not the local 500pc sphere), using the
  wavelet's own exact-Poisson-noise significance. 27_randomized_null_
  significance.py -- this project's most rigorous, bias-corrected
  significance test -- later re-tested this feature and called it
  "inconclusive" (+6%, sensitive to the mock model). BUT: script 27 tested
  it at (vphi,vR)=(-155,0) in the LOCAL 500pc sphere, in RAW vphi, not in
  Lz, and not in the wide R-annulus sample where the signal is strongest.
  Script 23's own log even reports the SAME 500pc sphere gives +6.8 sigma
  when binned in Lz, but only +2.0 when binned in vphi*R0 -- i.e. testing
  in vphi instead of Lz dilutes the signal, exactly the mismatch being
  fixed here. FINDINGS_LOG.md has flagged this position as "inconclusive,
  one [rigorous] method only" ever since -- this script gives it a second,
  properly-matched method.

What's actually different here vs. script 27's test
  1. Space: Lz = R*vphi (not raw vphi) is the x-axis, exactly as in script
     23's own detection.
  2. Volume: the WIDE sample (R in [7.5,8.7] kpc, |z|<1.0 kpc, poe>5) from
     23's SAMPLES["main"] -- not the local 500pc sphere.
  3. Everything else reuses this project's established, validated
     machinery verbatim or by direct analogy:
       - box_blur smoothing: scripts/_common.py, unchanged.
       - Bias-corrected aperture excess (real minus a smooth-GMM MOCK run
         through the identical null pipeline): 27_randomized_null_
         significance.py's MOCK mode, unchanged in spirit.
       - Scheme B ("global/shell", vR permuted within strata) and Scheme E
         ("local", bidirectional scale-s shuffle): 27's Stratifier/
         LocalShuffler/local_permute, generalized from (vphi,vR) to
         (Lz,vR) and from 20pc heliocentric-distance shells to narrow
         galactocentric-R strata (the natural stratifying variable for
         this volume -- preserves any R-dependent population mix /
         selection effect, the same role shells played for 27).
  Completeness weighting: UNWEIGHTED (w=1), per script 23's own documented
  design decision for this R-annulus x |z|-slab geometry (a heliocentric
  shell weight model is wrong for this volume, and Gaia's selection
  depends on position/brightness, not velocity, to first order -- see
  23's docstring for the full argument, unchanged here).

Aperture: reuses 23's own post-hoc "Arcturus box" literally -- Lz in
KB19's own tabulated V in [-127,-91] range (+-50 kpc km/s margin), |vR|<=30
-- rather than inventing a new one, so this is a genuine like-for-like
re-test of the exact region 23 flagged, not a new post-hoc choice.

Run:
    python scripts/37_af06_lz_randomized_null.py           [N_NULL_B] [N_NULL_E]
    MOCK=1 python scripts/37_af06_lz_randomized_null.py    [N_NULL_B] [N_NULL_E]   (negative control)
"""
import os
import sys
import time

import matplotlib.pyplot as plt
import numpy as np
import pyarrow.dataset as pads
from scipy import ndimage

from _common import box_blur

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")
os.makedirs(OUT_DIR, exist_ok=True)

R0 = 8.122
V_SUN_PHI = 245.6

# ---- sample: verbatim "main" definition from 23_angular_momentum_wavelet.py ----
R_RANGE = (7.5, 8.7)
Z_RANGE = (0.0, 1.0)
POE_MIN = 5.0
N_R_STRATA = 48          # narrow R-bins across the 1.2kpc range (~25pc each)
N_DSUN_STRATA = 10       # heliocentric-distance deciles within each R-bin -- see
                         # module docstring: script 23 itself flags that the
                         # stellar-population mix (and hence kinematics) is
                         # heliocentric-distance-dependent at this volume (far
                         # stars are luminous, kinematically hotter giants); an
                         # R-bin alone spans near-side to far-side stars at
                         # very different heliocentric distances and mixes
                         # them, which a first version of this script showed
                         # produces a huge spurious null-rejection (same
                         # "disk is non-separable" failure mode documented for
                         # schemes A-D in 27_randomized_null_significance.py,
                         # just along a dimension 27 didn't need to stratify
                         # by). Stratifying by (R-bin, dsun-decile) jointly
                         # fixes it, mirroring 27's own shell*vz_strata fix.

# ---- grid (shares bin size with script 23's 2D plane) ---------------------
LZ_RANGE = (-2925.0, -500.0)
VR_RANGE = (-110.0, 110.0)
DLZ = 10.0
DVR = (VR_RANGE[1] - VR_RANGE[0]) / 180
BINS_LZ = int(round((LZ_RANGE[1] - LZ_RANGE[0]) / DLZ))
BINS_VR = 180

DENOISE_RADIUS = 4
DENOISE_PASSES = 2
MIN_NULL_MEAN = 25
APERTURE_R = 8.0  # unused directly; box aperture below mirrors 23's own definition

N_NULL_B = int(sys.argv[1]) if len(sys.argv) > 1 else 500
N_NULL_E = int(sys.argv[2]) if len(sys.argv) > 2 else 400
E_WIDTH = 80.0   # kpc km/s, ~ scale j=3 (2^3*10=80) where 23 found the feature
RNG_SEED = 37
BLOCK = 16

LOG_LINES = []


def log(msg=""):
    print(msg)
    LOG_LINES.append(str(msg))


def vphi_from_V(V):
    return -(V_SUN_PHI + V)


KB_ARCTURUS_LZ = (R0 * vphi_from_V(-91.0), R0 * vphi_from_V(-127.0))  # (-1256, -963)
AF06_BOX = (min(KB_ARCTURUS_LZ) - 50.0, max(KB_ARCTURUS_LZ) + 50.0)   # Lz window
AF06_VR_HALF = 30.0                                                   # |vR| <= 30


def load_main_sample():
    cols = ["R", "z", "vR", "vphi", "parallax", "parallax_error", "r_cyl_sun_pc"]
    tb = pads.dataset(PROCESSED_DIR, format="parquet").to_table(columns=cols)
    d = {c: tb[c].to_numpy() for c in cols}
    poe = d["parallax"] / d["parallax_error"]
    m = ((d["R"] >= R_RANGE[0]) & (d["R"] < R_RANGE[1])
         & (np.abs(d["z"]) >= Z_RANGE[0]) & (np.abs(d["z"]) < Z_RANGE[1])
         & (poe > POE_MIN))
    R, vR, vphi, dsun = d["R"][m], d["vR"][m], d["vphi"][m], d["r_cyl_sun_pc"][m]
    Lz = R * vphi
    return R, Lz, vR, dsun


def joint_strata(R, dsun):
    """R-bin x heliocentric-distance-decile, see module docstring."""
    r_edges = np.linspace(R_RANGE[0], R_RANGE[1], N_R_STRATA + 1)
    r_bin = np.clip(np.digitize(R, r_edges) - 1, 0, N_R_STRATA - 2)
    d_edges = np.quantile(dsun, np.linspace(0, 1, N_DSUN_STRATA + 1)[1:-1])
    d_bin = np.digitize(dsun, d_edges)
    return r_bin * N_DSUN_STRATA + d_bin


def bin_idx(v, lo, d, nb):
    i = np.floor((v - lo) / d).astype(np.int64)
    i[(i < 0) | (i >= nb)] = -1
    return i


def hist2d(Lz, vR):
    ix = bin_idx(Lz, LZ_RANGE[0], DLZ, BINS_LZ)
    iy = bin_idx(vR, VR_RANGE[0], DVR, BINS_VR)
    ok = (ix >= 0) & (iy >= 0)
    flat = ix[ok] * BINS_VR + iy[ok]
    return np.bincount(flat, minlength=BINS_LZ * BINS_VR).reshape(BINS_LZ, BINS_VR).astype(float)


def smooth(H):
    return box_blur(H, radius=DENOISE_RADIUS, passes=DENOISE_PASSES)


def permute_within(groups, values, rng):
    o_stable = np.argsort(groups, kind="stable")
    o_rand = np.argsort(groups + rng.random(len(groups)))
    out = np.empty_like(values)
    out[o_stable] = values[o_rand]
    return out


def local_permute(strat, key_var, values, sigma_j, rng):
    """Verbatim logic from 27_randomized_null_significance.py's local_permute,
    with 'shell' generalized to any integer stratum array (here: R-bin)."""
    n = len(values)
    key = strat * 1e6 + key_var + rng.normal(0.0, sigma_j, n)
    o = np.argsort(key)
    st_sorted = strat[o]
    first = np.searchsorted(st_sorted, st_sorted, side="left")
    block = st_sorted * 1e7 + (np.arange(n) - first) // BLOCK
    o2 = np.argsort(block + rng.random(n))
    out = np.empty_like(values)
    out[o] = values[o[o2]]
    return out


class BShuffler:
    """Scheme B analogue: vR permuted within R-strata; Lz (=R*vphi, vphi
    untouched) is therefore EXACTLY unchanged for every star in every null
    -- the Lz marginal is preserved exactly by construction, same role
    27's shell-exact marginal preservation played for vphi."""

    def __init__(self, strat, Lz, vR):
        self.strat, self.Lz, self.vR = strat, Lz, vR

    def null_hist(self, rng):
        vR_n = permute_within(self.strat, self.vR, rng)
        return hist2d(self.Lz, vR_n)


class EShuffler:
    """Scheme E analogue: bidirectional local shuffle at scale s in (Lz,vR),
    within R-strata. Step 1 permutes vR among same-stratum stars with Lz
    within ~s; step 2 permutes Lz among same-stratum stars with (new) vR
    within ~s. Destroys (Lz,vR) structure narrower than ~s; preserves both
    marginals within each R-stratum on larger scales -- the generalization
    of 27's LocalShuffler from (vphi,vR) to (Lz,vR)."""

    def __init__(self, strat, Lz, vR, width):
        self.strat, self.Lz, self.vR = strat, Lz, vR
        self.sigma_j = width / np.sqrt(2.0)

    def null_hist(self, rng):
        vR_n = local_permute(self.strat, self.Lz, self.vR, self.sigma_j, rng)
        Lz_n = local_permute(self.strat, vR_n, self.Lz, self.sigma_j, rng)
        return hist2d(Lz_n, vR_n)


def run_scheme(name, shuffler, n_null, rng):
    t0 = time.time()
    nulls = np.empty((n_null, BINS_LZ, BINS_VR), dtype=np.float32)
    for k in range(n_null):
        nulls[k] = smooth(shuffler.null_hist(rng))
        if (k + 1) % 100 == 0:
            log(f"    [{name}] {k+1}/{n_null} nulls, {time.time()-t0:.0f}s")
    log(f"  [{name}] {n_null} nulls in {time.time()-t0:.0f}s ({(time.time()-t0)/n_null:.2f}s each)")
    return nulls


def aperture_excess(S_real, nulls, Xg, Yg):
    m = (Xg >= AF06_BOX[0]) & (Xg <= AF06_BOX[1]) & (np.abs(Yg) <= AF06_VR_HALF)
    obs = S_real[m].sum()
    nd = nulls[:, m].sum(axis=1, dtype=np.float64)
    z = (obs - nd.mean()) / nd.std()
    p_emp = (1 + (nd >= obs).sum()) / (len(nd) + 1)
    frac = obs / nd.mean() - 1
    return {"obs": obs, "null_mean": nd.mean(), "null_std": nd.std(), "z": z, "p_emp": p_emp, "frac": frac}


def main():
    t0 = time.time()
    R, Lz, vR, dsun = load_main_sample()
    n = len(R)
    log(f"Main sample (23_angular_momentum_wavelet.py definition: {R_RANGE[0]}<R<{R_RANGE[1]} kpc, "
        f"|z|<{Z_RANGE[1]} kpc, poe>{POE_MIN}): {n:,} stars (loaded in {time.time()-t0:.0f}s)")
    log(f"AF06/g1 aperture (23's own post-hoc box): Lz in [{AF06_BOX[0]:.0f},{AF06_BOX[1]:.0f}] kpc km/s, "
        f"|vR|<={AF06_VR_HALF:.0f}")

    strat = joint_strata(R, dsun)

    mock_mode = bool(os.environ.get("MOCK"))
    if mock_mode:
        from sklearn.mixture import GaussianMixture
        vrng = np.random.default_rng(1)
        idx = vrng.choice(n, size=min(500_000, n), replace=True)
        g = GaussianMixture(2, covariance_type="full", tol=1e-7, max_iter=500, n_init=2, random_state=0)
        g.fit(np.column_stack([Lz[idx], vR[idx]]))
        Xm, _ = g.sample(n)
        Xm = Xm[vrng.permutation(n)]
        Lz, vR = Xm[:, 0].copy(), Xm[:, 1].copy()
        log(f"MOCK mode: (Lz,vR) replaced by a smooth 2-comp GMM sample (means {np.round(g.means_, 1).tolist()})")

    H_real = hist2d(Lz, vR)
    S_real = smooth(H_real)
    xe = np.linspace(*LZ_RANGE, BINS_LZ + 1)
    ye = np.linspace(*VR_RANGE, BINS_VR + 1)
    xc, yc = 0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:])
    Xg, Yg = np.meshgrid(xc, yc, indexing="ij")
    extent = [xe[0], xe[-1], ye[0], ye[-1]]

    rng = np.random.default_rng(RNG_SEED)
    results = {}
    for name, shuffler, n_null in [
        ("B_Rstrat", BShuffler(strat, Lz, vR), N_NULL_B),
        (f"E_local_W{E_WIDTH:.0f}", EShuffler(strat, Lz, vR, E_WIDTH), N_NULL_E),
    ]:
        log(f"\n=== Scheme {name}: {n_null} nulls ===")
        nulls = run_scheme(name, shuffler, n_null, rng)
        mu, sd = nulls.mean(axis=0, dtype=np.float64), nulls.std(axis=0, dtype=np.float64)
        with np.errstate(divide="ignore", invalid="ignore"):
            Z = (S_real - mu) / sd
        Z[(mu < MIN_NULL_MEAN) | (sd <= 0)] = np.nan
        ap = aperture_excess(S_real, nulls, Xg, Yg)
        log(f"  AF06/g1 aperture: observed={ap['obs']:.0f}, null mean={ap['null_mean']:.0f} +/- {ap['null_std']:.0f}, "
            f"z={ap['z']:+.1f}, frac excess={ap['frac']*100:+.1f}%, p_emp={ap['p_emp']:.4f}")
        results[name] = dict(Z=Z, ap=ap, S_real=S_real)
        del nulls

    tag = "mock" if mock_mode else "real"
    np.savez_compressed(
        os.path.join(OUT_DIR, f"37_af06_lz_randomized_null_{tag}.npz"),
        **{f"{name}_Z": r["Z"] for name, r in results.items()},
        **{f"{name}_ap_z": r["ap"]["z"] for name, r in results.items()},
        **{f"{name}_ap_frac": r["ap"]["frac"] for name, r in results.items()},
        S_real=results[list(results)[0]]["S_real"],
    )

    if mock_mode:
        log(f"\nMOCK run done ({tag}). Total runtime {time.time()-t0:.0f}s")
        with open(os.path.join(OUT_DIR, "37_af06_lz_randomized_null_log.txt"), "a", encoding="utf-8") as f:
            f.write("\n".join(LOG_LINES) + "\n")
        return

    # ---------------- plot ----------------
    fig, axes = plt.subplots(1, 3, figsize=(20, 6))
    axes[0].imshow(np.log1p(results["B_Rstrat"]["S_real"].T), origin="lower", extent=extent,
                   aspect="auto", cmap="Greys")
    axes[0].set_title(f"Weighted density (log), 'main' sample N={n:,}", fontsize=10)

    for ax, name in zip(axes[1:], results):
        Z = results[name]["Z"]
        im = ax.imshow(np.clip(Z, -30, 30).T, origin="lower", extent=extent, aspect="auto",
                       cmap="RdBu_r", vmin=-30, vmax=30)
        fig.colorbar(im, ax=ax, label="Z")
        ax.set_title(f"Scheme {name}: Z map\nAF06/g1 aperture z={results[name]['ap']['z']:+.1f}, "
                     f"frac={results[name]['ap']['frac']*100:+.0f}%", fontsize=10)

    for ax in axes:
        ax.add_patch(plt.Rectangle((AF06_BOX[0], -AF06_VR_HALF), AF06_BOX[1] - AF06_BOX[0],
                                    2 * AF06_VR_HALF, fill=False, ec="lime", lw=1.5))
        ax.axvline(R0 * -130.0, color="orange", ls=":", lw=1.2)  # classical Arcturus marker
        ax.set_xlabel("$L_z = R v_\\phi$ [kpc km/s]")
        ax.set_ylabel("$v_R$ [km/s]")
    fig.suptitle("AF06/g1 feature: randomized-null test in (Lz,vR), same volume/space as "
                 "23_angular_momentum_wavelet.py's own +8.2σ detection\n"
                 "(green box = AF06/g1 aperture reused verbatim from script 23; orange line = classical Arcturus Lz)",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out_path = os.path.join(OUT_DIR, "37_af06_lz_randomized_null.png")
    fig.savefig(out_path, dpi=140)
    log(f"\nSaved {out_path}")
    log(f"Total runtime {time.time()-t0:.0f}s")

    with open(os.path.join(OUT_DIR, "37_af06_lz_randomized_null_log.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(LOG_LINES) + "\n")


if __name__ == "__main__":
    main()
