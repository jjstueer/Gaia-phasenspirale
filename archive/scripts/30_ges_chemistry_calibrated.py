"""
Phase 5e - GES [alpha/Fe] test redone with the OFFICIAL GSP-Spec calibration

Follow-up to 26_ges_chemistry_test.py, whose [alpha/Fe] result was
inconclusive: hot GES box (|vR|>150) offset -0.025+-0.015 dex vs the native
disk track at fixed ([M/H], logg) for the 'good' quality cut, flipping to
+0.046+-0.017 dex (alpha-RICH) for the 'strict' cut. 26 used RAW GSP-Spec.

Which calibration, and why (checked 2026-10-24 against the primary sources):
  * Gaia DR3 GSP-Spec values in gaiadr3.astrophysical_parameters are
    "deliberately uncalibrated" (Recio-Blanco et al. 2023, A&A 674, A29,
    arXiv:2206.05541, Sect. 9; ESA page "Gaia DR3 GSP-spec metallicity/logG
    calibration", cosmos.esa.int/web/gaia/dr3-gspspec-metallicity-logg-calibration).
    The archive has NO calibrated [M/H]/[alpha/Fe] columns (column list
    checked: only *_gspspec, *_lower, *_upper, *_nlines, *_linescatter, flags).
    So nothing needs (or can) be re-downloaded; the user applies the
    published polynomials. Coefficients below are copied verbatim from the
    official DPAC files CalibCoeffs_logg.csv / CalibCoeffs_teff.csv in
    CalibrationCoefficientsGSPSpecMetallicityLOGG.zip on that ESA page
    (= Tables 3 and 4 of Recio-Blanco+2023).
  * [M/H] (paper Eq. 2, field stars, fit to APOGEE DR17+GALAH DR3+RAVE DR6):
        [M/H]_cal = [M/H] + 0.274 - 0.1373 g - 0.0050 g^2 + 0.0048 g^3,
    g = UNCALIBRATED logg_gspspec, no validity clamp in the official table.
    (The open-cluster 4th-order alternative is thin-disc/metal-rich only, so
    not appropriate for GES.)
  * [alpha/Fe] (paper Eq. 3/4, Table 4 "alphaFe"; zero-point defined so that
    solar-neighbourhood, solar-[M/H], LSR-velocity stars have <[alpha/Fe]>=0
    at every logg):
        [a/Fe]_cal = [a/Fe] - 0.5809 + 0.7018 g - 0.2402 g^2 + 0.0239 g^3,
    g = uncalibrated logg clamped to the validity range [1.01, 4.85] (the
    official CalibrationExample.py clamps to the limits; the ESA page allows
    "exclude, or evaluate at the nearest limit"). This is the DEFAULT here.
  * Alternatives also run as robustness checks (all from the same tables):
      cal4   : Table 4 "alphaFe_2", 4th-degree in logg, range [0.84, 4.44]
               (fit with the extrapol flag relaxed to <=1)
      calT   : Teff-based [alpha/Fe]: p(t), t = Teff/5750, valid 4000-6830 K
               (paper recommends it when hot dwarfs are included; similar to
               the logg version for Teff<~5500 K)
      cal_in : default cal, but stars outside logg [1.01,4.85] are DROPPED
               instead of clamped.
    Caveat (honest): all calibration samples are near-solar [M/H]; the paper
    does not validate the corrections at [M/H] < -1, i.e. exactly the GES
    regime. They are zero-point corrections vs logg (and Teff), NOT
    metallicity-dependent corrections.

Key consequence for THIS test: the calibrations are additive functions of
logg (or Teff) only. 26's residual already compares each star with disk
stars in the SAME ([M/H], logg) bin, so a logg-only offset cancels to first
order (it survives only through the within-bin logg spread, the [M/H] bin
reshuffling from the logg-dependent [M/H] shift, and the 1D fall-back track).
We therefore expect little change in 26's own statistic, and add two
residual definitions that the calibration actually unlocks / tests:
  bin2d : 26's method unchanged ([M/H], logg) bins, on calibrated values.
  bin1d : track in [M/H] ONLY (no logg matching). Only legitimate after
          calibration (which is meant to remove the logg trend); the box is
          72% giants vs 19% for the disk, so on RAW values this is badly
          biased. Shows whether the calibration really removes the mix bias.
  knn   : matched control: local-linear fit of [a/Fe] over the K=50 nearest
          DISK stars in ([M/H]/0.1, logg/0.25, Teff/150 K, G/0.5 mag),
          evaluated at the star -- also matches Teff (second-order Teff
          trends, paper Sect. 9.1.2) and magnitude (S/N), which 26 did not,
          and avoids 26's 0.5-dex logg-bin granularity. Reference stars get
          a leave-self-out residual.

Quality ladder (flag digits per Recio-Blanco+2023 Table 2; 0-2 vbroadT/G/M,
3-5 vradT/G/M, 6 fluxNoise, 7 extrapol, 8-12 negFlux,nanFlux,emission,
nullFluxErr,KMgiantPar):
  good    : 26 baseline (digits 0-7 <=1, 8-12 ==0, both half-errors <0.2)
  ext0    : good + extrapol==0  (the paper's own calibration-sample cut)
  hq      : good + extrapol==0 + fluxNoise==0 (~Gaia Collab. 2023 chemical
            cartography "high quality": fluxNoise==0)
  cool    : good + Teff<6000 K (paper's cut for clean alpha sequences)
  strict  : 26 strict (all 13 digits == 0)

Headline statistic (same as 26): mean residual of box stars with
-1.5 < [M/H] < -0.5 MINUS mean residual of disk-reference stars in the same
window, bootstrap error. NEGATIVE = alpha-poor = GES prediction.
Reference: disk = |v - v_disk| < 210 & outside box (26); variant 'thick'
= |v - v_disk| < 150 & vphi < -100 (removes possible GES/halo stars from
the metal-poor end of the reference track, the confound 26 flagged).

RESULTS (2026-10-24 run; full numbers in the log):
  * Calibration does NOT produce the expected low-alpha GES signature.
    Hot-box offset (method bin2d = 26's statistic), raw -> cal:
      good  -0.025+-0.015 -> -0.021+-0.021 ; ext0 -0.026 -> +0.007+-0.010 ;
      hq +0.007 -> +0.028+-0.017 ; strict +0.042 -> +0.049+-0.018.
    Across 5 quality cuts x 5 calibration variants x 3 residual methods the
    offset spans about -0.05..+0.065 dex; NOT ONE configuration approaches
    the expected -0.1..-0.2. Once grid-edge stars are removed (ext0 / hq /
    strict / cal_in), every calibrated value is >= 0 (alpha-normal to mildly
    alpha-RICH), so the "sign flip" is gone but in the wrong direction.
  * The negative 'good' value is driven by a handful of GRID-EDGE solutions
    (logg ~5.5, Teff 2850-2975 K, [a/Fe] pinned at -0.39, extrapol flag=1;
    4 of the 98 hot-box stars in the calibrated window, 1 in the raw window).
    Dropping logg-out-of-range stars (cal_in) or requiring extrapol==0 moves
    the 'good' offset from ~-0.02 to ~+0.01..+0.02.
  * Residual-method systematics (~0.04 dex between 26's 0.5-dex logg bins
    and continuous kNN matching) are as large as any measured offset.
  * Purest kinematic GES (box, |vR|>200, giants, -1.5<[M/H]_cal<-0.9):
    median calibrated [a/Fe] = +0.43 vs +0.38 for the disk reference; 0% of
    them below [a/Fe]_cal = 0.15. No low-alpha population is seen locally,
    in tension with Gaia Collaboration, Recio-Blanco+2023 (A&A 674, A38),
    who find GES (E-Lz selected, Medium Quality sample) reaching
    [a/Fe]~0 at [M/H]~-1.2 in GSP-Spec. Unresolved; candidate causes:
    Ca-dominated GSP-Spec [a/Fe] with few lines in metal-poor giants,
    chemistry coverage only ~5% in the box (selection on which stars get an
    [a/Fe] at all), small N (~90 stars).

Run:
    python scripts/30_ges_chemistry_calibrated.py
Outputs:
    outputs/30_ges_chemistry_calibrated.png
    outputs/30_ges_chemistry_calibrated_table.csv
    outputs/30_ges_chemistry_calibrated_log.txt  (stdout copy)
"""
import io
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.neighbors import NearestNeighbors

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")
CHEM_DIR = os.path.join(DATA_DIR, "gaia_dr3_gspspec_metallicity")
os.makedirs(OUT_DIR, exist_ok=True)

LOCAL_RADIUS_PC = 500.0
LOCAL_VCIRC = -230.0
TOOMRE_HALO_CUT = 210.0
THICK_REF_CUT = 150.0
LOW_ROT_VPHI = (-70.0, 50.0)
HOT_VR = 150.0
COOL_VR = 100.0
MAX_HALF_ERR = 0.2
GIANT_LOGG = 3.5
MH_BINS = np.arange(-2.5, 1.01, 0.1)
LOGG_BINS = np.arange(0.0, 5.51, 0.5)
MP_WINDOW = (-1.5, -0.5)
KNN_K = 50
KNN_SCALES = np.array([0.1, 0.25, 150.0, 0.5])  # [M/H], logg, Teff, G
N_BOOT = 2000
RNG = np.random.default_rng(0)

# ---- Official DPAC calibration coefficients (CalibCoeffs_logg.csv / _teff.csv) ----
# rows: p0..p4, (min, max) of the independent variable
CAL = {
    "MH":        ([0.274, -0.1373, -0.0050, 0.0048, 0.0], (-9999.99, 9999.99)),
    "alphaFe":   ([-0.5809, 0.7018, -0.2402, 0.0239, 0.0], (1.01, 4.85)),
    "alphaFe_2": ([-0.2838, 0.3713, -0.1236, 0.0106, 0.0002], (0.84, 4.44)),
    "logg":      ([0.4496, -0.0036, -0.0224, 0.0, 0.0], (-9999.99, 9999.99)),
    "alphaFe_T": ([-6.6960, 20.8770, -21.0976, 6.8313, 0.0], (4000.0, 6830.0)),  # in t = Teff/5750
}


def cal_poly(x, key, scale=1.0):
    """Polynomial correction, independent variable clamped to the validity
    limits exactly as the official CalibrationExample.py does."""
    coeffs, (lo, hi) = CAL[key]
    xc = np.clip(x, lo, hi) / scale
    return np.polynomial.polynomial.polyval(xc, coeffs)


def calibrate(mh, af, logg, teff):
    """Returns dict name -> (mh_used, af_used, logg_used, valid_mask)."""
    mh_c = mh + cal_poly(logg, "MH")
    logg_c = logg + cal_poly(logg, "logg")
    ok = np.ones(len(mh), bool)
    in_rng = (logg >= CAL["alphaFe"][1][0]) & (logg <= CAL["alphaFe"][1][1])
    in_rngT = (teff >= 4000) & (teff <= 6830)
    return {
        "raw":    (mh, af, logg, ok),
        "cal":    (mh_c, af + cal_poly(logg, "alphaFe"), logg_c, ok),
        "cal4":   (mh_c, af + cal_poly(logg, "alphaFe_2"), logg_c, ok),
        "calT":   (mh_c, af + np.polynomial.polynomial.polyval(np.clip(teff, 4000, 6830) / 5750.0,
                                                                CAL["alphaFe_T"][0]), logg_c, in_rngT),
        "cal_in": (mh_c, af + cal_poly(logg, "alphaFe"), logg_c, in_rng),
    }


# --- copied from 26 (in turn from 24) ---
def flag_digits(flags: pd.Series) -> np.ndarray:
    s = flags.astype(str).str.pad(41, side="right", fillchar="9").str[:13]
    buf = "".join(s.tolist()).encode("ascii")
    return (np.frombuffer(buf, dtype=np.uint8).reshape(-1, 13) - ord("0")).astype(np.int8)


def load() -> pd.DataFrame:
    kin = pd.read_parquet(PROCESSED_DIR, columns=["source_id", "vR", "vphi", "vz", "z", "r_cyl_sun_pc",
                                                  "phot_g_mean_mag", "bp_rp"])
    kin = kin[kin["r_cyl_sun_pc"] < LOCAL_RADIUS_PC].reset_index(drop=True)
    chem = pd.read_parquet(CHEM_DIR).drop_duplicates("source_id")
    return kin.merge(chem, on="source_id", how="left", indicator=True)


def quality_masks(df: pd.DataFrame):
    has = df["_merge"].eq("both").to_numpy()
    f = np.full((len(df), 13), 9, dtype=np.int8)
    f[has] = flag_digits(df.loc[has, "flags_gspspec"])
    base = (f[:, :8] <= 1).all(axis=1) & (f[:, 8:13] == 0).all(axis=1)
    mh_err = 0.5 * (df["mh_gspspec_upper"] - df["mh_gspspec_lower"])
    a_err = 0.5 * (df["alphafe_gspspec_upper"] - df["alphafe_gspspec_lower"])
    good = (has & base & df["alphafe_gspspec"].notna().to_numpy()
            & (mh_err < MAX_HALF_ERR).to_numpy() & (a_err < MAX_HALF_ERR).to_numpy())
    teff = df["teff_gspspec"].to_numpy()
    return {
        "good": good,
        "ext0": good & (f[:, 7] == 0),
        "hq": good & (f[:, 7] == 0) & (f[:, 6] == 0),
        "cool": good & (teff < 6000),
        "strict": good & (f == 0).all(axis=1),
    }


def running_median(x, y, bins, min_n=20):
    idx = np.digitize(x, bins) - 1
    med = np.full(len(bins) - 1, np.nan)
    for i in range(len(bins) - 1):
        sel = idx == i
        if sel.sum() >= min_n:
            med[i] = np.median(y[sel])
    return med


def alpha_residual_2d(mh, logg, af, ref):
    ix = np.clip(np.digitize(mh, MH_BINS) - 1, 0, len(MH_BINS) - 2)
    iy = np.clip(np.digitize(logg, LOGG_BINS) - 1, 0, len(LOGG_BINS) - 2)
    key = ix * 100 + iy
    s = pd.DataFrame({"k": key[ref], "a": af[ref]}).groupby("k")["a"].agg(["median", "size"])
    s = s[s["size"] >= 15]["median"]
    track2d = pd.Series(key).map(s).to_numpy()
    track = np.where(np.isfinite(track2d), track2d, track_1d(mh, af, ref))
    return af - track
# --- end copy ---


def track_1d(mh, af, ref):
    med1 = running_median(mh[ref], af[ref], MH_BINS)
    c = 0.5 * (MH_BINS[:-1] + MH_BINS[1:]); ok = np.isfinite(med1)
    return np.interp(mh, c[ok], med1[ok])


def alpha_residual_knn(feat, af, ref, need):
    """Residual vs a LOCAL-LINEAR fit of [a/Fe] on the K nearest reference
    stars in scaled feature space, evaluated at the star's own features;
    computed only for rows in `need` (NaN elsewhere). Reference rows exclude
    themselves. Local-linear (not a plain neighbour median) because the disk
    [M/H] distribution is steep: a metal-poor box star's neighbours sit on
    average ~0.065 dex HIGHER in [M/H] (measured), which with the alpha-[M/H]
    slope would bias a median-based residual by ~+0.02 dex (alpha-rich)."""
    res = np.full(len(af), np.nan)
    X = feat / KNN_SCALES
    ref_idx = np.flatnonzero(ref)
    nn = NearestNeighbors(n_neighbors=KNN_K + 1).fit(X[ref_idx])
    q = np.flatnonzero(need)
    _, ind = nn.kneighbors(X[q])
    nbr = ref_idx[ind]                                  # (nq, K+1) global indices
    self_hit = nbr == q[:, None]
    # drop self if present, otherwise drop the farthest neighbour
    keep = np.where(self_hit.any(axis=1)[:, None], ~self_hit, np.arange(KNN_K + 1)[None, :] < KNN_K)
    wgt = keep.astype(float)
    dX = X[nbr] - X[q][:, None, :]                      # (nq, K+1, 4)
    A = np.concatenate([np.ones(dX.shape[:2] + (1,)), dX], axis=2)
    AtA = np.einsum("nki,nk,nkj->nij", A, wgt, A) + np.diag([0.0, 1, 1, 1, 1]) * 0.5  # mild ridge on slopes only
    Aty = np.einsum("nki,nk,nk->ni", A, wgt, af[nbr])
    beta = np.linalg.solve(AtA, Aty[..., None])[..., 0]
    res[q] = af[q] - beta[:, 0]
    return res


def boot_mean(x, n=N_BOOT):
    x = x[np.isfinite(x)]
    if len(x) < 3:
        return np.nan, np.nan
    if len(x) > 3000:  # large reference samples: bootstrap == SEM, avoid huge resample arrays
        return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))
    bs =RNG.choice(x, size=(n, len(x)), replace=True).mean(axis=1)
    return float(x.mean()), float(bs.std())


class Tee(io.TextIOBase):
    def __init__(self, *streams):
        self.streams = streams

    def write(self, s):
        for st in self.streams:
            st.write(s)
        return len(s)

    def flush(self):
        for st in self.streams:
            st.flush()


def main():
    df = load()
    qmasks = quality_masks(df)
    print(f"Local sample (r_cyl<500pc): {len(df):,}")
    for k, m in qmasks.items():
        print(f"  quality '{k}': {m.sum():,}")

    # Size of the corrections at representative logg (sanity printout)
    print("\nCorrection added to raw values vs raw logg (official polynomials):")
    print("  logg   d[M/H]   d[a/Fe](cal, 3rd)  d[a/Fe](cal4, 4th)")
    for g in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5]:
        print(f"  {g:4.1f}  {cal_poly(np.array([g]), 'MH')[0]:+.3f}   {cal_poly(np.array([g]), 'alphaFe')[0]:+.3f}"
              f"             {cal_poly(np.array([g]), 'alphaFe_2')[0]:+.3f}")

    rows = []
    keep_for_plot = {}
    for qname, qm in qmasks.items():
        d = df[qm].reset_index(drop=True)
        vphi, vR, vz = d["vphi"].to_numpy(), d["vR"].to_numpy(), d["vz"].to_numpy()
        mh0, af0 = d["mh_gspspec"].to_numpy(), d["alphafe_gspspec"].to_numpy()
        logg0, teff = d["logg_gspspec"].to_numpy(), d["teff_gspspec"].to_numpy()
        gmag = d["phot_g_mean_mag"].to_numpy()
        v_rel = np.sqrt(vR ** 2 + (vphi - LOCAL_VCIRC) ** 2 + vz ** 2)
        box = (vphi > LOW_ROT_VPHI[0]) & (vphi < LOW_ROT_VPHI[1])
        refs = {"disk": (v_rel < TOOMRE_HALO_CUT) & ~box,
                "thick": (v_rel < THICK_REF_CUT) & (vphi < -100) & ~box}
        # A Nissen & Schuster (2010)-style PROGRADE-halo reference (|v-v_disk|>210, vphi<-100) was tried,
        # but has only 34 'good' stars in the [M/H] window -- too few to build a track; only its count is logged.
        halo_pro = (v_rel > TOOMRE_HALO_CUT) & (vphi < -100) & ~box
        sels = {"box/all": box, f"box/|vR|>{HOT_VR:.0f}": box & (np.abs(vR) > HOT_VR),
                f"box/|vR|<{COOL_VR:.0f}": box & (np.abs(vR) < COOL_VR),
                "box/Toomre-halo": box & (v_rel > TOOMRE_HALO_CUT)}
        giant = logg0 < GIANT_LOGG
        if qname == "good":
            hot_m = sels[f"box/|vR|>{HOT_VR:.0f}"]
            a_err = 0.5 * (d["alphafe_gspspec_upper"] - d["alphafe_gspspec_lower"]).to_numpy()
            wr = (mh0 > MP_WINDOW[0]) & (mh0 < MP_WINDOW[1])
            print(f"\nMedian [a/Fe] half-error, {MP_WINDOW} raw window: hot box {np.median(a_err[hot_m & wr]):.3f}, "
                  f"disk {np.median(a_err[refs['disk'] & wr]):.3f};  N(halo_pro ref in window) = "
                  f"{(halo_pro & wr).sum()}")
            edge = hot_m & wr & ((logg0 > 5.3) | (teff < 3100))
            print(f"GRID-EDGE solutions (logg>5.3 or Teff<3100K) in hot box, raw window, 'good' cut: {edge.sum()}")
            print(d.loc[edge, ["logg_gspspec", "teff_gspspec", "mh_gspspec", "alphafe_gspspec",
                               "flags_gspspec"]].to_string())
            print(f"  same in disk ref window: {(refs['disk'] & wr & ((logg0 > 5.3) | (teff < 3100))).sum()} of "
                  f"{(refs['disk'] & wr).sum()}")
        for cname, (mh, af, logg, valid) in calibrate(mh0, af0, logg0, teff).items():
            w = (mh > MP_WINDOW[0]) & (mh < MP_WINDOW[1]) & valid
            for rname, ref0 in refs.items():
                if rname != "disk" and cname not in ("raw", "cal"):
                    continue
                ref = ref0 & valid
                res = {"bin2d": alpha_residual_2d(mh, logg, af, ref),
                       "bin1d": af - track_1d(mh, af, ref)}
                near = (mh > MP_WINDOW[0] - 0.3) & (mh < MP_WINDOW[1] + 0.3)
                feat = np.column_stack([mh, logg, teff, gmag])
                res["knn"] = (alpha_residual_knn(feat, af, ref & near, (box | ref) & w)
                              if (ref & near).sum() > 5 * KNN_K else np.full(len(d), np.nan))
                for mname, r in res.items():
                    for sub, sm in {"all": np.ones(len(d), bool), "giants": giant}.items():
                        mr, er = boot_mean(r[ref & w & sm])
                        for sname, s in sels.items():
                            a = s & w & sm
                            mb, eb = boot_mean(r[a])
                            row = dict(quality=qname, calib=cname, ref=rname, method=mname, stars=sub,
                                       subset=sname, N_box_MP=int(a.sum()), N_ref_MP=int((ref & w & sm).sum()),
                                       dA_box=mb, dA_box_err=eb, dA_ref=mr, dA_ref_err=er,
                                       offset=mb - mr, offset_err=np.hypot(eb, er),
                                       med_aFe_box=np.median(af[a]) if a.sum() else np.nan,
                                       med_aFe_ref=np.median(af[ref & w & sm]) if (ref & w & sm).sum() else np.nan,
                                       MH50_box_all=np.median(mh[s & valid]) if (s & valid).sum() else np.nan,
                                       MH50_ref_all=np.median(mh[ref]))
                            if a.sum() >= 5 and (ref & w & sm).sum() >= 5:
                                row["KS_p"] = stats.ks_2samp(r[a][np.isfinite(r[a])],
                                                             r[ref & w & sm][np.isfinite(r[ref & w & sm])]).pvalue
                            rows.append(row)
                if qname == "good" and rname == "disk" and cname in ("raw", "cal"):
                    keep_for_plot[cname] = dict(mh=mh, af=af, box=box, hot=sels[f"box/|vR|>{HOT_VR:.0f}"],
                                                ref=ref, res=res, w=w)

    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(OUT_DIR, "30_ges_chemistry_calibrated_table.csv"), index=False)
    pd.set_option("display.width", 300); pd.set_option("display.max_rows", 2000)

    hot = f"box/|vR|>{HOT_VR:.0f}"
    print("\n=== HEADLINE: hot GES box (|vR|>150), all stars, ref=disk; offset = box - ref mean residual in "
          f"{MP_WINDOW} (dex), NEGATIVE = alpha-poor ===")
    for mname in ["bin2d", "bin1d", "knn"]:
        sub = tab[(tab.subset == hot) & (tab.ref == "disk") & (tab.stars == "all") & (tab.method == mname)]
        piv = sub.pivot(index="calib", columns="quality", values="offset").loc[
            ["raw", "cal", "cal4", "calT", "cal_in"], list(qmasks)]
        pe = sub.pivot(index="calib", columns="quality", values="offset_err").loc[piv.index, piv.columns]
        pn = sub.pivot(index="calib", columns="quality", values="N_box_MP").loc[piv.index, piv.columns]
        print(f"\n method = {mname}")
        out = piv.copy().astype(object)
        for i in piv.index:
            for j in piv.columns:
                out.loc[i, j] = f"{piv.loc[i, j]:+.3f}+-{pe.loc[i, j]:.3f} (N={pn.loc[i, j]})"
        print(out.to_string())

    print("\n=== All subsets, method x calib x quality (all stars, ref=disk) ===")
    sub = tab[(tab.ref == "disk") & (tab.stars == "all")]
    print(sub[["quality", "calib", "method", "subset", "N_box_MP", "N_ref_MP", "dA_box", "dA_ref", "offset",
               "offset_err", "KS_p"]].to_string(index=False, float_format=lambda x: f"{x:+.4f}"))
    print("\n=== Giants only (logg_raw<3.5), ref=disk, calib in raw/cal ===")
    sub = tab[(tab.ref == "disk") & (tab.stars == "giants") & tab.calib.isin(["raw", "cal"])]
    print(sub[["quality", "calib", "method", "subset", "N_box_MP", "offset", "offset_err"]].to_string(
        index=False, float_format=lambda x: f"{x:+.4f}"))
    print("\n=== Reference variants: disk | thick (|v-v_disk|<150 & vphi<-100), calib raw/cal, all stars ===")
    sub = tab[(tab.stars == "all") & tab.calib.isin(["raw", "cal"]) & tab.subset.isin(["box/all", hot])]
    print(sub.pivot_table(index=["subset", "method", "calib", "ref"], columns="quality", values="offset").to_string(
        float_format=lambda x: f"{x:+.3f}"))

    # binned medians of calibrated alpha (good)
    s = keep_for_plot["cal"]
    print("\nBinned medians (good, CALIBRATED): [M/H]_cal bin | N disk, med aFe | N box, med aFe | N hot, med aFe")
    for lo in np.arange(-2.0, 0.51, 0.25):
        b = (s["mh"] >= lo) & (s["mh"] < lo + 0.25)
        f = lambda m: (int(m.sum()), np.median(s["af"][m]) if m.sum() >= 5 else np.nan)
        nd, ad = f(b & s["ref"]); nb, ab = f(b & s["box"]); nh, ah = f(b & s["hot"])
        print(f"  {lo:+.2f}: {nd:7d} {ad:+.3f} | {nb:5d} {ab:+.3f} | {nh:5d} {ah:+.3f}")

    make_figure(tab, keep_for_plot, list(qmasks))


def make_figure(tab, kp, qorder):
    hot = f"box/|vR|>{HOT_VR:.0f}"
    fig = plt.figure(figsize=(20, 6.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.35, 1.0], wspace=0.28)
    ax, ax2, ax3 = (fig.add_subplot(gs[i]) for i in range(3))

    s = kp["cal"]
    mh, af, ref, box, hotm = s["mh"], s["af"], s["ref"], s["box"], s["hot"]
    H, xe, ye = np.histogram2d(mh[ref], af[ref], bins=[160, 60], range=[[-2.4, 0.8], [-0.4, 0.8]])
    ax.imshow(np.log10(H.T + 1), origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], aspect="auto", cmap="Greys")
    rest = box & ~hotm
    ax.scatter(mh[rest], af[rest], s=5, c="limegreen", alpha=0.45, lw=0, label=f"GES box, |vR|$\\leq$150 (N={rest.sum()})")
    ax.scatter(mh[hotm], af[hotm], s=9, c="crimson", alpha=0.75, lw=0, label=f"GES box, |vR|>150 (N={hotm.sum()})")
    c = 0.5 * (MH_BINS[:-1] + MH_BINS[1:])
    ax.plot(c, running_median(mh[ref], af[ref], MH_BINS), color="black", lw=2.4, label="median: disk ref (calibrated)")
    cb = np.arange(-2.0, 0.01, 0.25); cc = 0.5 * (cb[:-1] + cb[1:])  # coarse bins: only 128 hot stars
    ax.plot(cc, running_median(mh[hotm], af[hotm], cb, min_n=8), color="crimson", lw=2.4, marker="o", ms=4,
            label="median: hot GES box (calibrated, 0.25-dex bins)")
    r0 = kp["raw"]
    ax.plot(c, running_median(r0["mh"][r0["ref"]], r0["af"][r0["ref"]], MH_BINS), color="black", lw=1.3, ls="--",
            label="median: disk ref (RAW, for comparison)")
    ax.plot(cc, running_median(r0["mh"][r0["hot"]], r0["af"][r0["hot"]], cb, min_n=8), color="crimson", lw=1.3,
            ls="--", label="median: hot GES box (RAW)")
    ax.axvspan(*MP_WINDOW, color="orange", alpha=0.08)
    ax.set_xlim(-2.4, 0.8); ax.set_ylim(-0.4, 0.8)
    ax.set_xlabel("[M/H] (GSP-Spec, Recio-Blanco+2023 logg calibration)")
    ax.set_ylabel("[$\\alpha$/Fe] (calibrated, Table 4 3rd-degree logg polynomial)")
    ax.set_title("(a) calibrated [$\\alpha$/Fe]-[M/H], 'good' quality, r<500pc\n"
                 "grey = disk reference (log density); dashed = same medians from RAW values", fontsize=10)
    ax.legend(loc="upper right", fontsize=7.2, markerscale=2.5, framealpha=0.9)

    # (b) stability across quality cuts: hot box offset, all stars, ref=disk
    calibs = [("raw", "black", "o", "RAW (26)"), ("cal", "crimson", "s", "cal (default, 3rd-deg logg)"),
              ("cal4", "darkorange", "D", "cal4 (4th-deg logg)"), ("calT", "royalblue", "^", "calT (Teff-based)"),
              ("cal_in", "purple", "v", "cal, logg-range stars only")]
    methods = [("bin2d", "-"), ("bin1d", ":"), ("knn", "--")]
    xq = np.arange(len(qorder))
    for mi, (mname, ls) in enumerate(methods):
        for ci, (cname, col, mk, lab) in enumerate(calibs):
            sub = tab[(tab.subset == hot) & (tab.ref == "disk") & (tab.stars == "all") & (tab.method == mname)
                      & (tab.calib == cname)].set_index("quality").loc[qorder]
            x = xq + (mi - 1) * 0.27 + (ci - 2) * 0.045
            ax2.errorbar(x, sub["offset"], yerr=sub["offset_err"], color=col, marker=mk, ms=4.5, lw=0.9, ls="none",
                         capsize=1.5, label=lab if mi == 0 else None, alpha=0.9)
    for mi, (mname, ls) in enumerate(methods):
        for xx in xq:
            ax2.text(xx + (mi - 1) * 0.27, 0.12, mname, ha="center", va="bottom", fontsize=6.5, color="dimgray",
                     rotation=90)
    ax2.axhline(0, color="gray", lw=0.8)
    ax2.axhspan(-0.2, -0.1, color="green", alpha=0.08, label="expected GES offset (-0.1 to -0.2)")
    ns = tab[(tab.subset == hot) & (tab.ref == "disk") & (tab.stars == "all") & (tab.method == "bin2d")
             & (tab.calib == "cal")].set_index("quality").loc[qorder, "N_box_MP"]
    ax2.set_xticks(xq, [f"{q}\nN={n}" for q, n in zip(qorder, ns)])
    ax2.set_ylim(-0.25, 0.23)
    ax2.set_ylabel("hot GES box $-$ disk: mean $\\Delta$[$\\alpha$/Fe] (dex), $-1.5<$[M/H]$<-0.5$")
    ax2.set_title("(b) stability of the hot-box (|vR|>150) alpha offset across quality cuts\n"
                  "groups per cut: residual method bin2d (26) | bin1d ([M/H] only) | knn (+Teff, G matched)",
                  fontsize=9.5)
    ax2.legend(fontsize=7, loc="lower right", ncol=2)

    # (c) histograms of the knn residual, calibrated, good
    s = kp["cal"]; r = s["res"]["knn"]; w = s["w"]
    bins = np.arange(-0.5, 0.41, 0.025)
    for m, col, lab in [(s["ref"] & w, "black", "disk ref"), (s["box"] & w, "green", "GES box all"),
                        (s["hot"] & w, "crimson", "GES box |vR|>150")]:
        x = r[m][np.isfinite(r[m])]
        ax3.hist(x, bins=bins, density=True, histtype="step", lw=2, color=col,
                 label=f"{lab}: N={len(x):,}, mean={x.mean():+.3f}, median={np.median(x):+.3f}")
    ax3.axvline(0, color="gray", lw=0.8)
    ax3.set_xlabel("$\\Delta$[$\\alpha$/Fe]$_{cal}$ vs local-linear fit to K=50 matched disk stars ([M/H], logg, Teff, G)")
    ax3.set_ylabel("density")
    ax3.set_title(f"(c) calibrated, 'good', {MP_WINDOW[0]}<[M/H]$_{{cal}}$<{MP_WINDOW[1]}\n"
                  "GES prediction: red shifted LEFT", fontsize=9.5)
    ax3.legend(fontsize=7.3, loc="upper left")

    fig.suptitle("GES [$\\alpha$/Fe] test with the official GSP-Spec calibration (Recio-Blanco et al. 2023, A&A 674, A29): "
                 "does the low-alpha signature become clear and stable?", fontsize=11.5)
    out_path = os.path.join(OUT_DIR, "30_ges_chemistry_calibrated.png")
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nSaved {os.path.normpath(out_path)}")


if __name__ == "__main__":
    log_path = os.path.join(OUT_DIR, "30_ges_chemistry_calibrated_log.txt")
    with open(log_path, "w", encoding="utf-8") as fh:
        sys.stdout = Tee(sys.__stdout__, fh)
        try:
            main()
        finally:
            sys.stdout = sys.__stdout__
