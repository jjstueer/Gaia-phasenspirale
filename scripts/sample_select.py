"""Star-sample selection for the local (vphi, vR) analyses.

SAMPLES
  all      no extra cut.
  cold     |vz| < VZ_COLD km/s. Kinematic thin-disk proxy: the thick disk is
           vertically hot, and moving groups are not separated in vz.
  lowalpha low-[alpha/Fe] population. Stars with GSP-Spec chemistry that pass the
           quality cut of script 31 are split by a 2-component GMM in
           ([M/H], [alpha/Fe]); the component with the lower mean [alpha/Fe] is
           the low-alpha one, and stars with posterior > 0.5 are kept.

Loaders
  load_local(sample)  r_cyl_sun_pc < 500 pc (as nulltest.load_local_sample).
  load_wide(sample)   7.5 <= R < 8.7 kpc, |z| < 1 kpc, parallax/parallax_error > 5.
Both print one line: sample name, N kept, N before the sample filter (i.e. after
the geometric cut, before cold / lowalpha).
"""
import numpy as np
import pandas as pd
import pyarrow.dataset as pads
from sklearn.mixture import GaussianMixture

from _common import LOCAL_RADIUS_PC, PROCESSED_DIR, load_local_sample, merge_chem, quality_mask

SAMPLES = ("all", "cold", "lowalpha")
VZ_COLD = 20.0
GMM_MAX_FIT = 300_000
GMM_SEED = 0

BASE_LOCAL = ["source_id", "vphi", "vR", "vz", "r_cyl_sun_pc"]
BASE_WIDE = ["source_id", "R", "z", "vR", "vphi", "vz", "r_cyl_sun_pc"]


def _check(sample):
    if sample not in SAMPLES:
        raise ValueError(f"sample must be one of {SAMPLES}, got {sample!r}")


def _lowalpha_mask(df):
    """Boolean mask (aligned with df) of low-alpha stars. df has GSP-Spec columns merged."""
    q = quality_mask(df)
    feat = df.loc[q, ["mh_gspspec", "alphafe_gspspec"]].to_numpy(dtype=float)
    fit_X = feat[feat[:, 0] > -1.0]
    if len(fit_X) > GMM_MAX_FIT:
        rng = np.random.default_rng(GMM_SEED)
        fit_X = fit_X[rng.choice(len(fit_X), GMM_MAX_FIT, replace=False)]
    gmm = GaussianMixture(2, covariance_type="full", tol=1e-7, max_iter=500, n_init=2,
                          random_state=GMM_SEED)
    gmm.fit(fit_X)
    low = int(np.argmin(gmm.means_[:, 1]))
    print(f"  GMM fit on {len(fit_X):,} quality stars with [M/H] > -1 (of {int(q.sum()):,} quality stars)")
    for k in range(2):
        tag = "low-alpha" if k == low else "high-alpha"
        print(f"  component {tag}: mean [M/H] {gmm.means_[k, 0]:+.3f}, mean [a/Fe] {gmm.means_[k, 1]:+.3f}, "
              f"weight {gmm.weights_[k]:.3f}")
    post = gmm.predict_proba(feat)[:, low]
    mask = np.zeros(len(df), dtype=bool)
    mask[np.flatnonzero(q)[post > 0.5]] = True
    print(f"  low-alpha stars (posterior > 0.5): {int(mask.sum()):,}")
    return mask


def _apply(df, sample, tag, base_cols):
    n_before = len(df)
    if sample == "all":
        keep = np.ones(n_before, dtype=bool)
    elif sample == "cold":
        keep = (df["vz"].abs() < VZ_COLD).to_numpy()
    else:
        df = merge_chem(df, calibrated=False)  # raw GSP-Spec values, so the selection is reproducible
        keep = _lowalpha_mask(df)
    out = df.loc[keep, base_cols].reset_index(drop=True)
    print(f"[sample_select] {tag} sample={sample}: kept {len(out):,} of {n_before:,} before filter", flush=True)
    return out


def load_local(sample="all") -> pd.DataFrame:
    """Local sample (r_cyl_sun_pc < 500 pc) with columns source_id, vphi, vR, vz, r_cyl_sun_pc."""
    _check(sample)
    df = load_local_sample(columns=BASE_LOCAL, radius_pc=LOCAL_RADIUS_PC)
    return _apply(df, sample, "load_local", BASE_LOCAL)


def load_wide(sample="all") -> pd.DataFrame:
    """Wide solar-neighbourhood sample with columns source_id, R, z, vR, vphi, vz, r_cyl_sun_pc."""
    _check(sample)
    cols = BASE_WIDE + ["parallax", "parallax_error"]
    flt = (pads.field("R") >= 7.5) & (pads.field("R") < 8.7) & (pads.field("z") > -1.0) & (pads.field("z") < 1.0)
    # not _common.load_wide_sample: that one also drops non-finite velocities, which this sample keeps
    df = pads.dataset(PROCESSED_DIR, format="parquet").to_table(columns=cols, filter=flt).to_pandas()
    df = df[(df["parallax"] / df["parallax_error"]) > 5.0]
    df = df.drop(columns=["parallax", "parallax_error"]).reset_index(drop=True)
    return _apply(df, sample, "load_wide", BASE_WIDE)
