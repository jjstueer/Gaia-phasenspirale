"""Wide (Lz, vR) plane shared by 40 (wide shuffle) and 44 (wide wavelet).

Grid, ellipse metric, pre-registered windows and the wide sample (7.5 <= R < 8.7 kpc,
|z| < 1 kpc, parallax S/N > 5) in Galactocentric angular momentum Lz = R0 * vphi
(kpc km/s, negative = prograde) and vR (km/s).  Windows and control ellipses have
semi-axes 65 km/s kpc (Lz) and 8 km/s (vR); scaled distance = hypot(dLz/65, dvR/8).
"""
import numpy as np

import _common as cm
import nulltest as nt

R_SUN = cm.R0_KPC
R_LO, R_HI = cm.WIDE_R_KPC
N_RBIN = 48

LZ_RANGE = (-2925.0, -500.0)
BINS_LZ = 242
VR_RANGE = (-110.0, 110.0)
BINS_VR = 180
DLZ = (LZ_RANGE[1] - LZ_RANGE[0]) / BINS_LZ
DVR = (VR_RANGE[1] - VR_RANGE[0]) / BINS_VR
XC = LZ_RANGE[0] + DLZ * (np.arange(BINS_LZ) + 0.5)
YC = VR_RANGE[0] + DVR * (np.arange(BINS_VR) + 0.5)
XG, YG = np.meshgrid(XC, YC, indexing="ij")

LZ_SCALE, VR_SCALE = 65.0, 8.0
CTRL_STEP_LZ, CTRL_STEP_VR = 65.0, 8.0
CTRL_MARGIN_LZ, CTRL_MARGIN_VR = 100.0, 12.0
CTRL_EXCLUDE = 2.5


def sdist(x1, y1, x2, y2):
    """Scaled distance in the ellipse metric (1 = ellipse boundary)."""
    return np.hypot((np.asarray(x1) - x2) / LZ_SCALE, (np.asarray(y1) - y2) / VR_SCALE)


def ellipse_mask(cx, cy):
    return sdist(XG, YG, cx, cy) < 1.0


def weighted_hist(lz, vR, w):
    ix = nt.bin_idx(lz, LZ_RANGE[0], DLZ, BINS_LZ)
    iy = nt.bin_idx(vR, VR_RANGE[0], DVR, BINS_VR)
    ok = (ix >= 0) & (iy >= 0)
    flat = ix[ok] * BINS_VR + iy[ok]
    return np.bincount(flat, weights=w[ok], minlength=BINS_LZ * BINS_VR).reshape(BINS_LZ, BINS_VR)


def load_windows():
    """Pre-registered windows as {name, x=Lz0, y=vR0} (Lz0 = R0_KPC * vphi0), plus frozen date."""
    wins, frozen = nt.load_windows()
    return [{"name": w["name"], "x": w["lz"], "y": w["y"]} for w in wins], frozen


def load_wide_sample():
    """Returns (lz, vR, shell, w) for the wide sample with w = 1.  Strata: 48 R bins x
    deciles of heliocentric distance sqrt(r_cyl_sun^2 + (1000 z)^2); shell = rbin * 10 + decile."""
    df = cm.load_wide_sample(columns=["R", "z", "vR", "vphi", "r_cyl_sun_pc"])
    R = df["R"].to_numpy(dtype=np.float64)
    z = df["z"].to_numpy(dtype=np.float64)
    vR = df["vR"].to_numpy(dtype=np.float64)
    vphi = df["vphi"].to_numpy(dtype=np.float64)
    r_sun = df["r_cyl_sun_pc"].to_numpy(dtype=np.float64)
    lz = R * vphi
    rbin = np.clip(np.floor((R - R_LO) / ((R_HI - R_LO) / N_RBIN)).astype(np.int64), 0, N_RBIN - 1)
    dsun = np.sqrt(r_sun ** 2 + (1000.0 * z) ** 2)
    dec_edges = np.quantile(dsun, np.arange(1, 10) / 10.0)
    dec = np.searchsorted(dec_edges, dsun, side="right")          # 0..9
    shell = rbin * 10 + dec
    w = np.ones(len(lz))
    return lz, vR, shell, w
