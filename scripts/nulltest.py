"""Randomized-null and calibration machinery (step 26) for the local (vphi, vR) plane.

Shuffle = scheme E of 27_randomized_null_significance.py ("local shuffle").
Paths, frame, loaders and weights come from _common and are re-exported here.
"""
import json as _json
import os

import numpy as np

from _common import (box_blur, uv_to_frame, load_local_sample, shell_index, completeness_weights,  # noqa: F401
                     ROOT, DATA_DIR, OUT_DIR, PROCESSED_DIR, CONFIG_DIR, R0_KPC,
                     LOCAL_RADIUS_PC, SHELL_WIDTH_PC, VPHI_RANGE, VR_RANGE, BINS_VPHI, BINS_VR)

DX = (VPHI_RANGE[1] - VPHI_RANGE[0]) / BINS_VPHI
DY = (VR_RANGE[1] - VR_RANGE[0]) / BINS_VR
DENOISE_RADIUS, DENOISE_PASSES = 4, 2
MIN_NULL_MEAN = 25.0
BLOCK = 16

XC = VPHI_RANGE[0] + DX * (np.arange(BINS_VPHI) + 0.5)
YC = VR_RANGE[0] + DY * (np.arange(BINS_VR) + 0.5)
XG, YG = np.meshgrid(XC, YC, indexing="ij")


def bin_idx(v, lo, d, nb):
    i = np.floor((v - lo) / d).astype(np.int64)
    i[(i < 0) | (i >= nb)] = -1
    return i


def weighted_hist(vphi, vR, w):
    ix = bin_idx(vphi, VPHI_RANGE[0], DX, BINS_VPHI)
    iy = bin_idx(vR, VR_RANGE[0], DY, BINS_VR)
    ok = (ix >= 0) & (iy >= 0)
    flat = ix[ok] * BINS_VR + iy[ok]
    return np.bincount(flat, weights=w[ok], minlength=BINS_VPHI * BINS_VR).reshape(BINS_VPHI, BINS_VR)


def smooth(H):
    return box_blur(H, radius=DENOISE_RADIUS, passes=DENOISE_PASSES)


def local_permute(shell, key_var, values, sigma_j, rng):
    """Exact within-shell permutation of `values` among stars whose `key_var`
    agree to ~N(0, sqrt2*sigma_j) (jittered-rank micro-blocks of BLOCK stars)."""
    n = len(values)
    key = shell * 1e6 + key_var + rng.normal(0.0, sigma_j, n)
    o = np.argsort(key)
    sh_sorted = shell[o]
    first = np.searchsorted(sh_sorted, sh_sorted, side="left")
    block = sh_sorted * 1e7 + (np.arange(n) - first) // BLOCK
    o2 = np.argsort(block + rng.random(n))
    out = np.empty_like(values)
    out[o] = values[o[o2]]
    return out


class LocalShuffler:
    """Scheme E of script 27: destroys structure narrower than ~width, keeps
    both weighted marginals and the joint distribution on larger scales."""

    def __init__(self, shell, vphi, vR, w, width=15.0):
        self.shell = shell.astype(np.float64)
        self.vphi, self.vR, self.w = vphi, vR, w
        self.sigma_j = width / np.sqrt(2.0)

    def null_hist(self, rng):
        vR_n = local_permute(self.shell, self.vphi, self.vR, self.sigma_j, rng)
        vphi_n = local_permute(self.shell, vR_n, self.vphi, self.sigma_j, rng)
        return weighted_hist(vphi_n, vR_n, self.w)


def aperture_mask(cx, cy, r):
    return np.hypot(XG - cx, YG - cy) < r


# ---------------------------------------------------------------------------
# Calibration helpers (step 26): pre-registered windows, empirical floor from
# control windows of similar density, detection threshold from injections.
# ---------------------------------------------------------------------------
WINDOWS_FILE = os.path.join(CONFIG_DIR, "apertures_local_preregistered.json")


def load_windows():
    """Pre-registered windows -> list of dicts {name, x=vphi, y=vR, lz=R0*vphi}, frozen date."""
    cfg = _json.load(open(WINDOWS_FILE, encoding="utf-8"))
    out = []
    for w in cfg["windows"]:
        x, y = (w["vphi"], w["vR"]) if "vphi" in w else uv_to_frame(w["U"], w["V"])
        out.append({"name": w["name"], "x": float(x), "y": float(y), "lz": float(R0_KPC * x)})
    return out, cfg["frozen_on"]


def local_floor(ctrl, logmu, q=95, tol=0.3, min_n=30):
    """q-th percentile of control 'frac' among controls whose 'logmu' is within
    tol dex of logmu (falls back to the min_n nearest in logmu).
    ctrl: list of dicts with keys 'frac' and 'logmu'. Returns (floor, array_of_selected_fracs)."""
    sel = [c["frac"] for c in ctrl if abs(c["logmu"] - logmu) < tol]
    if len(sel) < min_n:
        sel = [c["frac"] for c in sorted(ctrl, key=lambda c: abs(c["logmu"] - logmu))[:min_n]]
    sel = np.array(sel)
    return float(np.percentile(sel, q)), sel


def p_emp(value, sel):
    """Share of selected control values >= value (with +1 correction)."""
    return float((1 + (np.asarray(sel) >= value).sum()) / (len(sel) + 1))


def f_det(fracs, deltas, floor):
    """Smallest injected size f whose response delta reaches `floor`, by linear interpolation
    on the response curve with the point (0, 0) prepended (no injection = no response).
    0.0 if floor <= 0; None if never reached within the tested sizes."""
    if floor <= 0:
        return 0.0
    x = np.concatenate([[0.0], np.asarray(fracs, dtype=float)])
    d = np.concatenate([[0.0], np.asarray(deltas, dtype=float)])
    above = np.flatnonzero(d >= floor)
    if len(above) == 0:
        return None
    i = above[0]
    x0, x1, y0, y1 = x[i - 1], x[i], d[i - 1], d[i]
    return float(x0 + (floor - y0) * (x1 - x0) / (y1 - y0)) if y1 != y0 else float(x1)


def calib_limits(fracs, response, frac0, sel, q=95):
    """The step-26 rule for one window, given its injection response curve and the values
    `sel` of control windows of similar density:
      detected  frac0 >= q-th percentile of sel
      f_sens    injected size whose response reaches floor - median(sel)  (sensitivity)
      f_ul      95 % upper limit on a group in the window: size whose response reaches
                frac0 - q05(sel); 0.0 if frac0 <= q05; None if beyond the tested sizes;
                not defined (None) when detected.
    """
    sel = np.asarray(sel)
    floor = float(np.percentile(sel, q))
    med = float(np.median(sel))
    q05 = float(np.percentile(sel, 100 - q))
    detected = bool(frac0 >= floor)
    f_ul = None if detected else (f_det(fracs, response, frac0 - q05) if frac0 > q05 else 0.0)
    return {"detected": detected, "p": p_emp(frac0, sel), "floor": floor, "median": med, "q05": q05,
            "f_sens": f_det(fracs, response, floor - med), "f_ul": f_ul}


def partition(points, min_sep, dist=lambda p, q: np.hypot(p["x"] - q["x"], p["y"] - q["y"])):
    """Greedy split of points into groups whose members are all >= min_sep apart."""
    groups = []
    for p in points:
        for g in groups:
            if all(dist(p, q) >= min_sep for q in g):
                g.append(p)
                break
        else:
            groups.append([p])
    return groups


def null_ensemble(shuffler, n_null, rng, masks=()):
    """Mean/std of the smoothed null maps (running sums, no stored stack) and,
    for each mask, the per-null aperture sums."""
    s1 = np.zeros((BINS_VPHI, BINS_VR))
    s2 = np.zeros((BINS_VPHI, BINS_VR))
    ap = np.zeros((n_null, len(masks)))
    for k in range(n_null):
        S = smooth(shuffler.null_hist(rng))
        s1 += S
        s2 += S * S
        for j, m in enumerate(masks):
            ap[k, j] = S[m].sum()
    mu = s1 / n_null
    sd = np.sqrt(np.maximum(s2 / n_null - mu * mu, 0.0))
    return mu, sd, ap
