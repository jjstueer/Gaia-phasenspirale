"""Shared code of the pre-registered phase-spiral pipeline (scripts 45-51, docs/dr4_preregistration.md).

- config:   CFG, REL, time grid T, Omega bins NB
- vertical: tables of J_z, Omega_z and the angle phase in the 1D vertical potential
            Phi_z(R, z) = Phi(R, z) - Phi(R, 0); forward map (R, z, v_z) -> (J_z, Omega_z, theta_z) and
            the inverse (R, J_z, theta_z) -> (z, v_z) used by the mocks
- stat:     zstat (unwound Rayleigh statistic), ring edges, loader of sample + actions

Angle convention: theta_z = 0 at z = 0 moving up, increasing with time.
Units: z, zmax [kpc], v_z [km/s], J_z [kpc km/s], Omega_z [rad/Myr], t [Myr].
"""
import os

import numpy as np
import pandas as pd

from _common import ROOT, release_config

CFG = release_config()
REL = CFG["release"].lower()
SPIRAL_DIR = os.path.join(ROOT, "data", "spiral")
T = np.arange(CFG["stat"]["t_grid_myr"][0], CFG["stat"]["t_grid_myr"][1] + 1e-9, CFG["stat"]["t_grid_myr"][2])
NB = CFG["stat"]["omega_bins"]
# 47 and 50 take the time-odd part as Z - Z[::-1]; that equals Z(t) - Z(-t) only on a symmetric grid
if not np.allclose(T, -T[::-1]):
    raise SystemExit(f"config stat.t_grid_myr {CFG['stat']['t_grid_myr']} is not symmetric about t = 0")

KPC_PER_KMS_TO_MYR = 977.7922216807891          # 1 kpc / (km/s) in Myr
R_GRID = np.arange(6.9, 9.35 + 1e-9, 0.05)      # kpc; sample spans R0 +- 1 kpc (nearest row: |dR| <= 25 pc)
Z_FINE = np.linspace(0.0, 5.0, 1501)            # kpc
ZMAX_GRID = np.geomspace(0.002, 5.0, 400)       # kpc, turning heights
N_PSI = 256                                     # psi grid for z = zmax sin(psi)
_LZM = np.log(ZMAX_GRID)


# ---------------------------------------------------------------- vertical tables
def potential(potkey):
    p = CFG["potentials"][potkey]
    if p["name"] == "McMillan17":
        from galpy.potential.mwpotentials import McMillan17 as pot
    else:
        from galpy.potential import MWPotential2014 as pot
    return pot, p["ro_kpc"], p["vo_kms"]


def build_tables(potkey):
    """Dict of tables on (R_GRID, ZMAX_GRID[, psi]): Jz, Omz, phase(psi), phiz rows, psi_edges, and the
    inverse psi_inv(phase) on a uniform phase grid. Cached in data/spiral/vtables_<pot>.npz together with `meta`
    (potential entry of the config and the grids). A cache made for other settings stops the run: the actions of
    46 and the mock stages of 50 were computed from it and would be silently inconsistent with a rebuilt table."""
    cache = os.path.join(SPIRAL_DIR, f"vtables_{potkey}.npz")
    meta = _tables_meta(potkey)
    keys = ("Jz", "Omz", "phase", "phiz", "psi_edges")
    if os.path.exists(cache):
        d = np.load(cache)
        if "meta" not in d:                       # made before 20.11.: adopt only after a spot check against galpy
            k = int(np.argmin(np.abs(R_GRID - CFG["frame"]["R0_kpc"])))
            if d["phiz"].shape != (len(R_GRID), len(Z_FINE)) or not np.array_equal(d["phiz"][k], _phiz_row(potkey, R_GRID[k])):
                raise SystemExit(f"{cache} has no meta and does not match {potkey} now; delete it, rerun 46 and the 50 stages")
            tab = {k: d[k] for k in keys}
            np.savez_compressed(cache, R_GRID=R_GRID, Z_FINE=Z_FINE, meta=np.array(meta), **tab)
            print(f"note: {cache} checked against galpy at R = {R_GRID[k]:.2f} kpc and stamped with meta", flush=True)
        elif str(d["meta"]) != meta:
            raise SystemExit(f"{cache} was built for {d['meta']}, config now gives {meta}; delete it, rerun 46 and the 50 stages")
        else:
            tab = {k: d[k] for k in keys}
    else:
        tab = _build_tables(potkey)
        np.savez_compressed(cache, R_GRID=R_GRID, Z_FINE=Z_FINE, meta=np.array(meta), **tab)
    ph_grid = np.linspace(0.0, np.pi / 2, N_PSI + 1)
    inv = np.empty_like(tab["phase"])
    for i in range(inv.shape[0]):
        for j in range(inv.shape[1]):
            inv[i, j] = np.interp(ph_grid, tab["phase"][i, j], tab["psi_edges"])
    tab["psi_inv"] = inv
    return tab


def _tables_meta(potkey):
    import json
    grids = {"R": [R_GRID[0], R_GRID[-1], len(R_GRID)], "Z_FINE": [Z_FINE[0], Z_FINE[-1], len(Z_FINE)],
             "ZMAX": [ZMAX_GRID[0], ZMAX_GRID[-1], len(ZMAX_GRID)], "N_PSI": N_PSI}
    return json.dumps({"potential": CFG["potentials"][potkey], **grids}, sort_keys=True, default=float)


def _phi_grid(potkey, R):
    """Phi(R, Z_FINE) - Phi(R, 0) in (km/s)^2 for an array of R [kpc]; shape (len(R), len(Z_FINE))."""
    import astropy.units as u
    from galpy.potential import evaluatePotentials
    pot, ro, vo = potential(potkey)
    RR, ZZ = np.meshgrid(R, Z_FINE, indexing="ij")
    phi = evaluatePotentials(pot, RR.ravel() * u.kpc, ZZ.ravel() * u.kpc, ro=ro, vo=vo)
    phi = np.asarray(getattr(phi, "value", phi), dtype=float).reshape(RR.shape)
    return phi - phi[:, :1]


def _phiz_row(potkey, R):
    return _phi_grid(potkey, np.array([R]))[0]


def _build_tables(potkey):
    from scipy.interpolate import CubicSpline
    phiz = _phi_grid(potkey, R_GRID)
    psi_edges = np.linspace(0.0, np.pi / 2, N_PSI + 1)
    psi_mid = 0.5 * (psi_edges[1:] + psi_edges[:-1])
    dpsi = psi_edges[1] - psi_edges[0]
    nR, nZ = len(R_GRID), len(ZMAX_GRID)
    Jz = np.empty((nR, nZ)); Omz = np.empty((nR, nZ)); phase = np.empty((nR, nZ, N_PSI + 1))
    for i in range(nR):
        sp = CubicSpline(Z_FINE, phiz[i])
        Ez = sp(ZMAX_GRID)                                         # energy of each turning height
        z = ZMAX_GRID[:, None] * np.sin(psi_mid)[None, :]
        v = np.sqrt(np.maximum(2.0 * (Ez[:, None] - sp(z)), 1e-30))  # km/s
        dz = ZMAX_GRID[:, None] * np.cos(psi_mid)[None, :] * dpsi    # kpc
        dt = dz / v                                                  # kpc/(km/s)
        tq = dt.sum(axis=1) * KPC_PER_KMS_TO_MYR                     # quarter period, Myr
        Omz[i] = 2 * np.pi / (4 * tq)                                # rad/Myr
        Jz[i] = (2.0 / np.pi) * (v * dz).sum(axis=1)                 # kpc km/s
        cum = np.concatenate([np.zeros((nZ, 1)), np.cumsum(dt, axis=1)], axis=1) * KPC_PER_KMS_TO_MYR
        phase[i] = Omz[i][:, None] * cum                             # 0 .. pi/2
    return {"Jz": Jz, "Omz": Omz, "phase": phase, "phiz": phiz, "psi_edges": psi_edges}


def r_index(R):
    return np.clip(np.rint((R - R_GRID[0]) / (R_GRID[1] - R_GRID[0])).astype(int), 0, len(R_GRID) - 1)


def _zmax_index(zmax):
    x = np.clip((np.log(zmax) - _LZM[0]) / (_LZM[1] - _LZM[0]), 0, len(_LZM) - 1.000001)
    j0 = x.astype(int)
    return j0, x - j0


def actions(tab, R, z, vz):
    """Vertical J_z, Omega_z, theta_z for stars (kpc, kpc, km/s)."""
    half_step = 0.5 * (R_GRID[1] - R_GRID[0])
    if len(R) and (np.nanmin(R) < R_GRID[0] - half_step or np.nanmax(R) > R_GRID[-1] + half_step):
        # r_index would clamp them to the edge row silently (e.g. after an R0 variant); widen R_GRID instead
        raise ValueError(f"R spans {np.nanmin(R):.3f}..{np.nanmax(R):.3f} kpc, table grid {R_GRID[0]}..{R_GRID[-1]} kpc")
    i = r_index(R)
    az = np.abs(z)
    out_J = np.empty(len(R)); out_O = np.empty(len(R)); out_th = np.empty(len(R))
    for k in np.unique(i):
        m = i == k
        row = tab["phiz"][k]
        # Phi_z(|z|) by linear interpolation on the fine grid, then turning height from E_z
        Ez = 0.5 * vz[m] ** 2 + np.interp(az[m], Z_FINE, row)
        zmax = np.interp(Ez, row, Z_FINE)                                    # row is monotone in z
        zmax = np.maximum(zmax, np.maximum(az[m], ZMAX_GRID[0]))
        j0, f = _zmax_index(zmax)
        out_J[m] = (1 - f) * tab["Jz"][k, j0] + f * tab["Jz"][k, j0 + 1]
        out_O[m] = (1 - f) * tab["Omz"][k, j0] + f * tab["Omz"][k, j0 + 1]
        psi = np.arcsin(np.clip(az[m] / zmax, 0.0, 1.0))
        y = psi / (np.pi / 2) * N_PSI
        p0 = np.clip(y.astype(int), 0, N_PSI - 1); g = y - p0
        ph_lo = (1 - f) * tab["phase"][k, j0, p0] + f * tab["phase"][k, j0 + 1, p0]
        ph_hi = (1 - f) * tab["phase"][k, j0, p0 + 1] + f * tab["phase"][k, j0 + 1, p0 + 1]
        ph = (1 - g) * ph_lo + g * ph_hi                                     # Omega t from z = 0, in [0, pi/2]
        up, zpos = vz[m] >= 0, z[m] >= 0
        th = np.where(zpos & up, ph, np.where(zpos & ~up, np.pi - ph,
                      np.where(~zpos & ~up, np.pi + ph, 2 * np.pi - ph)))
        out_th[m] = np.mod(th, 2 * np.pi)
    return out_J, out_O, out_th


def zmax_from_Jz(tab, R, Jz):
    """Turning height [kpc] of each star; exact inverse of the J_z interpolation in actions()."""
    i = r_index(R)
    out = np.empty(len(R))
    idx = np.arange(len(ZMAX_GRID), dtype=float)
    for k in np.unique(i):
        m = i == k
        x = np.interp(Jz[m], tab["Jz"][k], idx)
        out[m] = np.exp(_LZM[0] + x * (_LZM[1] - _LZM[0]))
    return out


def position(tab, R, zmax, theta):
    """Inverse map: (z, v_z) of stars at angle theta (arrays of equal shape [N] or [N, K]; R, zmax per star [N]).
    Used by the mocks; round-trip accuracy against actions() is checked in script 50 --test."""
    theta = np.mod(theta, 2 * np.pi)
    two_d = theta.ndim == 2
    i = r_index(R)
    j0, f = _zmax_index(zmax)
    if two_d:
        i, j0, f, zm = i[:, None], j0[:, None], f[:, None], zmax[:, None]
    else:
        zm = zmax
    q = np.minimum((theta / (np.pi / 2)).astype(int), 3)
    ph = np.where(q == 0, theta, np.where(q == 1, np.pi - theta, np.where(q == 2, theta - np.pi, 2 * np.pi - theta)))
    y = np.clip(ph / (np.pi / 2) * N_PSI, 0, N_PSI - 1e-9)
    p0 = y.astype(int); g = y - p0
    inv = tab["psi_inv"]
    psi = ((1 - f) * ((1 - g) * inv[i, j0, p0] + g * inv[i, j0, p0 + 1])
           + f * ((1 - g) * inv[i, j0 + 1, p0] + g * inv[i, j0 + 1, p0 + 1]))
    az = zm * np.sin(psi)
    z = np.where(q <= 1, az, -az)
    # energy from the turning height, speed from Phi_z(|z|), both by linear interpolation as in actions()
    dzf = Z_FINE[1] - Z_FINE[0]
    phiz = tab["phiz"]

    def phi_at(zz):
        u = np.clip(zz / dzf, 0, len(Z_FINE) - 1.000001)
        a = u.astype(int); w = u - a
        return (1 - w) * phiz[i, a] + w * phiz[i, a + 1]

    v = np.sqrt(np.maximum(2.0 * (phi_at(zm + 0 * az) - phi_at(az)), 0.0))
    vz = np.where((q == 0) | (q == 3), v, -v)
    return z, vz


# ---------------------------------------------------------------- mocks (section 4)
MOCK_COLS = ("R", "z", "l", "b", "parallax", "parallax_error", "G")
_GAL2ICRS = None


def _gal2icrs():
    global _GAL2ICRS
    if _GAL2ICRS is None:
        import astropy.units as u
        from astropy.coordinates import SkyCoord
        _GAL2ICRS = SkyCoord(l=[0, 90, 0] * u.deg, b=[0, 0, 90] * u.deg, frame="galactic").icrs.cartesian.xyz.value
    return _GAL2ICRS


def healpix5(l_rad, b_rad):
    """Nested HEALPix level-5 pixel (equatorial, as encoded in source_id >> 49) of galactic (l, b)."""
    import astropy.units as u
    from astropy_healpix.core import lonlat_to_healpix
    cb = np.cos(b_rad)
    e = np.tensordot(_gal2icrs(), np.stack([cb * np.cos(l_rad), cb * np.sin(l_rad), np.sin(b_rad)]), axes=1)
    ra = np.mod(np.arctan2(e[1], e[0]), 2 * np.pi)
    dec = np.arcsin(np.clip(e[2], -1, 1))
    return lonlat_to_healpix(ra.ravel() * u.rad, dec.ravel() * u.rad, 32, order="nested").reshape(np.shape(ra))


class MockSet:
    """Redraws theta_z of the real stars of one set (ring or window), section 4 of the registration:
        p(theta) ∝ S_j(theta) * [1 + a cos(m (theta - psi0 - Omega_z t_inj))],
    S_j(theta) = C(pixel, G bin) * [|z| <= z_max] * [parallax S/N >= cut] of star j moved along its vertical
    orbit (R, phi, J_z, Omega_z, in-plane position, absolute magnitude, parallax error kept; extinction change
    with z neglected). S_j is tabulated on K angle bins (piecewise constant, uniform within a bin); the
    modulation is applied exactly by rejection. C = None means C = 1 (only volume and S/N cuts)."""

    def __init__(self, tab, df, Cmap=None, K=None, chunk=100_000):
        K = self.K = CFG["mocks"]["K_theta_bins"] if K is None else K     # was a hard 64 (= config) before 20.11.
        self.omega = df.Omz.to_numpy(float)
        self.n = len(df)
        cut = CFG["cuts"]
        thk = (np.arange(K) + 0.5) * 2 * np.pi / K
        cdf = np.empty((self.n, K), np.float32)
        self.n_flat = 0
        for a in range(0, self.n, chunk):
            d = df.iloc[a:a + chunk]
            R = d.R.to_numpy(float)
            zmax = zmax_from_Jz(tab, R, d.Jz.to_numpy(float))
            zk, _ = position(tab, R, zmax, np.broadcast_to(thk, (len(d), K)).copy())
            dist = 1.0 / d.parallax.to_numpy(float)                       # kpc
            b = np.radians(d.b.to_numpy(float))
            off = d.z.to_numpy(float) - dist * np.sin(b)                  # z_sun + tilt, per star
            s = dist * np.cos(b)                                          # in-plane distance, unchanged
            zh = zk - off[:, None]
            dk = np.hypot(s[:, None], zh)
            W = ((np.abs(zk) * 1000 <= cut["abs_z_max_pc"])
                 & ((1.0 / dk) / d.parallax_error.to_numpy(float)[:, None] >= cut["parallax_over_error_min"])).astype(float)
            if Cmap is not None:
                Gk = d.G.to_numpy(float)[:, None] + 5 * np.log10(dk / dist[:, None])
                # stars without G (71 of 7.85M in DR3) fall outside the map: C = 0 in every bin, so the star ends up
                # in n_flat (uniform theta). Before 24.11. the NaN went through an int cast (undefined value, numpy
                # gives INT_MIN on x86, same outcome); now explicit, same numbers
                gb = np.where(np.isfinite(Gk), np.floor(2 * Gk), -1).astype(int)
                pix = healpix5(np.broadcast_to(np.radians(d.l.to_numpy(float))[:, None], zk.shape), np.arctan2(zh, s[:, None]))
                inside = (gb >= 0) & (gb < Cmap.shape[1])
                W *= np.where(inside, Cmap[pix, np.clip(gb, 0, Cmap.shape[1] - 1)], 0.0)
            tot = W.sum(1)
            bad = tot <= 0                                                # star's own bin too coarse; keep it uniform
            self.n_flat += int(bad.sum())
            W[bad] = 1.0; tot[bad] = K
            cdf[a:a + len(d)] = np.cumsum(W, axis=1) / tot[:, None]
        cdf[:, -1] = 1.0
        self.cdf = cdf

    def subset(self, idx):
        """Same mock recipe restricted to stars idx (for the N_min rule); shares no arrays with self."""
        s = object.__new__(MockSet)
        s.K, s.n_flat = self.K, 0
        s.omega, s.cdf, s.n = self.omega[idx], self.cdf[idx], len(idx)
        return s

    def _draw_sel(self, rng, idx=None):
        c = self.cdf if idx is None else self.cdf[idx]
        u = rng.random(len(c), dtype=np.float32)
        # u = 0 (probability 2^-24 per draw) would pick bin 0 even when the star's selection is 0 there; the smallest
        # positive grid value skips empty leading bins. Only those draws change, the stream is the same (25.11.)
        u[u == 0] = np.float32(2.0 ** -24)
        k = (c < u[:, None]).sum(1)
        return (k + rng.random(len(c))) * (2 * np.pi / self.K)

    def draw(self, rng, a=0.0, m=1, psi0=0.0, t_inj=0.0, static=None):
        """static = (a_s, m_s, psi_s): an extra stationary factor [1 + a_s cos(m_s (theta - psi_s))] (F2 power mocks
        carry the H0 stationary term, registration section 4, change of 20.11.)."""
        th = self._draw_sel(rng)
        a_s, m_s, psi_s = static if static is not None else (0.0, 1, 0.0)
        if a == 0 and a_s == 0:
            return th
        # the envelope (1 + a)(1 + a_s) bounds f only for 0 <= a, a_s <= 1; outside, rejection silently draws
        # max(f, 0) or overshoots (25.11.; all callers pass sqrt / abs values far below 1, so no number changes)
        if not (0 <= a <= 1 and 0 <= a_s <= 1):
            raise ValueError(f"modulation amplitudes outside [0, 1]: a = {a}, a_s = {a_s}")
        phase = psi0 + self.omega * t_inj
        if not np.all(np.isfinite(phase)):     # NaN never passes the acceptance test below: endless loop (24.11.)
            raise ValueError(f"injection phase not finite (psi0 = {psi0}, t_inj = {t_inj})")
        todo = np.arange(self.n)
        while len(todo):
            f = (1 + a * np.cos(m * (th[todo] - phase[todo]))) * (1 + a_s * np.cos(m_s * (th[todo] - psi_s)))
            acc = rng.random(len(todo)) * ((1 + a) * (1 + a_s)) < f
            todo = todo[~acc]
            if len(todo):
                th[todo] = self._draw_sel(rng, todo)
        return th


def amplitude(Z, n):
    """Noise-debiased amplitude a of 1 + a cos(...) from Z (E[Z] = 2 for a = 0, Z ≈ n a^2 / 2 + 2)."""
    return np.sqrt(np.maximum(2.0 * (Z - 2.0) / n, 0.0))


# ---------------------------------------------------------------- statistic
class ZPlan:
    """Precomputed Omega binning and phase matrix for one star set and mode m (the mocks redraw only theta)."""

    def __init__(self, omega, m, t=T, nb=NB):
        lo, hi = omega.min(), omega.max()
        self.idx = np.minimum(((omega - lo) / (hi - lo) * nb).astype(int), nb - 1)
        cnt = np.bincount(self.idx, minlength=nb)
        om = np.bincount(self.idx, weights=omega, minlength=nb) / np.maximum(cnt, 1)   # mean Omega per bin
        self.E = np.exp(-1j * m * np.outer(t, om))
        self.m, self.nb, self.n = m, nb, len(omega)

    def __call__(self, theta, kernel=None):
        """kernel: optional per-star weight theta -> (re, im) replacing (cos m theta, sin m theta) (see arc_kernel)."""
        re, im = (np.cos(self.m * theta), np.sin(self.m * theta)) if kernel is None else kernel(theta)
        S = (np.bincount(self.idx, weights=re, minlength=self.nb)
             + 1j * np.bincount(self.idx, weights=im, minlength=self.nb))
        C = self.E @ S
        return 2.0 * np.abs(C) ** 2 / self.n, C


def zstat(theta, omega, m, t=T, nb=NB):
    """Z_m(t) and the complex sum at each t, via Omega pre-binning."""
    return ZPlan(omega, m, t, nb)(theta)


def _trig_basis(theta, mmax):
    return np.array([np.ones_like(theta)] + [f(k * theta) for k in range(1, mmax + 1) for f in (np.cos, np.sin)])


def arc_kernel(lo, hi, m=2, mmax=3, ngrid=200_000):
    """Leak-corrected replacement for e^{i m theta} when the stars only cover the arc lo < theta < hi
    (registration section 7, S6: V5a/b, where z > 0 <=> 0 < theta_z < pi).

    On an arc the Fourier modes are not orthogonal: m = 1 and 3 leak into m = 2. Per Omega bin, the density on the arc
    is fitted by least squares with 1, cos k theta, sin k theta (k <= mmax); the star weight w(theta) returns that fit's
    m coefficient, scaled so that w = e^{i m theta} on the full circle and a pure m pattern on the arc gives the same
    C as the raw sum. The fit is linear in the stars, so it is one weight per star.
    Returns (kernel, noise): kernel(theta) -> (re, im); noise = E|w|^2 for stars uniform on the arc, so Z built from
    w has E[Z] = 2 noise instead of 2 without signal (the correction costs variance)."""
    L = hi - lo
    g = lo + (np.arange(ngrid) + 0.5) * L / ngrid
    B = _trig_basis(g, mmax)
    Gi = np.linalg.inv(B @ B.T * (L / ngrid))
    gc, gs = 0.5 * L * Gi[2 * m - 1], 0.5 * L * Gi[2 * m]

    def kernel(theta):
        Bt = _trig_basis(np.asarray(theta, float), mmax)
        return gc @ Bt, gs @ Bt
    re, im = kernel(g)
    return kernel, float(np.mean(re ** 2 + im ** 2))


def ring_edges():
    """F1 ring edges in L_z [kpc km/s]. The registration fixes 12 rings; 50 and 55 rely on that count."""
    e = np.array(CFG["rings_F1"]["Rg_edges_kpc"])
    if len(e) != 13 or not np.all(np.diff(e) > 0):
        raise SystemExit(f"config rings_F1.Rg_edges_kpc must be 13 increasing edges (12 registered rings), got {len(e)}")
    return e * CFG["rings_F1"]["Rg_ref_vc_kms"]


ACT_INPUT = ("source_id", "R", "z", "vz")       # sample columns the actions of 46 are computed from


def actions_fingerprint(s, potkey):
    """SHA-256 over the stored sample columns ACT_INPUT (raw dtype, row order) and the table meta of `potkey`.
    Written by 46 into the actions parquet, checked by load()."""
    import hashlib
    h = hashlib.sha256(_tables_meta(potkey).encode())
    for c in ACT_INPUT:
        h.update(np.ascontiguousarray(s[c].to_numpy()).tobytes())
    return h.hexdigest()


def write_actions(df, potkey, fingerprint):
    import pyarrow as pa
    import pyarrow.parquet as pq
    t = pa.Table.from_pandas(df, preserve_index=False)
    t = t.replace_schema_metadata({**(t.schema.metadata or {}), b"actions_fingerprint": fingerprint.encode()})
    path = os.path.join(SPIRAL_DIR, f"{REL}_actions_{potkey}.parquet")
    pq.write_table(t, path)
    return path


def read_actions(potkey):
    import pyarrow.parquet as pq
    t = pq.read_table(os.path.join(SPIRAL_DIR, f"{REL}_actions_{potkey}.parquet"))
    a = t.to_pandas()
    fp = (t.schema.metadata or {}).get(b"actions_fingerprint")
    if fp is not None:
        a.attrs["fingerprint"] = fp.decode()
    return a


def load(half, pot, cols=("half", "Lz")):
    """Sample columns `cols` plus Jz, Omz, thz, J_z cut applied. `half`: "A"/"B" = hash half (DR3 search and
    rehearsal), "new" = DR4 confirmation set (column new_star of 45, both hash halves), "all" = every star
    (secondary in DR4)."""
    if half not in ("A", "B", "new", "all"):
        raise ValueError(f"half must be A, B, new or all, not {half!r}")
    want = list(dict.fromkeys(["source_id", "half", "Lz", *cols] + (["new_star"] if half == "new" else [])))
    s = pd.read_parquet(os.path.join(SPIRAL_DIR, f"{REL}_sample.parquet"), columns=list(dict.fromkeys(want + list(ACT_INPUT))))
    a = read_actions(pot)
    # same stars in the same order is not enough: a sample rebuilt after a frame change (z_sun, R0, ...) keeps
    # the source_ids, so the actions must have been computed from exactly these R, z, v_z and tables
    fp = actions_fingerprint(s, pot)
    if a.attrs.get("fingerprint") != fp:
        raise SystemExit(f"{REL}_actions_{pot}.parquet was not computed from the current sample/tables "
                         f"(fingerprint {a.attrs.get('fingerprint', 'missing')[:12]} != {fp[:12]}); rerun 46 --pot {pot}")
    df = pd.concat([s[[c for c in want if c != "source_id"]], a[["Jz", "Omz", "thz"]]], axis=1)
    return _jz_cut(df[_half_mask(df, half)])


def _half_mask(df, half):
    """Rows of the tested set `half` (pops new_star)."""
    if half == "new":
        if not df.new_star.any():
            raise ValueError(f"{REL}: no star has new_star (DR3 has none; DR4 needs 52 and 45 first)")
        return df.pop("new_star").astype(bool).to_numpy()
    return {"A": df.half == 0, "B": df.half == 1, "all": np.ones(len(df), bool)}[half]


def _jz_cut(df):
    c = CFG["cuts"]
    return df[(df.Jz >= c["Jz_min_kpc_kms"]) & (df.Jz <= c["Jz_max_kpc_kms"])].reset_index(drop=True)


def load_variant(half, pot, transform, cols=("half", "Lz")):
    """As load(), but J_z, Omega_z, theta_z are recomputed with the tables of `pot` after transform(df) has changed
    the frame (section 5, V2/V3). transform gets the stars of `half` before the J_z cut, with columns `cols` plus
    ACT_INPUT, and returns the frame with R, z, vz and Lz replaced. The J_z cut is applied afterwards, as in load()."""
    if half not in ("A", "B", "new", "all"):
        raise ValueError(f"half must be A, B, new or all, not {half!r}")
    want = list(dict.fromkeys(["source_id", "half", "Lz", *cols, *ACT_INPUT] + (["new_star"] if half == "new" else [])))
    s = pd.read_parquet(os.path.join(SPIRAL_DIR, f"{REL}_sample.parquet"), columns=want)
    s = transform(s[_half_mask(s, half)].reset_index(drop=True))
    J, O, th = actions(build_tables(pot), s.R.to_numpy(float), s.z.to_numpy(float), s.vz.to_numpy(float))
    s["Jz"], s["Omz"], s["thz"] = J, O, th
    return _jz_cut(s)


# ---------------------------------------------------------------- F1/F2 point statistics (section 3)
POS1 = (T >= 100) & (T <= 1500)                      # F1 search range for t_hat
POS2, NEG2 = (T >= 20) & (T <= 1500), (T <= -20) & (T >= -1500)


def f1_of(Z):
    """t_hat = argmax of the time-odd part on [100, 1500]; max Z1 on [100, 1500] (ring validity)."""
    D = Z - Z[::-1]
    return T[int(np.argmax(np.where(POS1, D, -np.inf)))], Z[POS1].max()


def f2_of(Z):
    """dZ2, t_hat2 (argmax on [20, 1500]), max Z2 over |t| <= 1500 (detection gate)."""
    return Z[POS2].max() - Z[NEG2].max(), T[int(np.argmax(np.where(POS2, Z, -np.inf)))], Z.max()


def wfit(x, y, w):
    """Weighted least-squares slope with weights w (section 3: w_r = N_r)."""
    return np.polyfit(x, y, 1, w=np.sqrt(w))[0]
