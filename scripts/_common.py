"""
Shared code for all active scripts.  One place for:

  * paths and the reference frame (R0, solar motion, sign convention)
  * loading the transformed all-sky Gaia table (local 500-pc cylinder, wide volume)
  * completeness weights (20-pc shells)
  * box blur and the (z, v_z) point-asymmetry map
  * the a-trous (starlet) wavelet with its Poisson variance
  * GSP-Spec chemistry: quality flags, DPAC calibration, alpha residual
  * weighted statistics

Frame (set in 11_transform_allsky.py): astropy Galactocentric, R0 = 8.122 kpc,
z_sun = 20.8 pc, solar motion (U, V, W) = (12.9, 245.6, 7.78) km/s.
vphi NEGATIVE = prograde (disk ~ -230 km/s). Two L_z conventions, never mix them:
  scripts up to 44 (23, 34, wideplane): Lz = R * vphi (negative = prograde);
  phase-spiral pipeline 45-55 (spiral.py, rings, F2 window): Lz = -R * vphi (positive = prograde).
Heliocentric (U, V) -> vR = -U - 12.9, vphi = -V - 245.6.
"""
import glob
import json
import os
import re

import numpy as np
import pandas as pd
from scipy import ndimage

# --- paths ------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
DATA_DIR = os.path.join(ROOT, "data")
OUT_DIR = os.path.join(ROOT, "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")
CHEM_DIR = os.path.join(DATA_DIR, "gaia_dr3_gspspec_metallicity")
CONFIG_DIR = os.path.join(ROOT, "config")
os.makedirs(OUT_DIR, exist_ok=True)


def release_config():
    """config/release.json, or the file named by the environment variable GAIA_RELEASE_CONFIG
    (dry runs of the DR4 path on a fake release; never for registered results)."""
    path = os.environ.get("GAIA_RELEASE_CONFIG") or os.path.join(CONFIG_DIR, "release.json")
    if os.environ.get("GAIA_RELEASE_CONFIG"):
        import sys
        print(f"NOTE: release config from GAIA_RELEASE_CONFIG = {path}", file=sys.stderr)
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def release_suffix(rel):
    """'' for DR3, '_dr4' etc. otherwise: output files of a confirmation release must not overwrite the DR3 ones."""
    return "" if rel.lower() == "dr3" else f"_{rel.lower()}"

# --- reference frame ----------------------------------------------------------
R0_KPC = 8.122
Z_SUN_PC = 20.8
V_SUN = (12.9, 245.6, 7.78)          # (U, V, W)_sun in km/s; 11 took them from the astropy default, 52 passes them
LOCAL_VCIRC = -230.0                 # typical disk vphi at the Sun in this frame

# --- samples ------------------------------------------------------------------
LOCAL_RADIUS_PC = 500.0              # local sample: r_cyl_sun_pc < 500
SHELL_WIDTH_PC = 20.0                # completeness shells
WIDE_R_KPC = (7.5, 8.7)              # wide sample: R range, |z| < 1 kpc, parallax S/N > 5
WIDE_ZMAX_KPC = 1.0
WIDE_PLX_SNR = 5.0

# --- local velocity plane (vphi, vR) -----------------------------------------
VPHI_RANGE = (-360.0, -100.0)
VR_RANGE = (-110.0, 110.0)
BINS_VPHI, BINS_VR = 220, 180


def uv_to_frame(U, V):
    """Heliocentric (U, V) -> project (vphi, vR)."""
    return -V - V_SUN[1], -U - V_SUN[0]


def id_fingerprint(ids):
    """SHA-256 of sorted source_ids as decimal ASCII, one per line, LF after each (registered in section 9; 51 writes it)."""
    import hashlib
    h = hashlib.sha256()
    for k in range(0, len(ids), 1_000_000):
        h.update(("\n".join(map(str, ids[k:k + 1_000_000].tolist())) + "\n").encode("ascii"))
    return h.hexdigest()


def check_stamps(dirs, stamps, pattern):
    """Bind cache folders to what their files were built from. stamps = {file name: (value, what)}. A folder that
    already holds files matching `pattern` must carry every stamp with the same value, else SystemExit (move it
    away and rerun); an empty folder gets the stamps. Nothing is written before every folder passed every check.
    Used by 48 (selection counts) and 52 (ingest pixels), whose resume reuses finished files."""
    for d in dirs:
        for name, (value, what) in stamps.items():
            f = os.path.join(d, name)
            if os.path.exists(f):
                with open(f) as fh:
                    old = fh.read().strip()
                if old != value:
                    raise SystemExit(f"{d} was built with another {what} ({old[:12]} != {value[:12]}); move it away and rerun")
            elif glob.glob(os.path.join(d, pattern)):
                raise SystemExit(f"{d} holds files without {name} ({what} unknown); move it away and rerun")
    for d in dirs:
        for name, (value, _) in stamps.items():
            f = os.path.join(d, name)
            if not os.path.exists(f):
                with open(f, "w") as fh:
                    fh.write(value + "\n")


def galactocentric(df: pd.DataFrame, R0_kpc: float, z_sun_pc: float, v_sun) -> pd.DataFrame:
    """ICRS (ra, dec, parallax, pmra, pmdec, radial_velocity) -> R, phi, z [kpc], vR, vphi, vz [km/s], r_cyl_sun_pc.
    Same formulas as 11_transform_allsky.py, but every frame parameter is passed explicitly: astropy's
    Galactocentric defaults follow "latest" and may change with an astropy update."""
    import astropy.coordinates as coord
    import astropy.units as u
    icrs = coord.SkyCoord(ra=df["ra"].to_numpy() * u.deg, dec=df["dec"].to_numpy() * u.deg,
                          distance=(df["parallax"].to_numpy() * u.mas).to(u.pc, equivalencies=u.parallax()),
                          pm_ra_cosdec=df["pmra"].to_numpy() * u.mas / u.yr, pm_dec=df["pmdec"].to_numpy() * u.mas / u.yr,
                          radial_velocity=df["radial_velocity"].to_numpy() * u.km / u.s, frame="icrs")
    g = icrs.transform_to(coord.Galactocentric(galcen_distance=R0_kpc * u.kpc, z_sun=z_sun_pc * u.pc,
                                               galcen_v_sun=coord.CartesianDifferential(list(v_sun) * u.km / u.s),
                                               roll=0 * u.deg))
    x, y, z = (g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc))
    vx, vy, vz = (g.v_x.to_value(u.km / u.s), g.v_y.to_value(u.km / u.s), g.v_z.to_value(u.km / u.s))
    R = np.hypot(x, y)
    out = df.copy()
    out["R"], out["z"] = R, z
    phi_sun = np.pi                                                    # arctan2(0, -R0), as in 11
    out["phi"] = np.mod(np.arctan2(y, x) - phi_sun + np.pi, 2 * np.pi) - np.pi
    out["vR"], out["vphi"], out["vz"] = (x * vx + y * vy) / R, (x * vy - y * vx) / R, vz
    out["r_cyl_sun_pc"] = np.hypot(x + R0_kpc, y) * 1000.0
    return out


def reframe(R, phi, z, vR, vphi, vz, old, new):
    """Move galactocentric coordinates from frame `old` to frame `new` (dicts with R0_kpc, z_sun_pc, v_sun_kms, as
    config "frame"), exactly via astropy (Galactocentric -> ICRS -> Galactocentric). Same conventions as
    galactocentric(): phi = 0 at the Sun, vphi < 0 prograde. Used for the R0 variant V2 (section 5), where the
    sample has no ICRS columns. Returns R, phi, z, vR, vphi, vz (float64)."""
    import astropy.coordinates as coord
    import astropy.units as u

    def frame(f):
        return coord.Galactocentric(galcen_distance=f["R0_kpc"] * u.kpc, z_sun=f["z_sun_pc"] * u.pc,
                                    galcen_v_sun=coord.CartesianDifferential(list(f["v_sun_kms"]) * u.km / u.s),
                                    roll=0 * u.deg)
    R, phi, z, vR, vphi, vz = (np.asarray(v, float) for v in (R, phi, z, vR, vphi, vz))
    a = phi + np.pi                                                    # arctan2(y, x) of the star
    c, s = np.cos(a), np.sin(a)
    kms = u.km / u.s
    g = coord.SkyCoord(frame(old).realize_frame(coord.CartesianRepresentation(
        R * c * u.kpc, R * s * u.kpc, z * u.kpc,
        differentials=coord.CartesianDifferential((vR * c - vphi * s) * kms, (vR * s + vphi * c) * kms, vz * kms))))
    g = g.transform_to(frame(new))
    x, y, zn = g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc)
    vx, vy, vzn = g.v_x.to_value(kms), g.v_y.to_value(kms), g.v_z.to_value(kms)
    Rn = np.hypot(x, y)
    phin = np.mod(np.arctan2(y, x) - np.pi + np.pi, 2 * np.pi) - np.pi
    return Rn, phin, zn, (x * vx + y * vy) / Rn, (x * vy - y * vx) / Rn, vzn


GAIA_CREDENTIALS = os.environ.get("GAIA_CREDENTIALS", os.path.join(os.path.expanduser("~"), ".gaia_credentials"))


def archive_login(tap):
    """Log in to the archive (astroquery Gaia or TapPlus) if the credentials file exists: two lines, user and
    password, outside the repository, never read or printed by the scripts beyond passing it to astroquery.
    Access only: query texts, stamps and rows are the same as anonymous. Reason: ESA counts all anonymous users as
    one user with one 50-job queue, which was full on the DR4 release day (2.12.2026, HTTP 429 on every job).
    Returns True if logged in, False if there is no file (anonymous, as before)."""
    if not os.path.exists(GAIA_CREDENTIALS):
        return False
    with open(GAIA_CREDENTIALS, encoding="utf-8-sig") as fh:
        lines = [x.strip() for x in fh.read().splitlines()]
    if len(lines) < 2 or not lines[0] or not lines[1]:      # user and password line both needed; nothing printed
        print(f"archive: {GAIA_CREDENTIALS} incomplete (needs user and password line), anonymous", flush=True)
        return False
    # TAP server only: astroquery's Gaia.login also logs in to the data (datalink) server, which the ADQL jobs do not
    # use and which reset the connection on 2.12.2026
    from astroquery.utils.tap.core import TapPlus
    TapPlus.login(tap, credentials_file=GAIA_CREDENTIALS)
    return True


def archive_fetch_range(job, select, where, lo, hi, limit=45_000, id_col="source_id"):
    """All rows of `select` with id_col in [lo, hi) AND `where`, checked against COUNT(*).
    `select` is "SELECT <cols> FROM <table or join>"; `job(adql)` returns an astropy table or DataFrame.
    Archive services truncate silently (ESA anonymous async 50,000 rows, ARI sync 2000), so a range with
    COUNT >= limit, or whose download does not match COUNT, is split into 4 and fetched again."""
    table = select.split(" FROM ")[-1].strip()
    rng = f"{id_col} >= {lo} AND {id_col} < {hi} AND ({where})"
    n = int(job(f"SELECT COUNT(*) AS n FROM {table} WHERE {rng}")["n"][0])
    if n == 0:
        return None
    if n < limit:
        t = job(f"{select} WHERE {rng}")
        t = t if isinstance(t, pd.DataFrame) else t.to_pandas()
        if len(t) == n:
            return t
    if hi - lo < 4:
        raise RuntimeError(f"cannot split [{lo}, {hi}) further: COUNT {n}")
    step = (hi - lo) // 4
    parts = [archive_fetch_range(job, select, where, lo + k * step, hi if k == 3 else lo + (k + 1) * step, limit,
                                 id_col) for k in range(4)]
    parts = [p for p in parts if p is not None]
    return pd.concat(parts, ignore_index=True) if parts else None


class ArchiveCols:
    """Archive-side column expressions of a release (config sources.<rel>), shared by 48 and 52.
    archive_columns: DR4 renames (column mapping only, registration section 8); empty = identical names.
    rv_table (optional, registration v0.9.10 section 2): {"table": ..., "columns": [...], "id": "source_id"}; the
    listed columns come from that table, joined to archive_table over equal DR4 source_id. Without rv_table every
    expression is the bare (mapped) name, so the DR3 and plain-DR4 query texts stay as they were.
    astrometry_where (optional, registration section 2 "5- oder 6-Parameter-Loesung"): a condition in archive names
    that with_astrometry() appends to the RV-sample filters of 48 (n_rv, n_new) and 52. DR3 gaia_source holds only
    5p/6p solutions with a parallax, so DR3 has no key and its query texts are unchanged; DR4 gaia_source also
    carries non-single-star astrometry (draft data model 2026-05-20, astrometry_origin / astrometric_params)."""
    _WORDS = {"AND", "OR", "NOT", "IS", "NULL", "IN", "BETWEEN", "LIKE", "AS"}

    def __init__(self, src):
        self.amap = src.get("archive_columns") or {}
        self.table = src["archive_table"]
        self.rv = src.get("rv_table")
        self.astro = src.get("astrometry_where")

    def with_astrometry(self, w):
        """`w` AND astrometry_where (if set); still to be passed through where()."""
        return f"{w} AND {self.astro}" if self.astro else w

    def col(self, name, alias=False):
        """Archive expression for a DR3-named column; alias=True forces the g./r. prefix (queries that alias the
        main table as g even without a join, 48 n_new)."""
        a = self.amap.get(name, name)
        if self.rv and name in self.rv["columns"]:
            return f"r.{a}"
        return f"g.{a}" if (self.rv or alias) else a

    def from_(self, rv=True, alias=False):
        """FROM clause; rv=False never joins (n_all counts all of archive_table)."""
        if self.rv and rv:
            rid = self.rv.get("id", "source_id")
            return f"{self.table} AS g JOIN {self.rv['table']} AS r ON r.{rid} = g.{self.col('source_id', True)[2:]}"
        return f"{self.table} AS g" if (self.rv or alias) else self.table

    def where(self, w, alias=False):
        """`w` (DR3 names, ANDed comparisons, no string literals) with every identifier mapped and qualified."""
        if "'" in w or '"' in w:
            raise SystemExit(f"ArchiveCols.where: string literals not supported in {w!r}")
        return re.sub(r"\b([A-Za-z_][A-Za-z0-9_]*)\b",
                      lambda m: m.group(1) if m.group(1).upper() in self._WORDS else self.col(m.group(1), alias), w)


# --- loading ------------------------------------------------------------------
def require_chunks():
    if not glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")):
        raise SystemExit(f"No transformed chunks in {PROCESSED_DIR} - run 11_transform_allsky.py first.")


def load_processed(columns, filter=None) -> pd.DataFrame:
    """Columns of the transformed all-sky table, optionally with a pyarrow filter
    (only the needed rows/columns are read)."""
    import pyarrow.dataset as pads
    require_chunks()
    ds = pads.dataset(PROCESSED_DIR, format="parquet")
    return ds.to_table(columns=list(columns), filter=filter).to_pandas()


def load_local_sample(columns=("vR", "vphi", "r_cyl_sun_pc"), radius_pc=LOCAL_RADIUS_PC) -> pd.DataFrame:
    """Stars with r_cyl_sun_pc < radius_pc (the local cylinder, no |z| cut)."""
    import pyarrow.dataset as pads
    cols = list(dict.fromkeys(list(columns) + ["r_cyl_sun_pc"]))
    df = load_processed(cols, filter=pads.field("r_cyl_sun_pc") < radius_pc)
    return df[list(columns)].reset_index(drop=True)


def load_wide_sample(columns=("R", "z", "vR", "vphi", "r_cyl_sun_pc")) -> pd.DataFrame:
    """Wide volume: 7.5 <= R < 8.7 kpc, |z| < 1 kpc, parallax/parallax_error > 5, finite velocities."""
    import pyarrow.dataset as pads
    f = pads.field
    flt = ((f("R") >= WIDE_R_KPC[0]) & (f("R") < WIDE_R_KPC[1])
           & (f("z") > -WIDE_ZMAX_KPC) & (f("z") < WIDE_ZMAX_KPC))
    cols = list(dict.fromkeys(list(columns) + ["parallax", "parallax_error", "vR", "vphi", "r_cyl_sun_pc"]))
    df = load_processed(cols, filter=flt)
    keep = ((df["parallax"] / df["parallax_error"] > WIDE_PLX_SNR) & np.isfinite(df["vR"])
            & np.isfinite(df["vphi"]) & np.isfinite(df["r_cyl_sun_pc"]))
    return df.loc[keep, list(columns)].reset_index(drop=True)


# --- completeness weights -------------------------------------------------------
def shell_index(r, radius_pc=LOCAL_RADIUS_PC, width_pc=SHELL_WIDTH_PC):
    edges = np.arange(0, radius_pc + width_pc, width_pc)
    return np.clip(np.digitize(r, edges) - 1, 0, len(edges) - 2)


def completeness_weights(r, radius_pc=LOCAL_RADIUS_PC, width_pc=SHELL_WIDTH_PC, verbose=False):
    """Weight = surface density of the innermost shell / surface density of the star's shell
    (cylindrical shells in r_cyl_sun_pc)."""
    edges = np.arange(0, radius_pc + width_pc, width_pc)
    idx = shell_index(r, radius_pc, width_pc)
    counts = np.bincount(idx, minlength=len(edges) - 1).astype(float)
    density = counts / (edges[1:] ** 2 - edges[:-1] ** 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        wshell = density[0] / density
    wshell = np.nan_to_num(wshell, nan=1.0, posinf=1.0)
    if verbose:
        print("Completeness weights by shell (reference = innermost shell):")
        for i in range(len(edges) - 1):
            print(f"  {edges[i]:.0f}-{edges[i+1]:.0f}pc: N={int(counts[i]):,}, "
                  f"density={density[i]:.3f}, weight={wshell[i]:.2f}")
    return wshell[idx]


# --- smoothing and asymmetry ------------------------------------------------------
def box_blur(img: np.ndarray, radius: int, passes: int = 3) -> np.ndarray:
    """Running-mean blur via cumulative sums (edge-replicated borders)."""
    out = img.copy()
    k = 2 * radius + 1
    for _ in range(passes):
        padded = np.pad(out, radius, mode="edge")
        csum = np.cumsum(np.cumsum(padded, axis=0), axis=1)
        csum = np.pad(csum, ((1, 0), (1, 0)), mode="constant")
        h, w = out.shape
        total = (csum[k:k + h, k:k + w] - csum[0:h, k:k + w]
                 - csum[k:k + h, 0:w] + csum[0:h, 0:w])
        out = total / (k * k)
    return out


def box_blur_1d(x: np.ndarray, radius: int, passes: int = 2) -> np.ndarray:
    """1D version of box_blur (same edge handling); equals box_blur on a 1 x N array."""
    return box_blur(np.asarray(x, dtype=float)[None, :], radius, passes)[0]


def asymmetry_map(z_pc: np.ndarray, vz: np.ndarray, *,
                  z_range_pc: float, vz_range_kms: float,
                  bins_z: int, bins_vz: int,
                  smooth_radius: int = 3, min_pair_count: int = 40):
    """Point-antisymmetry residual A(z,vz) = [rho(z,vz) - rho(-z,-vz)] / [sum], masked (NaN)
    where too few stars. Returns (raw_H, asym, extent). Bins must be even, ranges symmetric."""
    assert bins_z % 2 == 0 and bins_vz % 2 == 0, "bins must be even for exact point-reflection"
    extent = [-z_range_pc, z_range_pc, -vz_range_kms, vz_range_kms]
    H, _, _ = np.histogram2d(z_pc, vz, bins=[bins_z, bins_vz],
                             range=[[-z_range_pc, z_range_pc], [-vz_range_kms, vz_range_kms]])
    H_smooth = box_blur(H, radius=smooth_radius, passes=2)
    H_flipped = H_smooth[::-1, ::-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        asym = (H_smooth - H_flipped) / (H_smooth + H_flipped)
    asym[(H_smooth + H_flipped) < min_pair_count] = np.nan
    return H, asym, extent


# --- a-trous (starlet) wavelet, B3 spline ------------------------------------------
B3 = np.array([1, 4, 6, 4, 1], dtype=float) / 16.0


def dilated_b3(j: int) -> np.ndarray:
    """B3 spline with 2^(j-1)-1 zeros inserted between taps (the 'holes')."""
    step = 2 ** (j - 1)
    k = np.zeros(4 * step + 1)
    k[::step] = B3
    return k


def smooth_separable(img: np.ndarray, k: np.ndarray) -> np.ndarray:
    # mode="constant" is exact when the array is zero-padded beyond the kernel support.
    out = ndimage.convolve1d(img, k, axis=0, mode="constant", cval=0.0)
    return ndimage.convolve1d(out, k, axis=1, mode="constant", cval=0.0)


def a_trous(img: np.ndarray, J: int):
    """Returns (c, w): c[0]=img, c[j] smoothings, w[j] = c[j-1] - c[j] (w[0] is None)."""
    c = [img]
    for j in range(1, J + 1):
        c.append(smooth_separable(c[-1], dilated_b3(j)))
    w = [None] + [c[j - 1] - c[j] for j in range(1, J + 1)]
    return c, w


def wavelet_pad(J: int) -> int:
    """Zero padding (bins per side) that makes the transform exact up to scale J."""
    return 2 * (2 ** J - 1) + 1


def cumulative_1d_kernels(J: int):
    """k_j with phi_j = k_j (x) k_j the cumulative scaling kernel of c_j (k_0 = delta)."""
    half = 2 * (2 ** J - 1)
    cur = np.zeros(2 * half + 1)
    cur[half] = 1.0
    kernels = [cur.copy()]
    for j in range(1, J + 1):
        cur = ndimage.convolve1d(cur, dilated_b3(j), mode="constant", cval=0.0)
        kernels.append(cur.copy())
    return kernels


def wavelet_variance(V: np.ndarray, kernels, j: int) -> np.ndarray:
    """Variance of w_j for independent bins with variance V (Poisson: V = counts, or sum w^2)."""
    a, b = kernels[j - 1], kernels[j]
    return (smooth_separable(V, a * a) - 2.0 * smooth_separable(V, a * b)
            + smooth_separable(V, b * b))


# --- GSP-Spec chemistry ---------------------------------------------------------------
MAX_HALF_ERR = 0.2                   # dex, half of the (upper - lower) confidence interval
MH_BINS = np.arange(-2.5, 1.01, 0.1)
LOGG_BINS = np.arange(0.0, 5.51, 0.5)

# Official DPAC calibration (Recio-Blanco+2023, A&A 674, A29): polynomial in raw logg.
CAL = {
    "MH":      ([0.274, -0.1373, -0.0050, 0.0048, 0.0], (-9999.99, 9999.99)),
    "alphaFe": ([-0.5809, 0.7018, -0.2402, 0.0239, 0.0], (1.01, 4.85)),
    "logg":    ([0.4496, -0.0036, -0.0224, 0.0, 0.0], (-9999.99, 9999.99)),
}


def _cal_poly(x, key):
    coeffs, (lo, hi) = CAL[key]
    return np.polynomial.polynomial.polyval(np.clip(x, lo, hi), coeffs)


def calibrate(mh, af, logg):
    """Raw GSP-Spec ([M/H], [alpha/Fe], logg) -> DPAC-calibrated values (all from raw logg)."""
    return mh + _cal_poly(logg, "MH"), af + _cal_poly(logg, "alphaFe"), logg + _cal_poly(logg, "logg")


def flag_digits(flags: pd.Series) -> np.ndarray:
    """First 13 digits of flags_gspspec as an (N, 13) int8 array (missing -> 9)."""
    s = flags.astype(str).str.pad(41, side="right", fillchar="9").str[:13]
    buf = "".join(s.tolist()).encode("ascii")
    return (np.frombuffer(buf, dtype=np.uint8).reshape(-1, 13) - ord("0")).astype(np.int8)


def load_chem() -> pd.DataFrame:
    return pd.read_parquet(CHEM_DIR).drop_duplicates("source_id")


def merge_chem(df: pd.DataFrame, calibrated: bool = True) -> pd.DataFrame:
    """Left-merge GSP-Spec onto df by source_id (adds _merge). If calibrated, the columns
    mh_gspspec / alphafe_gspspec / logg_gspspec are replaced by DPAC-calibrated values
    and the raw ones are kept as *_raw."""
    out = df.merge(load_chem(), on="source_id", how="left", indicator=True)
    if calibrated:
        mh, af, lg = (out[c].to_numpy(dtype=float) for c in ("mh_gspspec", "alphafe_gspspec", "logg_gspspec"))
        for c in ("mh_gspspec", "alphafe_gspspec", "logg_gspspec"):
            out[c + "_raw"] = out[c]
        out["mh_gspspec"], out["alphafe_gspspec"], out["logg_gspspec"] = calibrate(mh, af, lg)
    return out


def quality_mask(df: pd.DataFrame, strict: bool = False) -> np.ndarray:
    """GSP-Spec quality cut used throughout: flags 1-8 <= 1, flags 9-13 == 0, finite [M/H],
    [alpha/Fe], logg, and half-errors < MAX_HALF_ERR. strict: all 13 flags == 0.
    df needs the merged GSP-Spec columns and _merge."""
    has = df["_merge"].eq("both").to_numpy()
    f = np.full((len(df), 13), 9, dtype=np.int8)
    f[has] = flag_digits(df.loc[has, "flags_gspspec"])
    ok = (f[:, :8] <= 1).all(axis=1) & (f[:, 8:13] == 0).all(axis=1)
    if strict:
        ok &= (f == 0).all(axis=1)
    mh_err = 0.5 * (df["mh_gspspec_upper"] - df["mh_gspspec_lower"]).to_numpy(dtype=float)
    a_err = 0.5 * (df["alphafe_gspspec_upper"] - df["alphafe_gspspec_lower"]).to_numpy(dtype=float)
    finite = (np.isfinite(df["mh_gspspec"].to_numpy(dtype=float)) & np.isfinite(df["alphafe_gspspec"].to_numpy(dtype=float))
              & np.isfinite(df["logg_gspspec"].to_numpy(dtype=float)))
    return has & ok & finite & (mh_err < MAX_HALF_ERR) & (a_err < MAX_HALF_ERR)


def running_median(x, y, bins, min_n=20):
    idx = np.digitize(x, bins) - 1
    med = np.full(len(bins) - 1, np.nan)
    for i in range(len(bins) - 1):
        sel = idx == i
        if sel.sum() >= min_n:
            med[i] = np.median(y[sel])
    return med


def alpha_residual(mh, logg, af, ref, mh_bins=MH_BINS, logg_bins=LOGG_BINS, min_cell=15):
    """[alpha/Fe] minus the reference stars' median track at the same ([M/H], logg) cell
    (falls back to a 1D track in [M/H] where a cell has < min_cell reference stars)."""
    ix = np.clip(np.digitize(mh, mh_bins) - 1, 0, len(mh_bins) - 2)
    iy = np.clip(np.digitize(logg, logg_bins) - 1, 0, len(logg_bins) - 2)
    key = ix * 100 + iy
    s = pd.DataFrame({"k": key[ref], "a": af[ref]}).groupby("k")["a"].agg(["median", "size"])
    s = s[s["size"] >= min_cell]["median"]
    track2d = pd.Series(key).map(s).to_numpy()
    med1 = running_median(mh[ref], af[ref], mh_bins)
    c = 0.5 * (mh_bins[:-1] + mh_bins[1:])
    ok = np.isfinite(med1)
    track1d = np.interp(mh, c[ok], med1[ok])
    return af - np.where(np.isfinite(track2d), track2d, track1d)


def boot_mean(x, n=2000, rng=None):
    """(mean, bootstrap std of the mean); NaNs if fewer than 3 values."""
    x = np.asarray(x)
    if len(x) < 3:
        return np.nan, np.nan
    rng = np.random.default_rng(0) if rng is None else rng
    bs = rng.choice(x, size=(n, len(x)), replace=True).mean(axis=1)
    return float(x.mean()), float(bs.std())


# --- weighted statistics -----------------------------------------------------------------
def wmean(x, w):
    return float(np.sum(w * x) / np.sum(w))


def wstd(x, w):
    m = wmean(x, w)
    return float(np.sqrt(np.sum(w * (x - m) ** 2) / np.sum(w)))


def wpercentile(x, w, q):
    order = np.argsort(x)
    cw = np.cumsum(w[order])
    cw /= cw[-1]
    return np.interp(np.asarray(q) / 100.0, cw, x[order])


# --- selection counts (48 writes, 49 reads) ------------------------------------
# One block per HEALPix-5 pixel: rows "pix,gb,n_all,n_rv[,n_new]" sorted by gb, closed by the seal row
# "pix,-1,<number of rows>,0[,0]" in the same write. A pixel counts as done only with a seal whose row count
# matches; a kill during the write (cut block, or a cut line merged with the next append) leaves it unsealed,
# so 48 refetches it and 49 marks it not done.
COUNT_FILE = re.compile(r"counts_t\d+\.csv$")


def selection_block(pix, rows, new):
    """Text of one sealed pixel block; rows are dicts with gb, n_all, n_rv (and n_new if new)."""
    cols = ["gb", "n_all", "n_rv"] + (["n_new"] if new else [])
    lines = [",".join(map(str, [pix] + [int(r[c]) for c in cols])) for r in rows]
    lines.append(",".join(map(str, [pix, -1, len(rows)] + [0] * (len(cols) - 2))))
    return "\n".join(lines) + "\n"


def read_selection_counts(sel_dir):
    """(DataFrame of rows from sealed blocks, sorted list of unsealed pixel ids). Only complete lines count
    (ending in a newline, 4 or 5 integer fields). A pixel sealed in two files must have identical rows."""
    blocks, bad = {}, set()
    for f in sorted(os.listdir(sel_dir)) if os.path.isdir(sel_dir) else []:
        if not COUNT_FILE.match(f):
            continue
        cur, cur_pix = [], None
        with open(os.path.join(sel_dir, f), newline="") as fh:
            for line in fh:
                p = line.rstrip("\r\n").split(",")
                ok = line.endswith("\n") and len(p) in (4, 5) and all(x.lstrip("-").isdigit() for x in p)
                v = [int(x) for x in p] if ok else None
                if not ok or (cur_pix is not None and v[0] != cur_pix):
                    if cur_pix is not None:
                        bad.add(cur_pix)                       # block ended without its seal
                    cur, cur_pix = [], None
                    if not ok:
                        continue
                if v[1] == -1:                                 # seal row
                    if (cur_pix == v[0] or (cur_pix is None and v[2] == 0)) and v[2] == len(cur) and all(len(r) == len(v) for r in cur):
                        if v[0] in blocks and blocks[v[0]] != cur:
                            raise SystemExit(f"{sel_dir}: pixel {v[0]} sealed twice with different counts")
                        blocks[v[0]] = cur
                    else:
                        bad.add(v[0])
                    cur, cur_pix = [], None
                else:
                    cur.append(v); cur_pix = v[0]
        if cur_pix is not None:
            bad.add(cur_pix)                                   # file ends inside a block
    rows = [r for b in blocks.values() for r in b]
    width = {len(r) for r in rows}
    if len(width) > 1:
        raise SystemExit(f"{sel_dir}: rows with and without n_new mixed; recount")
    cols = ["pix", "gb", "n_all", "n_rv", "n_new"][:width.pop() if width else 4]
    df = pd.DataFrame(rows, columns=cols)
    df.attrs["sealed"] = sorted(blocks)            # includes sealed pixels without any star (no rows)
    return df, sorted(bad - set(blocks))
