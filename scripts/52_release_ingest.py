"""Download and transform a Gaia release for the pre-registered phase-spiral test (docs/dr4_preregistration.md,
section 2). Release-agnostic: table, column names, ADQL filter and frame come from config/release.json.

For each HEALPix pixel (level download.healpix_level) all rows with source_id in the pixel's range are fetched and
checked against COUNT(*) (_common.archive_fetch_range; the archives truncate silently). Each pixel is written as
raw parquet (write-then-rename, so a rerun resumes), then transformed with _common.galactocentric into
<local_table>/chunk_pix_<p>.parquet with the same column names as the DR3 all-sky table, so 45 reads it unchanged.
At the end the total is checked against the archive COUNT(*) of the whole filter.
If sources.<rel>.rv_table is set (registration v0.9.10, section 2, fallback if DR4 gaia_source had no RV), the RV
columns come from that table, joined over equal source_id; query texts via _common.ArchiveCols (shared with 48).
The DR4 draft data model (2026-05-20) has the RVs in gaia_source, so no rv_table is set. sources.<rel>.astrometry_where
(v0.9.11: DR4 "astrometric_params IN (31, 95)", the registered 5p/6p condition) is appended to the filter. Without
both keys every query text is the same as before (DR3 checked 29.11.: all 48/52 texts and stamps byte-identical).

New stars (section 2), two columns per star:
  in_dr3_rv     the own source_id is in the DR3 RV list of 51
  xm_in_dr3_rv  any counterpart in the official crossmatch table (config sources.<rel>.crossmatch) is in that list;
                n_xm = number of counterparts. Queried only for candidates (own id not in the list, inside the
                registered volume) as IN lists of 2000 ids; n_xm = -1 = not queried. A join of the crossmatch table
                with gaia_source under the filter hit the ESA job time limit (HTTP 500 after ~60 s, 2026-11-20).
  45 sets new_star = neither. DR4: gaiadr4.dr3_neighbourhood, columns source_id / dr3_source_id from the draft data
  model (section 9); check on 2.12. against the released model.

Run:  py scripts/52_release_ingest.py --test [--pixels 0 200 400]
          dry run on the configured archive_table into data/spiral/ingest_test/; with release DR3 every row is
          compared with the existing local table (frame and column check, must agree to float precision)
      py scripts/52_release_ingest.py            full run (refused for DR3: its local table already exists)
"""
import argparse
import glob
import hashlib
import json
import os
import socket
import threading
import time

import certifi
os.environ.setdefault("SSL_CERT_FILE", certifi.where())
import numpy as np
import pandas as pd

from _common import ROOT, release_config, galactocentric, archive_fetch_range, id_fingerprint, check_stamps, ArchiveCols

CFG = release_config()
REL = CFG["release"]
SRC = CFG["sources"][REL]
AC = ArchiveCols(SRC)            # column map and the optional RV join (registration v0.9.10, section 2)
DL = CFG["download"]
FR = CFG["frame"]
CUT = CFG["cuts"]
LEVEL = DL["healpix_level"]
P = 2 ** (35 + 2 * (12 - LEVEL))         # source_id // 2^35 is the level-12 index
NPIX = 12 * 4 ** LEVEL
NTHREADS = 3
DR3_RV_LIST = os.path.join(ROOT, "data", "spiral", "dr3_rv_list", "dr3_rv_source_ids.npy")
DR3_RV_SHA = os.path.join(ROOT, "config", "dr3_rv_list.sha256")      # registered fingerprint (section 9)
socket.setdefaulttimeout(600)


def select_sql():
    cols = [f"{AC.col(n)} AS {n}" if AC.col(n) != n else n for n in DL["names"]]
    return f"SELECT {', '.join(cols)} FROM {AC.from_()}"


def where_sql():
    """The filter in archive column names (a DR4 rename or the RV join must reach the WHERE clause)."""
    return AC.where(AC.with_astrometry(DL["where"]))


def count_sql():
    """Total COUNT(*) of the whole filter (final completeness check)."""
    return f"SELECT COUNT(*) AS n FROM {AC.from_()} WHERE {where_sql()}"


def check_prefilter():
    """The ADQL parallax prefilter must not cut into the registered cylinder (section 2: the cylinder is cut locally).
    Farthest point: r_cyl_max out, abs_z_max + |z_sun| down, plus the frame tilt z_sun/R0 over r_cyl_max
    (conservative; the exact floor via _common.galactocentric is 0.5495 mas, 24.11.). 0.55 used to cut 1818-1820 pc."""
    import re
    m = re.search(r"\bparallax\s*>=?\s*([0-9.]+)", DL["where"])
    if m is None:
        return
    zs = abs(FR["z_sun_pc"])
    floor = 1000.0 / np.hypot(CUT["r_cyl_max_pc"], CUT["abs_z_max_pc"] + zs * (1 + CUT["r_cyl_max_pc"] / (FR["R0_kpc"] * 1000)))
    if float(m.group(1)) >= floor:
        raise SystemExit(f"download.where has parallax > {m.group(1)} mas, but the registered cylinder reaches "
                         f"{floor:.4f} mas: lower the prefilter")


def config_stamp():
    """SHA-256 of every config value the cached raw pixels, crossmatch caches and chunks depend on: the ADQL query
    (columns, table, filter, pixel level), the frame, the candidate cuts and the crossmatch table. Without it a resume
    after a config change (the prefilter went 0.55 -> 0.54 on 24.11.) would mix old and new files silently.
    Not covered: code changes in _common.galactocentric."""
    dep = {"select": select_sql(), "where": where_sql(), "level": LEVEL,
           "frame": [FR["R0_kpc"], FR["z_sun_pc"], list(FR["v_sun_kms"])],
           "cuts": [CUT["r_cyl_max_pc"], CUT["abs_z_max_pc"]], "crossmatch": SRC.get("crossmatch")}
    if AC.rv:                    # only then, so the stamps of folders built without the join stay valid
        dep["rv_table"] = AC.rv
    return hashlib.sha256(json.dumps(dep, sort_keys=True).encode()).hexdigest()


def job(q):
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    err = None
    for attempt in range(4):
        try:
            return Gaia.launch_job_async(q, output_format="csv", verbose=False).get_results()
        except Exception as e:          # network errors, timeouts, server 5xx
            err = e
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"{q[:120]}: {err}")


def in_sorted(x, ref):
    """x in ref for a sorted int64 ref (np.isin would re-sort the 21.6M list for every pixel)."""
    i = np.minimum(np.searchsorted(ref, x), len(ref) - 1)
    return ref[i] == x


def fetch_xm(path, ids, chunk=2000):
    """Crossmatch rows (source_id_new, old_id) for `ids`, IN lists of `chunk` ids (index lookups, about 10 s each).
    Checked: every returned id was asked for. Write-then-rename into `path`; reused if it exists."""
    if os.path.exists(path):
        return pd.read_parquet(path)
    xm, parts = SRC["crossmatch"], []
    for k in range(0, len(ids), chunk):
        sub = ids[k:k + chunk]
        t = job(f"SELECT {xm['new_id']} AS source_id_new, {xm['old_id']} AS old_id FROM {xm['table']} "
                f"WHERE {xm['new_id']} IN ({','.join(str(int(i)) for i in sub)})")
        t = t if isinstance(t, pd.DataFrame) else t.to_pandas()
        for c in ("source_id_new", "old_id"):
            if not pd.api.types.is_integer_dtype(t[c]) or t[c].isna().any():
                raise RuntimeError(f"crossmatch chunk {k}: column {c} is {t[c].dtype} or has nulls (ids need int64)")
        if len(t) >= 45_000 or not np.isin(t["source_id_new"].to_numpy(np.int64), sub).all():
            raise RuntimeError(f"crossmatch chunk {k}: {len(t)} rows or foreign ids")
        parts.append(t[["source_id_new", "old_id"]])
    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame({"source_id_new": [], "old_id": []})
    out = out.astype(np.int64)
    out.to_parquet(path + ".tmp", index=False)
    os.replace(path + ".tmp", path)
    return out


def fetch_once(path, select, cols, pix):
    """Fetch [pix*P, (pix+1)*P) under the filter into `path` (write-then-rename) unless it exists."""
    if not os.path.exists(path):
        t = archive_fetch_range(job, select, where_sql(), pix * P, (pix + 1) * P, id_col=AC.col("source_id"))
        t = pd.DataFrame(columns=cols) if t is None else t[cols]
        sid = t[cols[0]]
        if len(t) and not ((sid >= pix * P) & (sid < (pix + 1) * P)).all():
            raise RuntimeError(f"pixel {pix}: source_id outside its range in {path}")
        t.to_parquet(path + ".tmp", index=False)
        os.replace(path + ".tmp", path)
    return pd.read_parquet(path)


def ingest_pixel(pix, raw_dir, out_dir, in_list):
    out = os.path.join(out_dir, f"chunk_pix_{pix:03d}.parquet")
    if os.path.exists(out):
        return len(pd.read_parquet(out, columns=["source_id"]))
    t = fetch_once(os.path.join(raw_dir, f"pix_{pix:03d}.parquet"), select_sql(), DL["names"], pix)
    g = galactocentric(t, FR["R0_kpc"], FR["z_sun_pc"], FR["v_sun_kms"]) if len(t) else t.assign(
        **{c: pd.Series(dtype=float) for c in ("R", "phi", "z", "vR", "vphi", "vz", "r_cyl_sun_pc")})
    g["source_id"] = g["source_id"].astype(np.int64)
    sid = g["source_id"].to_numpy()
    g["in_dr3_rv"] = in_sorted(sid, in_list) if in_list is not None else False
    if "crossmatch" in SRC and in_list is not None:
        cand = ~g["in_dr3_rv"].to_numpy() & (g["r_cyl_sun_pc"].to_numpy() <= CUT["r_cyl_max_pc"]) \
            & (np.abs(g["z"].to_numpy() * 1000.0) <= CUT["abs_z_max_pc"])
        xm = fetch_xm(os.path.join(raw_dir, f"xm_{pix:03d}.parquet"), sid[cand])
        new_ids = xm["source_id_new"].to_numpy(np.int64)
        hit = in_sorted(xm["old_id"].to_numpy(np.int64), in_list)
        g["xm_in_dr3_rv"] = np.isin(sid, new_ids[hit])
        n = pd.Series(new_ids).value_counts().reindex(sid, fill_value=0).to_numpy(np.int16)
        g["n_xm"] = np.where(cand, n, -1).astype(np.int16)
    g.to_parquet(out + ".tmp", index=False)
    os.replace(out + ".tmp", out)
    return len(g)


def compare_with_dr3(out_dir):
    """Dry run on DR3: every downloaded row must be in the existing local table with identical coordinates."""
    import pyarrow.dataset as pads
    new = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(out_dir, "chunk_pix_*.parquet")))])
    old = pads.dataset(os.path.join(ROOT, CFG["sources"]["DR3"]["local_table"]), format="parquet").to_table(
        filter=pads.field("source_id").isin(new["source_id"].to_numpy())).to_pandas()
    m = new.merge(old, on="source_id", suffixes=("", "_old"))
    print(f"DR3 check: {len(new):,} rows downloaded, {len(m):,} found in the local table "
          f"(missing {len(new) - len(m):,}; the local table cuts radial_velocity_error < 5, the filter <= 5)")
    for c in ("ra", "parallax", "radial_velocity", "R", "phi", "z", "vR", "vphi", "vz", "r_cyl_sun_pc"):
        d = np.nanmax(np.abs(m[c].to_numpy(float) - m[c + "_old"].to_numpy(float))) if len(m) else np.nan
        print(f"  max |new - old| {c:15s} {d:.3g}")
    print(f"  in_dr3_rv: {m['in_dr3_rv'].mean():.4f} of the rows (must be 1 for DR3)")
    if "n_xm" in m:
        q = m[m.n_xm >= 0]
        print(f"  crossmatch: {len(q):,} candidates queried (DR3: 0 expected, every star is in its own list)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--pixels", type=int, nargs="*", default=[0, 200, 400])
    a = ap.parse_args()
    check_prefilter()
    in_list = np.load(DR3_RV_LIST) if os.path.exists(DR3_RV_LIST) else None
    if in_list is None:
        if not a.test:          # a full run without the list would mark every star new; 45 would only stop hours later
            raise SystemExit(f"{DR3_RV_LIST} missing: the new-star flags need it (run 51)")
        print(f"warning: {DR3_RV_LIST} missing, in_dr3_rv set to False")
    elif not a.test:            # the list must be the registered one, sorted (in_sorted relies on it)
        sha, n = open(DR3_RV_SHA).read().split()[0], int(open(DR3_RV_SHA).read().split("=")[1])
        if len(in_list) != n or not (np.diff(in_list) > 0).all() or id_fingerprint(in_list) != sha:
            raise SystemExit(f"{DR3_RV_LIST} does not match {DR3_RV_SHA} (N, order or SHA-256)")
        print(f"DR3 RV list: N = {n:,}, SHA-256 matches the registered fingerprint", flush=True)
    if a.test:
        base = os.path.join(ROOT, "data", "spiral", "ingest_test", REL.lower())
        raw_dir, out_dir = os.path.join(base, "raw"), os.path.join(base, "galactocentric")
        todo = a.pixels
    else:
        if REL == "DR3":
            raise SystemExit("release DR3: the local table exists (10/11); use --test for the dry run")
        out_dir = os.path.join(ROOT, SRC["local_table"])
        raw_dir = out_dir + "_raw"
        todo = list(range(NPIX))
    os.makedirs(raw_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)
    # Chunks and crossmatch caches are reused on resume; their new-star flags depend on the list. Bind both folders
    # to the list they were built with, so a changed list cannot mix with old chunks (cf. the 50 mock-cache bug).
    # The same holds for the config they were built with (query, frame, candidate cuts, crossmatch): config.stamp.
    check_stamps((raw_dir, out_dir), {
        "dr3_rv_list.stamp": (id_fingerprint(in_list) if in_list is not None else "none", "DR3 RV list"),
        "config.stamp": (config_stamp(), "query/frame/cut config")}, "*.parquet")
    print(f"{REL}: {select_sql()} WHERE {where_sql()}", flush=True)
    stats, lock, t0, errors = {"n": 0, "rows": 0}, threading.Lock(), time.time(), []

    def worker(pixels):
        for pix in pixels:
            if stats.get("stop"):
                return
            try:
                n = ingest_pixel(pix, raw_dir, out_dir, in_list)
            except Exception as e:      # keep the other pixels going, fail loudly at the end
                with lock:
                    errors.append((pix, repr(e)[:300]))
                    if stats["n"] == 0 and len(errors) >= NTHREADS:
                        stats["stop"] = True        # first pixel of every thread failed: query or service broken
                print(f"pixel {pix} FAILED: {repr(e)[:300]}", flush=True)
                continue
            with lock:
                stats["n"] += 1
                stats["rows"] += n
                if a.test or stats["n"] % 25 == 0:
                    el = time.time() - t0
                    print(f"{stats['n']}/{len(todo)} pixels, {stats['rows']:,} rows, {el / 60:.1f} min, "
                          f"ETA {el / stats['n'] * (len(todo) - stats['n']) / 60:.0f} min", flush=True)

    ths = [threading.Thread(target=worker, args=(todo[k::NTHREADS],)) for k in range(NTHREADS)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    if stats.get("stop"):
        raise SystemExit(f"stopped early: the first pixel of all {NTHREADS} threads failed ({errors[0][1]}); "
                         "check table, columns and service (52 --test) before rerunning")
    if errors:
        raise SystemExit(f"{len(errors)} pixels failed ({[p for p, _ in errors]}); rerun to resume")
    if a.test:
        if REL == "DR3":
            compare_with_dr3(out_dir)
        return
    done = sorted(glob.glob(os.path.join(out_dir, "chunk_pix_*.parquet")))
    if len(done) != NPIX:
        raise SystemExit(f"{NPIX - len(done)} pixels missing, rerun to resume")
    n_loc = sum(len(pd.read_parquet(f, columns=["source_id"])) for f in done)
    try:
        n_arch = int(job(count_sql())["n"][0])
    except RuntimeError as e:
        print(f"finished: {n_loc:,} rows; every id range matched its COUNT(*) (archive_fetch_range), but the "
              f"global COUNT(*) failed ({str(e)[-200:]}). Rerun 52 later for the global check (no download).", flush=True)
        return
    if n_arch != n_loc:
        raise SystemExit(f"archive COUNT {n_arch:,} != downloaded {n_loc:,}")
    print(f"finished: {n_loc:,} rows, equal to the archive COUNT(*)", flush=True)


if __name__ == "__main__":
    main()
