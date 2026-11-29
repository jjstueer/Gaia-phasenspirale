"""DR3 RV source list for the DR4 confirmation set (docs/dr4_preregistration.md, section 2 and section 9):
all gaiadr3.gaia_source rows with radial_velocity IS NOT NULL (33,812,183 = the published DR3 RV count).
A DR4 star counts as "new" only if neither its source_id nor its DR3 counterpart is in this list.
No parallax cut (v0.9.5): the list up to v0.9.4 had parallax > 0.4, which left out 12.2M DR3 RV stars; about 80k of
them lie within 2 sigma of the DR4 download cut parallax > 0.55 and could have entered the DR4 volume as "new".

The table is always DR3 (this list defines what was already known before DR4), independent of config/release.json.
Queried from the ESA archive (async jobs; the ARI mirror's sync TAP truncates at 2000 rows, its async jobs hung on
2026-11-19) per HEALPix level-3 pixel (source_id range [p * 2^53, (p+1) * 2^53), 768 pixels), 3 threads by default (--threads), resumable.
At the end the total is checked against one COUNT(*) over the whole table. The ESA archive is offline from
2026-11-25 12:00 CET until the DR4 release, so this must run before then.

Fingerprint (registered in section 9): SHA-256 of the sorted source_ids written as decimal ASCII, one per line (LF, not CRLF),
'\\n' after every line including the last. Anyone can recompute it from the archive with the same query.

Seed: if data/spiral/dr3_rv_list_plx04/pix_<p>.npy (the earlier parallax > 0.4 list, same pixels) exists, only the
complement (parallax <= 0.4 OR NULL) is fetched and joined; the union is checked against COUNT(*) of the full WHERE
in that pixel, so the seed cannot change the result, only the download time.

Run:  py scripts/51_dr3_rv_list.py [--test]     (--test: 4 pixels, timing only, writes nothing)
Out:  data/spiral/dr3_rv_list/pix_<p>.npy (per pixel), dr3_rv_source_ids.npy (sorted int64), dr3_rv_list.sha256
"""
import argparse
import os
import socket
import threading
import time

import certifi
os.environ.setdefault("SSL_CERT_FILE", certifi.where())
import numpy as np
from astroquery.gaia import Gaia

from _common import ROOT, id_fingerprint

LEVEL = 3
P = 2 ** (35 + 2 * (12 - LEVEL))     # source_id // 2^35 is the level-12 index
NPIX = 12 * 4 ** LEVEL
NTHREADS = 3
OUT = os.path.join(ROOT, "data", "spiral", "dr3_rv_list")
SEED = os.path.join(ROOT, "data", "spiral", "dr3_rv_list_plx04")
socket.setdefaulttimeout(600)


WHERE = "radial_velocity IS NOT NULL"
SEED_WHERE = "radial_velocity IS NOT NULL AND parallax > 0.4"           # the seed list; fetched below: its complement
REST_WHERE = "radial_velocity IS NOT NULL AND (parallax <= 0.4 OR parallax IS NULL)"
Gaia.ROW_LIMIT = -1


def _job(q):
    err = None
    for attempt in range(4):
        try:
            return Gaia.launch_job_async(q, output_format="csv", verbose=False).get_results()
        except Exception as e:      # network errors, timeouts, server 5xx
            err = e
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"{q}: {err}")


def count(lo, hi, where):
    return int(_job(f"SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE source_id >= {lo} AND source_id < {hi} "
                    f"AND {where}")["n"][0])


def fetch_range(lo, hi, where=WHERE):
    """All ids in [lo, hi), checked against COUNT(*). The anonymous async service silently truncates at 50,000 rows
    (seen 2026-11-19), so on any mismatch the range is split into 4 and fetched again."""
    if hi - lo < 4:
        raise RuntimeError(f"[{lo}, {hi}): row count never matches COUNT(*)")
    rng = f"source_id >= {lo} AND source_id < {hi} AND {where}"
    n = int(_job(f"SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE {rng}")["n"][0])
    if n == 0:
        return np.empty(0, np.int64)
    if n < 45_000:
        ids = np.asarray(_job(f"SELECT source_id FROM gaiadr3.gaia_source WHERE {rng}")["source_id"], dtype=np.int64)
        if len(ids) == n:
            return ids
    step = (hi - lo) // 4
    return np.concatenate([fetch_range(lo + k * step, hi if k == 3 else lo + (k + 1) * step, where) for k in range(4)])


def fetch(pix):
    lo, hi = pix * P, (pix + 1) * P
    seed = os.path.join(SEED, f"pix_{pix:03d}.npy")
    if not os.path.exists(seed):
        return fetch_range(lo, hi)
    a, b = np.load(seed).astype(np.int64), fetch_range(lo, hi, REST_WHERE)
    ids = np.concatenate([a, b])
    n = count(lo, hi, WHERE)
    if not ((ids >= lo) & (ids < hi)).all() or len(np.unique(ids)) != len(ids) or len(ids) != n:
        raise RuntimeError(f"pixel {pix}: seed {len(a):,} + rest {len(b):,} != COUNT {n:,} (or overlap/range)")
    return ids


def worker(pixels, stats, lock):
    for pix in pixels:
        try:
            ids = fetch(pix)
        except Exception as e:      # keep the other pixels going; main() stops on the missing file
            print(f"pixel {pix} FAILED: {repr(e)[:300]}", flush=True)
            continue
        np.save(os.path.join(OUT, f"pix_{pix:03d}.tmp.npy"), ids)
        os.replace(os.path.join(OUT, f"pix_{pix:03d}.tmp.npy"), os.path.join(OUT, f"pix_{pix:03d}.npy"))
        with lock:
            stats["n"] += 1
            stats["rows"] += len(ids)
            if stats["n"] % 25 == 0:
                el = time.time() - stats["t0"]
                print(f"{stats['n']}/{stats['todo']} pixels, {stats['rows']:,} ids, {el/60:.1f} min, "
                      f"ETA {el/stats['n']*(stats['todo']-stats['n'])/60:.0f} min", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--threads", type=int, default=NTHREADS)   # ESA waits dominate; 6 gave ~15 vs ~10 pixels/min (2026-11-20)
    a = ap.parse_args()
    if a.test:
        for pix in (0, 200, 400, 700):
            t0 = time.time()
            ids = fetch(pix)
            ok = bool(np.all((ids >= pix * P) & (ids < (pix + 1) * P)))
            print(f"pixel {pix}: {len(ids):,} ids, in range {ok}, {time.time()-t0:.1f} s", flush=True)
        return
    os.makedirs(OUT, exist_ok=True)
    todo = [p for p in range(NPIX) if not os.path.exists(os.path.join(OUT, f"pix_{p:03d}.npy"))]
    print(f"{len(todo)} of {NPIX} pixels to do", flush=True)
    stats, lock = {"n": 0, "rows": 0, "todo": len(todo), "t0": time.time()}, threading.Lock()
    ths = [threading.Thread(target=worker, args=(todo[k::a.threads], stats, lock)) for k in range(a.threads)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    parts = [os.path.join(OUT, f"pix_{p:03d}.npy") for p in range(NPIX)]
    missing = [f for f in parts if not os.path.exists(f)]
    if missing:
        raise SystemExit(f"{len(missing)} pixels missing, rerun to resume")
    ids = np.sort(np.concatenate([np.load(f) for f in parts]))
    if len(np.unique(ids)) != len(ids):
        raise SystemExit("duplicate source_ids, check the pixel ranges")
    n_arch = int(Gaia.launch_job_async(f"SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE {WHERE}",
                                       verbose=False).get_results()["n"][0])
    if n_arch != len(ids):
        raise SystemExit(f"archive COUNT {n_arch:,} != downloaded {len(ids):,}")
    np.save(os.path.join(OUT, "dr3_rv_source_ids.npy"), ids)
    sha = id_fingerprint(ids)
    open(os.path.join(OUT, "dr3_rv_list.sha256"), "w").write(f"{sha}  N = {len(ids)}\n")
    print(f"finished: N = {len(ids):,}, SHA-256 = {sha}", flush=True)


if __name__ == "__main__":
    main()
