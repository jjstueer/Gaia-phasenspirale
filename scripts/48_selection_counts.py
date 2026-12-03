"""Empirical RVS selection map for the pre-registered phase-spiral mocks
(docs/dr4_preregistration.md, section 4): per HEALPix level-5 pixel and 0.5-mag G bin (G <= 17.5),
  n_all = all gaia_source stars,  n_rv = stars with radial_velocity, ruwe < 1.4, radial_velocity_error <= 5.
C = n_rv / n_all. The parallax-S/N and volume cuts are NOT in C; the mocks apply them per star.
For a confirmation release (not DR3) a third count n_new: the n_rv stars that are new stars (section 2, as in 52):
neither the own source_id nor a counterpart in the crossmatch table (config sources.<rel>.crossmatch) is in the
previous release with sources.<rel>.previous.old_where (the 51 list). 49 then uses C = n_new / n_all
(section 4: "Neusterne / alle"). Checked on the ARI mirror 2026-11-20 as DR3 vs DR2, pixel 3000: server count
311 of 443 = the same count rebuilt from the downloaded ids (5 stars old only through the crossmatch); old_where
had parallax > 0.4 then, dropped in v0.9.5 (same query shape).

HEALPix level-5 pixel p is the contiguous source_id range [p * 2^49, (p+1) * 2^49).
One synchronous ADQL query per pixel (about 1 s each on the ARI mirror, tested 2026-11-19),
4 threads, resumable: finished pixels are appended to per-thread CSV files and skipped on restart.
Every request has a 120 s socket timeout and up to 4 retries.

Run:  py scripts/48_selection_counts.py [--test]      (--test: 8 pixels, prints timing, writes nothing)
Out:  data/spiral/selection_<release>/counts_t<k>.csv  (pix, gb, n_all, n_rv[, n_new]; one sealed block per
      pixel, format in _common.selection_block) -> 49
"""
import argparse
import hashlib
import os
import socket
import threading
import time

import certifi
os.environ.setdefault("SSL_CERT_FILE", certifi.where())
from astroquery.utils.tap.core import TapPlus

from _common import (ROOT, release_config, read_selection_counts, selection_block, check_stamps, ArchiveCols,
                     archive_login)

CFG = release_config()
REL = CFG["release"].lower()
SRC = CFG["sources"][CFG["release"]]
NEW = REL != "dr3"                # n_new only for the confirmation release; --test also runs it for DR3 vs DR2
TAP_URL = SRC["selection_tap"]               # ARI mirror; config, not code
P = 2 ** 49
CUT = CFG["cuts"]
AC = ArchiveCols(SRC)     # DR4 renames (mapping only, section 8) and the optional RV join (v0.9.10), as in 52


def where_51():
    """WHERE of 51_dr3_rv_list.py (the old-star list 52 flags against), read from its source: importing 51 would
    load astroquery.gaia, which contacts the ESA archive."""
    import ast
    tree = ast.parse(open(os.path.join(ROOT, "scripts", "51_dr3_rv_list.py"), encoding="utf-8").read())
    return next(n.value.value for n in tree.body if isinstance(n, ast.Assign)
                and any(getattr(t, "id", None) == "WHERE" for t in n.targets))


# n_new (48, server side) and new_star (52 -> 45, against the 51 list) must use the same old-star rule (24.11.)
if NEW and SRC["previous"]["table"] == "gaiadr3.gaia_source" and SRC["previous"]["old_where"] != where_51():
    raise SystemExit(f"config sources.{CFG['release']}.previous.old_where {SRC['previous']['old_where']!r} != "
                     f"WHERE in 51_dr3_rv_list.py {where_51()!r}: n_new and the sample's new_star would differ")


# same RV-quality cuts as 45 applies to the sample (config cuts), in DR3 names; AC maps them to the archive
RV_CUT = (f"radial_velocity IS NOT NULL AND ruwe < {CUT['ruwe_max']:g} "
          f"AND radial_velocity_error <= {CUT['rv_error_max_kms']:g}")


def rv_cut(alias=False):
    return AC.where(AC.with_astrometry(RV_CUT), alias)


NPIX = 12 * 4 ** 5
NTHREADS = 4
OUT = os.path.join(ROOT, "data", "spiral", f"selection_{REL}")
socket.setdefaulttimeout(300)     # dense Galactic-plane pixels take tens of seconds


def _grouped(sid, n):
    """n = 1: the registered per-pixel text (GROUP BY gb). n > 1 (bulk access, 2.12.2026): the same query over n
    consecutive pixels, grouped by pixel as well; the per-pixel counts are the same numbers."""
    return ("", "gb") if n == 1 else (f"{sid} / {P} AS pix, ", "pix, gb")


def query(pix, rv, n=1):
    lo = pix * P
    extra = f" AND {rv_cut()}" if rv else ""
    g, sid = AC.col("phot_g_mean_mag"), AC.col("source_id")
    sel, grp = _grouped(sid, n)
    return (f"SELECT {sel}FLOOR({g}*2) AS gb, COUNT(*) AS n FROM {AC.from_(rv=rv)} "
            f"WHERE {sid} >= {lo} AND {sid} < {lo + n * P} AND {g} <= 17.5{extra} GROUP BY {grp}")


def query_new(pix, n=1):
    """n_rv stars whose own id and every crossmatch counterpart are absent from the previous release's old list."""
    lo, xm, pv = pix * P, SRC["crossmatch"], SRC["previous"]
    old = " AND ".join(f"d.{c.strip()}" for c in pv["old_where"].split(" AND "))
    gm, sid = AC.col("phot_g_mean_mag", True), AC.col("source_id", True)    # d.* is the previous release: own names
    sel, grp = _grouped(sid, n)
    return (f"SELECT {sel}FLOOR({gm}*2) AS gb, COUNT(*) AS n FROM {AC.from_(alias=True)} "
            f"WHERE {sid} >= {lo} AND {sid} < {lo + n * P} AND {gm} <= 17.5 "
            f"AND {rv_cut(True)} "
            f"AND NOT EXISTS (SELECT 1 FROM {pv['table']} AS d WHERE d.source_id = {sid} AND {old}) "
            f"AND NOT EXISTS (SELECT 1 FROM {xm['table']} AS x JOIN {pv['table']} AS d "
            f"ON d.source_id = x.{xm['old_id']} WHERE x.{xm['new_id']} = {sid} AND {old}) GROUP BY {grp}")


def query_stamp():
    """SHA-256 of the three query texts for pixel 0 (they differ between pixels only in the source_id range): table,
    column map, RV cuts, G limit, old_where, crossmatch. Binds the resumable count files to the queries that wrote
    them (a crossmatch column fixed after a partial DR4 run would otherwise mix old and new n_new)."""
    qs = [query(0, False), query(0, True)] + ([query_new(0)] if NEW else [])
    return hashlib.sha256("\n".join(qs).encode()).hexdigest()


def _run(tap, q, pix):
    err = None
    for attempt in range(4):
        try:
            return tap.launch_job(q, output_format="csv").get_results()
        except Exception as e:      # network errors, timeouts, server 5xx
            err = e
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"pixel {pix}: {err}")


def fetch(tap, pix, new=NEW):
    """Rows (gb, n_all, n_rv[, n_new]). The mirror's ADQL has no SUM(CASE ...), hence separate queries."""
    a = {int(r["gb"]): int(r["n"]) for r in _run(tap, query(pix, False), pix)}
    b = {int(r["gb"]): int(r["n"]) for r in _run(tap, query(pix, True), pix)}
    c = {int(r["gb"]): int(r["n"]) for r in _run(tap, query_new(pix), pix)} if new else {}
    return combine(pix, a, b, c, new)


def combine(pix, a, b, c, new):
    """Rows of one pixel from the three {gb: n} counts, with the consistency checks."""
    if not set(b) <= set(a) or not set(c) <= set(b) or any(c[g] > b[g] for g in c):
        raise RuntimeError(f"pixel {pix}: inconsistent counts")
    # G < 0 gives gb < 0: gb = -1 is the seal marker of selection_block, and 49 ignores gb < 0 anyway (G bins
    # 0..34). DR3 had no such star; a DR4 star brighter than G = 0 is dropped here with a note (29.11.).
    neg = sorted(g for g in a if g < 0)
    if neg:
        print(f"pixel {pix}: {sum(a[g] for g in neg)} stars with G < 0 left out (gb {neg})", flush=True)
    return [{"gb": g, "n_all": a[g], "n_rv": b.get(g, 0), **({"n_new": c.get(g, 0)} if new else {})}
            for g in sorted(a) if g >= 0]


# Bulk access (2.12.2026, access only: the same three query texts over BLOCK consecutive pixels, grouped by pixel
# too, so the same per-pixel numbers). On the ESA archive the per-pixel synchronous queries ran at ~2 pixels/min
# (about 100 h for 12,288 pixels) and dense pixels hit the synchronous time limit (408). Async jobs of a logged-in
# user have no such limit. download.selection_block > 0 switches it on; without it 48 runs exactly as before.
BLOCK = int(CFG["download"].get("selection_block", 0))
BTHREADS = int(CFG["download"].get("selection_threads", 2))   # blocks in flight at once (3 async jobs each)


def _run_async(tap, q, tag, auth):
    err = None
    for attempt in range(4):
        try:
            j = tap.launch_job_async(q, output_format="csv", verbose=False)
            r = j.get_results()
            if auth:        # a logged-in user's jobs stay in the archive's user space
                try:
                    tap.remove_jobs([j.jobid])
                except Exception:
                    pass
            return r
        except Exception as e:
            err = e
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"{tag}: {err}")


def fetch_bulk(tap, pix0, n, auth, new=NEW):
    """{pix: rows} for pixels pix0 .. pix0+n-1 from three grouped async jobs; every pixel checked as in fetch."""
    tag = f"pixels {pix0}-{pix0 + n - 1}"
    qs = [query(pix0, False, n), query(pix0, True, n)] + ([query_new(pix0, n)] if new else [])
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(len(qs)) as ex:             # the three jobs of a block wait in the queue together
        tabs = list(ex.map(lambda q: _run_async(tap, q, tag, auth), qs))
    res = []
    for t in tabs:
        d = {}
        for r in t:
            p, g = int(r["pix"]), int(r["gb"])
            if not pix0 <= p < pix0 + n or (p, g) in d:
                raise RuntimeError(f"{tag}: pixel {p} out of the block or (pix, gb) twice")
            d[p, g] = int(r["n"])
        res.append(d)
    while len(res) < 3:
        res.append({})
    out = {}
    for p in range(pix0, pix0 + n):
        a, b, c = ({g: v for (q, g), v in d.items() if q == p} for d in res)
        out[p] = combine(p, a, b, c, new)
    return out


def worker_bulk(k, blocks, stats, lock):
    tap, auth = client(with_auth=True)
    path = os.path.join(OUT, f"counts_t{10 + k}.csv")      # t10.. : bulk threads, t0..t3: per-pixel threads
    if os.path.exists(path) and os.path.getsize(path):
        with open(path, "rb") as fh:
            fh.seek(-1, 2)
            cut = fh.read(1) != b"\n"
        if cut:
            with open(path, "a", newline="") as fh:
                fh.write("\n")
    with open(path, "a", newline="") as fh:
        for pix0, n, have in blocks:
            if stats.get("stop"):
                return
            try:
                r = fetch_bulk(tap, pix0, n, auth)
            except Exception as e:
                with lock:
                    stats["failed"].extend(p for p in range(pix0, pix0 + n) if p not in have)
                    if stats["n"] == 0 and len(stats["failed"]) >= NTHREADS * n:
                        stats["stop"] = True
                print(f"pixels {pix0}-{pix0 + n - 1} FAILED: {repr(e)[:200]}", flush=True)
                continue
            # pixels already sealed on disk are not written again but must agree row for row (identity check)
            diff = [p for p in have if selection_block(p, r[p], NEW) != have[p]]
            if diff:
                with lock:
                    stats["stop"] = True
                print(f"pixels {pix0}-{pix0 + n - 1}: bulk counts differ from the per-pixel counts on disk for "
                      f"pixels {diff[:10]}; stopping", flush=True)
                return
            fh.write("".join(selection_block(p, rows, NEW) for p, rows in sorted(r.items()) if p not in have))
            fh.flush()
            with lock:
                stats["checked"] += len(have)
                stats["n"] += n - len(have)
                el = time.time() - stats["t0"]
                print(f"{stats['n']}/{stats['todo']} pixels, {el/60:.1f} min, "
                      f"ETA {el/stats['n']*(stats['todo']-stats['n'])/60:.0f} min", flush=True)


def done_pixels():
    """Pixels with a sealed block (_common.read_selection_counts); cut blocks from a kill are refetched."""
    c, bad = read_selection_counts(OUT)
    if bad:
        print(f"{len(bad)} unsealed pixel blocks on disk (cut write?), refetching: {bad[:10]}", flush=True)
    return set(c.attrs["sealed"])


def client(with_auth=False):
    """TapPlus on the configured service, logged in if a credentials file exists (_common.archive_login, 2.12.2026:
    access only, query texts and counts unchanged)."""
    tap = TapPlus(url=TAP_URL, verbose=False)
    auth = archive_login(tap)
    return (tap, auth) if with_auth else tap


def worker(k, pixels, stats, lock):
    tap = client()
    path = os.path.join(OUT, f"counts_t{k}.csv")
    if os.path.exists(path) and os.path.getsize(path):
        with open(path, "rb") as fh:
            fh.seek(-1, 2)
            cut = fh.read(1) != b"\n"
        if cut:                          # a kill left half a line: close it so the next block starts clean
            with open(path, "a", newline="") as fh:
                fh.write("\n")
    with open(path, "a", newline="") as fh:
        for pix in pixels:
            if stats.get("stop"):
                return
            try:
                r = fetch(tap, pix)
            except Exception as e:      # before: the thread died and its remaining pixels were skipped silently
                with lock:
                    stats["failed"].append(pix)
                    if stats["n"] == 0 and len(stats["failed"]) >= NTHREADS:
                        stats["stop"] = True        # first pixel of every thread failed: query or service broken
                print(f"pixel {pix} FAILED: {repr(e)[:200]}", flush=True)
                continue
            # one write per pixel, seal row last: a kill can at worst cut this pixel's block, which then has
            # no valid seal and counts as not done (48 refetches it, 49 marks it missing)
            fh.write(selection_block(pix, r, NEW))
            fh.flush()
            with lock:
                stats["n"] += 1
                if stats["n"] % 200 == 0:
                    el = time.time() - stats["t0"]
                    print(f"{stats['n']}/{stats['todo']} pixels, {el/60:.1f} min, "
                          f"ETA {el/stats['n']*(stats['todo']-stats['n'])/60:.0f} min", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    if a.test:
        tap = client()
        for pix in (0, 1500, 3000, 5000, 7000, 9000, 10500, 12287):
            t0 = time.time()
            r = fetch(tap, pix, new=True)
            print(f"pixel {pix}: {sum(x['n_all'] for x in r):,} stars, {sum(x['n_rv'] for x in r):,} with RV+cuts, "
                  f"{sum(x['n_new'] for x in r):,} new against {SRC['previous']['table']}, {time.time()-t0:.1f} s",
                  flush=True)
        return
    os.makedirs(OUT, exist_ok=True)
    stamps = {"query.stamp": (query_stamp(), "48 query set")}
    if NEW:      # ARI or ESA: counts of two services must not mix on resume (DR3 folder is finished, has no tap.stamp)
        stamps["tap.stamp"] = (TAP_URL, "TAP service")
    check_stamps([OUT], stamps, "counts_t*.csv")
    have = done_pixels()     # once: inside the comprehension it reread all count files for each of 12288 pixels
    todo = [p for p in range(NPIX) if p not in have]      # (~3 h at 10k pixels on disk; fixed 3.12.2026, access only)
    print(f"{len(todo)} of {NPIX} pixels to do", flush=True)
    stats, lock = {"n": 0, "todo": len(todo), "t0": time.time(), "failed": [], "checked": 0}, threading.Lock()
    if BLOCK:       # bulk access: aligned blocks with at least one pixel to do; done pixels are recounted and compared
        c, _ = read_selection_counts(OUT)
        cols = ["gb", "n_all", "n_rv"] + (["n_new"] if NEW else [])
        done = {p: selection_block(p, g[cols].to_dict("records"), NEW) for p, g in c.groupby("pix")}
        done.update({p: selection_block(p, [], NEW) for p in c.attrs["sealed"] if p not in done})
        tset = set(todo)
        blocks = [(b, min(BLOCK, NPIX - b), {p: done[p] for p in range(b, min(b + BLOCK, NPIX)) if p in done})
                  for b in range(0, NPIX, BLOCK) if tset & set(range(b, b + BLOCK))]
        print(f"bulk access: {len(blocks)} blocks of {BLOCK} pixels, {BTHREADS} threads x 3 async jobs", flush=True)
        ths = [threading.Thread(target=worker_bulk, args=(k, blocks[k::BTHREADS], stats, lock)) for k in range(BTHREADS)]
    else:
        ths = [threading.Thread(target=worker, args=(k, todo[k::NTHREADS], stats, lock)) for k in range(NTHREADS)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    n_done = len(done_pixels())
    print(f"finished; {n_done} of {NPIX} pixels on disk"
          + (f"; {stats['checked']} pixels recounted in bulk and identical" if BLOCK else ""), flush=True)
    if n_done != NPIX:
        raise SystemExit(f"{NPIX - n_done} pixels missing (failed: {sorted(stats['failed'])[:20]}); rerun to resume")


if __name__ == "__main__":
    main()
