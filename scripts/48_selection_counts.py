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

from _common import ROOT, release_config, read_selection_counts, selection_block, check_stamps, ArchiveCols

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


def query(pix, rv):
    lo = pix * P
    extra = f" AND {rv_cut()}" if rv else ""
    g, sid = AC.col("phot_g_mean_mag"), AC.col("source_id")
    return (f"SELECT FLOOR({g}*2) AS gb, COUNT(*) AS n FROM {AC.from_(rv=rv)} "
            f"WHERE {sid} >= {lo} AND {sid} < {lo + P} AND {g} <= 17.5{extra} GROUP BY gb")


def query_new(pix):
    """n_rv stars whose own id and every crossmatch counterpart are absent from the previous release's old list."""
    lo, xm, pv = pix * P, SRC["crossmatch"], SRC["previous"]
    old = " AND ".join(f"d.{c.strip()}" for c in pv["old_where"].split(" AND "))
    gm, sid = AC.col("phot_g_mean_mag", True), AC.col("source_id", True)    # d.* is the previous release: own names
    return (f"SELECT FLOOR({gm}*2) AS gb, COUNT(*) AS n FROM {AC.from_(alias=True)} "
            f"WHERE {sid} >= {lo} AND {sid} < {lo + P} AND {gm} <= 17.5 "
            f"AND {rv_cut(True)} "
            f"AND NOT EXISTS (SELECT 1 FROM {pv['table']} AS d WHERE d.source_id = {sid} AND {old}) "
            f"AND NOT EXISTS (SELECT 1 FROM {xm['table']} AS x JOIN {pv['table']} AS d "
            f"ON d.source_id = x.{xm['old_id']} WHERE x.{xm['new_id']} = {sid} AND {old}) GROUP BY gb")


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
    if not set(b) <= set(a) or not set(c) <= set(b) or any(c[g] > b[g] for g in c):
        raise RuntimeError(f"pixel {pix}: inconsistent counts")
    # G < 0 gives gb < 0: gb = -1 is the seal marker of selection_block, and 49 ignores gb < 0 anyway (G bins
    # 0..34). DR3 had no such star; a DR4 star brighter than G = 0 is dropped here with a note (29.11.).
    neg = sorted(g for g in a if g < 0)
    if neg:
        print(f"pixel {pix}: {sum(a[g] for g in neg)} stars with G < 0 left out (gb {neg})", flush=True)
    return [{"gb": g, "n_all": a[g], "n_rv": b.get(g, 0), **({"n_new": c.get(g, 0)} if new else {})}
            for g in sorted(a) if g >= 0]


def done_pixels():
    """Pixels with a sealed block (_common.read_selection_counts); cut blocks from a kill are refetched."""
    c, bad = read_selection_counts(OUT)
    if bad:
        print(f"{len(bad)} unsealed pixel blocks on disk (cut write?), refetching: {bad[:10]}", flush=True)
    return set(c.attrs["sealed"])


def worker(k, pixels, stats, lock):
    tap = TapPlus(url=TAP_URL, verbose=False)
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
        tap = TapPlus(url=TAP_URL, verbose=False)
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
    todo = [p for p in range(NPIX) if p not in done_pixels()]
    print(f"{len(todo)} of {NPIX} pixels to do", flush=True)
    stats, lock = {"n": 0, "todo": len(todo), "t0": time.time(), "failed": []}, threading.Lock()
    ths = [threading.Thread(target=worker, args=(k, todo[k::NTHREADS], stats, lock)) for k in range(NTHREADS)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    n_done = len(done_pixels())
    print(f"finished; {n_done} of {NPIX} pixels on disk", flush=True)
    if n_done != NPIX:
        raise SystemExit(f"{NPIX - n_done} pixels missing (failed: {sorted(stats['failed'])[:20]}); rerun to resume")


if __name__ == "__main__":
    main()
