"""
Phase 1 - Data Extraction

Queries the real ESA Gaia DR3 archive for stars within a 300pc SPHERE
around the Sun that have a complete 6D phase-space vector (position +
full 3D velocity), and caches the result locally so repeated runs don't
re-download.

Why a sphere, and why 300pc (not 200pc)? We actually want a 200pc-radius
CYLINDER (see 02_transform.py / 04_compare_selection_bias.py for why: a
plain sphere is asymmetric about the midplane because the Sun sits
~20.8pc above it). But computing that requires a per-row trig term,
COS(RADIANS(b)), and pushing that into the server-side WHERE clause is
exactly what made the COUNT query hang against the Heidelberg mirror
(no index can help a trig expression, so it has to be evaluated row by
row over everything that survives the cheap filters). The simple
distance filter below is already proven fast and reliable (it's what
successfully downloaded 513,429 rows earlier). So instead of fighting
the server, we over-fetch a slightly larger SPHERE (300pc -- big enough
that it fully contains the 200pc cylinder, since a star at cylindrical
radius 200pc can be at most 300pc away in 3D as long as |z| <= ~224pc,
comfortably covering the z-range this analysis cares about) and do the
actual cylinder cut locally in pandas/numpy after download: free,
instant, and it keeps all per-row trig work off a server that's already
struggling.

Storage format -- designed to scale far past this one sample:
Each downloaded chunk is written as its OWN small parquet file inside
RAW_DIR, and NEVER rewritten afterwards. This matters a lot at scale: an
earlier version of this script re-read and rewrote one single growing
parquet file after every chunk, which is O(total_rows^2) disk I/O over
the course of a run (chunk k re-writes all k-1 chunks before it) --
fine for ~500k rows, but it would never finish for a dataset sized in
the hundreds of GB. Appending a new small file per chunk instead makes
total I/O O(total_rows): every byte is written exactly once. A tiny
JSON sidecar (STATE_FILE) tracks the resume point (last source_id,
how many chunks/rows so far) in O(1) to read, instead of having to
re-scan every chunk file on disk just to figure out where to resume --
that lookup cost would otherwise also grow with the dataset size.
Downstream scripts read the whole sample with pd.read_parquet(RAW_DIR):
pyarrow transparently treats a directory of parquet files as one
dataset, so there's no final "merge all chunks into one file" step
either (that step, too, would not scale).

Run:
    python scripts/01_query_gaia.py
    python scripts/01_query_gaia.py --max-count 2000000   # raise the safety cap
    python scripts/01_query_gaia.py --force                # ignore the cache, start over
"""
import argparse
import json
import os
import time

import certifi
# Must be set before astroquery/astropy touch the ssl module: some Windows
# Python builds don't trust the mirror's cert chain otherwise, and this
# just points to a current, legitimate root CA bundle (certifi) rather than
# disabling verification.
os.environ.setdefault("SSL_CERT_FILE", certifi.where())

import pandas as pd
from astroquery.utils.tap.core import TapPlus

# The official ESA archive (gea.esac.esa.int) rolled out a backend release on
# 2026-10-14 that is throwing server-side 500s (a NullPointerException in
# their Java TAP backend, confirmed from the error text) on most requests,
# and 2026-10-15 is its own announced maintenance window. Rather than fight
# that, we use the University of Heidelberg ARI mirror, which carries the
# same gaiadr3.gaia_source table and ADQL dialect. CSV output format is used
# instead of the default binary VOTable because astropy's fast VOTable
# parser has a Windows-specific bug: it reads BIGINT columns (like
# source_id) into a C `long`, which is only 32 bits on Windows even in a
# 64-bit Python build, so real source_id values overflow it.
TAP_URL = "https://gaia.ari.uni-heidelberg.de/tap"
tap = TapPlus(url=TAP_URL)

MAX_RETRIES = 6
RETRY_DELAY_S = 10


def with_retries(fn, *args, **kwargs):
    last_err = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            return fn(*args, **kwargs)
        except Exception as e:  # noqa: BLE001 - archive raises plain HTTPError/ValueError
            last_err = e
            print(f"  attempt {attempt}/{MAX_RETRIES} failed ({e}); retrying in {RETRY_DELAY_S}s...")
            time.sleep(RETRY_DELAY_S)
    raise last_err

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
os.makedirs(DATA_DIR, exist_ok=True)
RAW_DIR = os.path.join(DATA_DIR, "gaia_dr3_6d_300pc")       # directory of per-chunk parquet files
STATE_FILE = os.path.join(DATA_DIR, "gaia_dr3_6d_300pc.state.json")

# Simple 3D-distance cut only -- no trig here on purpose (see module
# docstring). This exact shape of filter (just parallax_over_error, ruwe,
# radial_velocity quality cuts + a plain distance cap) is the one that
# already proved fast and reliable for the 200pc sample.
WHERE_CLAUSE = """
    (1000.0 / parallax) < 300
    AND parallax_over_error > 5
    AND ruwe < 1.4
    AND radial_velocity IS NOT NULL
    AND radial_velocity_error < 5
"""

COLUMNS = """
    source_id, ra, dec, l, b, parallax, parallax_error,
    pmra, pmra_error, pmdec, pmdec_error,
    radial_velocity, radial_velocity_error,
    phot_g_mean_mag, bp_rp, ruwe
"""

COUNT_QUERY = f"SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE {WHERE_CLAUSE}"

# The archive is currently (as of its 2026-10-14 backend release) silently
# capping big async queries at ~50,000 rows instead of erroring or flagging
# overflow, and large responses occasionally get cut off mid-stream on top
# of that. Rather than trust one giant query, page through the table with
# keyset pagination (WHERE source_id > last_id ORDER BY source_id ASC TOP n):
# every request is small enough to reliably complete, and -- unlike OFFSET
# pagination -- the server never has to re-scan rows it already gave us.
CHUNK_SIZE = 50_000  # the mirror handled this fine in testing


def check_count() -> int:
    print("Checking how many rows this query would return (cheap COUNT query)...")

    def _run():
        job = tap.launch_job(COUNT_QUERY, output_format="csv")
        return int(job.get_results()["n"][0])

    n = with_retries(_run)
    print(f"  -> {n:,} stars match the selection")
    return n


def _fetch_chunk(last_id: int):
    query = f"""
        SELECT TOP {CHUNK_SIZE} {COLUMNS}
        FROM gaiadr3.gaia_source
        WHERE {WHERE_CLAUSE}
          AND source_id > {last_id}
        ORDER BY source_id ASC
    """

    def _run():
        job = tap.launch_job_async(query, output_format="csv", dump_to_file=False)
        return job.get_results()

    return with_retries(_run)


def _load_state() -> dict:
    if os.path.exists(STATE_FILE):
        with open(STATE_FILE, "r") as f:
            return json.load(f)
    return {"last_id": 0, "total_rows": 0, "next_chunk": 0, "done": False}


def _save_state(state: dict) -> None:
    # write-then-rename: a crash mid-write can never leave a corrupt/partial
    # state file behind, since the rename only happens once the new content
    # is fully flushed to disk.
    tmp = STATE_FILE + ".tmp"
    with open(tmp, "w") as f:
        json.dump(state, f)
    os.replace(tmp, STATE_FILE)


def _chunk_path(index: int) -> str:
    return os.path.join(RAW_DIR, f"chunk_{index:06d}.parquet")


def download(expected_count: int, max_minutes: float | None = None,
              target_rows: int | None = None) -> None:
    """Downloads in small chunks. Each chunk is written ONCE as its own
    file under RAW_DIR and never touched again (see module docstring for
    why -- this keeps total I/O linear in the dataset size, unlike
    rewriting one growing file). If the process crashes or the archive
    gives up entirely, just re-run the script: STATE_FILE says exactly
    where to resume, without needing to re-read any previously downloaded
    chunk. If max_minutes is set, stops cleanly (keeping whatever was
    collected) once that wall-clock budget is used up. If target_rows is
    set, stops once that many rows are collected -- whichever limit
    (time or rows) is hit first."""
    os.makedirs(RAW_DIR, exist_ok=True)
    state = _load_state()
    last_id = state["last_id"]
    total = state["total_rows"]
    next_chunk = state["next_chunk"]
    if total:
        print(f"Resuming from checkpoint: {total:,} rows already saved "
              f"(last source_id={last_id}, next chunk file #{next_chunk})")

    print(f"Downloading in chunks of up to {CHUNK_SIZE:,} rows, ordered by source_id...")
    start_time = time.monotonic()
    stopped_early = False
    try:
        while True:
            if max_minutes is not None and (time.monotonic() - start_time) > max_minutes * 60:
                print(f"Time budget of {max_minutes:.0f} min reached -- stopping with "
                      f"{total:,} rows collected so far.")
                stopped_early = True
                break

            table = _fetch_chunk(last_id)
            n = len(table)
            if n == 0:
                break

            # Write this chunk as a brand-new file -- no existing file on
            # disk is ever read back in or rewritten.
            chunk_path = _chunk_path(next_chunk)
            tmp_path = chunk_path + ".tmp"
            table.to_pandas().to_parquet(tmp_path, index=False)
            os.replace(tmp_path, chunk_path)

            last_id = int(table["source_id"][-1])
            total += n
            next_chunk += 1
            state = {"last_id": last_id, "total_rows": total, "next_chunk": next_chunk, "done": False}
            _save_state(state)

            print(f"  +{n:,} rows (total {total:,} / ~{expected_count:,})")
            if target_rows is not None and total >= target_rows:
                print(f"Reached target of {target_rows:,} rows -- stopping.")
                stopped_early = True
                break
            # NOTE: do NOT treat n < CHUNK_SIZE as "reached the end" -- today's
            # archive sometimes truncates a response mid-stream even when more
            # matching rows exist beyond last_id. The only reliable end-of-data
            # signal is an actual empty page (n == 0): since rows are consumed
            # strictly in ascending source_id order, that can only happen once
            # nothing beyond last_id matches the WHERE clause anymore.
    except Exception:
        print(f"Download interrupted after {total:,} rows. Progress is saved "
              "(every completed chunk is already on disk) -- just re-run this "
              "script to resume.")
        raise

    if not stopped_early and abs(total - expected_count) > max(50, 0.001 * expected_count):
        print(f"WARNING: downloaded {total:,} rows but the COUNT query said "
              f"{expected_count:,} -- the catalog may have changed, or a chunk "
              f"was silently incomplete. Inspect before trusting this sample.")
    if stopped_early:
        print(f"NOTE: stopped early by the time budget with {total:,} / {expected_count:,} "
              "rows. Still a valid, unbiased systematic sample (every row downloaded is real "
              "Gaia data) -- just smaller than the full selection. Re-run this script "
              "(it will resume) to keep extending it.")
    else:
        state["done"] = True
        _save_state(state)

    print(f"Saved {total:,} stars across {next_chunk} chunk file(s) in {RAW_DIR}")


def main():
    parser = argparse.ArgumentParser(description="Download the Gaia DR3 6D solar-neighborhood sample.")
    parser.add_argument("--max-count", type=int, default=5_000_000,
                         help="Abort before downloading if the query would return more rows than this.")
    parser.add_argument("--force", action="store_true",
                         help="Re-download even if a cached file already exists.")
    parser.add_argument("--max-minutes", type=float, default=None,
                         help="Stop cleanly after this many minutes, keeping whatever was "
                              "collected so far, instead of requiring the full sample.")
    parser.add_argument("--target-rows", type=int, default=None,
                         help="Stop cleanly once this many rows are collected.")
    args = parser.parse_args()

    state = _load_state()

    if state.get("done") and not args.force:
        print(f"Found complete cached data in {RAW_DIR} (pass --force to re-download).")
        print(f"  -> {state['total_rows']:,} stars already cached")
        return

    if args.force:
        import shutil
        if os.path.exists(RAW_DIR):
            shutil.rmtree(RAW_DIR)
        if os.path.exists(STATE_FILE):
            os.remove(STATE_FILE)

    n = check_count()
    if n > args.max_count:
        raise SystemExit(
            f"Query would return {n:,} rows, above --max-count={args.max_count:,}. "
            "Tighten the WHERE_CLAUSE cuts in this script, or re-run with a higher --max-count."
        )

    download(n, max_minutes=args.max_minutes, target_rows=args.target_rows)


if __name__ == "__main__":
    main()
