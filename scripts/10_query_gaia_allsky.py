"""
Phase 1 - Data Extraction (all-sky variant, parallel workers)

Queries the real ESA Gaia DR3 archive for ALL stars with a measured radial
velocity (the RVS-complete sample) that pass a set of quality cuts -- with
NO distance restriction -- and caches the result locally so repeated runs
don't re-download.

Purpose: this is the all-sky sample for velocity-space substructure hunting.
It feeds a Toomre diagram and the search for kinematic overdensities left by
known merger debris: the Gaia-Enceladus-Sausage (GES), the Hercules stream,
the Arcturus stream, and other accreted / dispersed substructure. That
signal is spread across the Galaxy's solar neighbourhood and beyond, so a
local sphere would throw most of it away. This file is NOT used for the
local phase-spiral analysis -- that stays in the 01-09 scripts, which work
from the 300pc sphere / 200pc cylinder sample in 01_query_gaia.py.

Real size of this sample (measured via a live TAP COUNT against the
Heidelberg mirror, same quality cuts, no distance cap): 19,320,674 rows,
about 3.07GB at ~159 bytes/row -- nowhere near the "up to 100GB" budget
originally discussed; it's physically capped by how many DR3 stars actually
have a measured radial velocity, not by the 1.8 billion row catalog.

Architecture decision (see project memory for the full comparison): a
third-party bulk Parquet mirror (LINEA's HATS mirror, 765GB/2016 files) was
evaluated and rejected. DuckDB+httpfs against it cannot skip row groups for
our filter (query time scales with total file size, not with how selective
the filter is, confirmed empirically), so pulling our ~3GB payload out of it
would mean scanning most/all of the 765GB. TAP filters server-side and only
ever transfers the rows we actually want.

TAP's one real weakness -- single-thread throughput of ~20-25k rows/min,
which would take ~14-16h for the full sample -- is fixed here by running
multiple worker threads concurrently, each paginating a disjoint source_id
range. Empirically confirmed against the Heidelberg mirror: 8 concurrent
threads gave a ~4.5-4.8x speedup (~109k rows/min combined) with zero
errors/throttling, cutting the full download to roughly 3 hours. The
bottleneck past ~8 threads looked to be shared server I/O/bandwidth
(throughput roughly halved per extra doubling of threads), so NUM_WORKERS
beyond ~8-16 is unlikely to help much.

Storage format -- designed to scale far past this one sample:
Each downloaded chunk is written as its OWN small parquet file inside
RAW_DIR, and NEVER rewritten afterwards (same append-only reasoning as
01_query_gaia.py -- O(total_rows) total I/O instead of O(total_rows^2)).
With multiple workers, each worker gets its own chunk-file namespace
(chunk_w{worker}_{index:06d}.parquet) and its own JSON state sidecar, so
workers never touch each other's files and each can resume independently.
Downstream scripts still just read the whole sample with
pd.read_parquet(RAW_DIR): pyarrow treats a flat directory of parquet files
as one dataset regardless of which worker wrote each one.

Run:
    python scripts/10_query_gaia_allsky.py                  # resume / start download, 8 workers
    python scripts/10_query_gaia_allsky.py --workers 12      # use a different worker count
    python scripts/10_query_gaia_allsky.py --force           # wipe the cache, start over
"""
import argparse
import json
import os
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import certifi
# Must be set before astroquery/astropy touch the ssl module: some Windows
# Python builds don't trust the mirror's cert chain otherwise, and this
# just points to a current, legitimate root CA bundle (certifi) rather than
# disabling verification.
os.environ.setdefault("SSL_CERT_FILE", certifi.where())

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

MAX_RETRIES = 6
RETRY_DELAY_S = 10

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
os.makedirs(DATA_DIR, exist_ok=True)
RAW_DIR = os.path.join(DATA_DIR, "gaia_dr3_6d_allsky")       # flat directory of per-chunk parquet files
STATE_DIR = os.path.join(DATA_DIR, "gaia_dr3_6d_allsky_state")  # one JSON sidecar per worker

# Quality cuts only -- deliberately NO distance restriction (all-sky sample).
# The parallax_over_error cut still limits the sample to nearby, bright stars
# (see module docstring).
WHERE_CLAUSE_QUALITY = """
    parallax_over_error > 5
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

# Keyset pagination (source_id > last_id, ORDER BY source_id ASC, TOP n)
# rather than OFFSET: every request is small and the server never has to
# re-scan rows it already gave us. CHUNK_SIZE matches what the mirror
# handled reliably in testing for the single-threaded version; it holds up
# fine per-thread here too (each thread is a fully independent session).
CHUNK_SIZE = 50_000

# Gaia DR3 source_id values are HEALPix-derived and range from near 0 up to
# just under 2^63 (observed max is ~6.9176e18). Splitting this fixed id
# space into NUM_WORKERS equal-width, disjoint ranges (rather than querying
# MIN/MAX first) avoids spending minutes on a scan just to find bounds --
# a sub-range with no matching rows just finishes instantly.
ID_SPACE_MIN = 0
ID_SPACE_MAX = 7_000_000_000_000_000_000


def with_retries(fn, *args, **kwargs):
    last_err = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            return fn(*args, **kwargs)
        except Exception as e:  # noqa: BLE001 - archive raises plain HTTPError/ValueError
            last_err = e
            time.sleep(RETRY_DELAY_S)
    raise last_err


def _chunk_path(worker_id: int, index: int) -> str:
    return os.path.join(RAW_DIR, f"chunk_w{worker_id}_{index:06d}.parquet")


def _state_path(worker_id: int) -> str:
    return os.path.join(STATE_DIR, f"worker_{worker_id}.json")


def _load_state(worker_id: int, range_start: int) -> dict:
    path = _state_path(worker_id)
    if os.path.exists(path):
        with open(path, "r") as f:
            return json.load(f)
    return {"last_id": range_start, "total_rows": 0, "next_chunk": 0, "done": False}


def _save_state(worker_id: int, state: dict) -> None:
    # write-then-rename: a crash mid-write can never leave a corrupt/partial
    # state file behind.
    path = _state_path(worker_id)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(state, f)
    os.replace(tmp, path)


def _fetch_chunk(tap: TapPlus, last_id: int, range_end: int):
    query = f"""
        SELECT TOP {CHUNK_SIZE} {COLUMNS}
        FROM gaiadr3.gaia_source
        WHERE {WHERE_CLAUSE_QUALITY}
          AND source_id > {last_id}
          AND source_id <= {range_end}
        ORDER BY source_id ASC
    """

    def _run():
        job = tap.launch_job_async(query, output_format="csv", dump_to_file=False)
        return job.get_results()

    return with_retries(_run)


def _worker_download(worker_id: int, range_start: int, range_end: int, print_lock: threading.Lock) -> int:
    """Downloads one disjoint source_id range in its own thread with its own
    TapPlus session, own chunk-file namespace, and own state file -- fully
    independent of every other worker, so workers can't corrupt each
    other's progress and each resumes on its own if interrupted."""
    tap = TapPlus(url=TAP_URL)
    state = _load_state(worker_id, range_start)
    last_id = state["last_id"]
    total = state["total_rows"]
    next_chunk = state["next_chunk"]

    if state.get("done"):
        with print_lock:
            print(f"  [worker {worker_id}] already complete: {total:,} rows")
        return total

    while True:
        table = _fetch_chunk(tap, last_id, range_end)
        n = len(table)
        if n == 0:
            break

        chunk_path = _chunk_path(worker_id, next_chunk)
        tmp_path = chunk_path + ".tmp"
        table.to_pandas().to_parquet(tmp_path, index=False)
        os.replace(tmp_path, chunk_path)

        last_id = int(table["source_id"][-1])
        total += n
        next_chunk += 1
        state = {"last_id": last_id, "total_rows": total, "next_chunk": next_chunk, "done": False}
        _save_state(worker_id, state)

        with print_lock:
            print(f"  [worker {worker_id}] +{n:,} rows (total {total:,}, up to source_id {last_id})")

    state["done"] = True
    _save_state(worker_id, state)
    with print_lock:
        print(f"  [worker {worker_id}] DONE: {total:,} rows across {next_chunk} chunk file(s)")
    return total


def download(num_workers: int) -> None:
    os.makedirs(RAW_DIR, exist_ok=True)
    os.makedirs(STATE_DIR, exist_ok=True)

    span = (ID_SPACE_MAX - ID_SPACE_MIN) // num_workers
    ranges = []
    for i in range(num_workers):
        start = ID_SPACE_MIN + i * span
        end = ID_SPACE_MAX if i == num_workers - 1 else (ID_SPACE_MIN + (i + 1) * span)
        ranges.append((start, end))

    print(f"Starting {num_workers} parallel workers over disjoint source_id ranges...")
    print("(No live COUNT run first -- real sample size was already measured at "
          "19,320,674 rows / ~3.07GB via a one-off TAP COUNT; see module docstring.)")

    print_lock = threading.Lock()
    t0 = time.monotonic()
    grand_total = 0
    with ThreadPoolExecutor(max_workers=num_workers) as pool:
        futures = {
            pool.submit(_worker_download, i, start, end, print_lock): i
            for i, (start, end) in enumerate(ranges)
        }
        for future in as_completed(futures):
            worker_id = futures[future]
            try:
                grand_total += future.result()
            except Exception as e:
                with print_lock:
                    print(f"  [worker {worker_id}] FAILED: {e} -- re-run the script to resume just this worker.")

    elapsed_min = (time.monotonic() - t0) / 60.0
    print(f"\nAll workers finished (or failed) in {elapsed_min:.1f} min. "
          f"Grand total this run: {grand_total:,} rows.")
    print(f"Data directory: {RAW_DIR}")


def main():
    parser = argparse.ArgumentParser(description="Download the Gaia DR3 all-sky RVS sample "
                                                  "(no distance cut) for velocity-space substructure work, "
                                                  "using multiple parallel TAP workers.")
    parser.add_argument("--workers", type=int, default=8,
                         help="Number of concurrent TAP worker threads (default: 8, "
                              "confirmed ~4.5-4.8x speedup over single-threaded).")
    parser.add_argument("--force", action="store_true",
                         help="Wipe all cached data/state and re-download from scratch.")
    args = parser.parse_args()

    if args.force:
        import shutil
        if os.path.exists(RAW_DIR):
            shutil.rmtree(RAW_DIR)
        if os.path.exists(STATE_DIR):
            shutil.rmtree(STATE_DIR)

    download(num_workers=args.workers)


if __name__ == "__main__":
    main()
