"""
Phase 5a - GSP-Spec metallicity / alpha-abundance download

Downloads the Gaia DR3 GSP-Spec chemistry (gaiadr3.astrophysical_parameters)
for EVERY star in the catalog that has a GSP-Spec [M/H] (mh_gspspec IS NOT
NULL, ~5.6M rows catalog-wide), so it can be joined locally (pandas, on
source_id) against our existing r_cyl_sun_pc<500pc kinematic sample in
data/gaia_dr3_galactocentric_allsky/.

Why download the whole GSP-Spec subset instead of only our ~3.85M ids:
  - A server-side join needs our 3.85M source_ids uploaded as a TAP user
    table (or millions of IN-list literals) -- slow, fragile, and the
    upload size limits on public mirrors are far below that.
  - The full GSP-Spec subset is only ~5.6M rows x 10 narrow columns
    (~0.5GB as CSV, far less as parquet), i.e. comparable in size to our
    own sample, and keyset-paginates cleanly on source_id exactly like
    10_query_gaia_allsky.py. The local join then costs seconds.
  - It also leaves the chemistry available for any other kinematic
    selection later (e.g. the >500pc stars, Hercules), not just this one.

No quality cut is applied server-side: flags_gspspec is downloaded as-is
and the cut is made (and documented) in the analysis script, so it can be
changed without re-downloading. teff_gspspec / logg_gspspec are fetched in
addition to the requested columns because GSP-Spec [M/H] and [alpha/Fe]
have known logg-dependent systematics (Recio-Blanco et al. 2023), so any
comparison between kinematic groups should be checked at fixed logg.

Pattern copied from 10_query_gaia_allsky.py: Heidelberg ARI mirror (the
ESA archive was unreliable), certifi SSL bundle, CSV output (works around
the Windows 32-bit `long` BIGINT bug in astropy's VOTable parser), keyset
pagination on source_id, NUM_WORKERS threads over disjoint source_id
ranges, one append-only parquet file per chunk (chunk_w{w}_{i:06d}.parquet),
and a per-worker JSON state sidecar so the download resumes after a crash.

Run:
    python scripts/22_query_gspspec_metallicity.py              # resume / start, 8 workers
    python scripts/22_query_gspspec_metallicity.py --workers 12
    python scripts/22_query_gspspec_metallicity.py --force      # wipe cache, start over
"""
import argparse
import json
import os
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import certifi
os.environ.setdefault("SSL_CERT_FILE", certifi.where())

from astroquery.utils.tap.core import TapPlus

TAP_URL = "https://gaia.ari.uni-heidelberg.de/tap"

MAX_RETRIES = 6
RETRY_DELAY_S = 10

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
os.makedirs(DATA_DIR, exist_ok=True)
RAW_DIR = os.path.join(DATA_DIR, "gaia_dr3_gspspec_metallicity")
STATE_DIR = os.path.join(DATA_DIR, "gaia_dr3_gspspec_metallicity_state")

WHERE_CLAUSE = "mh_gspspec IS NOT NULL"

COLUMNS = """
    source_id,
    mh_gspspec, mh_gspspec_lower, mh_gspspec_upper,
    alphafe_gspspec, alphafe_gspspec_lower, alphafe_gspspec_upper,
    teff_gspspec, logg_gspspec,
    flags_gspspec
"""

CHUNK_SIZE = 50_000
ID_SPACE_MIN = 0
ID_SPACE_MAX = 7_000_000_000_000_000_000


def with_retries(fn, *args, **kwargs):
    last_err = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            return fn(*args, **kwargs)
        except Exception as e:  # noqa: BLE001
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
    path = _state_path(worker_id)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(state, f)
    os.replace(tmp, path)


def _fetch_chunk(tap: TapPlus, last_id: int, range_end: int):
    query = f"""
        SELECT TOP {CHUNK_SIZE} {COLUMNS}
        FROM gaiadr3.astrophysical_parameters
        WHERE {WHERE_CLAUSE}
          AND source_id > {last_id}
          AND source_id <= {range_end}
        ORDER BY source_id ASC
    """

    def _run():
        job = tap.launch_job_async(query, output_format="csv", dump_to_file=False)
        return job.get_results()

    return with_retries(_run)


def _worker_download(worker_id: int, range_start: int, range_end: int, print_lock: threading.Lock) -> int:
    tap = TapPlus(url=TAP_URL)
    state = _load_state(worker_id, range_start)
    last_id = state["last_id"]
    total = state["total_rows"]
    next_chunk = state["next_chunk"]

    if state.get("done"):
        with print_lock:
            print(f"  [worker {worker_id}] already complete: {total:,} rows", flush=True)
        return total

    while True:
        table = _fetch_chunk(tap, last_id, range_end)
        n = len(table)
        if n == 0:
            break

        df = table.to_pandas()
        # flags_gspspec is a fixed-width 41-char digit string; keep it as str so
        # leading zeros are preserved (CSV parsing could otherwise make it numeric).
        df["flags_gspspec"] = df["flags_gspspec"].astype(str)
        chunk_path = _chunk_path(worker_id, next_chunk)
        tmp_path = chunk_path + ".tmp"
        df.to_parquet(tmp_path, index=False)
        os.replace(tmp_path, chunk_path)

        last_id = int(table["source_id"][-1])
        total += n
        next_chunk += 1
        state = {"last_id": last_id, "total_rows": total, "next_chunk": next_chunk, "done": False}
        _save_state(worker_id, state)

        with print_lock:
            print(f"  [worker {worker_id}] +{n:,} rows (total {total:,}, up to source_id {last_id})", flush=True)

        # Stop only on an empty page (n == 0). A short page does NOT end the range.

    state["done"] = True
    _save_state(worker_id, state)
    with print_lock:
        print(f"  [worker {worker_id}] DONE: {total:,} rows across {next_chunk} chunk file(s)", flush=True)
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

    print(f"Starting {num_workers} parallel workers over disjoint source_id ranges...", flush=True)
    print_lock = threading.Lock()
    t0 = time.monotonic()
    grand_total = 0
    with ThreadPoolExecutor(max_workers=num_workers) as pool:
        futures = {pool.submit(_worker_download, i, s, e, print_lock): i for i, (s, e) in enumerate(ranges)}
        for future in as_completed(futures):
            worker_id = futures[future]
            try:
                grand_total += future.result()
            except Exception as e:
                with print_lock:
                    print(f"  [worker {worker_id}] FAILED: {e} -- re-run the script to resume just this worker.",
                          flush=True)

    elapsed_min = (time.monotonic() - t0) / 60.0
    print(f"\nAll workers finished (or failed) in {elapsed_min:.1f} min. "
          f"Grand total (incl. resumed): {grand_total:,} rows.", flush=True)
    print(f"Data directory: {RAW_DIR}", flush=True)


def main():
    parser = argparse.ArgumentParser(description="Download Gaia DR3 GSP-Spec [M/H], [alpha/Fe] "
                                                  "for all stars with mh_gspspec, via parallel TAP workers.")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    if args.force:
        import shutil
        for d in (RAW_DIR, STATE_DIR):
            if os.path.exists(d):
                shutil.rmtree(d)

    download(num_workers=args.workers)


if __name__ == "__main__":
    main()
