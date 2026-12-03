"""Step 1 of the pre-registered phase-spiral pipeline (docs/dr4_preregistration.md, section 2):
build the registered volume from the local release table, assign the hash halves A/B, and count
stars per L_z ring (F1) and in the F2 window.

Volume: r_cyl_sun <= 1000 pc, |z| <= 1500 pc (galactocentric z = height above the midplane),
parallax_over_error >= 10, ruwe < 1.4, radial_velocity_error <= 5 km/s. The J_z cut follows after
the actions (script 46).
L_z is stored POSITIVE for prograde orbits (project frame has vphi < 0 prograde): Lz = -R * vphi.

Column new_star: confirmation set = neither in_dr3_rv nor xm_in_dr3_rv (columns of 52); False for DR3.

Output: data/spiral/<release>_sample.parquet (float32), outputs/45_spiral_sample_counts[_<release>].csv
        (DR3 without suffix; rows per half A/B and, if present, the new stars)
Run:    py scripts/45_spiral_sample.py
"""
import glob
import os

import numpy as np
import pandas as pd
import pyarrow.dataset as pads

from _common import ROOT, release_config, release_suffix, OUT_DIR

CFG = release_config()
REL = CFG["release"]
SRC = CFG["sources"][REL]
COL = SRC["columns"]
CUT = CFG["cuts"]
OUT_DATA = os.path.join(ROOT, "data", "spiral")
os.makedirs(OUT_DATA, exist_ok=True)


def splitmix64(x):
    """Deterministic 64-bit hash (vectorised, uint64 wrap-around)."""
    x = (x + np.uint64(0x9E3779B97F4A7C15))
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


def half_of(source_id, seed):
    with np.errstate(over="ignore"):
        return (splitmix64(source_id.astype(np.uint64) ^ np.uint64(seed)) & np.uint64(1)).astype(np.int8)


def ring_counts(out):
    """Stars per F1 ring and in the F2 window, per half A/B (and new stars), before the J_z cut.
    Counted from the STORED float32 Lz with half-open intervals [lo, hi), exactly as 46-55 select them
    (np.histogram closes the last bin, and float64 Lz moves stars that sit on an edge)."""
    edges_Lz = np.array(CFG["rings_F1"]["Rg_edges_kpc"]) * CFG["rings_F1"]["Rg_ref_vc_kms"]
    lo, hi = CFG["window_F2_Lz_kpc_kms"]
    rows = []
    sets = [("A", out.half == 0), ("B", out.half == 1)] + ([("new", out.new_star)] if out.new_star.any() else [])
    for name, sel in sets:
        lz = out.loc[sel, "Lz"].to_numpy()
        for i in range(len(edges_Lz) - 1):
            n = int(((lz >= edges_Lz[i]) & (lz < edges_Lz[i + 1])).sum())
            rows.append({"half": name, "set": f"F1 ring {i + 1}", "Lz_lo": edges_Lz[i], "Lz_hi": edges_Lz[i + 1], "N": n})
        rows.append({"half": name, "set": "F2 window", "Lz_lo": lo, "Lz_hi": hi, "N": int(((lz >= lo) & (lz < hi)).sum())})
    return pd.DataFrame(rows), sets[-1][0]


def main():
    want = ["source_id", "parallax", "parallax_error", "rv_error", "ruwe", "G", "l", "b",
            "R", "phi", "z", "vR", "vphi", "vz", "r_cyl"]
    # only the chunk files: 52 also writes config.stamp and dr3_rv_list.stamp into the DR4 folder, which pyarrow
    # would try to open as parquet (fixed 3.12.2026 before any statistic was computed; same rows)
    files = sorted(glob.glob(os.path.join(ROOT, SRC["local_table"], "chunk_*.parquet")))
    if not files:
        raise SystemExit(f"no chunk_*.parquet in {SRC['local_table']}")
    ds = pads.dataset(files, format="parquet")
    flt = (pads.field(COL["r_cyl"]) <= CUT["r_cyl_max_pc"]) & (pads.field(COL["ruwe"]) < CUT["ruwe_max"])
    flags = [c for c in ("in_dr3_rv", "xm_in_dr3_rv") if c in ds.schema.names]   # written by 52; absent in DR3
    extra = flags + (["n_xm"] if flags and "n_xm" in ds.schema.names else [])
    tb = ds.to_table(columns=[COL[k] for k in want] + extra, filter=flt).to_pandas()
    tb.columns = want + extra
    n0 = len(tb)
    keep = ((tb["parallax"] / tb["parallax_error"] >= CUT["parallax_over_error_min"])
            & (tb["rv_error"] <= CUT["rv_error_max_kms"])
            & (np.abs(tb["z"] * 1000.0) <= CUT["abs_z_max_pc"])
            & np.isfinite(tb[["R", "z", "vR", "vphi", "vz"]]).all(axis=1))
    df = tb.loc[keep].reset_index(drop=True)
    if df["source_id"].duplicated().any():     # halves, new-star counts and the 46 join assume one row per star
        raise SystemExit(f"{REL}: {int(df['source_id'].duplicated().sum()):,} duplicate source_id in the sample")
    df["Lz"] = -df["R"] * df["vphi"]                    # kpc km/s, positive = prograde
    df["half"] = half_of(df["source_id"].to_numpy(), CFG["halves"]["seed"])
    # Confirmation set (section 2): no DR3 RV for the own source_id nor for any DR3 counterpart (crossmatch).
    if flags:
        if flags != ["in_dr3_rv", "xm_in_dr3_rv"]:
            raise SystemExit(f"{REL}: only {flags} present; the registered new-star definition needs both (52)")
        if df[["in_dr3_rv", "xm_in_dr3_rv"]].isna().any().any():
            raise SystemExit(f"{REL}: null in_dr3_rv/xm_in_dr3_rv (astype(bool) would turn them into 'old' or 'new')")
        own, xm = df.pop("in_dr3_rv").astype(bool), df.pop("xm_in_dr3_rv").astype(bool)
        # every sample star without its own DR3 id must have had its crossmatch queried (52: n_xm = -1 = not queried);
        # otherwise xm = False would count it as new without checking (e.g. 52's candidate cut drifting from 45's)
        if "n_xm" not in df or ((n_xm := df.pop("n_xm")[~own]) < 0).any() or n_xm.isna().any():   # isna: 29.11.
            raise SystemExit(f"{REL}: n_xm missing, or sample stars without own DR3 id were never crossmatched (52)")
        df["new_star"] = ~own & ~xm
        print(f"new stars: {int(df.new_star.sum()):,} of {len(df):,} (own id in DR3 RV list {int(own.sum()):,}; "
              f"excluded only via a crossmatch counterpart {int((~own & xm).sum()):,})")
    else:
        df["new_star"] = False
    print(f"{REL}: {n0:,} stars with r_cyl <= {CUT['r_cyl_max_pc']:.0f} pc and ruwe cut; "
          f"{len(df):,} after all registered cuts (before J_z); half A {int((df.half == 0).sum()):,}, "
          f"half B {int((df.half == 1).sum()):,}")

    out = df.drop(columns=["rv_error", "ruwe", "r_cyl"])
    for c in out.columns:
        if out[c].dtype == np.float64:
            out[c] = out[c].astype(np.float32)
    path = os.path.join(OUT_DATA, f"{REL.lower()}_sample.parquet")
    out.to_parquet(path, index=False)
    print(f"wrote {path} ({os.path.getsize(path) / 1e6:.0f} MB)")

    cnt_df, last = ring_counts(out)
    suffix = release_suffix(REL)                              # a DR4 run must not overwrite the DR3 counts
    cnt_df.to_csv(os.path.join(OUT_DIR, f"45_spiral_sample_counts{suffix}.csv"), index=False)
    print(cnt_df[cnt_df.half == last].to_string(index=False))


if __name__ == "__main__":
    main()
