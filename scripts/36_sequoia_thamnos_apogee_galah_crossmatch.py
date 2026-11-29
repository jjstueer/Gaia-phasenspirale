"""
Phase 9 - Sequoia / Thamnos alpha/Fe: independent APOGEE + GALAH cross-match

35_sequoia_thamnos_energy_selection.py found Sequoia and Thamnos 2 both
alpha-POOR relative to the local disk in this project's GSP-Spec data
(raw AND officially DPAC-calibrated), which directly contradicts recent
high-resolution literature describing Thamnos as alpha-ENHANCED
(Koppelman et al. 2019's own tentative APOGEE/LAMOST hint, confirmed by
a 2025 high-resolution follow-up). GSP-Spec (Gaia RVS, R~11,500) is
known to be far less reliable for fine alpha/Fe distinctions than
APOGEE (R~22,500) or GALAH (R~28,000) -- this script checks whether an
independent, higher-resolution measurement agrees with GSP-Spec or with
the literature, for the SAME stars identified in 35 (same source_ids).

Data sources (both queried live, by Gaia source_id, no bulk download
needed since our candidate list is only ~300 stars):
  - APOGEE DR17 (SDSS): SDSS SkyServer SQL search REST API
    (skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch), joining
    aspcapStar (ASPCAP abundances: fe_h, alpha_m, mg_fe, aspcapflag) to
    apogeeStar (gaiaedr3_source_id) on apstar_id. Gaia EDR3 and DR3
    source_ids are the same astrometric solution/numbering, so this
    joins directly against our DR3 source_id list.
  - GALAH DR4: AAO Data Central TAP service
    (datacentral.org.au/vo/tap/sync), table galah_dr4.mainstartable,
    which carries gaiadr3_source_id directly (no EDR3/DR3 ambiguity).

Both surveys report [Mg/Fe] directly (the specific element the cited
2025 follow-up study used to claim Thamnos is alpha-enhanced), so this
is the natural quantity to compare, not a generic "alpha_m" blend.

Run:
    python scripts/36_sequoia_thamnos_apogee_galah_crossmatch.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(HERE, "..", "outputs")
CAND_PATH = os.path.join(OUT_DIR, "35_sequoia_thamnos_candidates_for_crossmatch.csv")

SDSS_URL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
GALAH_URL = "https://datacentral.org.au/vo/tap/sync"

LOG_LINES = []


def log(msg=""):
    print(msg)
    LOG_LINES.append(str(msg))


def query_apogee(source_ids):
    ids_str = ",".join(str(int(s)) for s in source_ids)
    sql = (
        "SELECT s.gaiaedr3_source_id AS source_id, a.fe_h, a.alpha_m, a.mg_fe, a.mg_fe_err, "
        "a.logg, a.teff, a.aspcapflag, s.snr "
        "FROM aspcapStar a JOIN apogeeStar s ON a.apstar_id = s.apstar_id "
        f"WHERE s.gaiaedr3_source_id IN ({ids_str})"
    )
    r = requests.get(SDSS_URL, params={"cmd": sql, "format": "json"}, timeout=60)
    r.raise_for_status()
    data = r.json()
    rows = data[0].get("Rows", [])
    if not rows or "error_message" in rows[0]:
        return pd.DataFrame()
    return pd.DataFrame(rows)


def query_galah(source_ids):
    ids_str = ",".join(str(int(s)) for s in source_ids)
    adql = (
        "SELECT gaiadr3_source_id AS source_id, fe_h, e_fe_h, flag_fe_h, mg_fe, e_mg_fe, flag_mg_fe, "
        "logg, teff FROM galah_dr4.mainstartable "
        f"WHERE gaiadr3_source_id IN ({ids_str})"
    )
    r = requests.get(GALAH_URL, params={"request": "doQuery", "lang": "ADQL", "format": "json",
                                        "query": adql}, timeout=60)
    r.raise_for_status()
    data = r.json()
    cols = [m["name"] for m in data["metadata"]]
    return pd.DataFrame(data["data"], columns=cols)


APOGEE_CACHE = os.path.join(OUT_DIR, "36_apogee_matches.csv")
GALAH_CACHE = os.path.join(OUT_DIR, "36_galah_matches.csv")


def dedup_by_source(df, label, snr_col, fallback_col):
    """One row per source_id: the highest-SNR row. The GALAH cache has no SNR column,
    so there the row with the smallest [Mg/Fe] error is kept instead (logged)."""
    n_before = len(df)
    if snr_col in df.columns:
        sort_col, asc, rule = snr_col, False, f"highest {snr_col}"
    else:
        sort_col, asc, rule = fallback_col, True, f"smallest {fallback_col} (no SNR column in this table)"
    out = (df.sort_values(sort_col, ascending=asc, na_position="last", kind="stable")
             .drop_duplicates("source_id", keep="first").reset_index(drop=True))
    log(f"  {label} dedup per source_id, keeping {rule}: {n_before} -> {len(out)} rows")
    return out


def main():
    if not os.path.exists(CAND_PATH):
        raise SystemExit(f"Missing {CAND_PATH} - run 35_sequoia_thamnos_energy_selection.py first.")
    cand = pd.read_csv(CAND_PATH)
    log(f"Loaded {len(cand)} candidate stars from 35's chemistry-quality-cut sample "
        f"({cand['structure'].value_counts().to_dict()})")

    source_ids = cand["source_id"].unique().tolist()

    if os.path.exists(APOGEE_CACHE) and os.path.exists(GALAH_CACHE):
        # cached downloads: no network access
        log("\nUsing cached survey matches (no network queries):")
        apogee = pd.read_csv(APOGEE_CACHE)
        galah = pd.read_csv(GALAH_CACHE)
        log(f"  APOGEE cached matches: {len(apogee)}; GALAH cached matches: {len(galah)}")
    else:
        log("\nQuerying APOGEE DR17 (SDSS SkyServer, aspcapStar join apogeeStar)...")
        apogee = query_apogee(source_ids)
        log(f"  APOGEE matches: {len(apogee)}")

        log("Querying GALAH DR4 (AAO Data Central TAP, mainstartable)...")
        galah = query_galah(source_ids)
        log(f"  GALAH matches: {len(galah)}")

        apogee.to_csv(APOGEE_CACHE, index=False)
        galah.to_csv(GALAH_CACHE, index=False)

    if len(apogee) == 0 and len(galah) == 0:
        log("\nNo matches in either survey -- our candidates are evidently too faint/not in either "
            "survey's footprint. Cannot cross-check alpha/Fe independently with these two surveys.")
        with open(os.path.join(OUT_DIR, "36_sequoia_thamnos_apogee_galah_crossmatch_log.txt"),
                 "w", encoding="utf-8") as f:
            f.write("\n".join(LOG_LINES) + "\n")
        return

    merged = cand.copy()
    if len(apogee):
        apogee_good = apogee[(apogee["mg_fe"] > -9) & (apogee["mg_fe"] < 9) & (apogee["aspcapflag"] == 0)]
        log(f"  APOGEE, aspcapflag==0 and finite mg_fe: {len(apogee_good)}")
        apogee_good = dedup_by_source(apogee_good, "APOGEE", "snr", "mg_fe_err")
        merged = merged.merge(apogee_good[["source_id", "fe_h", "mg_fe", "mg_fe_err", "logg", "teff"]]
                              .rename(columns={"fe_h": "apogee_fe_h", "mg_fe": "apogee_mg_fe",
                                               "mg_fe_err": "apogee_mg_fe_err", "logg": "apogee_logg",
                                               "teff": "apogee_teff"}),
                              on="source_id", how="left")
    if len(galah):
        galah_good = galah[(galah["flag_fe_h"] == 0) & (galah["flag_mg_fe"] == 0)]
        log(f"  GALAH, flag_fe_h==0 and flag_mg_fe==0: {len(galah_good)}")
        galah_good = dedup_by_source(galah_good, "GALAH", "snr_px_ccd3", "e_mg_fe")
        merged = merged.merge(galah_good[["source_id", "fe_h", "mg_fe", "e_mg_fe", "logg", "teff"]]
                              .rename(columns={"fe_h": "galah_fe_h", "mg_fe": "galah_mg_fe",
                                               "e_mg_fe": "galah_mg_fe_err", "logg": "galah_logg",
                                               "teff": "galah_teff"}),
                              on="source_id", how="left")

    merged.to_csv(os.path.join(OUT_DIR, "36_merged_crossmatch.csv"), index=False)

    log("\nPer-structure comparison (GSP-Spec vs APOGEE vs GALAH [Mg/Fe]):")
    for name, g in merged.groupby("structure"):
        n_apogee = g["apogee_mg_fe"].notna().sum() if "apogee_mg_fe" in g else 0
        n_galah = g["galah_mg_fe"].notna().sum() if "galah_mg_fe" in g else 0
        log(f"\n  {name} (N={len(g)} candidates):")
        log(f"    GSP-Spec [alpha/Fe]: median={g['alphafe_gspspec'].median():+.3f} (N={g['alphafe_gspspec'].notna().sum()})")
        if n_apogee:
            log(f"    APOGEE [Mg/Fe]:      median={g['apogee_mg_fe'].median():+.3f} (N={n_apogee})")
        else:
            log("    APOGEE: no quality-cut matches")
        if n_galah:
            log(f"    GALAH [Mg/Fe]:       median={g['galah_mg_fe'].median():+.3f} (N={n_galah})")
        else:
            log("    GALAH: no quality-cut matches")

    # ---------------- plot ----------------
    structures = merged["structure"].unique()
    colors = {"Gaia-Enceladus (cross-check)": "gray", "Sequoia": "crimson",
              "Thamnos 1": "darkorange", "Thamnos 2": "gold"}
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    for ax, col, title in [(axes[0], "apogee_mg_fe", "APOGEE DR17 [Mg/Fe]"),
                           (axes[1], "galah_mg_fe", "GALAH DR4 [Mg/Fe]")]:
        if col not in merged.columns or merged[col].notna().sum() == 0:
            ax.text(0.5, 0.5, "no quality-cut matches", ha="center", va="center", transform=ax.transAxes)
            ax.set_title(title, fontsize=10)
            continue
        for name in structures:
            g = merged[merged["structure"] == name]
            vals = g[col].dropna()
            if len(vals):
                ax.scatter(g.loc[vals.index, "alphafe_gspspec"], vals, label=f"{name} (N={len(vals)})",
                          color=colors.get(name, "black"), alpha=0.8)
        lims = [-0.3, 0.6]
        ax.plot(lims, lims, "k--", lw=0.8, label="1:1")
        ax.axhline(0, color="gray", lw=0.5); ax.axvline(0, color="gray", lw=0.5)
        ax.set_xlabel("GSP-Spec [alpha/Fe] (this project)")
        ax.set_ylabel(title)
        ax.set_title(f"{title} vs GSP-Spec", fontsize=10)
        ax.legend(fontsize=7)
    fig.suptitle("Sequoia/Thamnos: independent APOGEE/GALAH [Mg/Fe] vs this project's GSP-Spec [alpha/Fe]\n"
                "(same stars as 35_sequoia_thamnos_energy_selection.py)", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    out_path = os.path.join(OUT_DIR, "36_sequoia_thamnos_apogee_galah_crossmatch.png")
    fig.savefig(out_path, dpi=150)
    log(f"\nSaved {out_path}")
    plt.close(fig)

    with open(os.path.join(OUT_DIR, "36_sequoia_thamnos_apogee_galah_crossmatch_log.txt"),
             "w", encoding="utf-8") as f:
        f.write("\n".join(LOG_LINES) + "\n")
    print(f"Saved {os.path.join(OUT_DIR, '36_sequoia_thamnos_apogee_galah_crossmatch_log.txt')}")


if __name__ == "__main__":
    main()
