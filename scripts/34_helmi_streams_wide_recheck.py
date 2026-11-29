"""
Phase 7 - Helmi streams: proper literature-box re-check at wider volume

29_helmi_sequoia_chemistry_test.py found the Helmi-streams candidate
(30 stars, ad hoc box around vphi -200/-140, vz<-250, all from the
500pc-local sample) UNTESTABLE for chemistry: zero of the 30 had usable
GSP-Spec data. Flagged as "not a null result, just insufficient data" --
an open thread, not a resolved one.

Two things were wrong with that attempt, both fixed here:
  1. The selection box was an ad hoc guess, not the literature's own
     membership criterion.
  2. The search volume (500pc) was far smaller than what the discovery
     paper actually used (5 kpc) -- a tiny fraction of the available
     stars could ever have been found.

This script uses the literature selection directly. Koppelman, Helmi &
Veljanoski 2019 (A&A 625, A5, arXiv:1812.00846) define Helmi-stream
membership via angular momentum: Lz (z-component) and L_perp =
sqrt(Lx^2+Ly^2), in their sign convention (prograde disk = POSITIVE Lz,
the standard Galactic-dynamics convention -- opposite to this project's
vphi convention, where prograde = negative). Their boxes (Sect. 3.2):
  Box A (strict): 1000 < Lz < 1500 AND 1750 < Lperp < 2600  [kpc km/s]
  Box B (broad):   750 < Lz < 1700 AND 1600 < Lperp < 3200  [kpc km/s]
("We focus on ... selection B unless mentioned otherwise.") Applied to
their full extended sample within 5 kpc (no prior kinematic halo cut),
they found 235 (box A) / 523 (box B) members. Their core-sample check
(1 kpc) also reports |Vz| typically 200-290 km/s for confirmed members,
and that Vz<0 members outnumber Vz>0 members roughly 3:2 (26 vs 14 of
40) -- a signature of incomplete phase-mixing used later to date the
merger, not used as a selection criterion here.

Sign conversion used (this project's convention, validated in
24_vphi275_feature.py / 02_transform.py's own x,y,z,vx,vy,vz formulas):
  Lz_ours = R * vphi_ours = x*vy - y*vx           (negative = prograde)
  => Lz_Koppelman = -Lz_ours
  vx = vR*cos(phi) - vphi*sin(phi)
  vy = vR*sin(phi) + vphi*cos(phi)                 (standard cylindrical
                                                     -> Cartesian velocity,
                                                     matches 02_transform.py)
  Lx = y*vz - z*vy ;  Ly = z*vx - x*vz
  Lperp = sqrt(Lx^2 + Ly^2)                         (magnitude -- invariant
                                                     under the x-axis
                                                     orientation difference
                                                     between this project's
                                                     frame and Koppelman's)

Search volume: widened from 500pc to 2 kpc. The all-sky dataset already
contains everything needed (no new query) -- 11.3M stars within 2kpc vs
3.85M within 500pc. 2kpc rather than the paper's full 5kpc as a
compromise: far enough to plausibly recover a usable GSP-Spec-quality
subsample, not so far that the magnitude-limited RVS/GSP-Spec selection
function (already a concern at 500pc, see 16's caveats) becomes the
dominant effect. This is NOT a density/significance test (no background
model, no completeness weighting) -- membership itself rests on the
literature's own orbital-dynamics identification, not on anything
measured here; this script only characterizes the chemistry of the
stars the literature box selects.

Chemistry test: same GSP-Spec join, quality cuts (Recio-Blanco+2023
flags) and alpha-residual-at-fixed-(M/H,logg) method as 24/26/29, plus a
direct comparison to the paper's own reported metallicity range
([Fe/H] -2.3 to -1.0, peak ~-1.5, Fig. 10) -- a literature target this
project did not have to assume, since the discovery paper reports it
directly from independent (APOGEE/RAVE/LAMOST) spectroscopy.

Run:
    python scripts/34_helmi_streams_wide_recheck.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from _common import (LOCAL_VCIRC, OUT_DIR, alpha_residual, boot_mean, load_local_sample,
                     merge_chem, quality_mask)

SEARCH_RADIUS_PC = 2000.0  # widened from the original 500pc, see docstring
DISK_REF_VPHI_TOL = 30.0   # km/s, disk reference |vphi - LOCAL_VCIRC| (same as 35)
DISK_REF_RADIUS_PC = 500.0 # disk reference is the 500pc local cylinder (same as 35)

# Koppelman+2019 boxes, THEIR sign convention (prograde Lz > 0)
BOX_A = dict(lz=(1000.0, 1500.0), lperp=(1750.0, 2600.0))
BOX_B = dict(lz=(750.0, 1700.0), lperp=(1600.0, 3200.0))

RNG = np.random.default_rng(0)

LOG_LINES = []


def log(msg=""):
    print(msg)
    LOG_LINES.append(str(msg))


COLUMNS = ("source_id", "R", "phi", "z", "vR", "vphi", "vz", "r_cyl_sun_pc")


def main():
    log(f"Loading local sample (r_cyl_sun_pc < {SEARCH_RADIUS_PC:.0f}pc)...")
    df = load_local_sample(columns=COLUMNS, radius_pc=SEARCH_RADIUS_PC)
    log(f"N = {len(df):,} stars")

    R = df["R"].to_numpy(); phi = df["phi"].to_numpy(); z = df["z"].to_numpy()
    vR = df["vR"].to_numpy(); vphi = df["vphi"].to_numpy(); vz = df["vz"].to_numpy()
    r_cyl = df["r_cyl_sun_pc"].to_numpy()
    x = R * np.cos(phi); y = R * np.sin(phi)
    vx = vR * np.cos(phi) - vphi * np.sin(phi)
    vy = vR * np.sin(phi) + vphi * np.cos(phi)

    Lz_ours = x * vy - y * vx
    Lx = y * vz - z * vy
    Ly = z * vx - x * vz
    Lperp = np.hypot(Lx, Ly)
    Lz_kop = -Lz_ours   # Koppelman sign convention (prograde disk = +)

    log(f"Sanity check: median Lz_koppelman of the whole sample = {np.median(Lz_kop):.0f} kpc km/s "
        f"(disk circular value at R~8.1kpc, V~230km/s is ~1870 -- should be close, less for a mixed "
        f"local sample with lagging/slower stars included)")

    boxes = {"A (strict)": BOX_A, "B (broad, literature-preferred)": BOX_B}
    members = {}
    for name, box in boxes.items():
        m = ((Lz_kop > box["lz"][0]) & (Lz_kop < box["lz"][1])
             & (Lperp > box["lperp"][0]) & (Lperp < box["lperp"][1]))
        members[name] = m
        log(f"Box {name}: Lz in {box['lz']}, Lperp in {box['lperp']} -> {m.sum():,} candidate members "
            f"(lit. within 5kpc, no halo precut: A=235, B=523)")

    source_id = df["source_id"].to_numpy()

    # ---------------- chemistry join (_common: calibrated values, raw kept as *_raw) ----------------
    log("\nJoining GSP-Spec chemistry...")
    merged = merge_chem(df, calibrated=True)
    ok = merged["_merge"].eq("both").to_numpy()
    log(f"Local sample with ANY GSP-Spec row: {ok.sum():,} ({100*ok.mean():.1f}%)")

    mh = merged["mh_gspspec"].to_numpy(dtype=float)       # DPAC-calibrated
    af = merged["alphafe_gspspec"].to_numpy(dtype=float)  # DPAC-calibrated
    logg = merged["logg_gspspec"].to_numpy(dtype=float)   # DPAC-calibrated
    good = quality_mask(merged, strict=False)
    log(f"Local sample passing full quality cuts: {good.sum():,} ({100*good.sum()/len(df):.2f}%)")

    # disk reference: same definition as 35 (|vphi - LOCAL_VCIRC| < 30 km/s, r_cyl_sun_pc < 500 pc)
    disk_ref = (good & (np.abs(vphi - LOCAL_VCIRC) < DISK_REF_VPHI_TOL)
                & (r_cyl < DISK_REF_RADIUS_PC))
    log(f"Disk reference (|vphi - ({LOCAL_VCIRC:.0f})|<{DISK_REF_VPHI_TOL:.0f}, r_cyl_sun_pc<{DISK_REF_RADIUS_PC:.0f}pc, "
        f"quality-cut, DPAC-calibrated [M/H]): {disk_ref.sum():,} stars, "
        f"median [M/H]={np.nanmedian(mh[disk_ref]):.2f}")

    results = []
    for name, m in members.items():
        n_chem_any = (m & ok).sum()
        n_good = (m & good).sum()
        log(f"\n--- Box {name}: {m.sum():,} candidates, {n_chem_any} with any GSP-Spec row, "
            f"{n_good} passing full quality cuts ---")
        if n_good < 5:
            log("  Too few quality-cut stars for a meaningful chemistry test.")
            results.append(dict(box=name, n=int(m.sum()), n_good=n_good))
            continue
        sel_mh = mh[m & good]
        log(f"  [M/H]: median={np.median(sel_mh):.2f}, 16/84%={np.percentile(sel_mh,16):.2f}/"
            f"{np.percentile(sel_mh,84):.2f}, range=[{sel_mh.min():.2f},{sel_mh.max():.2f}]")
        log(f"  Literature (Koppelman+19, independent spectroscopy): peak ~-1.5, range -2.3 to -1.0")
        frac_in_lit_range = ((sel_mh > -2.3) & (sel_mh < -1.0)).mean()
        log(f"  Fraction of our quality-cut members within the literature's [-2.3,-1.0] range: "
            f"{100*frac_in_lit_range:.0f}%")

        res = alpha_residual(mh, logg, af, disk_ref)
        sel_res = res[m & good]
        mres, eres = boot_mean(sel_res, rng=RNG)
        log(f"  [alpha/Fe] residual vs local-disk reference track at same ([M/H],logg): "
            f"{mres:+.3f} +/- {eres:.3f} dex (accretion debris expected notably LOW, "
            f"e.g. GES was found consistent with ~0 to slightly positive in this same test -- "
            f"see 30_ges_chemistry_calibrated.py; a clearly negative value here would support "
            f"accretion, consistent-with-zero would not distinguish accreted from native)")
        ks = stats.ks_2samp(sel_mh, mh[disk_ref])
        log(f"  KS test vs disk reference [M/H] distribution: D={ks.statistic:.3f}, p={ks.pvalue:.2e}")
        results.append(dict(box=name, n=int(m.sum()), n_good=n_good, median_mh=float(np.median(sel_mh)),
                            alpha_res=mres, alpha_res_err=eres, ks_p=ks.pvalue))

    # ---------------- plot ----------------
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    ax = axes[0]
    for name, m in members.items():
        sel = m & good
        if sel.sum() >= 5:
            ax.hist(mh[sel], bins=np.arange(-2.6, 0.61, 0.1), alpha=0.5, label=f"Box {name} (N={sel.sum()})",
                    density=True)
    ax.hist(mh[disk_ref], bins=np.arange(-2.6, 0.61, 0.1), histtype="step", color="black",
            label=f"local disk ref (N={disk_ref.sum()})", density=True)
    ax.axvspan(-2.3, -1.0, color="gray", alpha=0.15, label="lit. range (Koppelman+19)")
    ax.set_xlabel("[M/H] (dex)"); ax.set_ylabel("density"); ax.legend(fontsize=8)
    ax.set_title("Helmi-streams candidates: [M/H] distribution\n(literature box, wide 2kpc volume)",
                 fontsize=10)

    ax2 = axes[1]
    ax2.scatter(Lz_kop[disk_ref], Lperp[disk_ref], s=1, alpha=0.1, color="gray", label="disk ref")
    for (name, m), color in zip(members.items(), ["crimson", "darkorange"]):
        ax2.scatter(Lz_kop[m & good], Lperp[m & good], s=14, alpha=0.8, color=color,
                    label=f"Box {name}, chem-good (N={(m&good).sum()})")
    for name, box in boxes.items():
        lz0, lz1 = box["lz"]; lp0, lp1 = box["lperp"]
        ax2.plot([lz0, lz1, lz1, lz0, lz0], [lp0, lp0, lp1, lp1, lp0], "k--", lw=0.8)
    ax2.set_xlim(-500, 2500); ax2.set_ylim(0, 4000)
    ax2.set_xlabel(r"$L_z$ (Koppelman convention, prograde>0) [kpc km/s]")
    ax2.set_ylabel(r"$L_\perp$ [kpc km/s]")
    ax2.set_title("Angular-momentum space, literature boxes overlaid", fontsize=10)
    ax2.legend(fontsize=7, loc="upper right")

    fig.suptitle(f"Helmi streams re-check: literature Lz/Lperp boxes, {SEARCH_RADIUS_PC/1000:.0f}kpc "
                 "search volume (was 500pc, ad hoc box)", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out_path = os.path.join(OUT_DIR, "34_helmi_streams_wide_recheck.png")
    fig.savefig(out_path, dpi=150)
    log(f"\nSaved {out_path}")
    plt.close(fig)

    pd.DataFrame(results).to_csv(os.path.join(OUT_DIR, "34_helmi_streams_wide_recheck_table.csv"), index=False)
    with open(os.path.join(OUT_DIR, "34_helmi_streams_wide_recheck_log.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(LOG_LINES) + "\n")
    print(f"Saved {os.path.join(OUT_DIR, '34_helmi_streams_wide_recheck_log.txt')}")


if __name__ == "__main__":
    main()
