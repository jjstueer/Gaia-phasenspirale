"""
Phase 8 - Sequoia / Thamnos 1&2, properly re-selected via orbital energy

FINDINGS_LOG.md's Sequoia/Thamnos thread has always rested on a crude
kinematic proxy (a single "vphi > +100" cut from 25_ges_wide_velocity_space.py),
not the literature's actual selection criterion, and the resulting
17-star chemistry sample (29_helmi_sequoia_chemistry_test.py) was too
small to separate Sequoia from Thamnos at all. The literature defines
these structures in orbital-ENERGY space, which this project has never
computed (everything so far used only (vphi, vR, vz) -- no potential
model).

Literature source: Koppelman, Rybizki, Natarajan, Starkenburg & Helmi
(2019), "Multiple retrograde substructures in the Galactic halo: a
shattered view of Galactic history" (A&A 631, L9, arXiv:1909.08924).
They use the McMillan (2017) Galactic potential (R0=8.21kpc,
V0=233.1km/s -- matches galpy's `McMillan17` preset exactly, used here)
to compute total orbital energy En and circularity circ = Lz/|Lz_circ(En)|
(Lz_circ(En) = the angular momentum of a circular orbit with the same
energy), then define (their Fig. 2, their sign convention: prograde
disk = POSITIVE Lz, same as Koppelman+2019's Helmi-streams paper already
used in 34_helmi_streams_wide_recheck.py):
  Gaia-Enceladus: -1.5 < En/1e5 < -1.1 (km^2/s^2)  AND |circ| < 0.2
  Sequoia:        -1.35 < En/1e5 < -1.0            AND -0.65 < circ < -0.4
  Thamnos 1 (vphi~-200 in THEIR convention, i.e. strongly retrograde):
                  circ < -0.75                      AND -1.65 < En/1e5 < -1.45
  Thamnos 2 (vphi~-150 in THEIR convention, more mildly retrograde):
                  -0.75 < circ < -0.4                AND -1.8 < En/1e5 < -1.6
(Gaia-Enceladus is included only as a cross-check against this project's
already-independently-confirmed GES result from 25/26/30 -- not a new
claim.)

Sign conversion (same as 34, consistent within this Koppelman-group
literature): Lz_koppelman = -Lz_ours = -(R*vphi_ours).

Energy computation: En = Phi_McMillan17(R,z) + 0.5*(vR^2 + vphi_ours^2 + vz^2)
(kinetic energy term is sign-convention-independent -- squaring removes
the vphi sign flip). circ computed via a precomputed circular-orbit
energy/angular-momentum curve (vcirc(R) over a dense R grid, interpolated
in energy) -- standard technique, no orbit integration needed.

Frame note: McMillan17 is defined with R0 = 8.21 kpc, while our
Galactocentric coordinates (_common.R0_KPC) use 8.122 kpc. The resulting
potential shift is ~0.006e5 km^2/s^2 in En (estimate), far below the box
widths (>= 0.2e5 km^2/s^2), so it does not move any box edge materially.

Practical note: galpy's C extension failed to load in this environment
(falls back to pure Python), which is far too slow to evaluate the
potential for the full multi-million-star local sample directly. Fix:
apply a cheap pre-cut first: vphi_ours > -60 km/s (PRECUT_VPHI). Every
Sequoia / Thamnos box requires circ < 0, i.e. vphi_ours > 0, so the cut
discards nothing they could select. The Gaia-Enceladus cross-check box
(|circ| < 0.2) has circ > 0 for vphi < 0 and needs vphi > ~-0.2*vc(R)*Rc/R
(about -46 km/s for R ~ Rc); -60 km/s covers that approximately (stars far
from their guiding radius are not rigorously covered). The earlier
vphi > 0 cut dropped half of the GES box.

Search volume: 3kpc (matches the paper's own HDBSCAN/box-selection
volume exactly, Sect. 2).

Run:
    python scripts/35_sequoia_thamnos_energy_selection.py
"""
import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.dataset as pads
from scipy import stats

from _common import OUT_DIR, alpha_residual, boot_mean, load_processed, merge_chem, quality_mask

MC17_RO = 8.21   # kpc -- McMillan17's own ro, must be passed explicitly: bare floats to
MC17_VO = 233.1  # km/s   evaluatePotentials/vcirc are read as NATURAL units (R/ro), not kpc,
                 # even though McMillan17 has roSet=voSet=True -- verified by hand (passing
                 # R=8.21 as a bare float evaluates the potential at 8.21*8.21=67.4kpc, not
                 # at the Sun). Using explicit astropy Quantities avoids this trap.

SEARCH_RADIUS_PC = 3000.0
PRECUT_VPHI = -60.0          # km/s, our sign convention (prograde disk ~ -230)
DISK_VPHI_RANGE = (-260.0, -200.0)   # disk reference: |vphi + 230| < 30
DISK_RADIUS_PC = 500.0

BOXES = {
    "Gaia-Enceladus (cross-check)": dict(en=(-1.5, -1.1), circ=None, circ_abs=0.2),
    "Sequoia": dict(en=(-1.35, -1.0), circ=(-0.65, -0.4)),
    "Thamnos 1": dict(en=(-1.65, -1.45), circ=(-1.0, -0.75)),
    "Thamnos 2": dict(en=(-1.8, -1.6), circ=(-0.75, -0.4)),
}

RNG = np.random.default_rng(0)
LOG_LINES = []


def log(msg=""):
    print(msg)
    LOG_LINES.append(str(msg))


def load_precut_sample() -> pd.DataFrame:
    f = pads.field
    flt = (f("r_cyl_sun_pc") < SEARCH_RADIUS_PC) & (f("vphi") > PRECUT_VPHI)
    return load_processed(["source_id", "R", "phi", "z", "vR", "vphi", "vz", "r_cyl_sun_pc"], filter=flt)


def load_disk_reference() -> pd.DataFrame:
    f = pads.field
    flt = ((f("r_cyl_sun_pc") < DISK_RADIUS_PC) & (f("vphi") < DISK_VPHI_RANGE[1])
           & (f("vphi") > DISK_VPHI_RANGE[0]))
    return load_processed(["source_id", "r_cyl_sun_pc", "vphi"], filter=flt)


def main():
    log(f"Loading pre-cut local sample (r_cyl_sun_pc < {SEARCH_RADIUS_PC:.0f}pc, "
        f"vphi_ours > {PRECUT_VPHI:.0f} km/s)...")
    df = load_precut_sample()
    log(f"N = {len(df):,} stars (free pre-cut, see docstring)")

    from galpy.potential.mwpotentials import McMillan17
    from galpy.potential import evaluatePotentials, vcirc

    R = df["R"].to_numpy(); phi = df["phi"].to_numpy(); z = df["z"].to_numpy()
    vR = df["vR"].to_numpy(); vphi = df["vphi"].to_numpy(); vz = df["vz"].to_numpy()

    log("Evaluating McMillan17 potential (galpy) for each star...")
    Phi = evaluatePotentials(McMillan17, R * u.kpc, np.abs(z) * u.kpc, ro=MC17_RO, vo=MC17_VO)
    Phi = np.asarray(Phi, dtype=float)
    En = (Phi + 0.5 * (vR ** 2 + vphi ** 2 + vz ** 2)) / 1.0e5  # units of 1e5 km^2/s^2
    Lz_ours = R * vphi
    Lz_kop = -Lz_ours

    log("Building circular-orbit energy/angular-momentum curve for circularity...")
    Rc_grid = np.concatenate([np.geomspace(0.05, 5, 400), np.linspace(5, 150, 400)[1:]])
    vc_grid = vcirc(McMillan17, Rc_grid * u.kpc, ro=MC17_RO, vo=MC17_VO)
    vc_grid = np.asarray(vc_grid, dtype=float)
    Phic_grid = evaluatePotentials(McMillan17, Rc_grid * u.kpc, np.zeros_like(Rc_grid) * u.kpc,
                                   ro=MC17_RO, vo=MC17_VO)
    Phic_grid = np.asarray(Phic_grid, dtype=float)
    Ec_grid = (Phic_grid + 0.5 * vc_grid ** 2) / 1.0e5
    Lzc_grid = Rc_grid * vc_grid  # always positive (prograde circular orbit), Koppelman sign convention
    order = np.argsort(Ec_grid)
    Ec_sorted, Lzc_sorted = Ec_grid[order], Lzc_grid[order]
    log(f"  circular-orbit energy range covered: [{Ec_sorted.min():.2f}, {Ec_sorted.max():.2f}] (1e5 km^2/s^2)")

    Lz_circ_at_En = np.interp(En, Ec_sorted, Lzc_sorted)
    circ = Lz_kop / np.abs(Lz_circ_at_En)

    out_of_grid = (En < Ec_sorted.min()) | (En > Ec_sorted.max())
    log(f"  stars with En outside the circular-orbit grid range (circ unreliable, excluded below): "
        f"{out_of_grid.sum():,} / {len(df):,}")

    log(f"\nEn range of sample: [{np.nanmin(En):.2f}, {np.nanmax(En):.2f}] (1e5 km^2/s^2); "
        f"circ range: [{np.nanmin(circ[~out_of_grid]):.2f}, {np.nanmax(circ[~out_of_grid]):.2f}]")

    members = {}
    for name, box in BOXES.items():
        m = (En > box["en"][0]) & (En < box["en"][1]) & (~out_of_grid)
        if box.get("circ_abs") is not None:
            m &= np.abs(circ) < box["circ_abs"]
        else:
            m &= (circ > box["circ"][0]) & (circ < box["circ"][1])
        members[name] = m
        log(f"{name}: En in {box['en']}, circ {'abs<'+str(box['circ_abs']) if box.get('circ_abs') else box['circ']}"
            f" -> {m.sum():,} candidates")

    source_id = df["source_id"].to_numpy()

    # ---------------- chemistry join (_common.merge_chem: calibrated columns, raw kept as *_raw) ----
    log("\nJoining GSP-Spec chemistry...")
    cand = merge_chem(df, calibrated=True)
    ok = cand["_merge"].eq("both").to_numpy()
    good = quality_mask(cand, strict=False)
    log(f"Pre-cut sample with ANY GSP-Spec row: {ok.sum():,} ({100*ok.mean():.1f}%)")
    log(f"Pre-cut sample passing full quality cuts: {good.sum():,}")

    # raw values: [M/H] statistics, KS test and the RAW alpha residual; calibrated: the CAL residual
    mh = cand["mh_gspspec_raw"].to_numpy(dtype=float)
    af = cand["alphafe_gspspec_raw"].to_numpy(dtype=float)
    logg = cand["logg_gspspec_raw"].to_numpy(dtype=float)
    mh_c = cand["mh_gspspec"].to_numpy(dtype=float)
    af_c = cand["alphafe_gspspec"].to_numpy(dtype=float)
    logg_c = cand["logg_gspspec"].to_numpy(dtype=float)

    # local disk reference, loaded separately (prograde; not in the pre-cut sample)
    log("\nLoading a local disk reference sample for the alpha-residual baseline...")
    disk = merge_chem(load_disk_reference(), calibrated=True)
    d_good = quality_mask(disk, strict=False)
    d_mh = disk["mh_gspspec_raw"].to_numpy(dtype=float)
    d_af = disk["alphafe_gspspec_raw"].to_numpy(dtype=float)
    d_logg = disk["logg_gspspec_raw"].to_numpy(dtype=float)
    d_mh_c = disk["mh_gspspec"].to_numpy(dtype=float)
    d_af_c = disk["alphafe_gspspec"].to_numpy(dtype=float)
    d_logg_c = disk["logg_gspspec"].to_numpy(dtype=float)
    log(f"Disk reference (|vphi+230|<30, 500pc, quality-cut): {d_good.sum():,} stars, "
        f"median [M/H]={np.nanmedian(d_mh[d_good]):.2f}")

    # candidates + disk reference together so the logg/[M/H] bins are shared
    ref_all = np.concatenate([np.zeros(len(df), dtype=bool), np.ones(d_good.sum(), dtype=bool)])
    res_raw_all = alpha_residual(np.concatenate([mh, d_mh[d_good]]), np.concatenate([logg, d_logg[d_good]]),
                                 np.concatenate([af, d_af[d_good]]), ref_all)
    res_cal_all = alpha_residual(np.concatenate([mh_c, d_mh_c[d_good]]), np.concatenate([logg_c, d_logg_c[d_good]]),
                                 np.concatenate([af_c, d_af_c[d_good]]), ref_all)

    results = []
    for name, m in members.items():
        n_good = (m & good).sum()
        log(f"\n--- {name}: {m.sum():,} candidates, {n_good} passing full quality cuts ---")
        if n_good < 5:
            log("  Too few quality-cut stars for a meaningful chemistry test.")
            results.append(dict(structure=name, n=int(m.sum()), n_good=int(n_good)))
            continue
        sel_mh = mh[m & good]
        log(f"  [M/H]: median={np.median(sel_mh):.2f}, 16/84%={np.percentile(sel_mh,16):.2f}/"
            f"{np.percentile(sel_mh,84):.2f}, range=[{sel_mh.min():.2f},{sel_mh.max():.2f}] (N={n_good})")
        sel_mask_all = np.concatenate([(m & good), np.zeros(d_good.sum(), dtype=bool)])
        mres, eres = boot_mean(res_raw_all[sel_mask_all], rng=RNG)
        mres_c, eres_c = boot_mean(res_cal_all[sel_mask_all], rng=RNG)
        log(f"  [alpha/Fe] residual vs local-disk reference track: RAW {mres:+.3f} +/- {eres:.3f} dex, "
            f"DPAC-CALIBRATED {mres_c:+.3f} +/- {eres_c:.3f} dex")
        ks = stats.ks_2samp(sel_mh, d_mh[d_good])
        log(f"  KS vs disk [M/H]: D={ks.statistic:.3f}, p={ks.pvalue:.2e}")
        results.append(dict(structure=name, n=int(m.sum()), n_good=int(n_good), median_mh=float(np.median(sel_mh)),
                            alpha_res_raw=mres, alpha_res_raw_err=eres,
                            alpha_res_cal=mres_c, alpha_res_cal_err=eres_c, ks_p=ks.pvalue))

    # ---------------- per-star candidate dump, for external (APOGEE/GALAH) cross-match ----------------
    rows = []
    for name, m in members.items():
        sel = m & good
        if sel.sum() == 0:
            continue
        rows.append(pd.DataFrame({
            "source_id": source_id[sel], "structure": name, "En_1e5": En[sel], "circ": circ[sel],
            "vphi_ours": vphi[sel], "vR": vR[sel], "vz": vz[sel],
            "mh_gspspec": mh[sel], "alphafe_gspspec": af[sel], "logg_gspspec": logg[sel],
        }))
    if rows:
        cand_df = pd.concat(rows, ignore_index=True)
        cand_path = OUT_DIR + "/35_sequoia_thamnos_candidates_for_crossmatch.csv"
        cand_df.to_csv(cand_path, index=False)
        log(f"\nSaved per-star candidate list for external cross-match: {cand_path} ({len(cand_df)} rows)")

    # literature comparison note
    log("\nLiterature comparison (Koppelman+2019, arXiv:1909.08924, qualitative, chemistry from their Fig.4/"
        "APOGEE cross-match, not reproduced numerically here): Sequoia and Thamnos both described as "
        "chemically distinct from each other and from the thick disk; Thamnos specifically as low-alpha "
        "relative to its metallicity given its age (contrary to the thick disk's high-alpha track) in some "
        "follow-up work, though Koppelman et al. 2019b (A&A 630, L4) and APOGEE-based studies disagree on "
        "exact alpha/Fe level -- treat any alpha/Fe match or mismatch here as suggestive, not decisive.")

    # ---------------- plot ----------------
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    ax = axes[0]
    colors = {"Gaia-Enceladus (cross-check)": "gray", "Sequoia": "crimson",
              "Thamnos 1": "darkorange", "Thamnos 2": "gold"}
    valid = ~out_of_grid
    ax.scatter(Lz_kop[valid], En[valid], s=1, alpha=0.15, color="black")
    for name, m in members.items():
        ax.scatter(Lz_kop[m], En[m], s=6, alpha=0.6, color=colors[name], label=f"{name} (N={m.sum()})")
    ax.set_xlabel(r"$L_z$ (Koppelman convention, prograde>0) [kpc km/s]")
    ax.set_ylabel(r"En [$10^5$ km$^2$/s$^2$]")
    ax.set_xlim(-2500, 1000); ax.set_ylim(-2.2, -0.5)
    ax.legend(fontsize=8, loc="lower right")
    ax.set_title(f"En-Lz diagram, pre-cut local sample (r<{SEARCH_RADIUS_PC/1000:.0f}kpc, N={len(df):,})",
                 fontsize=10)

    ax2 = axes[1]
    for name, m in members.items():
        sel = m & good
        if sel.sum() >= 5:
            ax2.hist(mh[sel], bins=np.arange(-2.6, 0.61, 0.15), alpha=0.5,
                     label=f"{name} (N={sel.sum()})", density=True, color=colors[name])
    ax2.hist(d_mh[d_good], bins=np.arange(-2.6, 0.61, 0.15), histtype="step", color="black",
            label=f"local disk ref (N={d_good.sum()})", density=True)
    ax2.set_xlabel("[M/H] (dex)"); ax2.set_ylabel("density"); ax2.legend(fontsize=8)
    ax2.set_title("GSP-Spec [M/H] of quality-cut candidates", fontsize=10)

    fig.suptitle("Sequoia / Thamnos 1&2: energy-based re-selection (McMillan17 potential via galpy)\n"
                 "Koppelman et al. 2019 (arXiv:1909.08924) En/circ boxes", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.91])
    out_path = OUT_DIR + "/35_sequoia_thamnos_energy_selection.png"
    fig.savefig(out_path, dpi=150)
    log(f"\nSaved {out_path}")
    plt.close(fig)

    pd.DataFrame(results).to_csv(OUT_DIR + "/35_sequoia_thamnos_energy_selection_table.csv", index=False)
    log_path = OUT_DIR + "/35_sequoia_thamnos_energy_selection_log.txt"
    with open(log_path, "w", encoding="utf-8") as f:
        f.write("\n".join(LOG_LINES) + "\n")
    print(f"Saved {log_path}")


if __name__ == "__main__":
    main()
