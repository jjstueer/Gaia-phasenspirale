"""
Phase 5c - Chemistry test of the Gaia-Enceladus-Sausage (GES) kinematic candidate

25_ges_wide_velocity_space.py found a radially anisotropic (beta ~0.84-0.85)
low-rotation population in the r_cyl_sun_pc<500pc sample, selected by the
box LOW_ROT_VPHI = (-70, +50) km/s (vphi only, all vR; project sign
convention: vphi NEGATIVE = prograde, disk at -230). This script checks
whether its GSP-Spec chemistry agrees with the literature GES signature:
  (1) much more metal-poor than the native disk: [Fe/H] ~ -1.5 to -0.5,
      peak near -1.2 (Helmi+2018; Feuillet+2020; Naidu+2020);
  (2) LOW [alpha/Fe] at fixed metallicity, below the native (thick-)disk
      alpha-enhanced track (Nissen & Schuster 2010; Hayes+2018; Helmi+2018).

Join and quality cuts come from _common: merge_chem(calibrated=True) applies
the DPAC calibration (Recio-Blanco+2023), and quality_mask() is the shared
GSP-Spec cut. Every comparison is run twice, on the raw GSP-Spec values
(*_raw columns) and on the calibrated values, and both are printed side by
side.

The "alpha residual at fixed ([M/H], logg)" track is built from HALF of the
disk reference (|v - v_disk| < 210 and outside the box), chosen at random
with a fixed seed. The comparison "disk" is the other half, so no disk star
is scored against a track it helped to build. The split is the same for the
raw and calibrated runs.

Box sub-selections (from 25's caveats: the vphi box also contains hot thick
disk / Splash stars, mostly at modest |vR|):
  box/all         the 25 box, all vR (headline selection)
  box/|vR|>150    radially hot part of the box = highest-purity GES
  box/|vR|<100    radially cool part = expected thick-disk/Splash contamination
  box/Toomre-halo box stars with |v - v_disk| > 210
  narrow(-40,20)  the narrowest variant box from 25
Reference: disk = |v - v_disk| < 210 and outside the box (split as above).

Unweighted (as before): chemistry coverage is already a strongly
magnitude-selected subsample.

Run:
    python scripts/26_ges_chemistry_test.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from _common import (LOCAL_RADIUS_PC, LOCAL_VCIRC, LOGG_BINS, MH_BINS, OUT_DIR, alpha_residual,
                     boot_mean, load_local_sample, merge_chem, quality_mask, running_median)

RNG = np.random.default_rng(0)
BOOT_N = 2000                 # bootstrap resamples (as before)
BOOT_CHUNK = 50               # resamples per _common.boot_mean call (memory)
TOOMRE_HALO_CUT = 210.0       # from 25
LOW_ROT_VPHI = (-70.0, 50.0)  # from 25: candidate GES box
NARROW_BOX = (-40.0, 20.0)    # from 25: narrowest variant
HOT_VR = 150.0
COOL_VR = 100.0
GIANT_LOGG = 3.5
MP_WINDOW = (-1.5, -0.5)      # literature GES metallicity range; used for metallicity-matched alpha tests
LOW_ALPHA_DELTA = -0.10

# (mh, alpha/Fe, logg) columns for each calibration: raw GSP-Spec or DPAC-calibrated
COLS = {"raw": ("mh_gspspec_raw", "alphafe_gspspec_raw", "logg_gspspec_raw"),
        "cal": ("mh_gspspec", "alphafe_gspspec", "logg_gspspec")}
CALS = ("raw", "cal")


def load() -> pd.DataFrame:
    df = load_local_sample(columns=("source_id", "vR", "vphi", "vz", "z"), radius_pc=LOCAL_RADIUS_PC)
    return merge_chem(df, calibrated=True)


def split_disk(mask, seed=0):
    """Random half-split of the disk reference: (track half A, comparison half B).
    Fixed seed, so the same split is used for the raw and the calibrated run."""
    idx = np.flatnonzero(mask)
    perm = np.random.default_rng(seed).permutation(idx)
    half = len(perm) // 2
    a = np.zeros(len(mask), dtype=bool)
    b = np.zeros(len(mask), dtype=bool)
    a[perm[:half]] = True
    b[perm[half:]] = True
    return a, b


def boot_mean_pooled(x, rng, n_total=BOOT_N, chunk=BOOT_CHUNK):
    """(mean, bootstrap std of the mean). Uses _common.boot_mean in chunks of `chunk` resamples,
    because one call with n_total resamples of ~8e5 stars needs ~12 GB. The chunk variances
    are pooled (bias-corrected for ddof=0), which estimates the std from n_total resamples."""
    x = np.asarray(x)
    if len(x) < 3:
        return np.nan, np.nan
    var = [boot_mean(x, n=chunk, rng=rng)[1] ** 2 * chunk / (chunk - 1) for _ in range(n_total // chunk)]
    return float(x.mean()), float(np.sqrt(np.mean(var)))


def compare(label, mh, af, res, a, ref, out, ref_cache, ref_key):
    row = {"subset": label, "N_box": int(a.sum()), "N_ref": int(ref.sum())}
    if a.sum() < 5:
        out.append(row); return row
    q = np.percentile(mh[a], [16, 50, 84]); qr = np.percentile(mh[ref], [16, 50, 84])
    row.update(MH16_box=q[0], MH50_box=q[1], MH84_box=q[2], MH16_ref=qr[0], MH50_ref=qr[1], MH84_ref=qr[2])
    row["frac_MH<-0.8_box"] = (mh[a] < -0.8).mean(); row["frac_MH<-0.8_ref"] = (mh[ref] < -0.8).mean()
    row["frac_MH<-1.0_box"] = (mh[a] < -1.0).mean(); row["frac_MH<-1.0_ref"] = (mh[ref] < -1.0).mean()
    ks = stats.ks_2samp(mh[a], mh[ref]); row["KS_MH_D"] = ks.statistic; row["KS_MH_p"] = ks.pvalue
    row["med_aFe_box"] = np.median(af[a]); row["med_aFe_ref"] = np.median(af[ref])
    ks = stats.ks_2samp(af[a], af[ref]); row["KS_aFe_D"] = ks.statistic; row["KS_aFe_p"] = ks.pvalue
    m, e = boot_mean_pooled(res[a], RNG)
    # reference bootstraps depend only on (variant, calibration, subset), so they are computed once
    if ref_key not in ref_cache:
        w_ref = (mh > MP_WINDOW[0]) & (mh < MP_WINDOW[1])
        rw_all = ref & w_ref
        ref_cache[ref_key] = dict(dA_ref=boot_mean_pooled(res[ref], RNG),
                                  dA_MP_ref=boot_mean_pooled(res[rw_all], RNG) if rw_all.sum() >= 5 else (np.nan, np.nan))
    mr, er = ref_cache[ref_key]["dA_ref"]
    row["dA_box"] = m; row["dA_box_err"] = e; row["dA_ref"] = mr
    ks = stats.ks_2samp(res[a], res[ref]); row["KS_dA_D"] = ks.statistic; row["KS_dA_p"] = ks.pvalue
    # Metallicity-matched: only stars inside the literature GES [M/H] window.
    w = (mh > MP_WINDOW[0]) & (mh < MP_WINDOW[1])
    aw, rw = a & w, ref & w
    row["N_box_MP"] = int(aw.sum()); row["N_ref_MP"] = int(rw.sum())
    if aw.sum() >= 5 and rw.sum() >= 5:
        m, e = boot_mean_pooled(res[aw], RNG)
        mr, er = ref_cache[ref_key]["dA_MP_ref"]
        row["dA_MP_box"] = m; row["dA_MP_box_err"] = e; row["dA_MP_ref"] = mr; row["dA_MP_ref_err"] = er
        row["KS_dA_MP_p"] = stats.ks_2samp(res[aw], res[rw]).pvalue
        la, lr = int((res[aw] < LOW_ALPHA_DELTA).sum()), int((res[rw] < LOW_ALPHA_DELTA).sum())
        row["lowA_frac_box_MP"] = la / aw.sum(); row["lowA_frac_ref_MP"] = lr / rw.sum()
        row["Fisher_lowA_p_1sided"] = stats.fisher_exact([[la, aw.sum() - la], [lr, rw.sum() - lr]],
                                                         alternative="greater").pvalue
    out.append(row)
    return row


def build_sample(df, qmask, key):
    """Subset of df passing qmask, with the kinematics and the chosen calibration's chemistry."""
    d = df[qmask].reset_index(drop=True)
    mh, af, logg = (d[c].to_numpy(dtype=float) for c in COLS[key])
    vphi, vR, vz = d["vphi"].to_numpy(), d["vR"].to_numpy(), d["vz"].to_numpy()
    v_rel = np.sqrt(vR ** 2 + (vphi - LOCAL_VCIRC) ** 2 + vz ** 2)
    halo = v_rel > TOOMRE_HALO_CUT
    box = (vphi > LOW_ROT_VPHI[0]) & (vphi < LOW_ROT_VPHI[1])
    narrow = (vphi > NARROW_BOX[0]) & (vphi < NARROW_BOX[1])
    disk_full = ~halo & ~box
    trk, cmp_disk = split_disk(disk_full)
    res = alpha_residual(mh, logg, af, trk, mh_bins=MH_BINS, logg_bins=LOGG_BINS, min_cell=15)
    sel = {"box/all": box, f"box/|vR|>{HOT_VR:.0f}": box & (np.abs(vR) > HOT_VR),
           f"box/|vR|<{COOL_VR:.0f}": box & (np.abs(vR) < COOL_VR), "box/Toomre-halo": box & halo,
           f"narrow{NARROW_BOX}": narrow}
    return dict(d=d, mh=mh, af=af, logg=logg, res=res, disk=cmp_disk, trk=trk, disk_full=disk_full,
                sel=sel, vR=vR, halo=halo, box=box)


def main():
    df = load()
    good = quality_mask(df)
    strict = quality_mask(df, strict=True)
    vphi_all, vR_all = df["vphi"].to_numpy(), df["vR"].to_numpy()
    in_box_all = (vphi_all > LOW_ROT_VPHI[0]) & (vphi_all < LOW_ROT_VPHI[1])
    has = df["_merge"].eq("both").to_numpy()
    print(f"Local sample (r_cyl<500pc): {len(df):,}; good GSP-Spec: {good.sum():,}; strict: {strict.sum():,}")
    print(f"GES box vphi in {LOW_ROT_VPHI}: {in_box_all.sum():,} local stars, {(in_box_all & has).sum():,} with "
          f"GSP-Spec, {(in_box_all & good).sum():,} good, {(in_box_all & strict).sum():,} strict "
          f"(coverage {100*(in_box_all & good).sum()/in_box_all.sum():.2f}% vs {100*good.mean():.2f}% overall)")
    hot_all = in_box_all & (np.abs(vR_all) > HOT_VR)
    print(f"  of which |vR|>{HOT_VR:.0f}: {hot_all.sum():,} local, {(hot_all & good).sum():,} good")

    rows = []
    store = {}
    ref_cache = {}
    for vname, qm in {"good": good, "strict": strict}.items():
        for key in CALS:
            st = build_sample(df, qm, key)
            store[(vname, key)] = st
            for sub, sm in {"all": np.ones(len(st["d"]), bool), "giants": st["logg"] < GIANT_LOGG,
                            "dwarfs": st["logg"] >= GIANT_LOGG}.items():
                for sname, s in st["sel"].items():
                    compare(f"{sname}/{vname}/{sub}/{key}", st["mh"], st["af"], st["res"],
                            s & sm, st["disk"] & sm, rows, ref_cache, (vname, key, sub))

    # ---------- raw vs calibrated side by side: main GES box vs disk comparison half ----------
    print("\nRaw vs DPAC-calibrated, GES box/all vs disk comparison half (dA = alpha residual vs native-disk track):")
    print(f"  {'sample':7s} {'calib':5s} {'N_box':>6s} {'N_disk':>6s} {'MH50_box':>9s} {'MH50_disk':>9s} "
          f"{'dA_box':>16s} {'dA_disk':>8s} {'KS_MH_p':>9s} {'KS_dA_p':>9s}")
    for vname in ("good", "strict"):
        for key in CALS:
            r = next(x for x in rows if x["subset"] == f"box/all/{vname}/all/{key}")
            print(f"  {vname:7s} {key:5s} {r['N_box']:6d} {r['N_ref']:6d} {r['MH50_box']:+9.3f} {r['MH50_ref']:+9.3f} "
                  f"{r['dA_box']:+.3f}+-{r['dA_box_err']:.3f} {r['dA_ref']:+8.3f} "
                  f"{r['KS_MH_p']:9.1e} {r['KS_dA_p']:9.1e}")

    st = store[("good", "cal")]
    print("\nDisk reference split: track half A / comparison half B = "
          f"{st['trk'].sum():,} / {st['disk'].sum():,} (of {st['disk_full'].sum():,}, good, calibrated)")
    print(f"Disk stars for the native track at [M/H]<-1.0: {(st['trk'] & (st['mh'] < -1)).sum():,}; "
          f"<-1.5: {(st['trk'] & (st['mh'] < -1.5)).sum():,}")

    tab = pd.DataFrame(rows)
    pd.set_option("display.width", 400); pd.set_option("display.max_columns", 60)
    cols = ["subset", "N_box", "N_ref", "MH16_box", "MH50_box", "MH84_box", "MH50_ref", "frac_MH<-0.8_box",
            "frac_MH<-0.8_ref", "frac_MH<-1.0_box", "KS_MH_D", "KS_MH_p", "med_aFe_box", "med_aFe_ref", "KS_aFe_p",
            "dA_box", "dA_box_err", "KS_dA_p", "N_box_MP", "N_ref_MP", "dA_MP_box", "dA_MP_box_err", "dA_MP_ref",
            "KS_dA_MP_p", "lowA_frac_box_MP", "lowA_frac_ref_MP", "Fisher_lowA_p_1sided"]
    print("\nComparison table, DPAC-calibrated (ref = comparison half of disk |v-v_disk|<210 outside box). "
          "dA = [alpha/Fe] residual vs NATIVE-DISK track at same ([M/H],logg); NEGATIVE = alpha-poor = GES prediction.")
    tab_cal = tab[tab["subset"].str.endswith("/cal")]
    print(tab_cal[cols].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    tab.to_csv(os.path.join(OUT_DIR, "26_ges_chemistry_test_table.csv"), index=False)

    # ---------- [alpha/Fe] profile vs [M/H]: box vs disk, binned (calibrated, good) ----------
    mh, af, res, disk, sel = st["mh"], st["af"], st["res"], st["disk"], st["sel"]
    box, hot = sel["box/all"], sel[f"box/|vR|>{HOT_VR:.0f}"]
    print("\nBinned medians (good, calibrated): [M/H] bin | N disk, med aFe disk | N box, med aFe box | N hot, med aFe hot")
    for lo in np.arange(-2.0, 0.51, 0.25):
        b = (mh >= lo) & (mh < lo + 0.25)
        f = lambda m: (int(m.sum()), np.median(af[m]) if m.sum() >= 5 else np.nan)
        nd, ad = f(b & disk); nb, ab = f(b & box); nh, ah = f(b & hot)
        print(f"  {lo:+.2f}: {nd:7d} {ad:+.3f} | {nb:5d} {ab:+.3f} | {nh:5d} {ah:+.3f}")

    # ---------- figure (calibrated, good) ----------
    fig = plt.figure(figsize=(19, 6.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1.1], wspace=0.30)
    ax = fig.add_subplot(gs[0]); ax2 = fig.add_subplot(gs[1]); ax3 = fig.add_subplot(gs[2])

    H, xe, ye = np.histogram2d(mh[disk], af[disk], bins=[160, 60], range=[[-2.4, 0.8], [-0.4, 0.8]])
    ax.imshow(np.log10(H.T + 1), origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], aspect="auto", cmap="Greys")
    rest_box = box & ~hot
    ax.scatter(mh[rest_box], af[rest_box], s=5, c="limegreen", alpha=0.45, lw=0,
               label=f"GES box $v_\\phi\\in({LOW_ROT_VPHI[0]:.0f},{LOW_ROT_VPHI[1]:.0f})$, |vR|$\\leq${HOT_VR:.0f} "
                     f"(N={rest_box.sum():,})")
    ax.scatter(mh[hot], af[hot], s=9, c="crimson", alpha=0.7, lw=0,
               label=f"GES box, |vR|>{HOT_VR:.0f} (radially hot; N={hot.sum():,})")
    c = 0.5 * (MH_BINS[:-1] + MH_BINS[1:])
    ax.plot(c, running_median(mh[disk], af[disk], MH_BINS), color="black", lw=2.4, label="median: disk comparison half")
    ax.plot(c, running_median(mh[box], af[box], MH_BINS, min_n=15), color="green", lw=2.2, label="median: GES box (all)")
    ax.plot(c, running_median(mh[hot], af[hot], MH_BINS, min_n=15), color="crimson", lw=2.2,
            label=f"median: GES box |vR|>{HOT_VR:.0f}")
    ax.set_xlim(-2.4, 0.8); ax.set_ylim(-0.4, 0.8)
    ax.set_xlabel("[M/H] (GSP-Spec, DPAC-calibrated)"); ax.set_ylabel("[$\\alpha$/Fe] (GSP-Spec, DPAC-calibrated)")
    ax.set_title(f"[$\\alpha$/Fe] vs [M/H], local r<500pc, quality-cut GSP-Spec\n"
                 f"grey = disk comparison half |v$-$v$_{{disk}}$|<210, outside box (N={disk.sum():,}, log density)",
                 fontsize=10)
    ax.legend(loc="upper right", fontsize=7.5, markerscale=2.5, framealpha=0.9)

    rmain = next(r for r in rows if r["subset"] == "box/all/good/all/cal")
    rhot = next(r for r in rows if r["subset"] == f"box/|vR|>{HOT_VR:.0f}/good/all/cal")
    fmt_p = lambda p: "<1e-300" if p < 1e-300 else f"{p:.1e}"
    for m, col, lab in [(disk, "black", f"disk comparison half (N={disk.sum():,})"),
                        (box, "green", f"GES box all (N={box.sum():,}); KS D={rmain['KS_MH_D']:.2f}, "
                                       f"p={fmt_p(rmain['KS_MH_p'])}"),
                        (hot, "crimson", f"GES box |vR|>{HOT_VR:.0f} (N={hot.sum():,}); KS D={rhot['KS_MH_D']:.2f}, "
                                         f"p={fmt_p(rhot['KS_MH_p'])}")]:
        x = np.sort(mh[m]); ax2.plot(x, np.arange(1, len(x) + 1) / len(x), color=col, lw=2, label=lab)
    ax2.axvspan(*MP_WINDOW, color="orange", alpha=0.12, label="literature GES [Fe/H] range")
    ax2.set_xlim(-2.4, 0.7); ax2.set_xlabel("[M/H]"); ax2.set_ylabel("cumulative fraction")
    ax2.set_title(f"[M/H] CDFs. Median: disk {rmain['MH50_ref']:+.2f}, box {rmain['MH50_box']:+.2f}, "
                  f"hot box {rhot['MH50_box']:+.2f}", fontsize=9.5)
    ax2.legend(fontsize=7.5, loc="upper left")

    w = (mh > MP_WINDOW[0]) & (mh < MP_WINDOW[1])
    bins = np.arange(-0.5, 0.41, 0.025)
    for m, col, lab in [(disk & w, "black", "disk comparison half"), (box & w, "green", "GES box all"),
                        (hot & w, "crimson", f"GES box |vR|>{HOT_VR:.0f}")]:
        if m.sum() < 5:
            continue
        ax3.hist(res[m], bins=bins, density=True, histtype="step", lw=2, color=col,
                 label=f"{lab}: N={m.sum():,}, mean={res[m].mean():+.3f}")
    ax3.axvline(0, color="gray", lw=0.8)
    ax3.axvline(LOW_ALPHA_DELTA, color="purple", ls=":", lw=1, label=f"'alpha-poor' threshold {LOW_ALPHA_DELTA}")
    ax3.set_xlabel("$\\Delta$[$\\alpha$/Fe] vs native-disk track at same ([M/H], log g) (dex)")
    ax3.set_ylabel("density")
    ax3.set_title(f"Metallicity-matched alpha test, {MP_WINDOW[0]}<[M/H]<{MP_WINDOW[1]}\n"
                  "GES prediction: box distribution shifted LEFT (alpha-poor)", fontsize=9.5)
    ax3.legend(fontsize=7.5, loc="upper left")

    fig.suptitle("GES chemistry test: is the kinematic low-rotation box (25_ges_wide_velocity_space) metal-POOR and "
                 "LOW in [$\\alpha$/Fe] relative to the native disk, as accreted GES debris should be?", fontsize=11.5)
    out_path = os.path.join(OUT_DIR, "26_ges_chemistry_test.png")
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nSaved {os.path.normpath(out_path)}")


if __name__ == "__main__":
    main()
