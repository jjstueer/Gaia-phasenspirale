"""
Phase 5b - Chemistry test of the Arcturus-group accretion hypothesis

(Numbered 24 rather than 23 because a parallel agent created
23_angular_momentum_wavelet.py at the same time.)

Hypothesis (Navarro, Helmi & Freeman 2004): stars in the Arcturus kinematic
region are debris of a disrupted dwarf satellite. Dwarf galaxies form stars
slowly, so Type Ia SNe enrich iron before alpha-enhancement is "locked in":
accreted stars should sit LOWER in [alpha/Fe] at fixed [M/H] than native
Milky Way stars. The native population at this vphi (lag ~75-120 km/s behind
the LSR) is increasingly thick disk, which is alpha-ENHANCED -- so a
strip-vs-bulk-disk difference is EXPECTED even with no accretion at all. The
discriminating test therefore needs (i) the SIGN of any alpha offset and (ii)
a kinematically adjacent control, not just the bulk disk.

Two candidate strips are tested side by side:
  classical  vphi in [-150,-110]  (literature (vphi,vR)~(-130,0); project
                                   convention from 16/19; null in velocity space)
  AF06/g1    vphi in [-165,-145]  (the +8.2 sigma Lz-wavelet feature found by
                                   23_angular_momentum_wavelet.py at
                                   Lz~-1257 kpc km/s ~ vphi -155; Kushniruk &
                                   Bensby 2019 "Arcturus g1"/AF06)
For each strip the neighbour control is the two 20-km/s flanks either side
(classical: [-170,-150] U [-110,-90]; AF06: [-185,-165] U [-145,-125]).
The bulk control is all local stars outside that strip. Every test is run
for all vR and for |vR|<40 km/s ("vR near 0").

Inputs:
  data/gaia_dr3_galactocentric_allsky/   (11_transform_allsky.py)
  data/gaia_dr3_gspspec_metallicity/     (22_query_gspspec_metallicity.py)

GSP-Spec quality (Recio-Blanco et al. 2023 flag definitions, first 13 digits
of flags_gspspec): vbroadT/G/M, vradT/G/M, fluxNoise, extrapol <= 1;
negFlux, nanFlux, emission, nullFluxErr, KMgiantPar == 0; plus [alpha/Fe]
not null and both 1-sigma half-widths (upper-lower)/2 < 0.2 dex. A strict
"all first 13 flags == 0" variant is also reported.

Values are the raw (uncalibrated) GSP-Spec values. GSP-Spec has known
logg-dependent offsets, and the dwarf/giant mix changes strongly with vphi
(giants are seen further out, where the thick disk is more prominent), so
the [alpha/Fe] "residual at fixed [M/H]" is measured against the median
track of the WHOLE quality-cut local sample in joint ([M/H], logg) bins --
each star is compared with typical local stars of the same metallicity AND
surface gravity (the strips are <2% of the sample, so including them in the
reference is negligible, and one common reference makes the two strips
directly comparable) -- and every test is also repeated for giants/dwarfs.

Run:
    python scripts/24_arcturus_chemistry_test.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")
CHEM_DIR = os.path.join(DATA_DIR, "gaia_dr3_gspspec_metallicity")
os.makedirs(OUT_DIR, exist_ok=True)

LOCAL_RADIUS_PC = 500.0
FLANK = 20.0
STRIPS = {
    "classical": (-150.0, -110.0),
    "AF06/g1": (-165.0, -145.0),
}
STRIP_COLORS = {"classical": "crimson", "AF06/g1": "darkorange"}
VR_NARROW = 40.0
MAX_HALF_ERR = 0.2
GIANT_LOGG = 3.5
MH_BINS = np.arange(-2.5, 1.01, 0.1)
LOGG_BINS = np.arange(0.0, 5.51, 0.5)
METAL_POOR = -0.5
LOW_ALPHA_DELTA = -0.10     # "alpha-poor outlier": >=0.10 dex below the reference track at same [M/H],logg
RNG = np.random.default_rng(0)


def neighbours(strip):
    lo, hi = strip
    return [(lo - FLANK, lo), (hi, hi + FLANK)]


def flag_digits(flags: pd.Series) -> np.ndarray:
    s = flags.astype(str).str.pad(41, side="right", fillchar="9").str[:13]
    buf = "".join(s.tolist()).encode("ascii")
    return (np.frombuffer(buf, dtype=np.uint8).reshape(-1, 13) - ord("0")).astype(np.int8)


def load() -> pd.DataFrame:
    kin = pd.read_parquet(PROCESSED_DIR, columns=["source_id", "vR", "vphi", "vz", "r_cyl_sun_pc",
                                                  "phot_g_mean_mag", "bp_rp", "parallax"])
    kin = kin[kin["r_cyl_sun_pc"] < LOCAL_RADIUS_PC].reset_index(drop=True)
    chem = pd.read_parquet(CHEM_DIR)
    n_raw = len(chem)
    chem = chem.drop_duplicates("source_id")
    print(f"GSP-Spec rows downloaded (mh_gspspec not null, catalog-wide): {n_raw:,} "
          f"({n_raw-len(chem):,} duplicate ids dropped)")
    df = kin.merge(chem, on="source_id", how="left", indicator=True)
    df.attrs["n_local"] = len(kin)
    return df


def quality_masks(df: pd.DataFrame):
    has = df["_merge"].eq("both").to_numpy()
    f = np.full((len(df), 13), 9, dtype=np.int8)
    f[has] = flag_digits(df.loc[has, "flags_gspspec"])
    base = (f[:, :8] <= 1).all(axis=1) & (f[:, 8:13] == 0).all(axis=1)
    mh_err = 0.5 * (df["mh_gspspec_upper"] - df["mh_gspspec_lower"])
    a_err = 0.5 * (df["alphafe_gspspec_upper"] - df["alphafe_gspspec_lower"])
    good = (has & base & df["alphafe_gspspec"].notna().to_numpy()
            & (mh_err < MAX_HALF_ERR).to_numpy() & (a_err < MAX_HALF_ERR).to_numpy())
    strict = good & (f == 0).all(axis=1)
    return has, good, strict


def in_ranges(v, ranges):
    m = np.zeros(len(v), bool)
    for lo, hi in ranges:
        m |= (v >= lo) & (v < hi)
    return m


def running_median(x, y, bins, min_n=20):
    idx = np.digitize(x, bins) - 1
    med = np.full(len(bins) - 1, np.nan)
    for i in range(len(bins) - 1):
        sel = idx == i
        if sel.sum() >= min_n:
            med[i] = np.median(y[sel])
    return med


def alpha_residual(mh, logg, af, ref):
    """[alpha/Fe] minus the median [alpha/Fe] of REFERENCE stars in the same
    ([M/H], logg) bin. Bins with <15 reference stars fall back to the 1D
    [M/H]-only median track (interpolated)."""
    ix = np.clip(np.digitize(mh, MH_BINS) - 1, 0, len(MH_BINS) - 2)
    iy = np.clip(np.digitize(logg, LOGG_BINS) - 1, 0, len(LOGG_BINS) - 2)
    key = ix * 100 + iy
    s = pd.DataFrame({"k": key[ref], "a": af[ref]}).groupby("k")["a"].agg(["median", "size"])
    s = s[s["size"] >= 15]["median"]
    track2d = pd.Series(key).map(s).to_numpy()
    med1 = running_median(mh[ref], af[ref], MH_BINS)
    c = 0.5 * (MH_BINS[:-1] + MH_BINS[1:]); ok = np.isfinite(med1)
    track1d = np.interp(mh, c[ok], med1[ok])
    track = np.where(np.isfinite(track2d), track2d, track1d)
    return af - track


def boot_mean(x, n=2000):
    if len(x) < 3:
        return np.nan, np.nan
    bs = RNG.choice(x, size=(n, len(x)), replace=True).mean(axis=1)
    return float(x.mean()), float(bs.std())


def compare(label, mh, res, vphi, a, nb, bk, nb_ranges, out):
    row = {"subset": label, "N_strip": int(a.sum()), "N_neigh": int(nb.sum()), "N_bulk": int(bk.sum())}
    if a.sum() < 5 or nb.sum() < 5:
        out.append(row); return
    row["med_MH_strip"] = np.median(mh[a]); row["med_MH_neigh"] = np.median(mh[nb]); row["med_MH_bulk"] = np.median(mh[bk])
    row["KS_MH_vs_bulk_p"] = stats.ks_2samp(mh[a], mh[bk]).pvalue
    row["KS_MH_vs_neigh_p"] = stats.ks_2samp(mh[a], mh[nb]).pvalue
    ma, ea = boot_mean(res[a]); mn, en = boot_mean(res[nb])
    row["dA_strip"] = ma; row["dA_strip_err"] = ea; row["dA_neigh"] = mn; row["dA_neigh_err"] = en
    row["dA_strip_minus_neigh"] = ma - mn; row["dA_strip_minus_neigh_err"] = np.hypot(ea, en)
    # The two neighbour flanks are very unequal in size (the faster-rotating side dominates),
    # so also compare against the EQUAL-WEIGHT average of the two flanks = a linear
    # interpolation across the strip. A localized anomaly must deviate from this.
    side = []
    for lo, hi in nb_ranges:
        sm = nb & (vphi >= lo) & (vphi < hi)
        side.append(boot_mean(res[sm]) if sm.sum() >= 3 else (np.nan, np.nan))
    interp_m = 0.5 * (side[0][0] + side[1][0])
    interp_e = 0.5 * np.hypot(side[0][1], side[1][1])
    row["dA_fastrot_flank"] = side[0][0]; row["dA_slowrot_flank"] = side[1][0]
    row["dA_strip_minus_interp"] = ma - interp_m
    row["dA_strip_minus_interp_err"] = np.hypot(ea, interp_e)
    row["KS_dA_vs_neigh_p"] = stats.ks_2samp(res[a], res[nb]).pvalue
    row["KS_dA_vs_bulk_p"] = stats.ks_2samp(res[a], res[bk]).pvalue
    mp = mh < METAL_POOR
    am, nm = a & mp, nb & mp
    row["N_strip_MP"] = int(am.sum()); row["N_neigh_MP"] = int(nm.sum())
    if am.sum() >= 5 and nm.sum() >= 5:
        ma, ea = boot_mean(res[am]); mn, en = boot_mean(res[nm])
        row["dA_MP_strip_minus_neigh"] = ma - mn; row["dA_MP_err"] = np.hypot(ea, en)
        row["KS_dA_MP_vs_neigh_p"] = stats.ks_2samp(res[am], res[nm]).pvalue
        la_a = int((res[am] < LOW_ALPHA_DELTA).sum()); la_n = int((res[nm] < LOW_ALPHA_DELTA).sum())
        row["lowA_frac_strip_MP"] = la_a / am.sum(); row["lowA_frac_neigh_MP"] = la_n / nm.sum()
        # one-sided: is the strip RICHER in alpha-poor outliers (the accretion prediction)?
        row["Fisher_lowA_p_1sided"] = stats.fisher_exact([[la_a, am.sum() - la_a], [la_n, nm.sum() - la_n]],
                                                         alternative="greater").pvalue
    out.append(row)


def main():
    df = load()
    n_local = df.attrs["n_local"]
    has, good, strict = quality_masks(df)
    print(f"Local sample (r_cyl<500pc): {n_local:,}")
    print(f"  with any GSP-Spec [M/H]:       {has.sum():,} ({100*has.mean():.2f}%)")
    print(f"  passing quality cuts (good):   {good.sum():,} ({100*good.mean():.2f}%)")
    print(f"  strict (all 13 flags == 0):    {strict.sum():,} ({100*strict.mean():.2f}%)")

    vphi_all = df["vphi"].to_numpy(); vR_all = df["vR"].to_numpy()
    g = df[good]
    gv = g["vphi"].to_numpy()
    for name, strip in STRIPS.items():
        m = in_ranges(vphi_all, [strip])
        mn = m & (np.abs(vR_all) < VR_NARROW)
        print(f"\n{name} strip vphi in {strip}: {m.sum():,} local stars, {(m & has).sum():,} with GSP-Spec, "
              f"{(m & good).sum():,} good, {(m & strict).sum():,} strict;  |vR|<40: {mn.sum():,} local, "
              f"{(mn & good).sum():,} good")
        print(f"  chemistry coverage inside strip: {(m & good).sum()/m.sum()*100:.2f}% "
              f"(whole local sample: {good.mean()*100:.2f}%)")
        print(f"  giant fraction in good-chem strip: "
              f"{(g.loc[in_ranges(gv, [strip]), 'logg_gspspec'] < GIANT_LOGG).mean()*100:.1f}%")

    print("\nBias of the chemistry subsample vs full local sample (medians):")
    for c in ["phot_g_mean_mag", "bp_rp", "r_cyl_sun_pc"]:
        print(f"  {c:16s} full={df[c].median():.2f}  good-chem={g[c].median():.2f}")
    print(f"  giant fraction (logg<{GIANT_LOGG}) in good-chem: {(g['logg_gspspec']<GIANT_LOGG).mean()*100:.1f}%")

    rows = []
    store = {}
    for vname, qm in {"good": good, "strict": strict}.items():
        d = df[qm].reset_index(drop=True)
        vphi, vR = d["vphi"].to_numpy(), d["vR"].to_numpy()
        mh, af, logg = d["mh_gspspec"].to_numpy(), d["alphafe_gspspec"].to_numpy(), d["logg_gspspec"].to_numpy()
        res = alpha_residual(mh, logg, af, np.ones(len(d), bool))
        store[vname] = (d, res)
        nar = np.abs(vR) < VR_NARROW
        for sname, strip in STRIPS.items():
            nbr = neighbours(strip)
            a = in_ranges(vphi, [strip]); nb = in_ranges(vphi, nbr); bk = ~a
            for sub, sm in {"all": np.ones(len(d), bool), "giants": logg < GIANT_LOGG,
                            "dwarfs": logg >= GIANT_LOGG}.items():
                compare(f"{sname}/{vname}/{sub}/allvR", mh, res, vphi, a & sm, nb & sm, bk & sm, nbr, rows)
                compare(f"{sname}/{vname}/{sub}/|vR|<40", mh, res, vphi, a & sm & nar, nb & sm & nar, bk & sm,
                        nbr, rows)
    tab = pd.DataFrame(rows)
    pd.set_option("display.width", 400); pd.set_option("display.max_columns", 60)
    key_cols = ["subset", "N_strip", "N_neigh", "med_MH_strip", "med_MH_neigh", "med_MH_bulk",
                "KS_MH_vs_bulk_p", "KS_MH_vs_neigh_p", "dA_strip", "dA_strip_err",
                "dA_fastrot_flank", "dA_slowrot_flank", "dA_strip_minus_interp", "dA_strip_minus_interp_err",
                "KS_dA_vs_neigh_p", "N_strip_MP", "dA_MP_strip_minus_neigh", "dA_MP_err",
                "lowA_frac_strip_MP", "lowA_frac_neigh_MP", "Fisher_lowA_p_1sided"]
    print("\nComparison table. dA = mean [alpha/Fe] residual vs local track at same ([M/H],logg); "
          "NEGATIVE strip-minus-interp = alpha-POOR = the accretion prediction.")
    print(tab[key_cols].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    tab.to_csv(os.path.join(OUT_DIR, "20_arcturus_chemistry_test_table.csv"), index=False)

    # ---------- figure (good-quality sample, all vR) ----------
    d, res = store["good"]
    vphi = d["vphi"].to_numpy(); mh = d["mh_gspspec"].to_numpy(); af = d["alphafe_gspspec"].to_numpy()
    rsel = {s: next(r for r in rows if r["subset"] == f"{s}/good/all/allvR") for s in STRIPS}
    masks = {s: in_ranges(vphi, [STRIPS[s]]) for s in STRIPS}
    any_strip = masks["classical"] | masks["AF06/g1"]
    rest = ~any_strip

    fig = plt.figure(figsize=(19, 6.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1.2], wspace=0.30)
    ax = fig.add_subplot(gs[0]); ax2 = fig.add_subplot(gs[1]); ax3 = fig.add_subplot(gs[2])

    # 0.02-dex bins: GSP-Spec values are quantized at 0.01 dex, so 0.01-dex bins alias into empty stripes.
    H, xe, ye = np.histogram2d(mh[rest], af[rest], bins=[140, 60], range=[[-2.0, 0.8], [-0.4, 0.8]])
    ax.imshow(np.log10(H.T + 1), origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]],
              aspect="auto", cmap="Greys")
    for s in ["AF06/g1", "classical"]:  # classical drawn on top (smaller)
        m = masks[s]
        ax.scatter(mh[m], af[m], s=4, c=STRIP_COLORS[s], alpha=0.35, lw=0,
                   label=f"{s} strip $v_\\phi\\in[{STRIPS[s][0]:.0f},{STRIPS[s][1]:.0f}]$ (N={m.sum():,})")
    c = 0.5 * (MH_BINS[:-1] + MH_BINS[1:])
    ax.plot(c, running_median(mh[rest], af[rest], MH_BINS), color="black", lw=2.4, label="median: rest of local sample")
    for s in STRIPS:
        ax.plot(c, running_median(mh[masks[s]], af[masks[s]], MH_BINS), color=STRIP_COLORS[s], lw=2.2,
                label=f"median: {s} strip")
    ax.set_xlim(-2.0, 0.8); ax.set_ylim(-0.4, 0.8)
    ax.set_xlabel("[M/H] (GSP-Spec, uncalibrated)"); ax.set_ylabel("[$\\alpha$/Fe] (GSP-Spec, uncalibrated)")
    ax.set_title(f"[$\\alpha$/Fe] vs [M/H], local r<500pc, quality-cut GSP-Spec (N={len(d):,})\n"
                 "grey = rest of local sample (log density); coloured = kinematic strips", fontsize=10)
    ax.legend(loc="upper right", fontsize=7.5, markerscale=3, framealpha=0.9)

    fmt_p = lambda p: "<1e-300" if p < 1e-300 else f"{p:.1e}"
    x = np.sort(mh[rest]); ax2.plot(x, np.arange(1, len(x) + 1) / len(x), color="black", lw=2,
                                    label=f"rest of local sample (N={len(x):,})")
    for s in STRIPS:
        x = np.sort(mh[masks[s]])
        ax2.plot(x, np.arange(1, len(x) + 1) / len(x), color=STRIP_COLORS[s], lw=2,
                 label=f"{s} (N={len(x):,}); KS vs rest p={fmt_p(rsel[s]['KS_MH_vs_bulk_p'])}")
    ax2.set_xlim(-1.6, 0.7); ax2.set_xlabel("[M/H]"); ax2.set_ylabel("cumulative fraction")
    ax2.set_title("[M/H] CDFs: both strips are more metal-POOR than the bulk,\n"
                  "as expected for slower-rotating (thick-disk-richer) stars;\n"
                  "a metallicity shift alone does NOT indicate accretion", fontsize=9)
    ax2.legend(fontsize=7.5, loc="upper left")

    edges = np.arange(-290, -59, 10); cen = 0.5 * (edges[:-1] + edges[1:])
    idx = np.digitize(vphi, edges) - 1
    prof = []
    for i in range(len(cen)):
        s_ = idx == i
        if s_.sum() < 30:
            prof.append((cen[i], s_.sum(), np.nan, np.nan, np.nan, np.nan)); continue
        prof.append((cen[i], s_.sum(), np.median(mh[s_]), 1.253 * mh[s_].std() / np.sqrt(s_.sum()),
                     res[s_].mean(), res[s_].std() / np.sqrt(s_.sum())))
    prof = np.array(prof, dtype=float)
    ax3.errorbar(prof[:, 0], prof[:, 4], yerr=prof[:, 5], color="darkgreen", marker="o", ms=4, lw=1.4,
                 label="mean $\\Delta$[$\\alpha$/Fe] at fixed ([M/H], log g)", zorder=3)
    ax3.axhline(0, color="gray", lw=0.8)
    for s in STRIPS:
        ax3.axvspan(*STRIPS[s], color=STRIP_COLORS[s], alpha=0.15,
                    label=f"{s}: strip$-$interp = {rsel[s]['dA_strip_minus_interp']:+.3f}"
                          f"$\\pm${rsel[s]['dA_strip_minus_interp_err']:.3f}")
    ax3.set_xlabel("$v_\\phi$ [km/s] (negative = prograde; 10 km/s bins)")
    ax3.set_ylabel("$\\Delta$[$\\alpha$/Fe] vs local track (dex)", color="darkgreen")
    ax3b = ax3.twinx()
    ax3b.errorbar(prof[:, 0], prof[:, 2], yerr=prof[:, 3], color="purple", marker="s", ms=3, lw=1.0, alpha=0.6)
    ax3b.set_ylabel("median [M/H]", color="purple")
    ax3.set_title("Either strip a LOCAL chemical anomaly, or part of a smooth trend?\n"
                  "accretion predicts a localized DIP (alpha-poor) in green inside a shaded band", fontsize=9.5)
    ax3.legend(fontsize=7.5, loc="lower left")

    fig.suptitle("Arcturus-group chemistry test (accretion hypothesis, Navarro, Helmi & Freeman 2004): "
                 "do stars in either Arcturus kinematic strip sit LOW in [$\\alpha$/Fe] at fixed [M/H] and log g?",
                 fontsize=11.5)
    out_path = os.path.join(OUT_DIR, "20_arcturus_chemistry_test.png")
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nSaved {os.path.normpath(out_path)}")
    print("vphi profile (centre, N, median MH, mean dAlpha +- err):")
    for p in prof:
        print(f"  {p[0]:6.0f} {int(p[1]):7d} {p[2]:+.3f} {p[4]:+.4f} +- {p[5]:.4f}")


if __name__ == "__main__":
    main()
