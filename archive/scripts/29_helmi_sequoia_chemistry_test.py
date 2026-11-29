"""
Phase 5d - Chemistry follow-up of the two "bonus" halo candidates from 25

25_ges_wide_velocity_space.py flagged, in the r_cyl_sun_pc<500pc sample (project
sign convention: vphi NEGATIVE = prograde, disk at -230 km/s):
  (1) Helmi-streams-like clump: vphi in (-200,-140) & vz in (-320,-240)
      -> 30 stars, vs 4 in the mirror box vz in (+240,+320).
      Literature (Helmi+1999; Koppelman+2019b): prograde, |vz|~250-300,
      vz-asymmetric, metal-poor accreted debris, [Fe/H] ~ -2.0 to -1.0.
  (2) Strongly retrograde halo: vphi > +100 -> 781 stars (all automatically
      Toomre-halo since |v - v_disk| > 330). Candidate Sequoia
      (Myeong+2019: very retrograde, high energy, [Fe/H] ~ -1.5 to -2.5) and/or
      Thamnos (Koppelman+2019a: mildly retrograde, LOW energy, low eccentricity).

Exact selections are copied from script 25 (lines with `clump`, `mirror`,
`vphi > 100`). A wider Helmi-like variant (25's `hs` box: vphi in
(-230,-120), |vz| > 200) is also tested to buy some statistics.

Join, Recio-Blanco+2023 quality flags, and the "alpha residual at fixed
([M/H], logg) relative to the NATIVE-DISK track" method are copied from
26_ges_chemistry_test.py (which itself copies 24). As in 26, the residual track
is built from the disk reference only (|v - v_disk| < 210).

Extra reference added here (because 26 showed the disk track is thin and
possibly halo-contaminated at [M/H] < -1): the radially hot GES sample from 26
(vphi in (-70,50), |vR| > 150), i.e. a CONFIRMED accreted population measured
with the same pipeline. "Looks like GES" vs "looks like disk" is a more
informative comparison for metal-poor stars than disk alone.

Retrograde sub-structure: split by vphi (Lz proxy; R ~ 8.1 kpc so vphi=+190
<-> Lz ~ -1540 kpc km/s, roughly the Sequoia/Thamnos boundary in Koppelman+19a
/ Myeong+19) and by an orbital-energy proxy E = v^2/2 + Phi, Phi a flattened
log potential (v0=230, q=0.9). Only the energy RANKING within this local
sample matters (median split), not absolute E.

Values are raw (uncalibrated) GSP-Spec, unweighted, as in 24/26.

Run:
    python scripts/29_helmi_sequoia_chemistry_test.py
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
LOCAL_VCIRC = -230.0          # from 25
TOOMRE_HALO_CUT = 210.0       # from 25
GES_BOX = (-70.0, 50.0)       # from 25/26
HOT_VR = 150.0                # from 26
SEQ_THAM_SPLIT = 190.0        # vphi split for the retrograde sample (see docstring)
V0, Q_FLAT = 230.0, 0.9
MAX_HALF_ERR = 0.2
GIANT_LOGG = 3.5
MH_BINS = np.arange(-2.5, 1.01, 0.1)
LOGG_BINS = np.arange(0.0, 5.51, 0.5)
WINDOWS = {"MP(-1.5,-0.5)": (-1.5, -0.5), "VMP(-2.0,-1.0)": (-2.0, -1.0)}
LOW_ALPHA_DELTA = -0.10
ROBUST_MH = (-2.1, -0.4)      # [M/H] range spanned by the retrograde stars; used for the robust/plot alpha test
RNG = np.random.default_rng(0)


# --- copied from 26_ges_chemistry_test.py (load adds R) ---
def flag_digits(flags: pd.Series) -> np.ndarray:
    s = flags.astype(str).str.pad(41, side="right", fillchar="9").str[:13]
    buf = "".join(s.tolist()).encode("ascii")
    return (np.frombuffer(buf, dtype=np.uint8).reshape(-1, 13) - ord("0")).astype(np.int8)


def load() -> pd.DataFrame:
    kin = pd.read_parquet(PROCESSED_DIR, columns=["source_id", "vR", "vphi", "vz", "R", "z", "r_cyl_sun_pc",
                                                  "phot_g_mean_mag", "bp_rp"])
    kin = kin[kin["r_cyl_sun_pc"] < LOCAL_RADIUS_PC].reset_index(drop=True)
    chem = pd.read_parquet(CHEM_DIR).drop_duplicates("source_id")
    return kin.merge(chem, on="source_id", how="left", indicator=True)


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


def running_median(x, y, bins, min_n=20):
    idx = np.digitize(x, bins) - 1
    med = np.full(len(bins) - 1, np.nan)
    for i in range(len(bins) - 1):
        sel = idx == i
        if sel.sum() >= min_n:
            med[i] = np.median(y[sel])
    return med


def alpha_residual(mh, logg, af, ref):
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
    if len(x) > 5000:  # change vs 26: analytic SE for large reference samples (bootstrap of ~8e5 stars is slow)
        return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))
    bs = RNG.choice(x, size=(n, len(x)), replace=True).mean(axis=1)
    return float(x.mean()), float(bs.std())
# --- end copy ---


def selections(vR, vphi, vz, R, z):
    """Candidate and reference masks, exactly as defined in 25/26."""
    v_rel = np.sqrt(vR ** 2 + (vphi - LOCAL_VCIRC) ** 2 + vz ** 2)
    halo = v_rel > TOOMRE_HALO_CUT
    clump = (vphi > -200) & (vphi < -140) & (vz < -240) & (vz > -320)
    mirror = (vphi > -200) & (vphi < -140) & (vz > 240) & (vz < 320)
    hs = (vphi > -230) & (vphi < -120)
    retro = vphi > 100
    E = 0.5 * (vR ** 2 + vphi ** 2 + vz ** 2) + 0.5 * V0 ** 2 * np.log(R ** 2 + (z / Q_FLAT) ** 2)
    ges_hot = (vphi > GES_BOX[0]) & (vphi < GES_BOX[1]) & (np.abs(vR) > HOT_VR)
    sel = {
        "Helmi clump (25 exact)": clump,
        "Helmi mirror vz>0 (25 exact)": mirror,
        "Helmi-wide vz<-200": hs & (vz < -200),
        "Helmi-wide vz>+200": hs & (vz > 200),
        "Retro vphi>+100 (25 exact)": retro,
        f"Retro +100<vphi<+{SEQ_THAM_SPLIT:.0f} (Thamnos-like Lz)": retro & (vphi < SEQ_THAM_SPLIT),
        f"Retro vphi>+{SEQ_THAM_SPLIT:.0f} (Sequoia-like Lz)": retro & (vphi >= SEQ_THAM_SPLIT),
    }
    return halo, sel, E, ges_hot


def compare(label, mh, af, res, a, ref, ref_name, out):
    row = {"subset": label, "ref": ref_name, "N": int(a.sum()), "N_ref": int(ref.sum())}
    if a.sum() < 3:
        out.append(row); return row
    q = np.percentile(mh[a], [16, 50, 84])
    row.update(MH16=q[0], MH50=q[1], MH84=q[2], MH50_ref=np.median(mh[ref]))
    row["frac_MH<-1.0"] = (mh[a] < -1.0).mean(); row["frac_MH<-1.0_ref"] = (mh[ref] < -1.0).mean()
    ks = stats.ks_2samp(mh[a], mh[ref]); row["KS_MH_D"] = ks.statistic; row["KS_MH_p"] = ks.pvalue
    row["med_aFe"] = np.median(af[a]); row["med_aFe_ref"] = np.median(af[ref])
    m, e = boot_mean(res[a]); mr, er = boot_mean(res[ref])
    row["dA"] = m; row["dA_err"] = e; row["dA_ref"] = mr; row["dA_ref_err"] = er
    row["dA_minus_ref"] = m - mr; row["dA_minus_ref_err"] = np.hypot(e, er)
    row["KS_dA_p"] = stats.ks_2samp(res[a], res[ref]).pvalue
    for wn, (lo, hi) in WINDOWS.items():
        w = (mh > lo) & (mh < hi)
        aw, rw = a & w, ref & w
        row[f"N_{wn}"] = int(aw.sum()); row[f"N_ref_{wn}"] = int(rw.sum())
        if aw.sum() >= 3 and rw.sum() >= 5:
            m, e = boot_mean(res[aw]); mr, er = boot_mean(res[rw])
            row[f"dA_{wn}"] = m; row[f"dA_{wn}_err"] = e; row[f"dA_ref_{wn}"] = mr
            row[f"dA_minus_ref_{wn}"] = m - mr; row[f"dA_minus_ref_{wn}_err"] = np.hypot(e, er)
            row[f"KS_dA_{wn}_p"] = stats.ks_2samp(res[aw], res[rw]).pvalue
            la, lr = int((res[aw] < LOW_ALPHA_DELTA).sum()), int((res[rw] < LOW_ALPHA_DELTA).sum())
            row[f"lowA_frac_{wn}"] = la / aw.sum(); row[f"lowA_frac_ref_{wn}"] = lr / rw.sum()
            row[f"Fisher_lowA_{wn}_p1"] = stats.fisher_exact([[la, aw.sum() - la], [lr, rw.sum() - lr]],
                                                             alternative="greater").pvalue
    out.append(row)
    return row


def main():
    df = load()
    has, good, strict = quality_masks(df)
    vR, vphi, vz = df["vR"].to_numpy(), df["vphi"].to_numpy(), df["vz"].to_numpy()
    R, z = df["R"].to_numpy(), df["z"].to_numpy()
    halo_all, sel_all, E_all, ges_all = selections(vR, vphi, vz, R, z)
    print(f"Local sample (r_cyl<500pc): {len(df):,}; any GSP-Spec: {has.sum():,} ({100*has.mean():.1f}%); "
          f"good: {good.sum():,} ({100*good.mean():.1f}%); strict: {strict.sum():,}")
    print("\nSample sizes: raw candidates -> any GSP-Spec value -> good quality -> strict")
    for name, m in list(sel_all.items()) + [("GES hot reference", ges_all)]:
        print(f"  {name:48s} {m.sum():6,} -> {(m & has).sum():5,} -> {(m & good).sum():5,} -> "
              f"{(m & strict).sum():5,}   (good coverage {100*(m & good).sum()/max(m.sum(),1):.1f}%)")
    retro_all = sel_all["Retro vphi>+100 (25 exact)"]
    print(f"\nRetro candidate: median G = {np.median(df['phot_g_mean_mag'][retro_all]):.2f} (all) vs "
          f"{np.median(df['phot_g_mean_mag'][retro_all & good]):.2f} (good-chem); "
          f"sample overall {np.nanmedian(df['phot_g_mean_mag']):.2f}")
    # Why is chemistry coverage so low for the retrograde stars? Which flags fail among those WITH GSP-Spec?
    m = retro_all & has
    fd = flag_digits(df.loc[m, "flags_gspspec"])
    names = ["vbroadT", "vbroadG", "vbroadM", "vradT", "vradG", "vradM", "fluxNoise", "extrapol",
             "negFlux", "nanFlux", "emission", "nullFluxErr", "KMgiantPar"]
    bad = np.concatenate([(fd[:, :8] > 1), (fd[:, 8:13] != 0)], axis=1)
    mh_err = 0.5 * (df.loc[m, "mh_gspspec_upper"] - df.loc[m, "mh_gspspec_lower"])
    a_err = 0.5 * (df.loc[m, "alphafe_gspspec_upper"] - df.loc[m, "alphafe_gspspec_lower"])
    print(f"Retro stars with GSP-Spec (N={m.sum()}): fraction failing each flag: " +
          ", ".join(f"{n}={bad[:, i].mean():.2f}" for i, n in enumerate(names) if bad[:, i].mean() > 0.05) +
          f"; alphafe null: {df.loc[m, 'alphafe_gspspec'].isna().mean():.2f}; "
          f"mh_err>=0.2: {(mh_err >= MAX_HALF_ERR).mean():.2f}; aFe_err>=0.2: {(a_err >= MAX_HALF_ERR).mean():.2f}")
    Emed_all = np.median(E_all[retro_all])

    rows = []
    store = {}
    for vname, qm in {"good": good, "strict": strict}.items():
        d = df[qm].reset_index(drop=True)
        dvR, dvphi, dvz = d["vR"].to_numpy(), d["vphi"].to_numpy(), d["vz"].to_numpy()
        mh, af, logg = d["mh_gspspec"].to_numpy(), d["alphafe_gspspec"].to_numpy(), d["logg_gspspec"].to_numpy()
        halo, sel, E, ges_hot = selections(dvR, dvphi, dvz, d["R"].to_numpy(), d["z"].to_numpy())
        retro = sel["Retro vphi>+100 (25 exact)"]
        # energy split uses the median E of the FULL (kinematic) retrograde sample
        sel["Retro, E < median (low-E, Thamnos-like)"] = retro & (E < Emed_all)
        sel["Retro, E > median (high-E, Sequoia-like)"] = retro & (E >= Emed_all)
        sel["Retro, |vR|<150 (low-ecc)"] = retro & (np.abs(dvR) < 150)
        sel["Retro, |vR|>150 (high-ecc)"] = retro & (np.abs(dvR) >= 150)
        disk = ~halo
        res = alpha_residual(mh, logg, af, disk)
        store[vname] = dict(d=d, mh=mh, af=af, logg=logg, res=res, disk=disk, sel=sel, ges=ges_hot, E=E)
        for sname, s in sel.items():
            for sub, sm in {"all": np.ones(len(d), bool), "giants": logg < GIANT_LOGG}.items():
                compare(f"{sname}/{vname}/{sub}", mh, af, res, s & sm, disk & sm, "disk", rows)
                compare(f"{sname}/{vname}/{sub}", mh, af, res, s & sm, ges_hot & sm, "GES_hot", rows)
        if vname == "good":
            print("\nCandidate stars with good chemistry (individual values):")
            for nm in ["Helmi clump (25 exact)", "Helmi mirror vz>0 (25 exact)", "Helmi-wide vz>+200",
                       "Retro vphi>+100 (25 exact)"]:
                for i in np.where(sel[nm])[0]:
                    print(f"  {nm:30s} id={d['source_id'][i]} vphi={dvphi[i]:+.0f} vz={dvz[i]:+.0f} "
                          f"[M/H]={mh[i]:+.2f} [a/Fe]={af[i]:+.2f} logg={logg[i]:.2f} dA={res[i]:+.3f}")
            print(f"\nGiant fraction: retro {np.mean(logg[retro] < GIANT_LOGG)*100:.0f}%, GES hot "
                  f"{np.mean(logg[ges_hot] < GIANT_LOGG)*100:.0f}%, disk {np.mean(logg[disk] < GIANT_LOGG)*100:.0f}%")
            print("[M/H] histogram, retro vphi>+100 (good):")
            h, e = np.histogram(mh[retro], bins=np.arange(-2.5, 0.76, 0.25))
            for i in range(len(h)):
                print(f"  {e[i]:+.2f}..{e[i+1]:+.2f}: {h[i]:4d}")

    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(OUT_DIR, "29_helmi_sequoia_chemistry_test_table.csv"), index=False)
    pd.set_option("display.width", 400); pd.set_option("display.max_columns", 60)
    cols = ["subset", "ref", "N", "N_ref", "MH16", "MH50", "MH84", "MH50_ref", "frac_MH<-1.0", "frac_MH<-1.0_ref",
            "KS_MH_D", "KS_MH_p", "med_aFe", "med_aFe_ref", "dA", "dA_err", "dA_minus_ref", "dA_minus_ref_err",
            "KS_dA_p"]
    print("\nComparison table. dA = [alpha/Fe] residual vs NATIVE-DISK track at same ([M/H],logg); "
          "NEGATIVE = alpha-poor = accretion prediction. dA_minus_ref = candidate minus reference.")
    print(tab[cols].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    for wn in WINDOWS:
        wc = ["subset", "ref", f"N_{wn}", f"N_ref_{wn}", f"dA_{wn}", f"dA_{wn}_err", f"dA_ref_{wn}",
              f"dA_minus_ref_{wn}", f"dA_minus_ref_{wn}_err", f"KS_dA_{wn}_p", f"lowA_frac_{wn}",
              f"lowA_frac_ref_{wn}", f"Fisher_lowA_{wn}_p1"]
        wc = [c for c in wc if c in tab.columns]
        print(f"\nMetallicity-matched alpha test, window {wn}:")
        print(tab[wc].to_string(index=False, float_format=lambda x: f"{x:.3g}"))

    # ---------- binned medians ----------
    s = store["good"]
    mh, af, res, disk, sel, ges = s["mh"], s["af"], s["res"], s["disk"], s["sel"], s["ges"]
    retro = sel["Retro vphi>+100 (25 exact)"]
    print("\nBinned median [a/Fe] (good): [M/H] bin | disk N, med | GES-hot N, med | retro N, med")
    for lo in np.arange(-2.25, 0.26, 0.25):
        b = (mh >= lo) & (mh < lo + 0.25)
        f = lambda m: (int(m.sum()), np.median(af[m]) if m.sum() >= 5 else np.nan)
        nd, ad = f(b & disk); ng, ag = f(b & ges); nr, ar = f(b & retro)
        print(f"  {lo:+.2f}: {nd:7d} {ad:+.3f} | {ng:4d} {ag:+.3f} | {nr:4d} {ar:+.3f}")

    # ---------- robust (median / rank) versions: N is tiny and a few stars sit at [a/Fe]~-0.4 ----------
    logg = s["logg"]
    edge = logg > 5.4   # GSP-Spec grid edge (logg_max ~5.5): solutions pinned there are suspect
    print(f"\nROBUST alpha test (good). Reference stars restricted to the same [M/H] range as the candidate "
          f"({ROBUST_MH[0]}<[M/H]<{ROBUST_MH[1]}). Median dA with 2000-bootstrap 68% CI; Mann-Whitney 1-sided "
          f"(candidate MORE alpha-poor).")
    win = (mh > ROBUST_MH[0]) & (mh < ROBUST_MH[1])
    for clean in (False, True):
        ok = ~edge if clean else np.ones(len(mh), bool)
        tag = "excl. logg>5.4 grid-edge" if clean else "all good"
        for cname, cm in [("retro vphi>+100", retro), ("retro giants", retro & (logg < GIANT_LOGG)),
                          ("GES hot", ges)]:
            a = cm & ok & win
            if a.sum() < 3:
                continue
            x = res[a]
            bs = np.median(RNG.choice(x, size=(2000, len(x)), replace=True), axis=1)
            line = (f"  [{tag}] {cname:16s} N={a.sum():3d} median dA={np.median(x):+.3f} "
                    f"[{np.percentile(bs, 16):+.3f},{np.percentile(bs, 84):+.3f}] mean={x.mean():+.3f}; "
                    f"frac dA<-0.10: {(x < LOW_ALPHA_DELTA).mean():.2f}")
            for rname, rm in [("disk", disk), ("GES", ges)]:
                r = rm & ok & win & ~cm
                if r.sum() >= 5 and rname != cname.split()[0]:
                    p = stats.mannwhitneyu(x, res[r], alternative="less").pvalue
                    line += f" | vs {rname} (N={r.sum():,}, median {np.median(res[r]):+.3f}) MW p={p:.3f}"
            print(line)

    # ---------- figure: retrograde candidate (Helmi has too few stars; overplotted for reference only) ----------
    tham = sel[f"Retro +100<vphi<+{SEQ_THAM_SPLIT:.0f} (Thamnos-like Lz)"]
    seq = sel[f"Retro vphi>+{SEQ_THAM_SPLIT:.0f} (Sequoia-like Lz)"]
    helmi = sel["Helmi clump (25 exact)"]
    fig = plt.figure(figsize=(19, 6.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1.1], wspace=0.30)
    ax = fig.add_subplot(gs[0]); ax2 = fig.add_subplot(gs[1]); ax3 = fig.add_subplot(gs[2])

    H, xe, ye = np.histogram2d(mh[disk], af[disk], bins=[160, 60], range=[[-2.4, 0.8], [-0.4, 0.8]])
    ax.imshow(np.log10(H.T + 1), origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], aspect="auto", cmap="Greys")
    ax.scatter(mh[ges], af[ges], s=8, c="deepskyblue", alpha=0.45, lw=0,
               label=f"GES hot reference (26), N={ges.sum():,}")
    ax.scatter(mh[tham], af[tham], s=22, c="darkorange", alpha=0.85, lw=0.3, edgecolor="k",
               label=f"retro +100<$v_\\phi$<+{SEQ_THAM_SPLIT:.0f} (Thamnos-like $L_z$), N={tham.sum()}")
    ax.scatter(mh[seq], af[seq], s=30, c="crimson", marker="D", alpha=0.9, lw=0.3, edgecolor="k",
               label=f"retro $v_\\phi$>+{SEQ_THAM_SPLIT:.0f} (Sequoia-like $L_z$), N={seq.sum()}")
    if helmi.sum():
        ax.scatter(mh[helmi], af[helmi], s=80, marker="*", c="magenta", lw=0.5, edgecolor="k",
                   label=f"Helmi clump (25), N={helmi.sum()} -- too few to test")
    c = 0.5 * (MH_BINS[:-1] + MH_BINS[1:])
    ax.plot(c, running_median(mh[disk], af[disk], MH_BINS), color="black", lw=2.4, label="median: disk reference")
    ax.plot(c, running_median(mh[ges], af[ges], MH_BINS, min_n=10), color="deepskyblue", lw=2.2,
            label="median: GES hot")
    ax.axhline(-0.4, color="purple", ls=":", lw=0.8)
    ax.text(0.75, -0.43, "[α/Fe]=-0.4: approx. lower edge of GSP-Spec model grid", color="purple", fontsize=7, ha="right")
    ax.set_xlim(-2.4, 0.8); ax.set_ylim(-0.46, 0.8)
    ax.set_xlabel("[M/H] (GSP-Spec, uncalibrated)"); ax.set_ylabel("[$\\alpha$/Fe] (GSP-Spec, uncalibrated)")
    ax.set_title(f"[$\\alpha$/Fe] vs [M/H], local r<500pc, quality-cut GSP-Spec\n"
                 f"grey = disk reference |v$-$v$_{{disk}}$|<210 (N={disk.sum():,}, log density)", fontsize=10)
    ax.legend(loc="upper right", fontsize=7.2, markerscale=1.3, framealpha=0.9)

    fmt_p = lambda p: "<1e-300" if p < 1e-300 else f"{p:.1e}"
    rr = next(r for r in rows if r["subset"] == "Retro vphi>+100 (25 exact)/good/all" and r["ref"] == "disk")
    rg = next(r for r in rows if r["subset"] == "Retro vphi>+100 (25 exact)/good/all" and r["ref"] == "GES_hot")
    for m, col, lab in [(disk, "black", f"disk reference (N={disk.sum():,})"),
                        (ges, "deepskyblue", f"GES hot (N={ges.sum():,})"),
                        (retro, "darkorange", f"retro vphi>+100 (N={retro.sum()}); KS vs disk p={fmt_p(rr['KS_MH_p'])},"
                                              f"\n   vs GES p={fmt_p(rg['KS_MH_p'])}"),
                        (tham, "goldenrod", f"  Thamnos-like Lz (N={tham.sum()})"),
                        (seq, "crimson", f"  Sequoia-like Lz (N={seq.sum()})")]:
        if m.sum() == 0:
            continue
        x = np.sort(mh[m]); ax2.plot(x, np.arange(1, len(x) + 1) / len(x), color=col, lw=2,
                                     ls="--" if col in ("goldenrod", "crimson") else "-", label=lab)
    ax2.axvspan(-2.5, -1.5, color="crimson", alpha=0.08, label="lit. Sequoia [Fe/H] range")
    ax2.set_xlim(-2.4, 0.7); ax2.set_xlabel("[M/H]"); ax2.set_ylabel("cumulative fraction")
    ax2.set_title(f"[M/H] CDFs. Median: disk {rr['MH50_ref']:+.2f}, GES hot {rg['MH50_ref']:+.2f}, "
                  f"retro {rr['MH50']:+.2f}", fontsize=9.5)
    ax2.legend(fontsize=7.2, loc="upper left")

    lo, hi = ROBUST_MH
    w = (mh > lo) & (mh < hi)
    bins = np.arange(-1.0, 0.41, 0.05)
    for m, col, lab in [(disk & w, "black", "disk ref"), (ges & w, "deepskyblue", "GES hot"),
                        (retro & w, "darkorange", "retro vphi>+100")]:
        if m.sum() < 5:
            continue
        mm, ee = boot_mean(res[m])
        ax3.hist(res[m], bins=bins, density=True, histtype="step", lw=2, color=col,
                 label=f"{lab}: N={m.sum():,}, median={np.median(res[m]):+.3f}, mean={mm:+.3f}$\\pm${ee:.3f}")
    for i in np.where(retro & w)[0]:
        ax3.plot(res[i], -0.15, "|", color="crimson" if logg[i] > 5.4 else "darkorange", ms=12, mew=2)
    ax3.text(-0.98, -0.45, "ticks = individual retro stars (red = logg at GSP-Spec grid edge)", fontsize=7)
    ax3.axvline(0, color="gray", lw=0.8)
    ax3.axvline(LOW_ALPHA_DELTA, color="purple", ls=":", lw=1, label=f"'alpha-poor' threshold {LOW_ALPHA_DELTA}")
    ax3.set_xlabel("$\\Delta$[$\\alpha$/Fe] vs native-disk track at same ([M/H], log g) (dex)")
    ax3.set_ylabel("density")
    ax3.set_title(f"Metallicity-matched alpha test, {lo}<[M/H]<{hi}\n"
                  "accretion prediction: distribution shifted LEFT (alpha-poor)", fontsize=9.5)
    ax3.set_ylim(-0.6, None)
    ax3.legend(fontsize=7.5, loc="upper left")

    fig.suptitle("Retrograde halo (vphi>+100, Sequoia/Thamnos candidate from 25) chemistry vs native disk and GES; "
                 f"Helmi-streams clump (30 stars) has {helmi.sum()} quality-cut stars -> untestable", fontsize=11.5)
    out_path = os.path.join(OUT_DIR, "29_helmi_sequoia_chemistry_test.png")
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nSaved {os.path.normpath(out_path)}")


if __name__ == "__main__":
    main()
