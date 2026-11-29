"""Flowchart step 26 (local track): pre-registered windows + measured sensitivity.

Question: how big must a moving group be before the local-shuffle test (scheme E
of script 27, width 15 km/s) can tell it apart from what this map produces
anyway?  And what does each literature window show when it is fixed in advance?

Why this design (no mock):
  Script 27 showed the test is limited by a systematic bias of a few percent
  (curvature of the disk distribution), and every attempt to subtract that bias
  with a smooth mock mostly measured how badly the mock fits.  Here the bias is
  measured empirically instead, from the data themselves:
    1. FLOOR.  Fractional aperture excess frac = S_obs / <S_null> - 1 in many
       control windows (r = 8 km/s on an 8 km/s grid) away from every
       pre-registered window.  Their distribution is "what a random window in
       this map shows": test bias + noise + any unknown real structure, so it is
       a conservative floor.
    2. PRE-REGISTERED TEST.  frac in each literature window
       (config/apertures_local_preregistered.json, frozen before this run),
       ranked against the control distribution -> empirical p-value.
    3. INJECTION-RECOVERY.  Add a Gaussian clump (sigma 4 or 8 km/s) of known
       size at each window, rerun the full null (clump stars get shuffled too,
       as real members would), and record the response
       delta(f) = frac(with clump) - frac(without).  f is the clump weight that
       lands inside the window, as a fraction of the window's real weighted count.
       Detection rule (nulltest.calib_limits): f_sens = smallest f with
       delta(f) >= floor95 - median of the controls of similar density.
  Clumps are injected several at a time, >= 45 km/s apart, far beyond the 15 km/s
  shuffle scale, so they do not interact.

Run:
    py scripts/39_injection_recovery_local.py          # full run (~30-45 min)
    QUICK=1 py scripts/39_injection_recovery_local.py  # smoke test, few nulls
"""
import json
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import nulltest as nt

QUICK = bool(os.environ.get("QUICK"))
SAMPLE = os.environ.get("SAMPLE", "all")   # all | cold | lowalpha (see sample_select.py)
SUF = "" if SAMPLE == "all" else f"_{SAMPLE}"
SAMPLE_TAG = "" if SAMPLE == "all" else f"[Stichprobe: {SAMPLE}] "
N_BASE = 20 if QUICK else 100   # aperture noise is <1% even at 6 nulls (pure-noise z 9-170); bias, not noise, limits
N_INJ = 6 if QUICK else 20
SIGMAS = (4.0,) if QUICK else (4.0, 8.0)
FRACS = (0.1, 0.4) if QUICK else (0.05, 0.1, 0.2, 0.3, 0.5, 0.8)
WIDTH = 15.0
R_AP = 8.0
CTRL_STEP = 8.0
CTRL_EXCLUDE = 20.0
MIN_SEP = 45.0
N_CTRL_INJ = 4
SEED = 39

TAG = "quick" if QUICK else "full"
OUT_PNG = os.path.join(nt.OUT_DIR, f"39_injection_recovery_local{'_quick' if QUICK else ''}{SUF}.png")
OUT_JSON = os.path.join(nt.OUT_DIR, f"39_injection_recovery_local_{TAG}{SUF}.json")
OUT_LOG = os.path.join(nt.OUT_DIR, f"39_injection_recovery_local_{TAG}{SUF}_log.txt")
LOG = []


def log(msg):
    print(msg, flush=True)
    LOG.append(msg)


def ap_frac(S, mu, m):
    return S[m].sum() / mu[m].sum() - 1.0


def valid_window(mu, m):
    # mean over the window, not every bin: edge windows (Arcturus) otherwise drop out
    return m.any() and mu[m].mean() >= nt.MIN_NULL_MEAN


def main():
    t0 = time.time()
    windows, frozen = nt.load_windows()
    windows = [{"name": w["name"], "x": w["x"], "y": w["y"]} for w in windows]
    log(f"Pre-registered windows frozen on {frozen}: " + ", ".join(f"{w['name']} ({w['x']:.0f},{w['y']:.0f})" for w in windows))
    if SAMPLE == "all":
        df = nt.load_local_sample()
    else:
        import sample_select
        df = sample_select.load_local(SAMPLE)
    vphi, vR, r = df["vphi"].to_numpy(), df["vR"].to_numpy(), df["r_cyl_sun_pc"].to_numpy()
    del df
    w = nt.completeness_weights(r)
    shell = nt.shell_index(r)
    log(f"Local sample: {len(vphi):,} stars, loaded in {time.time() - t0:.0f}s. "
        f"Nulls: base {N_BASE}, per injection {N_INJ}; shuffle width {WIDTH} km/s; window r={R_AP} km/s")
    rng = np.random.default_rng(SEED)

    # ---------------- baseline
    S0 = nt.smooth(nt.weighted_hist(vphi, vR, w))
    wmasks = [nt.aperture_mask(wd["x"], wd["y"], R_AP) for wd in windows]
    t1 = time.time()
    mu0, _, apn = nt.null_ensemble(nt.LocalShuffler(shell, vphi, vR, w, WIDTH), N_BASE, rng, wmasks)
    log(f"Baseline nulls: {time.time() - t1:.0f}s ({(time.time() - t1) / N_BASE:.2f}s each)")

    # ---------------- control windows -> floor
    ctrl = []
    for x in np.arange(nt.VPHI_RANGE[0] + 12, nt.VPHI_RANGE[1] - 12 + 1e-9, CTRL_STEP):
        for y in np.arange(nt.VR_RANGE[0] + 12, nt.VR_RANGE[1] - 12 + 1e-9, CTRL_STEP):
            if min(np.hypot(x - wd["x"], y - wd["y"]) for wd in windows) < CTRL_EXCLUDE:
                continue
            m = nt.aperture_mask(x, y, R_AP)
            if valid_window(mu0, m):
                ctrl.append({"x": float(x), "y": float(y), "frac": float(ap_frac(S0, mu0, m)),
                             "logmu": float(np.log10(mu0[m].mean()))})
    cf = np.array([c["frac"] for c in ctrl])
    floor95, floor99 = np.percentile(cf, 95), np.percentile(cf, 99)
    log(f"Control windows: {len(ctrl)}; frac median {np.median(cf)*100:+.1f}%, "
        f"5-95% [{np.percentile(cf,5)*100:+.1f}, {floor95*100:+.1f}]%, 99%: {floor99*100:+.1f}%")

    # ---------------- pre-registered test
    log("Pre-registered windows (frac vs control floor, empirical p = share of control windows at least as high):")
    for wd, m, j in zip(windows, wmasks, range(len(windows))):
        if not valid_window(mu0, m):
            wd["valid"] = False
            log(f"  {wd['name']:20s} outside the reliable map area -> skipped")
            continue
        wd["valid"] = True
        wd["frac0"] = float(ap_frac(S0, mu0, m))
        wd["logmu"] = float(np.log10(mu0[m].mean()))
        wd["floor95"], sel = nt.local_floor(ctrl, wd["logmu"])
        wd["p"] = nt.p_emp(wd["frac0"], sel)
        wd["p_all"] = nt.p_emp(wd["frac0"], cf)
        nd = apn[:, j]
        wd["z_noise"] = float((S0[m].sum() - nd.mean()) / nd.std())
        log(f"  {wd['name']:20s} frac {wd['frac0']*100:+6.1f}%   p {wd['p']:.3f} vs {len(sel)} controls of similar "
            f"density (floor95 {wd['floor95']*100:+.1f}%; vs all controls p {wd['p_all']:.3f}); pure-noise z {wd['z_noise']:+.0f}")

    # ---------------- injection positions: windows + quiet control windows
    inj_pts = [dict(wd) for wd in windows if wd["valid"]]
    quiet = sorted(ctrl, key=lambda c: abs(c["frac"] - np.median(cf)))[:60]
    chosen = []
    for c in quiet:
        if all(np.hypot(c["x"] - q["x"], c["y"] - q["y"]) >= 40 for q in chosen + inj_pts):
            chosen.append({"name": f"control ({c['x']:.0f},{c['y']:.0f})", "x": c["x"], "y": c["y"],
                           "frac0": c["frac"], "control": True, "logmu": c["logmu"]})
        if len(chosen) == N_CTRL_INJ:
            break
    inj_pts += chosen
    groups = nt.partition(inj_pts, MIN_SEP)
    log(f"Injection points: {len(inj_pts)} in {len(groups)} non-interacting groups; "
        f"{len(SIGMAS)} widths x {len(FRACS)} sizes x {len(groups)} groups x {N_INJ} nulls")

    resp = {p["name"]: {s: [] for s in SIGMAS} for p in inj_pts}
    pmask = {p["name"]: nt.aperture_mask(p["x"], p["y"], R_AP) for p in inj_pts}
    pfrac0 = {p["name"]: p["frac0"] for p in inj_pts}
    n_real = len(vphi)
    for sig in SIGMAS:
        p_in = 1.0 - np.exp(-R_AP ** 2 / (2 * sig ** 2))
        for gi, g in enumerate(groups):
            for f in FRACS:
                t2 = time.time()
                add_x, add_y, add_w, add_s = [], [], [], []
                for p in g:
                    in_ap = np.hypot(vphi - p["x"], vR - p["y"]) < R_AP
                    target = f * w[in_ap].sum() / p_in          # total clump weight
                    k = max(1, int(round(target / w.mean())))
                    donors = rng.integers(0, n_real, k)
                    scale = target / w[donors].sum()             # hit the target weight exactly
                    add_x.append(rng.normal(p["x"], sig, k)); add_y.append(rng.normal(p["y"], sig, k))
                    add_w.append(w[donors] * scale); add_s.append(shell[donors])
                vphi_i = np.concatenate([vphi] + add_x); vR_i = np.concatenate([vR] + add_y)
                w_i = np.concatenate([w] + add_w); sh_i = np.concatenate([shell] + add_s)
                S_i = nt.smooth(nt.weighted_hist(vphi_i, vR_i, w_i))
                mu_i, _, _ = nt.null_ensemble(nt.LocalShuffler(sh_i, vphi_i, vR_i, w_i, WIDTH), N_INJ, rng)
                for p in g:
                    fr = ap_frac(S_i, mu_i, pmask[p["name"]])
                    resp[p["name"]][sig].append(float(fr - pfrac0[p["name"]]))
                log(f"  sigma {sig:.0f}, group {gi + 1}/{len(groups)}, f={f:.2f}: "
                    + ", ".join(f"{p['name']} {resp[p['name']][sig][-1]*100:+.1f}%" for p in g)
                    + f"  [{time.time() - t2:.0f}s]")

    # ---------------- detection limits (nulltest.calib_limits)
    log("Sensitivity f_sens (clump weight inside window / window count): response reaches floor95 - median of "
        "controls of similar density; f_ul = 95 % upper limit for a group in the window:")
    summary = []
    for p in inj_pts:
        _, sel = nt.local_floor(ctrl, p["logmu"])
        lim = {str(s): nt.calib_limits(FRACS, resp[p["name"]][s], p["frac0"], sel) for s in SIGMAS}
        l0 = lim[str(SIGMAS[0])]
        row = {"name": p["name"], "x": p["x"], "y": p["y"], "frac0": p["frac0"], "control": p.get("control", False),
               "p": l0["p"], "floor95": l0["floor"], "median_sel": l0["median"],
               "response": {str(s): resp[p["name"]][s] for s in SIGMAS},
               "f_sens": {k: v["f_sens"] for k, v in lim.items()},
               "f_ul": {k: v["f_ul"] for k, v in lim.items()},
               "recovery": {str(s): [d / f for d, f in zip(resp[p["name"]][s], FRACS)] for s in SIGMAS}}
        summary.append(row)
        log(f"  {p['name']:24s} floor95 {row['floor95']*100:+5.1f}%  median {row['median_sel']*100:+5.1f}%  " + "  ".join(
            f"sigma{s:.0f}: f_sens={'>' + str(FRACS[-1]) if row['f_sens'][str(s)] is None else format(row['f_sens'][str(s)], '.3f')}"
            f" (recovery {np.median(row['recovery'][str(s)])*100:.0f}% of injected)" for s in SIGMAS))
    by_name = {r["name"]: r for r in summary}
    for wd in windows:
        if wd.get("valid"):
            r = by_name[wd["name"]]
            wd.update(median_sel=r["median_sel"], f_sens=r["f_sens"], f_ul=r["f_ul"])

    json.dump({"frozen_on": frozen, "quick": QUICK, "n_base": N_BASE, "n_inj": N_INJ, "width": WIDTH, "r_ap": R_AP,
               "fracs": FRACS, "sigmas": SIGMAS, "floor95": floor95, "floor99": floor99, "control": ctrl,
               "windows": windows, "injection": summary}, open(OUT_JSON, "w", encoding="utf-8"), indent=1)
    plot(S0, mu0, ctrl, cf, floor95, floor99, windows, summary)
    log(f"Total runtime {time.time() - t0:.0f}s. Wrote {OUT_PNG}, {OUT_JSON}")
    open(OUT_LOG, "w", encoding="utf-8").write("\n".join(LOG) + "\n")


def plot(S0, mu0, ctrl, cf, floor95, floor99, windows, summary):
    fig, ax = plt.subplots(2, 2, figsize=(16, 12))
    with np.errstate(divide="ignore", invalid="ignore"):
        fr = S0 / mu0 - 1
    fr[mu0 < nt.MIN_NULL_MEAN] = np.nan
    a = ax[0, 0]
    im = a.imshow(fr.T * 100, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-20, vmax=20,
                  extent=[*nt.VPHI_RANGE, *nt.VR_RANGE])
    fig.colorbar(im, ax=a, label="Überschuss gegenüber Null-Test [%]")
    a.scatter([c["x"] for c in ctrl], [c["y"] for c in ctrl], s=4, c="k", alpha=.35, label="Kontrollfenster")
    for wd in windows:
        a.add_patch(plt.Circle((wd["x"], wd["y"]), R_AP, fill=False, lw=1.6, color="k"))
        a.text(wd["x"], wd["y"] + R_AP + 2, wd["name"], ha="center", fontsize=8)
    a.set_xlabel("$v_\\phi$ [km/s]"); a.set_ylabel("$v_R$ [km/s]")
    a.set_title("a) Karte und vorab festgelegte Fenster (Kreise)")
    a.legend(loc="lower left", fontsize=8)

    a = ax[0, 1]
    a.hist(cf * 100, bins=40, color="0.6")
    a.axvline(floor95 * 100, color="k", ls="--", label=f"95 % der Kontrollfenster ({floor95*100:.1f} %)")
    a.axvline(floor99 * 100, color="k", ls=":", label=f"99 % ({floor99*100:.1f} %)")
    for wd in windows:
        if wd.get("valid"):
            a.axvline(wd["frac0"] * 100, color="C3", lw=1)
            a.text(wd["frac0"] * 100, a.get_ylim()[1] * 0.95, " " + wd["name"], rotation=90, va="top", fontsize=8, color="C3")
    a.set_xlabel("Überschuss im Fenster [%]"); a.set_ylabel("Anzahl Kontrollfenster")
    a.set_title("b) Vorab-Test: Literaturfenster gegen zufällige Fenster")
    a.legend(fontsize=8, loc="center right")

    a = ax[1, 0]
    for i, row in enumerate(summary):
        col = "0.55" if row["control"] else f"C{i % 10}"
        for s, ls in zip(SIGMAS, ("-", "--")):
            a.plot(np.array(FRACS) * 100, np.array(row["response"][str(s)]) * 100, ls, color=col, marker="o", ms=3,
                   label=row["name"] if s == SIGMAS[0] and not row["control"] else None)
    thr = floor95 - float(np.median(cf))
    a.axhline(thr * 100, color="k", ls="--", lw=1, label=f"Schwelle: floor95 - Median ({thr*100:.1f} %)")
    a.plot([0, FRACS[-1] * 100], [0, FRACS[-1] * 100], color="k", lw=.6, alpha=.4)
    a.set_xlabel("eingesetzter Klumpen f [% der Sterne im Fenster]")
    a.set_ylabel("gemessener zusätzlicher Überschuss [%]")
    a.set_title("c) Wie viel vom eingesetzten Klumpen kommt an? (durchgezogen σ=4, gestrichelt σ=8 km/s; grau = Kontrolle)")
    a.legend(fontsize=7, ncol=2)

    a = ax[1, 1]
    names = [r["name"] for r in summary]
    for k, (s, off) in enumerate(zip(SIGMAS, (-0.2, 0.2))):
        vals = [r["f_sens"][str(s)] for r in summary]
        y = [v * 100 if v is not None else FRACS[-1] * 100 * 1.6 for v in vals]
        bars = a.barh(np.arange(len(names)) + off, y, height=0.38, label=f"Klumpenbreite σ={s:.0f} km/s",
                      color=f"C{k}", alpha=.85)
        for b, v in zip(bars, vals):
            if v is None:
                b.set_hatch("//")
    a.set_yticks(np.arange(len(names))); a.set_yticklabels(names, fontsize=8)
    a.set_xscale("log"); a.set_xlabel("nötige Klumpengröße für Empfindlichkeit f_sens [%] (schraffiert: > größter Testwert)")
    a.set_title("d) Empfindlichkeit: ab welcher Größe hebt sich ein Klumpen ab?")
    a.legend(fontsize=8)
    fig.suptitle(SAMPLE_TAG + "Schritt 26 (lokal): vorab festgelegte Fenster und gemessene Empfindlichkeit des lokalen Misch-Tests",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(OUT_PNG, dpi=130)


if __name__ == "__main__":
    main()
