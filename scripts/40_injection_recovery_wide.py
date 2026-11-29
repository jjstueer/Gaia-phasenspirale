"""Flowchart step 26 (wide track, L_z): pre-registered windows + measured sensitivity.

Same analysis as 39_injection_recovery_local.py, but in the wide (Lz, vR) plane
(Galactocentric angular momentum Lz = R * vphi, not the local vphi) with
elliptical windows instead of circular ones.  Grid, sample and windows: wideplane.py.

Question: how big must a moving group be before the wide local-shuffle test
(vR shuffled among stars with similar Lz, then Lz among similar vR) can tell it
apart from what this map produces anyway?  And what does each literature window
show when it is fixed in advance?

Design (see 39 for the reasoning):
  1. FLOOR.  Fractional excess frac = S_obs / <S_null> - 1 in control ellipses
     away from every pre-registered window.
  2. PRE-REGISTERED TEST.  frac in each literature window
     (config/apertures_local_preregistered.json), ranked against the controls.
  3. INJECTION-RECOVERY.  Gaussian clumps (sd 8.122*sigma in Lz, sigma in vR)
     are injected at each window and at quiet control points; the full null is
     rerun, and the response delta(f) = frac(with clump) - frac(without) is
     recorded.  Detection limits via nulltest.calib_limits: f_sens = smallest f
     with delta(f) >= floor95 - median of similar-density controls; f_ul = 95 %
     upper limit for a group sitting in the window.

Run:
    py scripts/40_injection_recovery_wide.py          # full run
    QUICK=1 py scripts/40_injection_recovery_wide.py  # smoke test, few nulls
"""
import json
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np

import nulltest as nt
import wideplane as wp

QUICK = bool(os.environ.get("QUICK"))
N_BASE = 20 if QUICK else 60
N_INJ = 6 if QUICK else 12
SIGMAS = (4.0,) if QUICK else (4.0, 8.0)
FRACS = (0.1, 0.4) if QUICK else (0.05, 0.1, 0.2, 0.3, 0.5, 0.8)
WIDTH_LZ = 120.0
WIDTH_VR = 15.0
MIN_SEP_SCALED = 5.6
CTRL_SPACING = 5.0
N_CTRL_INJ = 4
SEED = 40

TAG = "quick" if QUICK else "full"
OUT_PNG = os.path.join(nt.OUT_DIR, f"40_injection_recovery_wide{'_quick' if QUICK else ''}.png")
OUT_JSON = os.path.join(nt.OUT_DIR, f"40_injection_recovery_wide_{TAG}.json")
OUT_LOG = os.path.join(nt.OUT_DIR, f"40_injection_recovery_wide_{TAG}_log.txt")
LOG = []


def log(msg):
    print(msg, flush=True)
    LOG.append(msg)


def ap_frac(S, mu, m):
    return S[m].sum() / mu[m].sum() - 1.0


def valid_window(mu, m):
    # mean over the window, not every bin: edge windows otherwise drop out
    return m.any() and mu[m].mean() >= nt.MIN_NULL_MEAN


class LocalShufflerWide:
    """Two-step local shuffle in (Lz, vR): vR is permuted among same-stratum stars
    with similar Lz (sigma 120/sqrt2), then Lz among same-stratum stars with similar
    new vR (sigma 15/sqrt2)."""

    def __init__(self, shell, lz, vR, w):
        self.shell = shell.astype(np.float64)
        self.lz, self.vR, self.w = lz, vR, w
        self.sigma_lz = WIDTH_LZ / np.sqrt(2.0)
        self.sigma_vr = WIDTH_VR / np.sqrt(2.0)

    def null_hist(self, rng):
        vR_n = nt.local_permute(self.shell, self.lz, self.vR, self.sigma_lz, rng)
        lz_n = nt.local_permute(self.shell, vR_n, self.lz, self.sigma_vr, rng)
        return wp.weighted_hist(lz_n, vR_n, self.w)


def null_ensemble(shuffler, n_null, rng, masks=()):
    """Mean/std of the smoothed null maps (running sums) and, for each mask, the
    per-null aperture sums.  (Own copy only because the wide grid shape differs from nulltest.)"""
    s1 = np.zeros((wp.BINS_LZ, wp.BINS_VR))
    s2 = np.zeros((wp.BINS_LZ, wp.BINS_VR))
    ap = np.zeros((n_null, len(masks)))
    for k in range(n_null):
        S = nt.smooth(shuffler.null_hist(rng))
        s1 += S
        s2 += S * S
        for j, m in enumerate(masks):
            ap[k, j] = S[m].sum()
    mu = s1 / n_null
    sd = np.sqrt(np.maximum(s2 / n_null - mu * mu, 0.0))
    return mu, sd, ap


def main():
    t0 = time.time()
    windows, frozen = wp.load_windows()
    log(f"Pre-registered windows frozen on {frozen} (Lz0, vR0): "
        + ", ".join(f"{w['name']} ({w['x']:.0f},{w['y']:.0f})" for w in windows))
    lz, vR, shell, w = wp.load_wide_sample()
    log(f"Wide sample: {len(lz):,} stars (7.5 <= R < 8.7 kpc, |z| < 1 kpc, parallax/error > 5), loaded in "
        f"{time.time() - t0:.0f}s. Nulls: base {N_BASE}, per injection {N_INJ}; shuffle widths "
        f"{WIDTH_LZ:.0f} km/s kpc (Lz) and {WIDTH_VR:.0f} km/s (vR); ellipse {wp.LZ_SCALE:.0f} x {wp.VR_SCALE:.0f}")
    rng = np.random.default_rng(SEED)

    # ---------------- baseline
    S0 = nt.smooth(wp.weighted_hist(lz, vR, w))
    wmasks = [wp.ellipse_mask(wd["x"], wd["y"]) for wd in windows]
    t1 = time.time()
    mu0, _, apn = null_ensemble(LocalShufflerWide(shell, lz, vR, w), N_BASE, rng, wmasks)
    log(f"Baseline nulls: {time.time() - t1:.0f}s ({(time.time() - t1) / N_BASE:.2f}s each)")

    # ---------------- control windows -> floor
    ctrl = []
    for x in np.arange(wp.LZ_RANGE[0] + wp.CTRL_MARGIN_LZ, wp.LZ_RANGE[1] - wp.CTRL_MARGIN_LZ + 1e-9, wp.CTRL_STEP_LZ):
        for y in np.arange(wp.VR_RANGE[0] + wp.CTRL_MARGIN_VR, wp.VR_RANGE[1] - wp.CTRL_MARGIN_VR + 1e-9, wp.CTRL_STEP_VR):
            if min(wp.sdist(x, y, wd["x"], wd["y"]) for wd in windows) < wp.CTRL_EXCLUDE:
                continue
            m = wp.ellipse_mask(x, y)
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
        if all(wp.sdist(c["x"], c["y"], q["x"], q["y"]) >= CTRL_SPACING for q in chosen + inj_pts):
            chosen.append({"name": f"control ({c['x']:.0f},{c['y']:.0f})", "x": c["x"], "y": c["y"],
                           "frac0": c["frac"], "control": True, "logmu": c["logmu"]})
        if len(chosen) == N_CTRL_INJ:
            break
    inj_pts += chosen
    groups = nt.partition(inj_pts, MIN_SEP_SCALED, dist=lambda p, q: wp.sdist(p["x"], p["y"], q["x"], q["y"]))
    log(f"Injection points: {len(inj_pts)} in {len(groups)} non-interacting groups; "
        f"{len(SIGMAS)} widths x {len(FRACS)} sizes x {len(groups)} groups x {N_INJ} nulls")

    resp = {p["name"]: {s: [] for s in SIGMAS} for p in inj_pts}
    pmask = {p["name"]: wp.ellipse_mask(p["x"], p["y"]) for p in inj_pts}
    pfrac0 = {p["name"]: p["frac0"] for p in inj_pts}
    n_real = len(lz)
    for sig in SIGMAS:
        p_in = 1.0 - np.exp(-8.0 ** 2 / (2 * sig ** 2))   # ellipse matched to the clump: both axes scale with sigma
        sd_lz = wp.R_SUN * sig
        for gi, g in enumerate(groups):
            for f in FRACS:
                t2 = time.time()
                add_x, add_y, add_w, add_s = [], [], [], []
                for p in g:
                    in_ap = wp.sdist(lz, vR, p["x"], p["y"]) < 1.0
                    target = f * w[in_ap].sum() / p_in          # total clump weight
                    k = max(1, int(round(target / w.mean())))
                    donors = rng.integers(0, n_real, k)
                    scale = target / w[donors].sum()             # hit the target weight exactly
                    add_x.append(rng.normal(p["x"], sd_lz, k)); add_y.append(rng.normal(p["y"], sig, k))
                    add_w.append(w[donors] * scale); add_s.append(shell[donors])
                lz_i = np.concatenate([lz] + add_x); vR_i = np.concatenate([vR] + add_y)
                w_i = np.concatenate([w] + add_w); sh_i = np.concatenate([shell] + add_s)
                S_i = nt.smooth(wp.weighted_hist(lz_i, vR_i, w_i))
                mu_i, _, _ = null_ensemble(LocalShufflerWide(sh_i, lz_i, vR_i, w_i), N_INJ, rng)
                for p in g:
                    fr = ap_frac(S_i, mu_i, pmask[p["name"]])
                    resp[p["name"]][sig].append(float(fr - pfrac0[p["name"]]))
                log(f"  sigma {sig:.0f}, group {gi + 1}/{len(groups)}, f={f:.2f}: "
                    + ", ".join(f"{p['name']} {resp[p['name']][sig][-1]*100:+.1f}%" for p in g)
                    + f"  [{time.time() - t2:.0f}s]")

    # ---------------- detection limits (nulltest.calib_limits)
    log("Sensitivity f_sens (clump weight inside ellipse / ellipse count): response reaches floor95 - median of "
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

    json.dump({"frozen_on": frozen, "quick": QUICK, "n_base": N_BASE, "n_inj": N_INJ,
               "width_lz": WIDTH_LZ, "width_vr": WIDTH_VR, "ellipse_scale": {"lz": wp.LZ_SCALE, "vr": wp.VR_SCALE},
               "r_sun": wp.R_SUN, "lz_range": wp.LZ_RANGE, "bins_lz": wp.BINS_LZ, "vr_range": wp.VR_RANGE,
               "bins_vr": wp.BINS_VR, "fracs": FRACS, "sigmas": SIGMAS, "floor95": floor95, "floor99": floor99,
               "control": ctrl, "windows": windows, "injection": summary},
              open(OUT_JSON, "w", encoding="utf-8"), indent=1)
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
                  extent=[*wp.LZ_RANGE, *wp.VR_RANGE])
    fig.colorbar(im, ax=a, label="Überschuss gegenüber Null-Test [%]")
    a.scatter([c["x"] for c in ctrl], [c["y"] for c in ctrl], s=4, c="k", alpha=.35, label="Kontrollfenster")
    for wd in windows:
        a.add_patch(Ellipse((wd["x"], wd["y"]), width=130, height=16, fill=False, lw=1.6, color="k"))
        a.text(wd["x"], wd["y"] + 12, wd["name"], ha="center", fontsize=8)
    a.set_xlabel("$L_z$ [kpc km/s]"); a.set_ylabel("$v_R$ [km/s]")
    a.set_title("a) Karte und vorab festgelegte Fenster (Ellipsen)")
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
    fig.suptitle("Schritt 26 (weit, L_z): vorab festgelegte Fenster und gemessene Empfindlichkeit des weiten Misch-Tests",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(OUT_PNG, dpi=130)


if __name__ == "__main__":
    main()
