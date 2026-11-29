"""Schritt 26 (weit, 1D-Drehimpuls): Rücken-Test mit vorab festgelegten Fenstern.

1D profile of Lz = R * vphi in the wide sample (7.5 <= R < 8.7, |z| < 1,
parallax/error > 5, |vR| < 60). Background: LSQUnivariateSpline on log(counts+1).
Pre-registered windows (nulltest.load_windows) are tested against empirical
control windows; sensitivity via injected Gaussian clumps (refit of background).

Usage (from scripts/):  py 42_lz_ridge_1d.py      env SAMPLE=all (default) or a sample_select name
"""
import json
import math
import os
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pyarrow.dataset as pads  # noqa: E402
from scipy.interpolate import LSQUnivariateSpline  # noqa: E402

import nulltest as nt  # noqa: E402

T0 = time.time()
SAMPLE = os.environ.get("SAMPLE", "all")
SUFFIX = "" if SAMPLE == "all" else f"_{SAMPLE}"
KNOT_MAIN = 300.0
KNOTS_ROB = (200.0, 300.0, 450.0)
SIGMAS_KMS = (4.0, 8.0)
FRACS = [0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5]
HALF = 65.0
SEP_QUIET = 200.0
SEP_CTRL_WIN = 160.0
EDGES = np.linspace(-3200.0, -300.0, 291)  # 10 kpc km/s bins
XC = 0.5 * (EDGES[:-1] + EDGES[1:])
NROLL = 13  # 13 bins x 10 = 130 kpc km/s window
SEED = 42
LOG = []


def log(msg=""):
    print(msg, flush=True)
    LOG.append(str(msg))


def load_sample():
    cols = ["R", "z", "vR", "vphi", "parallax", "parallax_error"]
    if SAMPLE == "all":
        df = pads.dataset(nt.PROCESSED_DIR, format="parquet").to_table(columns=cols).to_pandas()
    else:
        try:
            import sample_select
        except Exception as exc:
            raise SystemExit(f"SAMPLE={SAMPLE!r} needs module sample_select (import failed: {exc})")
        df = sample_select.load_wide(SAMPLE)
    R = df["R"].to_numpy(float)
    z = df["z"].to_numpy(float)
    vR = df["vR"].to_numpy(float)
    vphi = df["vphi"].to_numpy(float)
    plx = df["parallax"].to_numpy(float)
    eplx = df["parallax_error"].to_numpy(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        snr = plx / eplx
    m = (R >= 7.5) & (R < 8.7) & (np.abs(z) < 1.0) & (snr > 5) & (np.abs(vR) < 60)
    return R[m] * vphi[m], int(m.sum()), len(R)


def fit_bg(counts, knot):
    y = np.log(counts + 1.0)
    t = np.arange(EDGES[0] + knot, EDGES[-1], knot)  # interior knots, every `knot`
    spl = LSQUnivariateSpline(XC, y, t, k=3)
    return np.exp(spl(XC)) - 1.0


def win_stats(counts, bg, lz0):
    m = (XC >= lz0 - HALF) & (XC < lz0 + HALF)
    n = counts[m].sum()
    frac = n / bg[m].sum() - 1.0
    logmu = float(np.log10(bg[m].mean()))
    return float(frac), logmu, float(n), m


def controls(counts, bg, win_lz):
    out = []
    for c in np.arange(-2900.0, -600.0 + 1e-9, 65.0):
        if any(abs(c - wl) < SEP_CTRL_WIN for wl in win_lz):
            continue
        frac, logmu, n, _ = win_stats(counts, bg, c)
        if 10 ** logmu < 25.0:  # keep if mean bg >= 25
            continue
        out.append({"c": float(c), "frac": frac, "logmu": logmu, "n": n})
    return out


def pick_quiet(ctrl, win_lz, k=4):
    fr = np.array([c["frac"] for c in ctrl])
    med = float(np.median(fr))
    chosen = []
    for i in np.argsort(np.abs(fr - med)):
        c = ctrl[i]
        if any(abs(c["c"] - w) < SEP_QUIET for w in win_lz):
            continue
        if any(abs(c["c"] - q["c"]) < SEP_QUIET for q in chosen):
            continue
        chosen.append(c)
        if len(chosen) == k:
            break
    return chosen, med


def jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def main():
    os.makedirs(nt.OUT_DIR, exist_ok=True)
    windows, frozen = nt.load_windows()
    wl = [w["lz"] for w in windows]
    lz, n_cut, n_all = load_sample()
    counts = np.histogram(lz, bins=EDGES)[0].astype(float)
    log(f"Sample {SAMPLE}: rows {n_all}, after cuts {n_cut}, inside Lz range {int(counts.sum())}")
    log(f"Windows (frozen {frozen}): " + ", ".join(f"{w['name']} Lz={w['lz']:.0f}" for w in windows))

    def analyse(knot):
        bg = fit_bg(counts, knot)
        ctrl = controls(counts, bg, wl)
        rows = []
        for w in windows:
            frac0, logmu, n, _ = win_stats(counts, bg, w["lz"])
            fl, sel = nt.local_floor(ctrl, logmu)
            rows.append({"name": w["name"], "lz": w["lz"], "n": n, "frac0": frac0,
                         "logmu": logmu, "floor95": fl, "p": nt.p_emp(frac0, sel), "n_sel": len(sel)})
        overall95 = float(np.percentile([c["frac"] for c in ctrl], 95))
        return bg, ctrl, rows, overall95

    res = {kn: analyse(kn) for kn in KNOTS_ROB}

    # ---- robustness table
    log("")
    log("Knot robustness (frac0 per window):")
    log("  knot  n_ctrl  overall95  " + "  ".join(f"{w['name'][:12]:>12s}" for w in windows))
    for kn in KNOTS_ROB:
        bg, ctrl, rows, o95 = res[kn]
        log(f"  {kn:4.0f}  {len(ctrl):6d}  {o95:9.4f}  " + "  ".join(f"{r['frac0']:12.4f}" for r in rows))

    # ---- main analysis (KNOT_MAIN), p and floor per window
    bg, ctrl, rows, o95 = res[KNOT_MAIN]
    log("")
    log(f"Control floor (knot {KNOT_MAIN:.0f}): overall 95% = {o95:.4f} from n={len(ctrl)} controls")
    for r in rows:
        log(f"  {r['name']}: frac0={r['frac0']:+.4f} floor95={r['floor95']:.4f} p={r['p']:.3f} (n_sel={r['n_sel']})")

    # ---- injections
    quiet, med = pick_quiet(ctrl, wl)
    if len(quiet) < 4:
        log(f"WARNING: only {len(quiet)} quiet controls found")
    log(f"Control median frac = {med:+.4f}; quiet controls: " + ", ".join(f"{c['c']:.0f}" for c in quiet))

    points = [{"name": r["name"], "lz": r["lz"], "kind": "window", "n": r["n"], "frac0": r["frac0"],
               "logmu": r["logmu"], "p": r["p"]} for r in rows]
    points += [{"name": f"Kontrolle {c['c']:.0f}", "lz": c["c"], "kind": "control", "n": c["n"],
                "frac0": c["frac"], "logmu": c["logmu"], "p": None} for c in quiet]

    rng = np.random.default_rng(SEED)
    for pt in points:
        fl, _ = nt.local_floor(ctrl, pt["logmu"])
        pt["floor95"] = fl
        pt["delta"], pt["fdet"], pt["k"] = {}, {}, {}
        for sig in SIGMAS_KMS:
            sd = 8.122 * sig
            p_in = math.erf(HALF / (sd * math.sqrt(2.0)))
            deltas, ks = [], []
            for f in FRACS:
                k = int(round(f * pt["n"] / p_in))
                vals = rng.normal(pt["lz"], sd, k)
                add = np.histogram(vals, bins=EDGES)[0]
                c_inj = counts + add
                bg_i = fit_bg(c_inj, KNOT_MAIN)
                frac_i = win_stats(c_inj, bg_i, pt["lz"])[0]
                deltas.append(frac_i - pt["frac0"])
                ks.append(k)
            pt["delta"][sig] = deltas
            pt["k"][sig] = ks
            pt["fdet"][sig] = nt.f_det(FRACS, deltas, fl)

    log("")
    log("Injection results (f_det at point floor95):")
    for pt in points:
        for sig in SIGMAS_KMS:
            fd = pt["fdet"][sig]
            log(f"  {pt['name']:>14s} sigma={sig:.0f}: floor95={pt['floor95']:.4f} "
                f"f_det={'not reached' if fd is None else f'{fd:.4f}'}")

    # ---- plot
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))
    ax = axes[0, 0]
    ax.step(XC, counts, where="mid", color="0.3", lw=0.8, label="Zählungen")
    bg_pos = np.where(bg > 0, bg, np.nan)
    ax.plot(XC, bg_pos, color="C0", lw=1.5, label="Untergrund (Spline)")
    for w in windows:
        ax.axvspan(w["lz"] - HALF, w["lz"] + HALF, color="C1", alpha=0.25)
        ax.text(w["lz"], 0.97, w["name"], transform=ax.get_xaxis_transform(), rotation=90,
                ha="center", va="top", fontsize=7)
    ax.set_yscale("log")
    ax.set_ylim(0.5, max(counts.max(), 1) * 2)
    ax.set_xlabel("Drehimpuls Lz = R·vphi [kpc km/s]")
    ax.set_ylabel("Zählungen pro Bin (log)")
    ax.set_title("a) Zählungen und Untergrund")
    ax.legend(fontsize=8, loc="lower left")

    ax = axes[0, 1]
    kern = np.ones(NROLL)
    rc = np.convolve(counts, kern, mode="valid")
    rb = np.convolve(bg, kern, mode="valid")
    xr = XC[NROLL // 2: len(XC) - NROLL // 2]
    resid = np.where(rb > 0, (rc / np.where(rb > 0, rb, 1.0) - 1.0) * 100, np.nan)
    ax.plot(xr, resid, color="0.2", lw=1, label="laufende Summe (130er Fenster)")
    ax.axhline(o95 * 100, ls="--", color="C3", label=f"Kontroll-95%-Grenze ({o95*100:+.1f}%)")
    for w in windows:
        ax.axvspan(w["lz"] - HALF, w["lz"] + HALF, color="C1", alpha=0.25)
    ax.axhline(0, color="0.7", lw=0.6)
    ax.set_xlabel("Drehimpuls Lz [kpc km/s]")
    ax.set_ylabel("Residuum [%]")
    ax.set_title("b) Dichte-Residuum gegen Untergrund")
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[1, 0]
    ci = 0
    for pt in points:
        is_ctrl = pt["kind"] == "control"
        color = "0.6" if is_ctrl else f"C{ci % 10}"
        if not is_ctrl:
            ci += 1
        for sig, ls in ((SIGMAS_KMS[0], "-"), (SIGMAS_KMS[1], "--")):
            ax.plot(FRACS, pt["delta"][sig], ls=ls, color=color, marker="o", ms=3,
                    label=(pt["name"] if (not is_ctrl and sig == SIGMAS_KMS[0]) else None))
    ax.plot([], [], color="0.6", label="Kontrollen (quiet)")
    ax.plot([], [], color="k", ls="-", label="σ_v = 4 km/s")
    ax.plot([], [], color="k", ls="--", label="σ_v = 8 km/s")
    ax.set_xscale("log")
    ax.set_xlabel("injizierter Anteil f")
    ax.set_ylabel("Antwort delta = frac_inj − frac0")
    ax.set_title("c) Antwort je Punkt")
    ax.legend(fontsize=7, loc="upper left")

    ax = axes[1, 1]
    ypos = np.arange(len(points))
    lo = FRACS[0] * 0.5
    for j, (sig, off, col) in enumerate(((SIGMAS_KMS[0], -0.18, "C0"), (SIGMAS_KMS[1], 0.18, "C2"))):
        for i, pt in enumerate(points):
            fd = pt["fdet"][sig]
            y = ypos[i] + off
            if fd is None:
                ax.plot(FRACS[-1] * 1.25, y, marker=">", color="C3", ms=5)
                ax.text(FRACS[-1] * 1.4, y, "nicht erreicht", fontsize=6, va="center", color="C3")
            else:
                ax.hlines(y, lo, fd, color=col, lw=4, alpha=0.8)
                ax.plot(fd, y, marker="|", color=col, ms=8)
    ax.plot([], [], color="C0", lw=4, label=f"σ_v = {SIGMAS_KMS[0]:.0f} km/s")
    ax.plot([], [], color="C2", lw=4, label=f"σ_v = {SIGMAS_KMS[1]:.0f} km/s")
    ax.set_yticks(ypos)
    ax.set_yticklabels([p["name"] for p in points], fontsize=8)
    ax.set_xscale("log")
    ax.set_xlim(lo, FRACS[-1] * 3.5)
    ax.set_xlabel("f_det (kleinster nachweisbarer Anteil, log)")
    ax.set_title("d) f_det je Punkt")
    ax.legend(fontsize=8, loc="lower right")
    ax.invert_yaxis()

    fig.suptitle("Schritt 26 (weit, 1D-Drehimpuls): Rücken-Test mit vorab festgelegten Fenstern")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    base = os.path.join(nt.OUT_DIR, f"42_lz_ridge_1d{SUFFIX}")
    fig.savefig(base + ".png", dpi=130)
    plt.close(fig)

    # ---- json and log
    out = {
        "sample": SAMPLE, "frozen_on": frozen, "n_rows": n_all, "n_after_cuts": n_cut,
        "n_in_range": int(counts.sum()), "knot_main": KNOT_MAIN, "seed": SEED,
        "control_floor_overall95": o95, "n_controls": len(ctrl), "control_median": med,
        "knot_robustness": {str(int(kn)): {"overall95": res[kn][3], "n_controls": len(res[kn][1]),
                                           "rows": res[kn][2]} for kn in KNOTS_ROB},
        "windows": rows, "points": points, "control": [{"frac": c["frac"], "logmu": c["logmu"], "lz": c["c"]} for c in ctrl], "fracs": FRACS, "sigmas_kms": list(SIGMAS_KMS),
        "runtime_s": time.time() - T0,
    }
    with open(base + ".json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, default=jsonable)
    log(f"Runtime {time.time() - T0:.1f} s")
    with open(base + "_log.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
    log(f"Wrote {base}.png / .json / _log.txt")


if __name__ == "__main__":
    main()
