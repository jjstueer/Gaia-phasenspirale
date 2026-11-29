"""Step 26 summary: all calibrated tests side by side, with the corrected detection rule.

Reads the JSON results of 39 (local shuffle), 40 (wide shuffle), 41 (local wavelet;
samples all / cold / lowalpha) and 44 (wide wavelet); no new computation on stars.

Rule (nulltest.calib_limits, shared with the producing scripts):
  For each window, `sel` = control windows of similar density (nt.local_floor).
  * p        = share of sel at least as high as the window's own value (pre-registered test)
  * f_sens   = injected size whose response reaches floor95 - median(sel):
               how big a group must be to stand out at this density (method sensitivity)
  * f_UL     = 95 % upper limit on a group actually sitting in this window: the injected
               size whose response reaches frac0 - q05(sel), i.e. the most the window value
               could contain on top of the lowest plausible background.  If frac0 >= floor95
               the window counts as detected; values at the grid's first point mean "<= that".

Run:  py scripts/43_step26_summary.py
"""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import nulltest as nt

O = nt.OUT_DIR
METHODS = [  # label, file, kind
    ("Misch-Test lokal", "39_injection_recovery_local_full.json", "shuffle"),
    ("Misch-Test weit (L_z)", "40_injection_recovery_wide_full.json", "shuffle"),
    ("Wavelet lokal", "41_wavelet_calibration_local.json", "wavelet"),
    ("Wavelet lokal, kalt", "41_wavelet_calibration_local_cold.json", "wavelet"),
    ("Wavelet lokal, α-arm", "41_wavelet_calibration_local_lowalpha.json", "wavelet"),
    ("Wavelet weit (L_z)", "44_wavelet_calibration_wide.json", "wavelet"),
]  # the 1D Lz ridge test (42) was archived: ridges everywhere, knot-dependent
SIG = "4.0"


def rows_of(d, kind):
    """Yield (name, frac0, logmu, fracs, response_for_sigma4) for pre-registered windows."""
    fr = d["fracs"]
    if kind == "shuffle":
        lm = {w["name"]: w.get("logmu") for w in d["windows"]}
        for p in d["injection"]:
            if not p["control"]:
                yield p["name"], p["frac0"], lm.get(p["name"]), fr, p["response"][SIG]
    else:
        for p in d["points"]:
            if not p["control"]:
                yield p["name"], p["frac0"], p["logmu"], fr, p["response"][SIG]


def main():
    windows, _ = nt.load_windows()
    names = [w["name"] for w in windows]
    labels, P, FS, FU = [], [], [], []
    table = []
    for label, fn, kind in METHODS:
        path = os.path.join(O, fn)
        if not os.path.exists(path):
            print(f"skip {label}: {fn} missing")
            continue
        d = json.load(open(path, encoding="utf-8"))
        ctrl = d["control"]
        res = {}
        for name, frac0, logmu, fr, resp in rows_of(d, kind):
            if logmu is None:
                continue
            _, sel = nt.local_floor(ctrl, logmu)
            lim = nt.calib_limits(fr, resp, frac0, sel)
            p, fs, floor, med = lim["p"], lim["f_sens"], lim["floor"], lim["median"]
            fu = "nachgewiesen" if lim["detected"] else lim["f_ul"]
            res[name] = (p, fs, fu, frac0, floor, med, max(fr))
            table.append({"Methode": label, "Fenster": name, "Wert": round(frac0 * 100, 1),
                          "Median Kontrollen": round(med * 100, 1), "Schwelle95": round(floor * 100, 1),
                          "p": round(p, 3), "f_sens": "> %.0f %%" % (max(fr) * 100) if fs is None else round(fs * 100, 1),
                          "f_UL": fu if isinstance(fu, str) else ("> %.0f %%" % (max(fr) * 100) if fu is None else round(fu * 100, 1))})
        labels.append(label)
        P.append([res.get(n, (np.nan,) * 7)[0] for n in names])
        FS.append([res[n][1] if n in res and res[n][1] is not None else (np.inf if n in res else np.nan) for n in names])
        FU.append([(-1 if res[n][2] == "nachgewiesen" else (np.inf if res[n][2] is None else res[n][2]))
                   if n in res else np.nan for n in names])

    with open(os.path.join(O, "43_step26_summary.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(table[0].keys()))
        wr.writeheader(); wr.writerows(table)

    P, FS, FU = (np.array(a, dtype=float).T for a in (P, FS, FU))
    fig, ax = plt.subplots(1, 3, figsize=(21, 7.5))
    def panel(a, M, title, cmap, vmin, vmax, fmt, log=False):
        disp = np.where(np.isfinite(M), M, np.nan)
        if log:
            disp = np.log10(np.clip(disp, 1e-3, None))
        im = a.imshow(disp, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                a.text(j, i, fmt(M[i, j]), ha="center", va="center", fontsize=9)
        a.set_xticks(range(len(labels))); a.set_xticklabels(labels, rotation=30, ha="right", fontsize=9)
        a.set_yticks(range(len(names))); a.set_yticklabels(names, fontsize=9)
        a.set_title(title, fontsize=11)
        return im
    panel(ax[0], P, "a) Vorab-Test: Anteil Kontrollfenster gleicher Dichte,\ndie mindestens so hoch liegen (p)",
          "RdYlGn_r", 0, 0.5, lambda v: "–" if np.isnan(v) else f"{v:.2f}")
    fs_txt = lambda v: "–" if np.isnan(v) else ("zu groß" if np.isinf(v) else f"{v*100:.0f} %")
    panel(ax[1], FS, "b) Empfindlichkeit: nötige Gruppengröße, um sich bei\ndieser Dichte abzuheben (σ = 4 km/s)",
          "viridis_r", np.log10(0.02), np.log10(0.8), fs_txt, log=True)
    fu_txt = lambda v: "–" if np.isnan(v) else ("gefunden" if v == -1 else ("> 80 %" if np.isinf(v) else
                                              ("≈ 0" if v == 0 else f"≤ {v*100:.0f} %")))
    FUd = np.where(FU <= 0, 0.02, FU)
    im = ax[2].imshow(np.log10(np.clip(np.where(np.isfinite(FUd), FUd, np.nan), 1e-3, None)), cmap="magma_r",
                      vmin=np.log10(0.02), vmax=np.log10(0.8), aspect="auto")
    for i in range(FU.shape[0]):
        for j in range(FU.shape[1]):
            ax[2].text(j, i, fu_txt(FU[i, j]), ha="center", va="center", fontsize=9,
                       color="white" if np.isfinite(FU[i, j]) and FU[i, j] > 0.2 else "black")
    ax[2].set_xticks(range(len(labels))); ax[2].set_xticklabels(labels, rotation=30, ha="right", fontsize=9)
    ax[2].set_yticks(range(len(names))); ax[2].set_yticklabels(names, fontsize=9)
    ax[2].set_title("c) Ergebnis je Fenster: gefunden, oder höchstens so\ngroß kann eine Gruppe dort sein (95 %)", fontsize=11)
    fig.suptitle("Schritt 26: alle kalibrierten Tests im Vergleich (vorab festgelegte Fenster, gleiche Regeln)", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(O, "43_step26_summary.png"), dpi=140)
    for r in table:
        print(" | ".join(str(v) for v in r.values()).encode("ascii", "replace").decode())
    print("wrote 43_step26_summary.png / .csv")


if __name__ == "__main__":
    main()
