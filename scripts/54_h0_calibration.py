"""Size of the registered tests under their own null (strategy, 26.11.: "p-Werte unter H0 gleichverteilt").

Reads only the cached stages of 50 (no star data). Each F1-H0 mock is treated as data:
  p_H0   leave-one-out rank against the other n-1 H0 mocks (uniform by exchangeability, a code check only),
  p_perm its own permutation null over its valid rings (the non-trivial part: rings differ in N, hence in noise),
  p_F1 = max(p_H0, p_perm), p = 1 if fewer than 8 rings are valid.
F2: leave-one-out of dZ2 against the other F2-H0 mocks is uniform by construction; only reported as a code check.
Ring bias: under H0 each ring's t_hat has its own systematic offset from t0 (stored as ring_bias_t_hat), so t_hat
is not exchangeable across rings and p_perm is conservative here; p_H0 is the guard that models these offsets.
What this does NOT test: re-calibration of the H0 recipe (t0, ring amplitudes, static m=2 term) on pseudo-data.

Criterion fixed before the first run (24.11.): share of F1-H0 mocks with p_F1 <= 0.025 at most
0.025 + 2 sqrt(0.025 * 0.975 / n).

Run:  py scripts/54_h0_calibration.py [--half A] [--pot V0] [--flat]
"""
import argparse
import importlib
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from _common import OUT_DIR
from spiral import CFG, REL, SPIRAL_DIR

m50 = importlib.import_module("50_spiral_mocks")
MK = CFG["mocks"]


def loo_p(x):
    """Leave-one-out rank p of each entry against the others (nan = gate failed counts as exceeding)."""
    return np.array([m50.p_value(np.delete(x, i), x[i]) if np.isfinite(x[i]) else 1.0 for i in range(len(x))])


def main(half, pot, flat):
    folder = os.path.join(SPIRAL_DIR, f"mocks_{REL}", f"{half}_{pot}" + ("_flat" if flat else ""))
    with open(os.path.join(folder, "results.json"), encoding="utf-8") as fh:
        res = json.load(fh)
    f1 = res["F1"]
    N = np.array([g["N"] for g in f1["rings"]], float)
    P99 = np.array([g["P99"] for g in f1["rings"]], float)
    nm = np.array(f1["Nmin"], float)
    edges = np.array(CFG["rings_F1"]["Rg_edges_kpc"])
    Rmid = 0.5 * (edges[:-1] + edges[1:])
    st = [np.load(os.path.join(folder, f"F1H0_ring{r+1:02d}.npz")) for r in range(12)]
    TH = np.stack([s["s0"] for s in st], 1)
    MZ = np.stack([s["s1"] for s in st], 1)
    V = (N >= nm) & (MZ > P99)
    n = len(TH)
    b = np.array([m50.b_from(TH[i], V[i], N, Rmid)[0] for i in range(n)])
    if not np.allclose(np.nanstd(b), f1["H0_sd"], rtol=1e-9):
        raise SystemExit(f"rebuilt H0 slopes sd {np.nanstd(b)} != results.json {f1['H0_sd']}: stage/ring mismatch")
    rng = np.random.default_rng([MK["seed"], 54])
    pH = loo_p(b)
    pP, perm_sd = np.ones(n), np.full(n, np.nan)
    for i in range(n):
        if np.isfinite(b[i]):
            nb = m50.perm_b(TH[i], V[i], N, Rmid, MK["n_perm_power"], rng)
            pP[i], perm_sd[i] = m50.p_value(nb, b[i]), np.nanstd(nb)
    gate = V.sum(1) >= m50.F1_GATE
    pF1 = np.where(gate, np.maximum(pH, pP), 1.0)
    H2 = np.load(os.path.join(folder, "F2_H0.npz"))["s0"]
    pF2 = loo_p(H2)

    lim = 0.025 + 2 * np.sqrt(0.025 * 0.975 / n)
    al = (0.01, 0.025, 0.05, 0.1)
    rate = lambda p: {str(a): float(np.mean(p <= a)) for a in al}
    out = {"half": half, "pot": pot, "n": n, "gate_fail": int((~gate).sum()),
           "H0_b_mean": float(np.nanmean(b)), "H0_b_sd": float(np.nanstd(b)),
           "ring_bias_t_hat": [round(float(x), 1) for x in TH.mean(0) - f1["t0"]],
           "perm_null_sd_median": float(np.nanmedian(perm_sd)),   # nan for gate-failed mocks
           "rate_p_perm": rate(pP), "rate_p_H0_loo": rate(pH), "rate_p_F1": rate(pF1), "rate_p_F2_loo": rate(pF2),
           "criterion": f"rate(p_F1 <= 0.025) <= {lim:.4f}", "passed": bool(np.mean(pF1 <= 0.025) <= lim)}
    tag = f"{half}_{pot}" + ("_flat" if flat else "")
    with open(os.path.join(OUT_DIR, f"54_h0_calibration_{tag}.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    for k, v in out.items():
        print(f"{k}: {v}")

    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    bins = np.linspace(0, 1, 21)
    for a, p, t in zip(ax, (pP, pF1, pF2), ("p_perm (F1-Permutation)", "p_F1 = max(p_H0, p_perm)", "p_F2 (Leave-one-out)")):
        a.hist(p, bins=bins, color="#4a7bb7", edgecolor="white")
        a.axhline(n / 20, color="k", lw=1, ls="--", label="gleichverteilt")
        a.set_title(t, fontsize=10); a.set_xlabel("p")
    ax[0].set_ylabel(f"Anzahl von {n} H0-Mocks"); ax[0].legend(fontsize=8)
    fig.suptitle(f"54: Größe der Tests unter ihrer eigenen Null, Hälfte {half}, {pot} ({res['selection']}); "
                 f"Anteil p_F1 ≤ 0,025 = {np.mean(pF1 <= 0.025):.3f} (Grenze {lim:.3f})", fontsize=10)
    fig.tight_layout()
    path = os.path.join(OUT_DIR, f"54_h0_calibration_{tag}.png")
    fig.savefig(path, dpi=130)
    print("wrote", path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--half", default="A")
    ap.add_argument("--pot", default="V0")
    ap.add_argument("--flat", action="store_true")
    a = ap.parse_args()
    if a.half != "A":
        raise SystemExit("half B is reserved for the dress rehearsal (29.11.)")
    main(a.half, a.pot, a.flat)
