"""Step 3 of the pre-registered phase-spiral pipeline: the unwound Rayleigh statistic
    Z_m(t) = (2/N) | sum_j exp[i m (theta_z,j - Omega_z,j t)] |^2
on the fixed grid t = -1500..1500 Myr (5 Myr), per L_z ring (F1, m = 1) and in the F2 window (m = 2),
following docs/dr4_preregistration.md section 3. Omega_z is pre-binned (config stat.omega_bins).

This script only computes the statistic on one star set (DR3: development half A by default; other
releases need --half). Decisions need the mocks (script 50); nothing here is a test result.

Run:  py scripts/47_spiral_stat.py [--half A|B] [--pot V0|V1]
Out:  outputs/47_spiral_stat_<half>_<pot>[_<release>].csv / .png  (no suffix for DR3)
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _common import OUT_DIR, release_suffix
from spiral import CFG, REL, T, zstat, ring_edges, load, f1_of, f2_of, wfit


def main():
    ap = argparse.ArgumentParser()
    # DR3: default half A (search set). Any other release: no default, so a bare call cannot run on DR4 data
    # outside the registered set ("new") by accident.
    ap.add_argument("--half", default="A" if REL == "dr3" else None, required=REL != "dr3")
    ap.add_argument("--pot", default="V0")
    a = ap.parse_args()
    if REL == "dr3" and a.half == "B":    # as 54 (24.11.): 47 is not part of the rehearsal, a look would spoil it
        raise SystemExit("half B is reserved for the dress rehearsal (29.11.: 50, 53, 55 only)")
    df = load(a.half, a.pot)
    E = ring_edges()
    rows, curves = [], []
    for r in range(len(E) - 1):
        d = df[(df.Lz >= E[r]) & (df.Lz < E[r + 1])]
        if len(d) == 0:                                  # zstat would stop with a bare numpy reduction error
            raise SystemExit(f"ring {r+1}: no stars in half {a.half} ({a.pot})")
        Z, _ = zstat(d.thz.to_numpy(float), d.Omz.to_numpy(float), 1)
        t_hat, _ = f1_of(Z)                              # shared with 50: argmax of Z(t) - Z(-t) on [100, 1500]
        k = np.flatnonzero(T == t_hat)[0]
        rows.append({"set": f"ring {r+1}", "Rg_mid": 0.5 * (CFG["rings_F1"]["Rg_edges_kpc"][r] + CFG["rings_F1"]["Rg_edges_kpc"][r + 1]), "N": len(d), "t_hat": t_hat, "Dmax": Z[k] - Z[::-1][k],
                     "Z_at_0": Z[np.argmin(np.abs(T))]})
        curves.append(Z)
    lo, hi = CFG["window_F2_Lz_kpc_kms"]
    d = df[(df.Lz >= lo) & (df.Lz < hi)]
    if len(d) == 0:
        raise SystemExit(f"F2 window: no stars in half {a.half} ({a.pot})")
    Z2, C2 = zstat(d.thz.to_numpy(float), d.Omz.to_numpy(float), 2)
    dZ2, t2, _ = f2_of(Z2)                              # shared with 50 and 53
    p2, neg = (T >= 20) & (T <= 1500), (T <= -20) & (T >= -1500)   # only for the two reported maxima
    i0 = np.argmin(np.abs(T))
    rows.append({"set": "F2 window m=2", "Rg_mid": np.nan, "N": len(d), "t_hat": t2,
                 "Zmax": Z2[p2].max(), "Zmax_neg": Z2[neg].max(), "dZ2": dZ2,
                 "A2_t0": np.sqrt(2 * Z2[i0] / len(d)), "psi2_t0": np.angle(C2[i0]) / 2})
    res = pd.DataFrame(rows)
    rings = res[res.set.str.startswith("ring")]
    w = rings.N.to_numpy(float)
    b = wfit(rings.Rg_mid.to_numpy(float), rings.t_hat.to_numpy(float), w)
    base = os.path.join(OUT_DIR, f"47_spiral_stat_{a.half}_{a.pot}{release_suffix(REL)}")
    res.to_csv(base + ".csv", index=False)
    print(res.to_string(index=False))
    print(f"\nweighted slope of t_hat vs R_g* (no mocks, no validity gate, half {a.half}): b = {b:.0f} Myr/kpc")

    fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
    Rg = CFG["rings_F1"]["Rg_edges_kpc"]
    for r, Z in enumerate(curves):
        ax[0].plot(T, Z, lw=1, color=plt.cm.viridis(r / max(len(curves) - 1, 1)), label=f"R_g* {Rg[r]:.2f}-{Rg[r + 1]:.2f}")
    ax[0].axvline(0, color="k", lw=0.5)
    ax[0].set_xlabel("Rückdrehzeit t [Myr]"); ax[0].set_ylabel("Z_1(t)")
    which = {"A": "Hälfte A (Suche)", "B": "Hälfte B (Generalprobe)", "new": "Neusterne (Bestätigung)",
             "all": "alle Sterne"}[a.half]
    ax[0].set_title(f"a) Einarmige Spirale je L_z-Ring ({REL.upper()} {which}, {a.pot}); Maximum bei t>0 = Wickelzeit")
    ax[0].legend(fontsize=7, ncol=2)
    ax[1].plot(T, Z2, color="C3")
    ax[1].plot(-T, Z2, color="C3", ls=":", alpha=0.6, label="gespiegelt (t → −t)")
    ax[1].axvline(0, color="k", lw=0.5)
    ax[1].set_xlabel("Rückdrehzeit t [Myr]"); ax[1].set_ylabel("Z_2(t)")
    ax[1].set_title(f"b) Zweiarmige Mode, L_z {lo:.0f}–{hi:.0f}: Asymmetrie in t = Wickeln")
    ax[1].legend(fontsize=8)
    fig.suptitle(f"Phasenspirale {REL.upper()}, {which} – Teststatistik ohne Mocks (keine Entscheidung)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(base + ".png", dpi=130)
    print(f"wrote {base}.csv/.png")


if __name__ == "__main__":
    main()
