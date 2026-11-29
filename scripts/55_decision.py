"""Decision rule of docs/dr4_preregistration.md, section 6, applied mechanically to the outputs of 50 (V0) and 53.

Computes nothing new from stars or mocks. Reads
  data/spiral/mocks_<rel>/<half>_V0/results.json   gates, p-values, Holm, sigma_stat, power (script 50)
  outputs/53_spiral_variants_<half><suffix>.json   point estimates per variant (script 53)
and writes outputs/55_decision_<half><suffix>.json / .md with JA / NEIN / nicht entscheidbar per question and the
reason for each condition. Thresholds come from config "decision".

Section 5 sign rule: "dasselbe Vorzeichen in allen anwendbaren Varianten". Read here as V0 plus V1-V4b for F1 (b and
Theil-Sen > 0) and V0 plus V1-V5b for F2 (dZ2 > 0). 53 prints the rule over V1-V4b / V1-V5b only; including V0 can
only make JA harder.
sigma_tot^2 = sigma_stat^2 + sigma_syst^2, sigma_stat from 50 (F1: max(H0 sd, permutation sd), v0.9.2; F2: sd of
F2-H0), sigma_syst = half range over V0-V3 (v0.9.6).
F2-NEIN addendum (phase): sigma of psi_2(0) is defined here (24.11., before half B and DR4; the registration names
"2 sigma" without a definition) as star noise of the Fourier coefficient, sigma_psi = 1 / (2 sqrt(Z_2(0))), from
Z = 2|C|^2/n and Var(Re C) = Var(Im C) = n/2. It does not include selection or frame uncertainty.
psi2_0 (from 50) is arg(C_2)/2, the pattern angle with period pi, so "on an axis" means within F2_phase_nsigma sigma_psi
of 0 or pi/2 (mod pi); sigma(arg C) = 1/sqrt(Z), hence the factor 1/2 above.

Run:  py scripts/55_decision.py [--half A|B|new]
"""
import argparse
import importlib
import json
import os
import sys

import numpy as np

from _common import OUT_DIR, release_suffix
from spiral import CFG, REL, SPIRAL_DIR

m53 = importlib.import_module("53_spiral_variants")
D, MK = CFG["decision"], CFG["mocks"]


def f1_decision(r50, V):
    f = r50["F1"]
    sig = bool(r50["holm_significant"]["F1"])
    f1v = [v for v in m53.VARIANTS if v not in m53.F2_ONLY]
    robust = f["gate"] and all(V[v].get("b", -1) > 0 and V[v].get("theil_sen", -1) > 0 for v in f1v)
    syst = 0.5 * np.ptp([V[v]["b"] for v in ("V0", "V1", "V2", "V3")]) if f["gate"] else np.nan
    tot = float(np.hypot(f["sigma_stat"], syst))
    upper = f["b"] + D["F1_no_z"] * tot
    if f["gate"] and sig and robust:
        res = "JA"
    elif f["gate"] and not sig and upper < D["F1_no_threshold_myr_per_kpc"]:
        res = "NEIN"
    else:
        res = "nicht entscheidbar"
    return {"result": res, "gate": f["gate"], "n_valid": f["n_valid"], "p": f["p"], "holm_significant": sig,
            "b": f["b"], "theil_sen": f["theil_sen"], "sign_all_variants": robust,
            "signs": {v: [V[v].get("b"), V[v].get("theil_sen")] for v in f1v},
            "sigma_stat": f["sigma_stat"], "sigma_syst": syst, "sigma_tot": tot,
            "upper_b": upper, "upper_rule": f"b + {D['F1_no_z']} sigma_tot < {D['F1_no_threshold_myr_per_kpc']}"}


def f2_decision(r50, V):
    f = r50["F2"]
    sig = bool(r50["holm_significant"]["F2"])
    robust = f["gate"] and all(V[v]["dZ2"] > 0 for v in m53.VARIANTS)
    syst = 0.5 * np.ptp([V[v]["dZ2"] for v in ("V0", "V1", "V2", "V3")])
    tot = float(np.hypot(f["sigma_stat"], syst))
    pw = f["power"][str(D["F2_no_power_t_inj_myr"])][f"power_{D['F2_no_power_alpha']}"]
    psi = f["psi2_0"]
    s_psi = 1.0 / (2.0 * np.sqrt(f["Z2_0_data"]))
    d_axis = abs(psi - round(psi / (np.pi / 2)) * np.pi / 2)        # distance to the nearest of 0, pi/2 (mod pi)
    on_axis = bool(d_axis <= D["F2_phase_nsigma"] * s_psi)
    if f["gate"] and sig and robust:
        res = "JA"
    elif f["gate"] and not sig and pw >= D["F2_no_power_min"]:
        res = ("NEIN (stationär, von einem Selektionsmuster nicht unterscheidbar)" if on_axis
               else "NEIN (stationär, Phase abseits der Achsen)")
    else:
        res = "nicht entscheidbar"
    return {"result": res, "gate": f["gate"], "p": f["p"], "holm_significant": sig, "dZ2": f["dZ2"],
            "sign_all_variants": robust, "signs": {v: V[v]["dZ2"] for v in m53.VARIANTS},
            "sigma_stat": f["sigma_stat"], "sigma_syst": syst, "sigma_tot": tot,
            "power_t50_alpha0025": pw, "psi2_0": psi, "sigma_psi2_0": s_psi, "psi_distance_to_axis": d_axis,
            "psi_on_axis": on_axis,
            # section 7, S6: m = 1 leak of the half-circle removed; diagnostic only, never part of the rule above
            "S6_diagnostic": {v: V[v]["S6"] for v in m53.F2_ONLY if "S6" in V[v]}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--half", default="A" if REL == "dr3" else None, required=REL != "dr3")
    a = ap.parse_args()
    p50 = os.path.join(SPIRAL_DIR, f"mocks_{REL}", f"{a.half}_V0", "results.json")
    p53 = os.path.join(OUT_DIR, f"53_spiral_variants_{a.half}{release_suffix(REL)}.json")
    for p, how in ((p50, f"50 --full --half {a.half} --pot V0"), (p53, f"53 --half {a.half}")):
        if not os.path.exists(p):
            raise SystemExit(f"{p} missing: run {how} first")
    r50, r53 = json.load(open(p50, encoding="utf-8")), json.load(open(p53, encoding="utf-8"))
    V = r53["variants"]
    if missing := [v for v in m53.VARIANTS if v not in V]:
        raise SystemExit(f"53 output lacks variants {missing}: the sign rule needs all of them")
    if r50.get("pot") != "V0" or r50.get("half") != a.half or r53.get("half") != a.half:
        raise SystemExit("50/53 outputs do not belong to this half and V0")
    # 29.11. (consistency check, before DR4): outputs of another release must never be decided under this config, and
    # the confirmation set needs the n_new map (section 4). '--flat' (C = 1) is not null variant B: that also replaces
    # the F2 null by Omega_z permutations, which 50 does not implement, so 55 refuses it instead of deciding silently.
    if r50.get("release") != REL or r53.get("release") != REL:
        raise SystemExit(f"50/53 outputs are from release {r50.get('release')}/{r53.get('release')}, config is {REL}")
    sel = str(r50.get("selection"))
    if a.half == "new" and not sel.startswith("C from 49 (n_new;"):
        raise SystemExit(f"new stars decided with selection '{sel}': section 4 needs the n_new map of 49 "
                         "(null variant B is not implemented in 50/55)")
    if a.half != "new" and "n_new" in sel:
        raise SystemExit(f"half {a.half} ran with the n_new map ('{sel}'), wrong numerator")
    # section 4: "Unter 1000 H0-Mocks wird keine Entscheidung getroffen"; table minimum P 1000, H0 1000, power 200 (24.11.)
    if (cnt := r50.get("counts")) is None or cnt[0] < 1000 or cnt[1] < 1000 or cnt[2] < 200:
        raise SystemExit(f"50 ran with mock counts {cnt} (P, H0, power, N_min); section 4 needs at least 1000, 1000, 200")
    if a.half != "A" and r50.get("stages_injection_unverified"):   # half A (development) reuses legacy stages by design
        raise SystemExit(f"50 reused injection stages without kw record {r50['stages_injection_unverified'][:4]}: "
                         f"delete them and rerun 50 for half {a.half}")
    if not (np.isclose(V["V0"]["dZ2"], r50["F2"]["dZ2"], rtol=1e-6)
            and (not r50["F1"]["gate"] or np.isclose(V["V0"]["b"], r50["F1"]["b"]))):
        raise SystemExit("53 V0 does not reproduce 50: rerun 53 after the last 50 run")
    out = {"release": REL, "half": a.half, "selection": r50.get("selection"), "F1": f1_decision(r50, V),
           "F2": f2_decision(r50, V), "thresholds": {k: v for k, v in D.items() if not k.startswith("_")},
           "alpha": [MK["alpha_holm_first"], MK["alpha"]]}
    base = os.path.join(OUT_DIR, f"55_decision_{a.half}{release_suffix(REL)}")
    with open(base + ".json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, default=float)
    f1, f2 = out["F1"], out["F2"]
    which = "Neusterne (Bestätigungsmenge)" if a.half == "new" else f"Hälfte {a.half}"
    lines = [f"# Entscheidung nach Abschnitt 6, {REL.upper()} {which}", "",
             f"| Frage | Ergebnis | Tor | p (Holm) | Vorzeichen in allen Varianten | Weiteres |", "|---|---|---|---|---|---|",
             f"| F1 | **{f1['result']}** | {f1['n_valid']}/12, {f1['gate']} | {f1['p']:.4g} ({f1['holm_significant']}) | "
             f"{f1['sign_all_variants']} | b = {f1['b']:.1f} ± {f1['sigma_tot']:.1f} (stat {f1['sigma_stat']:.1f}, syst "
             f"{f1['sigma_syst']:.1f}); Obergrenze {f1['upper_b']:.1f} |",
             f"| F2 | **{f2['result']}** | {f2['gate']} | {f2['p']:.4g} ({f2['holm_significant']}) | {f2['sign_all_variants']} | "
             f"ΔZ_2 = {f2['dZ2']:.0f} ± {f2['sigma_tot']:.0f}; Power(50 Myr, 0,025) = {f2['power_t50_alpha0025']:.2f}; "
             f"ψ_2(0) = {f2['psi2_0']:.3f} ± {f2['sigma_psi2_0']:.3f} (auf Achse: {f2['psi_on_axis']}) |", "",
             "Vorzeichen F2 je Variante: " + ", ".join(f"{v} {x:.0f}" for v, x in f2["signs"].items()),
             "Diagnose S6 (Abschnitt 7, ohne Einfluss auf die Entscheidung), ΔZ_2 roh / ohne m=1-Leck, ± Bootstrap: "
             + (", ".join(f"{v} {f2['signs'][v]:.0f} ± {q['boot_sd_raw']:.0f} / {q['dZ2_leakcorr']:.0f} ± "
                          f"{q['boot_sd_leakcorr']:.0f}" for v, q in f2["S6_diagnostic"].items())
                or "nicht berechnet (53 vor v0.9.9)"),
             "Vorzeichen F1 je Variante (b, Theil-Sen): " + ", ".join(f"{v} {x[0]:.0f}/{x[1]:.0f}" for v, x in f1["signs"].items()
                                                                      if x[0] is not None)]
    with open(base + ".md", "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")     # Windows console is cp1252 (ΔZ, ψ)
    print("\n".join(lines))
    print(f"wrote {base}.json/.md")


if __name__ == "__main__":
    main()
