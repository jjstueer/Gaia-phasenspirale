"""Systematic variants V1-V5 of docs/dr4_preregistration.md, section 5: point estimates only (no p-values; those come
from V0 in script 50).

Per variant: t_hat_r per F1 ring (m = 1, argmax of the time-odd part on [100, 1500] Myr), the slope b of t_hat_r
against R_g* (weighted LSQ, w = N_r, plus Theil-Sen), and dZ2 in the F2 window (m = 2).

  V0   base: actions of 46 (McMillan17), project frame. Must reproduce t_hat, b and dZ2 of 50 (checked here).
  V1   MWPotential2014: actions of 46 --pot V1.
  V2   R0 = config variants.V2_R0_kpc: R, z, vR, vphi, vz moved to the new frame (_common.reframe, exact via astropy;
       v_sun and z_sun unchanged), L_z = -R vphi recomputed (stars change ring), actions recomputed (McMillan17).
  V3   z_sun and W_sun per tested set: z -= median z of its stars with r_cyl_sun < 300 pc, v_z -= median v_z of its
       stars (both before the J_z cut), actions recomputed. A shift, not a re-tilt: the tilt change from a few pc of
       z_sun is ~1e-3 rad, i.e. < 0.1 km/s in v_z.
  V4a/b  l < 180 deg / l >= 180 deg (V0 actions).
  V5a/b  north z > 0 / south z < 0 (V0 actions), F2 only. Plus S6 (section 7, diagnostic only): dZ2 with the m = 1
         leak removed (spiral.arc_kernel on the theta_z half-circle, 0 < theta < pi is z > 0) and bootstrap scatter
         of the raw and corrected dZ2. Never enters the sign rule.

Fixed 24.11.2026, before any variant was computed (registration v0.9.6, section 5):
  - Ring set: b uses the rings valid in V0 (results.json of 50 for the same half and V0, real C). Variants
    re-estimate t_hat_r and N_r on those rings; validity (N_min, P99) is not re-derived per variant, which would need
    a mock run per variant and would turn a sign question into a power question (V4 halves the stars).
  - sigma_syst = half the range of the point estimate over V0-V3 (conservative reading of "over V1-V3": with V0
    included it can only grow).
The robustness rule itself is the registered one: "yes" needs b > 0 (WLS and Theil-Sen) in V1-V4 for F1, and
dZ2 > 0 in V1-V5 for F2.

Run:  py scripts/53_spiral_variants.py [--half A] [--only V2,V3]      (DR3 half A: ~5 min, one load at a time)
Out:  outputs/53_spiral_variants_<half>[_<release>].csv / .json / .png
"""
import argparse
import json
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import theilslopes

from _common import OUT_DIR, release_suffix, reframe
from spiral import (CFG, REL, SPIRAL_DIR, T, ZPlan, arc_kernel, f1_of, f2_of, load, load_variant, ring_edges, wfit,
                    zstat)

FRAME_COLS = ("l", "phi", "vR", "vphi")
VARIANTS = ("V0", "V1", "V2", "V3", "V4a", "V4b", "V5a", "V5b")
F2_ONLY = ("V5a", "V5b")
ARC = {"V5a": (0.0, np.pi), "V5b": (np.pi, 2 * np.pi)}     # theta_z = 0 at z = 0 moving up (spiral.py)
VC = CFG["variants"]


def v2_transform(s):
    f = CFG["frame"]
    new = dict(f, R0_kpc=CFG["variants"]["V2_R0_kpc"])
    s = s.copy()
    s["R"], s["phi"], s["z"], s["vR"], s["vphi"], s["vz"] = reframe(s.R, s.phi, s.z, s.vR, s.vphi, s.vz, f, new)
    s["Lz"] = -s.R * s.vphi
    return s


def v3_transform(info):
    def tr(s):
        R0 = CFG["frame"]["R0_kpc"]
        rcyl = np.hypot(R0 - s.R * np.cos(s.phi), s.R * np.sin(s.phi))          # kpc; Sun at phi = 0, R = R0
        dz, dvz = float(np.median(s.z[rcyl < 0.3])), float(np.median(s.vz))
        info.update(dz_pc=dz * 1000.0, dvz_kms=dvz, n_rcyl300=int((rcyl < 0.3).sum()), n=len(s))
        s = s.copy()
        s["z"], s["vz"] = s.z - dz, s.vz - dvz
        return s
    return tr


def variant_data(name, half, info):
    if name == "V1":
        return load(half, "V1", FRAME_COLS)
    if name == "V2":
        return load_variant(half, "V0", v2_transform, FRAME_COLS)
    if name == "V3":
        return load_variant(half, "V0", v3_transform(info), FRAME_COLS + ("z",))
    df = load(half, "V0", FRAME_COLS + ("z",))
    sel = {"V0": np.ones(len(df), bool), "V4a": df.l < 180, "V4b": df.l >= 180, "V5a": df.z > 0, "V5b": df.z < 0}[name]
    return df[sel].reset_index(drop=True)


def s6_leak(th, om, arc):
    """S6: dZ2 with the m = 1 leak of the half-circle removed, plus bootstrap sd of raw and corrected dZ2 (descriptive
    star noise of a max statistic, not a calibrated null; no p-value by registration)."""
    lo, hi = arc
    if th.min() < lo - 1e-4 or th.max() > hi + 1e-4:
        raise SystemExit(f"S6: theta_z outside {arc} ({th.min():.4f}..{th.max():.4f}): angle convention changed?")
    kern, noise = arc_kernel(lo, hi, m=2, mmax=VC["S6_arc_mmax"])
    dz = f2_of(ZPlan(om, 2)(th, kern)[0])[0]
    rng = np.random.default_rng(VC["S6_seed"])
    raw, cor = [], []
    for _ in range(VC["S6_n_boot"]):
        j = rng.integers(0, len(th), len(th))
        P = ZPlan(om[j], 2)
        raw.append(f2_of(P(th[j])[0])[0])
        cor.append(f2_of(P(th[j], kern)[0])[0])
    return {"dZ2_leakcorr": float(dz), "boot_sd_raw": float(np.std(raw)), "boot_sd_leakcorr": float(np.std(cor)),
            "noise_factor": noise, "mmax": VC["S6_arc_mmax"], "arc": [lo, hi], "n_boot": VC["S6_n_boot"]}


def point_estimates(df, valid, f2_too, f1_too, arc=None):
    E = ring_edges()
    edges = np.array(CFG["rings_F1"]["Rg_edges_kpc"])
    Rmid = 0.5 * (edges[:-1] + edges[1:])
    out = {"N_F1": [], "t_hat": []}
    if f1_too:
        for r in range(len(E) - 1):
            d = df[(df.Lz >= E[r]) & (df.Lz < E[r + 1])]
            out["N_F1"].append(len(d))
            if len(d) < 2 or np.ptp(d.Omz.to_numpy(float)) == 0:
                # 29.11. (documented bug fix): before, an empty ring stopped 53 for every variant, also when V0 marks
                # it invalid (it then never enters b). t_hat = nan; if a V0-valid ring is empty, b is nan below.
                out["t_hat"].append(np.nan)
                print(f"     ring {r+1}: {len(d)} stars, t_hat undefined" + (" (valid in V0: b undefined)" if valid[r] else ""), flush=True)
                continue
            out["t_hat"].append(float(f1_of(zstat(d.thz.to_numpy(float), d.Omz.to_numpy(float), 1)[0])[0]))
        N, th = np.array(out["N_F1"], float), np.array(out["t_hat"])
        if np.isnan(th[valid]).any():      # sign rule then fails for this variant (b missing counts as not > 0)
            out["b"] = out["theil_sen"] = np.nan
        else:
            out["b"] = float(wfit(Rmid[valid], th[valid], N[valid]))
            out["theil_sen"] = float(theilslopes(th[valid], Rmid[valid])[0])
    if f2_too:
        lo, hi = CFG["window_F2_Lz_kpc_kms"]
        d = df[(df.Lz >= lo) & (df.Lz < hi)]
        if len(d) < 2:
            raise SystemExit(f"F2 window: {len(d)} stars, F2 undefined")
        dZ2, t2, _ = f2_of(zstat(d.thz.to_numpy(float), d.Omz.to_numpy(float), 2)[0])
        out.update(N_F2=len(d), dZ2=float(dZ2), t_hat2=float(t2))
        if arc is not None:
            out["S6"] = s6_leak(d.thz.to_numpy(float), d.Omz.to_numpy(float), arc)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--half", default="A" if REL == "dr3" else None, required=REL != "dr3")
    ap.add_argument("--only", default=",".join(VARIANTS))
    a = ap.parse_args()
    ref_path = os.path.join(SPIRAL_DIR, f"mocks_{REL}", f"{a.half}_V0", "results.json")
    if not os.path.exists(ref_path):
        raise SystemExit(f"{ref_path} missing: run 50 --full --half {a.half} first (V0 ring validity)")
    with open(ref_path, encoding="utf-8") as fh:
        ref = json.load(fh)
    valid = np.array(ref["F1"]["valid"], bool)
    if not ref["F1"]["gate"]:
        print(f"note: F1 gate failed in V0 ({valid.sum()}/12 valid): F1 variants not computed")
    names = [v for v in a.only.split(",") if v]
    if bad := set(names) - set(VARIANTS):
        raise SystemExit(f"unknown variants {bad}")
    base = os.path.join(OUT_DIR, f"53_spiral_variants_{a.half}{release_suffix(REL)}")
    ref50 = {"F1_b": ref["F1"]["b"], "F1_gate": ref["F1"]["gate"], "F2_dZ2": ref["F2"]["dZ2"]}
    res = {}
    if os.path.exists(base + ".json") and set(names) != set(VARIANTS):
        with open(base + ".json", encoding="utf-8") as fh:
            res = json.load(fh)
    if res and (res.get("ref50") != json.loads(json.dumps(ref50)) or res.get("valid_V0") != valid.tolist()):
        # 24.11.: a partial rerun (--only) used to merge variants computed against an older run of 50
        raise SystemExit(f"{base}.json was computed against another run of 50: rerun 53 without --only")
    res.setdefault("variants", {})
    res.update(release=REL, half=a.half, valid_V0=valid.tolist(), ref50=ref50)
    for v in names:
        t0, info = time.time(), {}
        df = variant_data(v, a.half, info)
        r = point_estimates(df, valid, True, v not in F2_ONLY and ref["F1"]["gate"], ARC.get(v))
        r.update(info, N=len(df), runtime_s=round(time.time() - t0, 1))
        res["variants"][v] = r
        del df
        print(f"{v:4s}: N = {r['N']:,}  b = {r.get('b', np.nan):7.1f}  Theil-Sen = {r.get('theil_sen', np.nan):7.1f}  "
              f"dZ2 = {r['dZ2']:8.1f}  t_hat2 = {r['t_hat2']:.0f}  {info or ''}  ({r['runtime_s']:.0f} s)", flush=True)
        if "S6" in r:
            q = r["S6"]
            print(f"      S6 (diagnostic): dZ2 raw {r['dZ2']:.0f} +- {q['boot_sd_raw']:.0f}, m=1 leak removed "
                  f"{q['dZ2_leakcorr']:.0f} +- {q['boot_sd_leakcorr']:.0f} (noise factor {q['noise_factor']:.1f})", flush=True)
        if v == "V0":       # the base must reproduce script 50 exactly, else the variants compare against something else
            # F1 is only computed when the V0 gate passed (24.11.: before, a failed gate crashed here on r["b"])
            ok1 = not ref["F1"]["gate"] or (np.allclose(r["t_hat"], [g["t_hat"] for g in ref["F1"]["rings"]], equal_nan=True)
                                            and np.isclose(r["b"], ref["F1"]["b"]))
            ok2 = np.isclose(r["dZ2"], ref["F2"]["dZ2"], rtol=1e-6)
            if not (ok1 and ok2):
                raise SystemExit(f"V0 does not reproduce {ref_path}: b {r.get('b')} vs {ref['F1']['b']}, "
                                 f"dZ2 {r['dZ2']} vs {ref['F2']['dZ2']}")
            print("     V0 reproduces " + ("t_hat, b and " if ref["F1"]["gate"] else "") + "dZ2 of script 50", flush=True)
    with open(base + ".json", "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1)
    summarize(res, base)


def summarize(res, base):
    V = res["variants"]
    have = [v for v in VARIANTS if v in V]
    rows = [{"variant": v, "N": V[v]["N"], "b": V[v].get("b", np.nan), "theil_sen": V[v].get("theil_sen", np.nan),
             "dZ2": V[v]["dZ2"], "t_hat2": V[v]["t_hat2"], "dZ2_S6": V[v].get("S6", {}).get("dZ2_leakcorr", np.nan)}
            for v in have]
    tab = pd.DataFrame(rows)
    tab.to_csv(base + ".csv", index=False)
    print("\n" + tab.to_string(index=False))
    syst = [v for v in ("V0", "V1", "V2", "V3") if v in V]
    if len(syst) == 4:
        for k in ("b", "theil_sen", "dZ2"):
            x = [V[v][k] for v in syst if k in V[v]]
            if len(x) == 4:
                print(f"sigma_syst({k}) = half range over V0-V3 = {0.5 * (max(x) - min(x)):.1f}"
                      f" (V1-V3 only: {0.5 * (max(x[1:]) - min(x[1:])):.1f})")
    f1v, f2v = [v for v in have if v != "V0" and v not in F2_ONLY], [v for v in have if v != "V0"]
    if all(v in V for v in VARIANTS):
        f1_same = all(V[v].get("b", -1) > 0 and V[v].get("theil_sen", -1) > 0 for v in f1v)
        f2_same = all(V[v]["dZ2"] > 0 for v in f2v)
        print(f"sign rule (section 5): F1 b > 0 and Theil-Sen > 0 in all of {f1v}: {f1_same}; "
              f"F2 dZ2 > 0 in all of {f2v}: {f2_same}")
    plot(res, base, have)


def plot(res, base, have):
    V = res["variants"]
    edges = np.array(CFG["rings_F1"]["Rg_edges_kpc"])
    Rmid = 0.5 * (edges[:-1] + edges[1:])
    valid = np.array(res["valid_V0"], bool)
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
    for i, v in enumerate([v for v in have if "t_hat" in V[v] and V[v]["t_hat"]]):
        th = np.array(V[v]["t_hat"])
        ax[0].plot(Rmid[valid] + 0.012 * (i - 3), th[valid], "o-" if v == "V0" else "o--", ms=4, lw=1.6 if v == "V0" else 0.9,
                   color="k" if v == "V0" else f"C{i}", label=f"{v}: b = {V[v]['b']:.0f}, Theil-Sen {V[v]['theil_sen']:.0f} Myr/kpc")
    ax[0].set_xlabel("Ringmitte R_g* [kpc]"); ax[0].set_ylabel("t̂ [Myr]")
    ax[0].set_title(f"a) F1: Wickelzeit je Ring in den Varianten ({valid.sum()} in V0 gültige Ringe)")
    ax[0].legend(fontsize=7)
    x = np.arange(len(have))
    d = [V[v]["dZ2"] for v in have]
    ax[1].bar(x, d, color=["k" if v == "V0" else ("C3" if v in F2_ONLY else "C0") for v in have])
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_xticks(x, have)
    ax[1].set_ylabel("ΔZ_2 = max Z_2(t>0) − max Z_2(t<0)")
    ax[1].set_title("b) F2: Asymmetrie der m=2-Mode je Variante (rot: nur F2)")
    s6 = [(xi, V[v]["S6"]) for xi, v in zip(x, have) if "S6" in V[v]]
    if s6:
        ax[1].errorbar([xi + 0.5 for xi, _ in s6], [q["dZ2_leakcorr"] for _, q in s6],
                       yerr=[q["boot_sd_leakcorr"] for _, q in s6], fmt="D", mfc="w", color="k", ms=6, capsize=3,
                       label="S6: m=1-Leck entfernt (Diagnose, ± Bootstrap)")
        ax[1].legend(fontsize=7)
    for xi, di, v in zip(x, d, have):
        ax[1].text(xi, di, f"N={V[v]['N_F2']:,}", ha="center", va="bottom", fontsize=7)
    which = "Neusterne" if res["half"] == "new" else f"Hälfte {res['half']}"
    fig.suptitle(f"Systematik-Varianten (Abschnitt 5), {res['release'].upper()} {which}: "
                 "nur Punktschätzungen, p-Werte kommen aus V0", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(base + ".png", dpi=130)
    print(f"wrote {base}.csv/.json/.png")


if __name__ == "__main__":
    main()
