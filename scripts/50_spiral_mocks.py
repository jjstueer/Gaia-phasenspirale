"""Mocks for the pre-registered phase-spiral test (docs/dr4_preregistration.md, sections 4, 6, 9).

--test  (minutes): timing, sign convention by injection, time-evenness of phase-mixed mocks, validation of the
        short path (mock theta -> (z, v_z) -> full action computation of script 46 -> same Z_m(t)).
--full  the registered mock set: P (ring validity), F2 noise mocks with C = 1 (F2 gate, v0.9.4), N_min per ring (computed
        for DR3 half A only, else config mocks.Nmin_frozen), F1-H0 and F1-power (b), F2-H0 and
        F2-power (dZ2); p-values, gates and decision for the analysed half. Stages are cached as npz in
        data/spiral/mocks_<release>/<half>_<pot>[_flat]/ and skipped on a rerun (delete the folder to redo).
        --scale k divides all mock counts by k (timing/debug only; results then go to a _scale<k> folder).

Injection rule (config "mocks"._doc): amplitude and phase of an injected mode = measured complex coefficient minus
the mean of the P mocks at the same t, so the selection imprint already in the mocks is not counted twice.

Uses the selection map of script 49 if present, else C = 1 (--flat forces C = 1).
Run:  py scripts/50_spiral_mocks.py --test|--full [--half A] [--pot V0] [--flat] [--scale 20]
"""
import argparse
import json
import os
import shutil
import time

import numpy as np
from scipy.stats import theilslopes

from spiral import (CFG, REL, SPIRAL_DIR, T, MOCK_COLS, MockSet, ZPlan, amplitude, actions, build_tables, load,
                    position, ring_edges, zmax_from_Jz, f1_of, f2_of, wfit)

SEL = os.path.join(SPIRAL_DIR, f"selection_{REL}", "C_map.npz")
MK = CFG["mocks"]
MK_DRAW = {k: v for k, v in MK.items() if k not in ("Nmin_frozen", "_doc_Nmin_frozen")}   # what cached stages depend on
I0 = int(np.argmin(np.abs(T)))
F1_GATE = 8                      # section 6: F1 needs at least 8 of 12 valid rings, else it enters Holm with p = 1


def cmap(flat, half):
    """C for the tested set: new stars need the n_new map (section 4, "Neusterne / alle"), halves A/B the n_rv map.
    No silent fallback to C = 1 for the confirmation set (null variant B only if entered in section 9)."""
    if flat:
        return None, "C = 1"
    if not os.path.exists(SEL):
        if half == "new":
            raise SystemExit(f"{SEL} missing: run 48 and 49 for {REL} first (or --flat if null variant B is registered)")
        return None, "C = 1 (no map)"
    d = np.load(SEL)
    num = str(d["numerator"]) if "numerator" in d else "n_rv"
    if (half == "new") != (num == "n_new"):
        raise SystemExit(f"{SEL} has numerator {num}, wrong for half {half}")
    if half == "new" and not d["done"].all():
        raise SystemExit(f"{SEL}: only {int(d['done'].sum())}/{len(d['done'])} pixels counted; finish 48 and rerun 49")
    return d["C"], f"C from 49 ({num}; {int(d['done'].sum())}/{len(d['done'])} pixels counted)"


def p_value(null, obs):
    """One-sided rank p with floor 1/(n+1); nan in the null (gate failed) counts as exceeding (conservative)."""
    null = np.asarray(null, float)
    return (1 + int(np.sum(np.isnan(null) | (null >= obs)))) / (len(null) + 1)


def inj(Cd, CP, k, n, m):
    """Injected (a, psi0) from the measured complex sum Cd and the P-mock mean CP at grid index k."""
    c = Cd[k] - CP[k]
    return float(amplitude(2 * abs(c) ** 2 / n, n)), float(np.angle(c) / m)


def calib_static(ms, plan, Cd, k, m, a, psi, rng, n_it=4, n_m=10):
    """Iterate the stationary term (a, psi) until the mean mock complex sum at grid index k equals the data's.
    The factor multiplies the selection, so the first-order rule in inj() misses the measured value
    (half A, F2 window: mock Z2(0) 3824 vs data 2917 before this step; fix of 20.11.)."""
    g = 0.5 * a * np.exp(1j * m * psi)
    for _ in range(n_it):
        Cm = np.mean([plan(ms.draw(rng, static=(2 * abs(g), m, np.angle(g) / m)))[1][k] for _ in range(n_m)])
        g += (Cd[k] - Cm) / ms.n
    return float(2 * abs(g)), float(np.angle(g) / m)


# ------------------------------------------------------------------------------------------------- test mode
def test(half, pot, flat):
    t00 = time.time()
    rng = np.random.default_rng(1)
    tab = build_tables(pot)
    C, ctxt = cmap(flat, half)
    df = load(half, pot, MOCK_COLS)
    E = ring_edges()
    ring = df[(df.Lz >= E[5]) & (df.Lz < E[6])].reset_index(drop=True)
    lo, hi = CFG["window_F2_Lz_kpc_kms"]
    win = df[(df.Lz >= lo) & (df.Lz < hi)].reset_index(drop=True)
    print(f"[{half}/{pot}] {ctxt}; ring 6 N = {len(ring):,}, F2 window N = {len(win):,}; load {time.time()-t00:.0f} s")

    t0 = time.time()
    ms = MockSet(tab, ring, C)
    tb = time.time() - t0
    P1 = ZPlan(ms.omega, 1)
    t0 = time.time()
    for _ in range(3):
        th = ms.draw(rng)
    td = (time.time() - t0) / 3
    t0 = time.time()
    for _ in range(3):
        P1(th)
    ts = (time.time() - t0) / 3
    print(f"timing ring 6: build {tb:.1f} s ({tb/len(ring)*1e6:.1f} us/star), draw {td*1000:.0f} ms, stat {ts*1000:.0f} ms; "
          f"{ms.n_flat} stars with empty selection row")

    Zd, Cd = P1(ring.thz.to_numpy(float))
    t1d, z1d = f1_of(Zd)
    kd = int(np.argmin(np.abs(T - t1d)))
    a1 = amplitude(Zd[kd], len(ring))
    print(f"data ring 6: t_hat = {t1d:.0f} Myr, max Z1[100,1500] = {z1d:.0f}, Z1(0) = {Zd[I0]:.0f}, a1(t_hat) = {a1:.3f}")
    for i in range(3):
        Z, _ = P1(ms.draw(rng))
        t1, z1 = f1_of(Z)
        print(f"  P mock {i}: max Z1[100,1500] = {z1:.1f}, Z1(0) = {Z[I0]:.1f}, max|Z(t)-Z(-t)| = {np.abs(Z - Z[::-1]).max():.1f}, t_hat = {t1:.0f}")
    for t_inj in (150, 300, 600):
        Z, _ = P1(ms.draw(rng, a=max(a1, 0.05), m=1, psi0=0.7, t_inj=t_inj))
        print(f"  injected m=1 a={max(a1,0.05):.3f} t_inj={t_inj}: t_hat (odd part) = {f1_of(Z)[0]:.0f}, argmax Z = {T[np.argmax(Z)]:.0f}")

    t0 = time.time()
    mw = MockSet(tab, win, C)
    P2 = ZPlan(mw.omega, 2)
    Z2d, C2d = P2(win.thz.to_numpy(float))
    dZd, t2d, _ = f2_of(Z2d)
    a2 = amplitude(Z2d[I0], len(win)); psi2 = np.angle(C2d[I0]) / 2
    print(f"F2 window: build {time.time()-t0:.0f} s; data dZ2 = {dZd:.0f}, t_hat2 = {t2d:.0f}, a2(0) = {a2:.3f}, psi2(0) = {psi2:.3f}")
    for i in range(2):
        Z, C2 = P2(mw.draw(rng))
        print(f"  P mock {i}: dZ2 = {f2_of(Z)[0]:.1f}, Z2(0) = {Z[I0]:.1f}, a2(0) = {amplitude(Z[I0], len(win)):.3f}, psi2 = {np.angle(C2[I0])/2:.3f}")
    CP = np.mean([P2(mw.draw(rng))[1] for _ in range(5)], axis=0)
    a0, ps0 = calib_static(mw, P2, C2d, I0, 2, *inj(C2d, CP, I0, mw.n, 2), rng)   # static term as in F2-H0 (full mode)
    Zs = np.mean([P2(mw.draw(rng, static=(a0, 2, ps0)))[0][I0] for _ in range(5)])
    print(f"  static term (calibrated at t = 0): a = {a0:.3f}, psi = {ps0:.3f}; mock Z2(0) = {Zs:.0f} vs data {Z2d[I0]:.0f}")
    for t_inj in (0, 50, 200, 400):
        Z, _ = P2(mw.draw(rng, a=a2, m=2, psi0=psi2, t_inj=t_inj, static=(a0, 2, ps0)))
        dz, t2, _ = f2_of(Z)
        print(f"  F2 injected t_inj={t_inj}: dZ2 = {dz:.0f}, t_hat2 = {t2:.0f}, Z2(0) = {Z[I0]:.0f}")

    R = ring.R.to_numpy(float)
    zmax = zmax_from_Jz(tab, R, ring.Jz.to_numpy(float))
    for i in range(5):
        th = ms.draw(rng, a=max(a1, 0.05), m=1, psi0=0.7, t_inj=300)
        z, vz = position(tab, R, zmax, th)
        J2, O2, th2 = actions(tab, R, z, vz)
        Za, _ = P1(th); Zb, _ = ZPlan(O2, 1)(th2)
        print(f"  validation mock {i}: max|dtheta| = {np.abs(np.angle(np.exp(1j*(th2-th)))).max():.1e}, "
              f"max|dOmega/Omega| = {np.abs(O2/ms.omega-1).max():.1e}, max|dZ1| = {np.abs(Za-Zb).max():.2f}")
    print(f"total {time.time()-t00:.0f} s")


# ------------------------------------------------------------------------------------------------- full mode
def cache_fingerprint(df, C, counts, pot):
    """What the cached stages depend on: the star table (every column 50 reads), the selection map, the mock
    settings and the config the mock draws read (t grid, omega bins, cuts, frame, F2 window, potential).
    A rerun after 45/46/49 or a config change must not silently reuse mocks of the old inputs."""
    import hashlib
    import pandas as pd
    h = lambda b: hashlib.sha256(b).hexdigest()[:16]
    return {"data": h(pd.util.hash_pandas_object(df, index=False).to_numpy().tobytes()) + f" N={len(df)}",
            "C": "flat" if C is None else h(np.ascontiguousarray(C).tobytes()),
            "mocks": h(json.dumps([MK_DRAW, CFG["rings_F1"], counts, T.tolist()], sort_keys=True, default=str).encode()),
            "config": h(json.dumps([CFG["stat"], CFG["cuts"], CFG["frame"], CFG["window_F2_Lz_kpc_kms"],
                                    CFG["potentials"][pot]], sort_keys=True, default=str).encode())}


class Stage:
    """Runs n mocks of one kind for one star set, caches the per-mock numbers (and the mean complex sum).
    The folder carries fingerprint.json; a mismatch stops the run (delete the folder to recompute).
    legacy_ok: adopt stages from before the fingerprint/kw records (20.11.) with a note. Only DR3 half A has such
    folders; for half B (dress rehearsal) and the confirmation set a folder without full records stops the run (24.11.)."""

    def __init__(self, folder, fp, legacy_ok):
        self.folder = folder
        self.legacy_ok = legacy_ok
        self.unverified = []          # reused injection stages from before 20.11. that carry no kw record
        os.makedirs(folder, exist_ok=True)
        path = os.path.join(folder, "fingerprint.json")
        if os.path.exists(path):
            old = json.load(open(path, encoding="utf-8"))
            new = [k for k in fp if k not in old]     # key added after the folder was made (20.11.: "config")
            bad = [k for k in fp if k in old and old[k] != fp[k]]
            if bad:
                raise SystemExit(f"{folder}: cached stages were made from other {bad} (old {[old.get(k) for k in bad]}, "
                                 f"now {[fp[k] for k in bad]}); delete the folder to recompute")
            if new and not legacy_ok:
                raise SystemExit(f"{folder}: fingerprint has no {new}; this set must start from an empty folder")
            if new:
                print(f"  note: {folder} fingerprint has no {new} (made before that key existed); adopting the current "
                      f"value, not verified", flush=True)
                with open(path, "w", encoding="utf-8") as fh:
                    json.dump({**old, **{k: fp[k] for k in new}}, fh, indent=1)
        else:
            if any(f.endswith(".npz") for f in os.listdir(folder)):
                if not legacy_ok:
                    raise SystemExit(f"{folder}: stages without fingerprint; this set must start from an empty folder")
                print(f"  note: {folder} has stages without fingerprint (made before 20.11.); adopting the current one",
                      flush=True)
            with open(path, "w", encoding="utf-8") as fh:
                json.dump(fp, fh, indent=1)

    def __call__(self, name, n, seed_key, ms, plan, of, **kw):
        """kw (injected amplitude, phase, age, static term) is stored with the stage and must match on reuse: the
        injection follows from data and code (e.g. the 20.11. static term), which the folder fingerprint does not see."""
        path = os.path.join(self.folder, name + ".npz")
        kws = json.dumps(kw, sort_keys=True, default=float)
        if os.path.exists(path):
            d = np.load(path)
            if "kw" in d.files and str(d["kw"]) != kws:
                raise SystemExit(f"{path}: made with injection {d['kw']}, now {kws}; delete the stage to recompute")
            if "kw" not in d.files and kw:
                if not self.legacy_ok:
                    raise SystemExit(f"{path}: injection stage without kw record; delete it to recompute")
                self.unverified.append(name)
            return {k: d[k] for k in d.files if k != "kw"}
        rng = np.random.default_rng([MK["seed"], *seed_key])
        t0 = time.time()
        rows, Csum = [], np.zeros(len(T), complex)
        for _ in range(n):
            Z, Cm = plan(ms.draw(rng, **kw))
            rows.append(of(Z)); Csum += Cm
        out = {f"s{j}": np.array([r[j] for r in rows], float) for j in range(len(rows[0]))}
        out["Cmean"] = Csum / n
        np.savez(path, kw=np.array(kws), **out)
        print(f"    {name}: {n} mocks, N = {ms.n:,}, {time.time()-t0:.0f} s", flush=True)
        return out


def nmin_for_ring(ms, a, psi, t_inj, n, seed_key):
    """Smallest N on the grid at which >= frac of n injected mocks give |t_hat - t_inj| < tol (section 9)."""
    rng = np.random.default_rng([MK["seed"], *seed_key])
    for N in MK["Nmin_grid"]:
        if N >= ms.n:
            break
        sub = ms.subset(np.sort(rng.choice(ms.n, N, replace=False)))
        plan = ZPlan(sub.omega, 1)
        hit = np.mean([abs(f1_of(plan(sub.draw(rng, a=a, m=1, psi0=psi, t_inj=t_inj))[0])[0] - t_inj) < MK["Nmin_tol_myr"]
                       for _ in range(n)])
        if hit >= MK["Nmin_frac"]:
            return N, hit
    return ms.n + 1, np.nan        # not reached on the grid below N_r: N_min > N_r, so the ring is invalid (section 9
                                   # "smallest N"; before 21.11. this returned N_r and the ring counted as valid untested)


def perm_b(that, valid, N, Rmid, n, rng):
    """F1 permutation null (section 3, F1 point 4): weighted slope after permuting t_hat over the valid rings, ring
    centres and weights N_r stay in place. Closed form of wfit: b = sum_i c_i y_i. nan if the gate fails."""
    if valid.sum() < F1_GATE:
        return np.full(n, np.nan)
    x, y, w = Rmid[valid], that[valid], N[valid]
    xc = x - np.sum(w * x) / np.sum(w)
    c = w * xc / np.sum(w * xc ** 2)
    return y[np.argsort(rng.random((n, len(y))), axis=1)] @ c


def b_from(that, valid, N, Rmid):
    """F1 slope (weighted LSQ, w = N_r) over valid rings, nan if the gate (>= 8 valid rings) fails."""
    if valid.sum() < F1_GATE:
        return np.nan, np.nan
    return wfit(Rmid[valid], that[valid], N[valid]), theilslopes(that[valid], Rmid[valid])[0]


def full(half, pot, flat, scale):
    t00 = time.time()
    nP, nH, nW, nN = (max(MK[k] // scale, 10) for k in ("n_P", "n_H0", "n_power", "n_Nmin"))
    folder = os.path.join(SPIRAL_DIR, f"mocks_{REL}", f"{half}_{pot}" + ("_flat" if flat else "") + (f"_scale{scale}" if scale > 1 else ""))
    tab = build_tables(pot)
    C, ctxt = cmap(flat, half)
    df = load(half, pot, MOCK_COLS)
    st = Stage(folder, cache_fingerprint(df, C, [nP, nH, nW, nN], pot), legacy_ok=(REL == "dr3" and half == "A"))
    E = ring_edges()
    Rmid = 0.5 * (np.array(CFG["rings_F1"]["Rg_edges_kpc"][:-1]) + np.array(CFG["rings_F1"]["Rg_edges_kpc"][1:]))
    q = MK["valid_quantile"]
    print(f"[{half}/{pot}] {ctxt}; mocks P/H0/power/Nmin = {nP}/{nH}/{nW}/{nN}; out {folder}", flush=True)
    res = {"release": REL, "half": half, "pot": pot, "selection": ctxt, "counts": [nP, nH, nW, nN]}

    # ---- F1: per ring P mocks, data, N_min
    rings = []
    for r in range(12):
        d = df[(df.Lz >= E[r]) & (df.Lz < E[r + 1])].reset_index(drop=True)
        if len(d) < 2 or np.ptp(d.Omz.to_numpy(float)) == 0:
            # 29.11. (documented bug fix): a ring with < 2 stars crashed ZPlan (division by max - min of Omega_z).
            # Such a ring is invalid anyway (N < N_min); no mocks, maxZ = -inf so it fails every validity test.
            rings.append(dict(ms=None, plan=None, N=len(d), t_hat=np.nan, maxZ=-np.inf, P99=np.nan, a=np.nan, psi=np.nan,
                              n_flat=0, Pthat_odd_sd=np.nan))
            print(f"  ring {r+1:2d}: N = {len(d)}: too few stars, invalid (no mocks)", flush=True)
            continue
        ms = MockSet(tab, d, C)
        plan = ZPlan(ms.omega, 1)
        P = st(f"P_ring{r+1:02d}", nP, (1, r), ms, plan, f1_of)
        Zd, Cd = plan(d.thz.to_numpy(float))
        th, mz = f1_of(Zd)
        k = int(np.argmin(np.abs(T - th)))
        a, psi = inj(Cd, P["Cmean"], k, ms.n, 1)
        rings.append(dict(ms=ms, plan=plan, N=ms.n, t_hat=th, maxZ=mz, P99=np.quantile(P["s1"], q), a=a, psi=psi,
                          n_flat=ms.n_flat, Pthat_odd_sd=float(np.std(P["s0"]))))
        print(f"  ring {r+1:2d}: N = {ms.n:7,}, t_hat = {th:5.0f}, max Z1 = {mz:8.1f} (P99 {rings[-1]['P99']:.1f}), a = {a:.3f}", flush=True)

    path = os.path.join(folder, "Nmin.npz")
    if not (REL == "dr3" and half == "A"):
        # section 9: N_min per ring is frozen from DR3 half A (V0, real C); it is not re-derived from the amplitude
        # of the tested set (before 20.11. this branch did not exist and DR4 would have used its own amplitude)
        nm = np.array(MK["Nmin_frozen"])
        print(f"  N_min frozen from config (section 9): {nm.tolist()}", flush=True)
    else:
        # the injection (a, psi, t_hat per ring) follows from data and code, which the folder fingerprint does not
        # fully see; store it with N_min and require a match on reuse, as Stage does with kw (21.11.)
        kws = json.dumps({"n": nN, "inj": [[g["a"], g["psi"], g["t_hat"]] for g in rings]}, default=float)
        d = np.load(path) if os.path.exists(path) else None
        if d is not None and "kw" in d.files and str(d["kw"]) != kws:
            raise SystemExit(f"{path}: made with other injection/n; delete it to recompute")
        if d is not None:
            nm = d["nmin"]
            if "kw" not in d.files:
                print(f"  note: {path} has no injection record (made before 21.11.); reused, not verified", flush=True)
        else:
            t0 = time.time()
            nm = np.array([nmin_for_ring(g["ms"], g["a"], g["psi"], g["t_hat"], nN, (2, r))[0] if g["ms"] is not None
                           else g["N"] + 1 for r, g in enumerate(rings)])
            np.savez(path, nmin=nm, kw=kws)
            print(f"    N_min: {time.time()-t0:.0f} s", flush=True)
    N = np.array([g["N"] for g in rings], float)
    that = np.array([g["t_hat"] for g in rings], float)
    valid = (N >= nm) & (np.array([g["maxZ"] for g in rings]) > np.array([g["P99"] for g in rings]))
    valid &= np.array([g["ms"] is not None for g in rings])       # placeholder rings (29.11.) are never valid
    b_obs, ts_obs = b_from(that, valid, N, Rmid)
    # t0 = N-weighted mean t_hat (registration, F1-H0) over the valid rings. With no valid ring (gate missed, p = 1
    # anyway) the mean over all rings: before 24.11. t0 was NaN there and the H0 injection never accepted a draw
    # (endless loop in MockSet.draw). Only the descriptive H0/power numbers depend on it; half A has 12/12 valid.
    w0 = valid if valid.any() else np.isfinite(that)     # placeholder rings have t_hat = nan (29.11.)
    t0_age = float(np.sum(N[w0] * that[w0]) / np.sum(N[w0]))
    print(f"F1 data: {valid.sum()}/12 rings valid, b = {b_obs:.1f} Myr/kpc (Theil-Sen {ts_obs:.1f}), t0 = {t0_age:.0f} Myr", flush=True)

    def f1_mocks(tag, t_of_ring, n, code):
        """Per ring n mocks with ring amplitude/phase at age t_of_ring[r]; returns b, Theil-Sen per mock."""
        TH = np.empty((n, 12)); MZ = np.empty((n, 12))
        for r, g in enumerate(rings):
            if g["ms"] is None:                # placeholder ring (29.11.): no mocks, never valid
                TH[:, r], MZ[:, r] = np.nan, -np.inf
                continue
            s = st(f"{tag}_ring{r+1:02d}", n, (code, r), g["ms"], g["plan"], f1_of, a=g["a"], m=1, psi0=g["psi"], t_inj=t_of_ring[r])
            TH[:, r], MZ[:, r] = s["s0"], s["s1"]
        P99 = np.array([g["P99"] for g in rings])
        V = (N >= nm) & (MZ > P99) & np.array([g["ms"] is not None for g in rings])
        out = np.array([b_from(TH[i], V[i], N, Rmid) for i in range(n)])
        return out[:, 0], out[:, 1], TH, V

    bH, tsH, _, _ = f1_mocks("F1H0", np.full(12, t0_age), nH, 3)
    rngP = np.random.default_rng([MK["seed"], 99])
    bP = perm_b(that, valid, N, Rmid, MK["n_perm"], rngP)
    pH = p_value(bH, b_obs) if np.isfinite(b_obs) else 1.0
    pP = p_value(bP, b_obs) if np.isfinite(b_obs) else 1.0
    gate1 = bool(valid.sum() >= F1_GATE)
    pF1 = max(pH, pP) if gate1 else 1.0    # intersection-union (v0.9.2); gate missed -> p = 1 (section 6; fixed 20.11.,
                                           # before: p entered Holm without the gate; half A had 12/12 valid, no effect)

    def pF1_of(x, th, v):
        """Combined F1 p of one power mock (its own permutation null with n_perm_power draws)."""
        if not np.isfinite(x) or v.sum() < F1_GATE:     # each power mock must pass the same gate as the data
            return 1.0
        return max(p_value(bH, x), p_value(perm_b(th, v, N, Rmid, MK["n_perm_power"], rngP), x))
    res["F1"] = {"rings": [{k: float(v) for k, v in g.items() if k not in ("ms", "plan")}
                           for g in rings],
                 "Nmin": nm.tolist(), "valid": valid.tolist(), "n_valid": int(valid.sum()), "gate": gate1,
                 "b": float(b_obs), "theil_sen": float(ts_obs), "t0": t0_age, "t0_all_rings": not valid.any(), "p": pF1, "p_H0": pH, "p_perm": pP,
                 "sigma_stat": float(max(np.nanstd(bH), np.nanstd(bP))), "H0_sd": float(np.nanstd(bH)),
                 "perm_sd": float(np.nanstd(bP)), "H0_gate_fail": int(np.isnan(bH).sum()),
                 "H0_theil_sen_sd": float(np.nanstd(tsH)), "power": {}}
    print(f"F1-H0: b = {np.nanmean(bH):.1f} +- {np.nanstd(bH):.1f} (gate failed in {np.isnan(bH).sum()}); p_H0 = {pH:.4f}; "
          f"permutation sd = {np.nanstd(bP):.1f}, p_perm = {pP:.2e}; p_F1 = {pF1:.4f}", flush=True)
    for bi in MK["F1_b_inj_myr_per_kpc"]:
        bW, _, THW, VW = f1_mocks(f"F1pow{bi}", t0_age + bi * (Rmid - MK["F1_Rg_pivot_kpc"]), nW, 4 + bi)
        pW = np.array([pF1_of(x, THW[i], VW[i]) for i, x in enumerate(bW)])
        pw = [float(np.mean(pW <= al)) for al in (MK["alpha_holm_first"], MK["alpha"])]
        res["F1"]["power"][str(bi)] = {"recovered_b_mean": float(np.nanmean(bW)), "recovered_b_sd": float(np.nanstd(bW)),
                                       "power_0.025": pw[0], "power_0.05": pw[1]}
        print(f"F1-power b_inj = {bi}: recovered b = {np.nanmean(bW):.1f} +- {np.nanstd(bW):.1f}; power(0.025) = {pw[0]:.2f}, power(0.05) = {pw[1]:.2f}", flush=True)
    for g in rings:
        g.pop("ms"); g.pop("plan")

    # ---- F2
    lo, hi = CFG["window_F2_Lz_kpc_kms"]
    w = df[(df.Lz >= lo) & (df.Lz < hi)].reset_index(drop=True)
    if len(w) < 2 or np.ptp(w.Omz.to_numpy(float)) == 0:
        raise SystemExit(f"F2 window: {len(w)} stars, F2 is undefined (29.11.: before, ZPlan crashed here)")
    ms = MockSet(tab, w, C)
    p2, p1 = ZPlan(ms.omega, 2), ZPlan(ms.omega, 1)
    P = st("F2_P", nP, (10,), ms, p2, f2_of)
    Z2d, C2d = p2(w.thz.to_numpy(float))
    dZ, t2, zmax2 = f2_of(Z2d)
    # Gate (v0.9.4, 20.11., changed after inspecting half A): max Z2 against noise, i.e. P mocks with C = 1. The
    # selection-only P99 (registered up to v0.9.3) cannot be passed when the selection imprints more m=2 than the data
    # (half A, real C: 13681 vs data 4468). Whether the m=2 winds is decided by dZ2 against F2-H0, not by the gate.
    N0 = P if C is None else st("F2_noise", nP, (14,), MockSet(tab, w, None), p2, f2_of)
    g99 = float(np.quantile(N0["s2"], q))
    gate = bool(zmax2 > g99)
    t1w = f1_of(p1(w.thz.to_numpy(float))[0])[0]
    a0_1, psi0_1 = inj(C2d, P["Cmean"], I0, ms.n, 2)
    a0, psi0 = calib_static(ms, p2, C2d, I0, 2, a0_1, psi0_1, np.random.default_rng([MK["seed"], 13]))
    kmax = int(np.argmax(Z2d))
    print(f"F2 data: N = {ms.n:,}, dZ2 = {dZ:.1f}, t_hat2 = {t2:.0f}, max Z2 = {zmax2:.0f} (gate P99 noise {g99:.0f}: {gate}; selection-only P99 {np.quantile(P['s2'], q):.0f}), "
          f"A2(0) = {amplitude(Z2d[I0], ms.n):.3f}, psi2(0) = {np.angle(C2d[I0])/2:.3f}; injected a(0) = {a0:.3f}, psi = {psi0:.3f} "
          f"(first order {a0_1:.3f}, {psi0_1:.3f}); "
          f"t_hat1 = {t1w:.0f}", flush=True)
    H = st("F2_H0", nH, (11,), ms, p2, lambda Z: (*f2_of(Z), Z[I0]), a=a0, m=2, psi0=psi0, t_inj=0.0)
    pF2 = p_value(H["s0"], dZ) if gate else 1.0
    am, psim = inj(C2d, H["Cmean"], kmax, ms.n, 2)    # 20.11.: winding part = data minus H0 mean (H0 carries the static term)
    print(f"F2-H0: dZ2 = {H['s0'].mean():.1f} +- {H['s0'].std():.1f}; mock Z2(0) = {H['s3'].mean():.0f} vs data {Z2d[I0]:.0f}; p = {pF2:.4f}", flush=True)
    res["F2"] = {"N": ms.n, "dZ2": float(dZ), "t_hat2": float(t2), "maxZ2": float(zmax2), "P99": g99, "P99_selection_only": float(np.quantile(P["s2"], q)),
                 "gate": gate, "gate_rule": "noise (C = 1), v0.9.4", "A2_0": float(amplitude(Z2d[I0], ms.n)), "psi2_0": float(np.angle(C2d[I0]) / 2),
                 "inj_a0": a0, "inj_psi0": psi0, "inj_a0_first_order": a0_1, "inj_psi0_first_order": psi0_1, "inj_a_max": am, "t_at_maxZ2": float(T[kmax]), "t_hat1": float(t1w),
                 "p": pF2, "H0_mean": float(H["s0"].mean()), "sigma_stat": float(H["s0"].std()),
                 "H0_Z2_0_mean": float(H["s3"].mean()), "Z2_0_data": float(Z2d[I0]), "power": {}}
    for ti in MK["F2_t_inj_myr"]:
        W = st(f"F2pow{ti}", nW, (12, ti), ms, p2, f2_of, a=am, m=2, psi0=psim, t_inj=float(ti), static=(a0, 2, psi0))
        ok = W["s2"] > g99                              # each power mock must pass the same gate as the data
        pw = [np.mean([o and p_value(H["s0"], x) <= al for x, o in zip(W["s0"], ok)]) for al in (MK["alpha_holm_first"], MK["alpha"])]
        res["F2"]["power"][str(ti)] = {"dZ2_mean": float(W["s0"].mean()), "t_hat2_median": float(np.median(W["s1"])),
                                       "power_0.025": pw[0], "power_0.05": pw[1]}
        print(f"F2-power t_inj = {ti}: dZ2 = {W['s0'].mean():.0f}, t_hat2 median = {np.median(W['s1']):.0f}; "
              f"power(0.025) = {pw[0]:.2f}, power(0.05) = {pw[1]:.2f}", flush=True)

    # ---- Holm over the family {F1, F2}
    ps = {"F1": pF1, "F2": pF2}
    lo_k = min(ps, key=ps.get)
    sig = {k: False for k in ps}
    if ps[lo_k] <= MK["alpha_holm_first"]:
        sig[lo_k] = True
        other = "F2" if lo_k == "F1" else "F1"
        sig[other] = ps[other] <= MK["alpha"]
    res["holm_significant"] = sig
    res["runtime_min"] = (time.time() - t00) / 60
    res["stages_injection_unverified"] = st.unverified
    if st.unverified:
        print(f"WARNING: {len(st.unverified)} reused injection stages have no kw record ({st.unverified[:4]} ...); "
              f"their injection may differ from the one in results.json. Delete them for a clean run.", flush=True)
    with open(os.path.join(folder, "results.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, default=float)
    # data/ is git-ignored: the versioned copy of the test result goes to outputs/ (runbook: commit it at once; 25.11.)
    from _common import OUT_DIR, release_suffix
    copy = os.path.join(OUT_DIR, f"50_results_{os.path.basename(folder)}{release_suffix(REL)}.json")
    shutil.copyfile(os.path.join(folder, "results.json"), copy)
    print(f"Holm: {sig}; total {res['runtime_min']:.1f} min; wrote {folder}/results.json and {copy}", flush=True)


def plot(half, pot, flat, scale):
    """Figure from the cached stages and results.json of --full (no star data loaded)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from _common import OUT_DIR, release_suffix
    tag = f"{half}_{pot}" + ("_flat" if flat else "") + (f"_scale{scale}" if scale > 1 else "")
    folder = os.path.join(SPIRAL_DIR, f"mocks_{REL}", tag)
    res = json.load(open(os.path.join(folder, "results.json"), encoding="utf-8"))
    f1, f2 = res["F1"], res["F2"]
    ld = lambda n: np.load(os.path.join(folder, n + ".npz"))
    Eg = np.array(CFG["rings_F1"]["Rg_edges_kpc"]); Rmid = 0.5 * (Eg[:-1] + Eg[1:])     # as in full(), from config
    N = np.array([g["N"] for g in f1["rings"]]); that = np.array([g["t_hat"] for g in f1["rings"]])
    P99 = np.array([g["P99"] for g in f1["rings"]]); nm = np.array(f1["Nmin"]); valid = np.array(f1["valid"])

    def bs(tag_):
        # placeholder rings (< 2 stars, 29.11.) have no mock stage: t_hat nan, max Z = -inf (never valid), as in full()
        st_ = [ld(f"{tag_}_ring{r+1:02d}") if np.isfinite(g["t_hat"]) else None for r, g in enumerate(f1["rings"])]
        n_ = next(len(s["s0"]) for s in st_ if s is not None)
        TH = np.stack([s["s0"] if s is not None else np.full(n_, np.nan) for s in st_], 1)
        MZ = np.stack([s["s1"] if s is not None else np.full(n_, -np.inf) for s in st_], 1)
        return np.array([b_from(TH[i], (N >= nm) & (MZ[i] > P99), N, Rmid)[0] for i in range(len(TH))])

    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    a = ax[0, 0]
    a.scatter(Rmid[valid], that[valid], s=N[valid] / 4000, c="k", label="Daten, Fläche ∝ N")
    a.scatter(Rmid[~valid], that[~valid], s=30, facecolors="none", edgecolors="r", label="ungültig")
    xx = Eg[[0, -1]]
    if f1["gate"]:      # gate missed (e.g. few new stars in DR4): no slope lines; polyfit/theilslopes fail below 2 rings
        c = np.polyfit(Rmid[valid], that[valid], 1, w=np.sqrt(N[valid]))
        a.plot(xx, np.polyval(c, xx), "C0-", label=f"gewichtet (w = N): b = {f1['b']:.0f} Myr/kpc")
        ts = theilslopes(that[valid], Rmid[valid])
        a.plot(xx, ts[1] + ts[0] * xx, "C1--", label=f"Theil-Sen: b = {ts[0]:.0f} Myr/kpc")
    a.axhline(f1["t0"], color="gray", lw=0.8, ls=":", label=f"t0 = {f1['t0']:.0f} Myr (F1-H0)")
    a.set_xlabel(f"R_g* = L_z / {CFG['rings_F1']['Rg_ref_vc_kms']:.0f} km/s [kpc]"); a.set_ylabel("t̂_r [Myr] (argmax des ungeraden Teils)")
    a.set_title(f"F1 Daten: {f1['n_valid']}/12 Ringe gültig"); a.legend(fontsize=8)

    a = ax[0, 1]
    bH = bs("F1H0")
    bP = perm_b(that, valid, N, Rmid, MK["n_perm"], np.random.default_rng([MK["seed"], 99]))
    bb = np.linspace(-150, 300, 181)
    a.hist(np.clip(bH[np.isfinite(bH)], -150, 300), bins=bb, color="C0", alpha=0.7, label=f"F1-H0-Mocks (n = {len(bH)}), registriert")
    bP = bP[np.isfinite(bP)]      # all nan when the gate is missed
    a.hist(np.clip(bP, -150, 300), bins=bb, weights=np.full(len(bP), len(bH) / max(len(bP), 1)), color="C2", alpha=0.4, label=f"Permutation der Ringe (registriert 19.11.), p = {f1.get('p_perm', float('nan')):.1e}")
    for bi, col in zip(MK["F1_b_inj_myr_per_kpc"], ("C3", "C4", "C5")):
        bW = bs(f"F1pow{bi}")
        a.hist(np.clip(bW[np.isfinite(bW)], -150, 300), bins=bb, histtype="step", color=col, lw=1.5,
               label=f"Power b_inj = {bi}: {f1['power'][str(bi)]['power_0.025']:.2f}")
    a.axvline(f1["b"] if np.isfinite(f1["b"]) else 0, color="k" if np.isfinite(f1["b"]) else "none", lw=2, label=f"Daten b = {f1['b']:.0f}, p_F1 = max(p_H0, p_perm) = {f1['p']:.4f}")
    a.set_yscale("log"); a.set_xlabel("b [Myr/kpc] (Ränder: gekappt)"); a.set_ylabel("Anzahl (Permutation auf n_H0 skaliert)"); a.set_title("F1: Nullverteilungen und Power"); a.legend(fontsize=7)

    a = ax[1, 0]
    H = ld("F2_H0")["s0"]
    a.hist(H, bins=40, color="C0", alpha=0.7, label=f"F2-H0 stationär (n = {len(H)})")
    for ti, col in zip(MK["F2_t_inj_myr"], ("C3", "C4", "C5")):
        W = ld(f"F2pow{ti}")["s0"]
        a.hist(W, bins=30, histtype="step", color=col, label=f"windend t_inj = {ti}: Power {f2['power'][str(ti)]['power_0.025']:.2f}")
    a.axvline(f2["dZ2"], color="k", lw=2, label=f"Daten ΔZ2 = {f2['dZ2']:.0f}, p = {f2['p']:.4f}")
    a.set_xlabel("ΔZ2 = max Z2[20,1500] − max Z2[−1500,−20]"); a.set_ylabel("Anzahl"); a.legend(fontsize=7)
    a.set_title(f"F2: Fenster L_z {CFG['window_F2_Lz_kpc_kms'][0]:.0f}–{CFG['window_F2_Lz_kpc_kms'][1]:.0f}, N = {f2['N']:,}, Tor {'passiert' if f2['gate'] else 'verfehlt'}")

    a = ax[1, 1]
    mz = np.array([g["maxZ"] for g in f1["rings"]])
    a.semilogy(Rmid, mz, "ko-", label="Daten max Z1 auf [100, 1500]")
    a.semilogy(Rmid, P99, "C0s--", label="99-%-Quantil P-Mocks")
    a2 = a.twinx(); a2.semilogy(Rmid, N, "C2^:", label="N_r"); a2.semilogy(Rmid, nm, "C2v-", label="N_min")
    a2.set_ylabel("Anzahl Sterne", color="C2")
    a.set_xlabel("R_g* [kpc]"); a.set_ylabel("Z1"); a.set_title("Ring-Gültigkeit")
    h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); a.legend(h1 + h2, l1 + l2, fontsize=8)
    role = {"A": "Hälfte A ist Entwicklungsmenge, keine Bestätigung", "B": "Hälfte B: Generalprobe",
            "new": "Neusterne: registrierte Bestätigungsmenge"}.get(half, "")
    fig.suptitle(f"50: Mock-Kalibrierung {REL.upper()} {'Neusterne' if half == 'new' else 'Hälfte ' + half}, {pot}, "
                 f"{res['selection']}, Mocks P/H0/Power = {res['counts'][0]}/{res['counts'][1]}/{res['counts'][2]} — {role}",
                 fontsize=10)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"50_mocks_{tag}{release_suffix(REL)}.png")
    fig.savefig(out, dpi=120)
    print(f"wrote {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--plot", action="store_true")
    # DR3: default half A (search set). Any other release: no default, so a bare call cannot run on DR4 data
    # outside the registered set ("new") by accident.
    ap.add_argument("--half", default="A" if REL == "dr3" else None, required=REL != "dr3")
    ap.add_argument("--pot", default="V0")
    ap.add_argument("--flat", action="store_true")
    ap.add_argument("--scale", type=int, default=1)
    a = ap.parse_args()
    if a.test:
        test(a.half, a.pot, a.flat)
    if a.full:
        full(a.half, a.pot, a.flat, a.scale)
    if a.plot:
        plot(a.half, a.pot, a.flat, a.scale)
