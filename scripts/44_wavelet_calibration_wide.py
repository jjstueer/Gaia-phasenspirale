"""Schritt 26 (weit, Wavelet): das Wavelet aus 41 im weiten (L_z, v_R)-Raum, mit denselben
Regeln wie 41 (vorab festgelegte Fenster, Kontrollfenster gleicher Dichte, Injektionen).

Weite Probe und Gitter: wideplane.py (7.5 <= R < 8.7 kpc, |z| < 1 kpc, Parallaxe S/N > 5, ungewichtet).
Gitter: L_z 242 Bins zu 10.0 kpc km/s (= 1.23 km/s in v_phi bei R0), v_R 180 Bins zu 1.22 km/s,
also in Geschwindigkeitseinheiten fast isotrop -> Wavelet-Skalen j=2,3 bedeuten dasselbe wie lokal.
Fenster: Ellipsen 65 x 8 (L_z x v_R), Zentren L_z = R0 * v_phi.
Statistik: frac = (w2+w3)[m].sum() / c3[m].sum(); Dichte logmu = log10(mean c3 in m).
Grenzen: nulltest.calib_limits (f_sens, f_ul).

Run:  py scripts/44_wavelet_calibration_wide.py      (Ausgabe outputs/44_wavelet_calibration_wide.*)
"""
import json
import math
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np

import nulltest as nt
import wideplane as wp
from _common import a_trous

PAD = 40
NX = wp.BINS_LZ + 2 * PAD
NY = wp.BINS_VR + 2 * PAD
LLO = wp.LZ_RANGE[0] - PAD * wp.DLZ
RLO = wp.VR_RANGE[0] - PAD * wp.DVR
SCALES_J = 3
SIGMAS = (4.0, 8.0)                       # Klumpenbreite in km/s (L_z-Breite = R0 * sigma)
FRACS = (0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8)
N_QUIET = 4
QUIET_SEP = 5.0                           # in Ellipsen-Einheiten (= 40 km/s)
SEED = 44
OUT_BASE = os.path.join(nt.OUT_DIR, "44_wavelet_calibration_wide")
LOG = []


def log(s=""):
    print(str(s).encode("ascii", "replace").decode(), flush=True)
    LOG.append(str(s))


def hist_ext(lz, vR, w):
    ix = np.floor((lz - LLO) / wp.DLZ).astype(np.int64)
    iy = np.floor((vR - RLO) / wp.DVR).astype(np.int64)
    ok = (ix >= 0) & (ix < NX) & (iy >= 0) & (iy < NY)
    return np.bincount(ix[ok] * NY + iy[ok], weights=w[ok], minlength=NX * NY).reshape(NX, NY)


def transform(H):
    c, wl = a_trous(H, SCALES_J)
    return c[SCALES_J], wl[2] + wl[3]


def crop(A):
    return A[PAD:PAD + wp.BINS_LZ, PAD:PAD + wp.BINS_VR]


def stat(c3c, Ec, m):
    return float(Ec[m].sum() / c3c[m].sum()), float(c3c[m].mean())


def main():
    t0 = time.time()
    lz, vR, _, w = wp.load_wide_sample()
    log(f"weite Probe: {len(lz):,} Sterne (ungewichtet); Gitter {wp.BINS_LZ}x{wp.BINS_VR}, "
        f"erweitert {NX}x{NY}; dLz/R0 = {wp.DLZ / wp.R_SUN:.3f} km/s, dvR = {wp.DVR:.3f} km/s")
    H0 = hist_ext(lz, vR, w)
    c3f, Ef = transform(H0)
    c3c, Ec = crop(c3f), crop(Ef)

    windows, frozen = wp.load_windows()
    for wd in windows:
        m = wp.ellipse_mask(wd["x"], wd["y"])
        wd["frac0"], wd["mu"] = stat(c3c, Ec, m)
        wd["logmu"] = float(np.log10(wd["mu"]))

    xs = np.arange(wp.LZ_RANGE[0] + wp.CTRL_MARGIN_LZ, wp.LZ_RANGE[1] - wp.CTRL_MARGIN_LZ + 1e-9, wp.CTRL_STEP_LZ)
    ys = np.arange(wp.VR_RANGE[0] + wp.CTRL_MARGIN_VR, wp.VR_RANGE[1] - wp.CTRL_MARGIN_VR + 1e-9, wp.CTRL_STEP_VR)
    ctrl, n_cand, n_near, n_dens = [], 0, 0, 0
    for cx in xs:
        for cy in ys:
            n_cand += 1
            if any(wp.sdist(cx, cy, wd["x"], wd["y"]) < wp.CTRL_EXCLUDE for wd in windows):
                n_near += 1
                continue
            frac, mu = stat(c3c, Ec, wp.ellipse_mask(cx, cy))
            if mu < nt.MIN_NULL_MEAN:
                n_dens += 1
                continue
            ctrl.append({"x": float(cx), "y": float(cy), "frac": frac, "mu": mu, "logmu": float(np.log10(mu))})
    all_fracs = np.array([c["frac"] for c in ctrl])
    log(f"Kontrollen: {n_cand} Kandidaten, {n_near} nahe Fenster, {n_dens} zu dünn, {len(ctrl)} behalten; "
        f"Median {np.median(all_fracs)*100:.2f} %, 95 % {np.percentile(all_fracs, 95)*100:.2f} %")

    points = []
    for wd in windows:
        floor95, sel = nt.local_floor(ctrl, wd["logmu"])
        wd.update(floor95=floor95, n_sel=int(len(sel)), p=nt.p_emp(wd["frac0"], sel))
        points.append({"name": wd["name"], "control": False, "x": wd["x"], "y": wd["y"], "frac0": wd["frac0"],
                       "logmu": wd["logmu"], "floor95": floor95, "p": wd["p"], "n_sel": wd["n_sel"],
                       "median_sel": float(np.median(sel))})
        log(f"  {wd['name']}: frac0={wd['frac0']*100:.2f} %, Median ähnl.={np.median(sel)*100:.2f} %, "
            f"floor95={floor95*100:.2f} %, p={wd['p']:.3f} (n={len(sel)}, logmu={wd['logmu']:.2f})")

    med = float(np.median(all_fracs))
    quiet = []
    for c in sorted(ctrl, key=lambda c: abs(c["frac"] - med)):
        if len(quiet) >= N_QUIET:
            break
        if any(wp.sdist(c["x"], c["y"], o["x"], o["y"]) < QUIET_SEP for o in windows + quiet):
            continue
        quiet.append(c)
    for i, q in enumerate(quiet):
        floor95, sel = nt.local_floor(ctrl, q["logmu"])
        points.append({"name": f"Ruhe {i+1} ({q['x']:.0f}, {q['y']:.0f})", "control": True, "x": q["x"], "y": q["y"],
                       "frac0": q["frac"], "logmu": q["logmu"], "floor95": floor95,
                       "p": nt.p_emp(q["frac"], sel), "n_sel": int(len(sel)), "median_sel": float(np.median(sel))})

    rng = np.random.default_rng(SEED)
    for pt in points:
        x, y = pt["x"], pt["y"]
        m = wp.ellipse_mask(x, y)
        R_real = float(np.count_nonzero(wp.sdist(lz, vR, x, y) < 1.0))
        pt["R_real"], pt["response"] = R_real, {}
        for s in SIGMAS:
            norm = 1.0 - math.exp(-wp.VR_SCALE ** 2 / (2.0 * s * s))   # Anteil des Klumpens in der Ellipse
            deltas = []
            for f in FRACS:
                k = max(1, int(round(f * R_real / norm)))
                px = rng.normal(x, wp.R_SUN * s, k)
                py = rng.normal(y, s, k)
                c3i, Ei = transform(H0 + hist_ext(px, py, np.ones(k)))
                deltas.append(stat(crop(c3i), crop(Ei), m)[0] - pt["frac0"])
            pt["response"][str(s)] = deltas
        _, sel = nt.local_floor(ctrl, pt["logmu"])
        lim = {str(s): nt.calib_limits(FRACS, pt["response"][str(s)], pt["frac0"], sel) for s in SIGMAS}
        pt["f_sens"] = {key: v["f_sens"] for key, v in lim.items()}
        pt["f_ul"] = {key: v["f_ul"] for key, v in lim.items()}
        log(f"{pt['name']}: Antwort sigma4 = " + ", ".join(f"{d*100:.1f}" for d in pt["response"]["4.0"])
            + f" %; f_sens = {pt['f_sens']['4.0']}")

    # Grafik: Karte + Vorab-Test + Antwortkurven
    fig, ax = plt.subplots(1, 3, figsize=(21, 6.5))
    a = ax[0]
    fr = Ec / c3c
    fr[c3c < nt.MIN_NULL_MEAN] = np.nan
    v = float(np.nanpercentile(np.abs(fr), 99))
    im = a.imshow(fr.T * 100, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-v * 100, vmax=v * 100,
                  extent=[*wp.LZ_RANGE, *wp.VR_RANGE])
    fig.colorbar(im, ax=a, label="Wavelet-Überschuss (w2+w3)/c3 [%]")
    a.scatter([c["x"] for c in ctrl], [c["y"] for c in ctrl], s=3, c="k", alpha=.3)
    for wd in windows:
        a.add_patch(Ellipse((wd["x"], wd["y"]), 2 * wp.LZ_SCALE, 2 * wp.VR_SCALE, fill=False, lw=1.5, color="k"))
        a.text(wd["x"], wd["y"] + wp.VR_SCALE + 2, wd["name"], ha="center", fontsize=8)
    a.set_xlabel("$L_z$ [kpc km/s] (negativ = mitrotierend)"); a.set_ylabel("$v_R$ [km/s]")
    a.set_title("a) Wavelet-Karte, weites Volumen (7,5–8,7 kpc)")
    a = ax[1]
    a.hist(all_fracs * 100, bins=40, color="0.6")
    for wd in windows:
        a.axvline(wd["frac0"] * 100, color="C3", lw=1)
        a.text(wd["frac0"] * 100, a.get_ylim()[1] * .95, " " + wd["name"], rotation=90, va="top", fontsize=8, color="C3")
    a.set_xlabel("Wavelet-Überschuss im Fenster [%]"); a.set_ylabel("Anzahl Kontrollfenster")
    a.set_title("b) Vorab-Fenster gegen zufällige Fenster")
    a = ax[2]
    for i, pt in enumerate(points):
        a.plot(np.array(FRACS) * 100, np.array(pt["response"]["4.0"]) * 100, "-o", ms=3,
               color="0.6" if pt["control"] else f"C{i % 10}", label=None if pt["control"] else pt["name"])
    a.plot([0, 80], [0, 80], "k", lw=.6, alpha=.4)
    a.set_xlabel("eingesetzte Gruppe f [% der Sterne im Fenster]"); a.set_ylabel("gemessener zusätzlicher Überschuss [%]")
    a.set_title("c) Antwort auf eingesetzte Gruppen (σ = 4 km/s; grau = ruhige Kontrollen)")
    a.legend(fontsize=7, ncol=2)
    fig.suptitle("Schritt 26 (weit, Wavelet): vorab festgelegte Fenster im (L_z, v_R)-Raum", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(OUT_BASE + ".png", dpi=130)

    out = {"n_stars": int(len(lz)), "windows_frozen_on": frozen, "pad_bins": PAD, "scales_J": SCALES_J,
           "sigmas": list(SIGMAS), "fracs": list(FRACS), "points": points,
           "control": [{k: c[k] for k in ("x", "y", "frac", "logmu")} for c in ctrl],
           "runtime_s": time.time() - t0}
    with open(OUT_BASE + ".json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    with open(OUT_BASE + "_log.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
    log(f"Laufzeit {time.time() - t0:.0f} s -> {OUT_BASE}.png/.json")


if __name__ == "__main__":
    main()
