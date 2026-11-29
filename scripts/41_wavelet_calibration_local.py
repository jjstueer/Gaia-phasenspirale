"""Schritt 26 (lokal, Wavelet): Kalibrierung des a-trous-Wavelets als Detektor fuer
Bewegungsgruppen, analog zur Kalibrierung des Misch-Tests in Skript 39, aber ohne
Mischen (Null-Test entfaellt, daher schnell).

Statistik fuer ein Fenster m:  frac = (w_2 + w_3)[m].sum() / c_3[m].sum()
(Detailebenen w_j = c_{j-1} - c_j, Ueberschuss bei ~3-15 km/s gegenueber dem Glaettungsniveau c_3).
Dichte fuer die Floor-Zuordnung: logmu = log10(mean c_3 ueber m).
Wavelet: _common.a_trous (B3-Spline, a-trous).  Grenzen: nulltest.calib_limits
(f_sens = Groesse, bei der die Antwort floor95 - Median erreicht; f_ul = 95 %-Obergrenze).

Histogramm und Transformation laufen auf einem um PAD Bins erweiterten Gitter, damit
die Randbereiche echte Daten enthalten; danach wird auf das nt-Gitter zurueckgeschnitten.
"""
import json
import math
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import nulltest as nt
from _common import a_trous

# --- Konstanten -------------------------------------------------------------
R_AP = 8.0                 # Fensterradius [km/s]
PAD = 40                   # Erweiterung des Gitters auf jeder Seite [Bins]
NX = nt.BINS_VPHI + 2 * PAD
NY = nt.BINS_VR + 2 * PAD
VLO = nt.VPHI_RANGE[0] - PAD * nt.DX
RLO = nt.VR_RANGE[0] - PAD * nt.DY
SIGMAS = (4.0, 8.0)
FRACS = (0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8)
N_QUIET = 4
CTRL_STEP = 8.0
CTRL_EDGE = 12.0
CTRL_WIN_SEP = 20.0
QUIET_SEP = 40.0
CLUMP_R = 8.0
SEED = 41
SCALES_J = 3

LOG = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def hist_ext(vphi, vR, w):
    """Gewichtetes Histogramm auf dem erweiterten Gitter (NX x NY, Index [vphi, vR])."""
    ix = np.floor((vphi - VLO) / nt.DX).astype(np.int64)
    iy = np.floor((vR - RLO) / nt.DY).astype(np.int64)
    ok = (ix >= 0) & (ix < NX) & (iy >= 0) & (iy < NY)
    flat = ix[ok] * NY + iy[ok]
    return np.bincount(flat, weights=w[ok], minlength=NX * NY).reshape(NX, NY)


def transform(H):
    """Erweitertes Histogramm -> (c_3, w_2 + w_3) auf dem erweiterten Gitter."""
    c, wl = a_trous(H, SCALES_J)
    return c[SCALES_J], wl[2] + wl[3]


def crop(A):
    return A[PAD:PAD + nt.BINS_VPHI, PAD:PAD + nt.BINS_VR]


def stat(c3c, Ec, m):
    """Returns (frac, mu) fuer die Maske m auf dem nt-Gitter."""
    mu = float(c3c[m].mean())
    frac = float(Ec[m].sum() / c3c[m].sum())
    return frac, mu


def plot(fr_map, c3c, ctrl, windows, points, all_fracs, p95_all):
    fig, ax = plt.subplots(2, 2, figsize=(16, 12))

    a = ax[0, 0]
    fr = fr_map.copy()
    fr[c3c < nt.MIN_NULL_MEAN] = np.nan
    vlim = float(np.nanpercentile(np.abs(fr), 99))
    im = a.imshow(fr.T * 100, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-vlim * 100, vmax=vlim * 100,
                  extent=[*nt.VPHI_RANGE, *nt.VR_RANGE])
    fig.colorbar(im, ax=a, label="Wavelet-Ueberschuss (w2+w3)/c3 [%]")
    a.scatter([c["x"] for c in ctrl], [c["y"] for c in ctrl], s=4, c="k", alpha=.35, label="Kontrollfenster")
    for wd in windows:
        a.add_patch(plt.Circle((wd["x"], wd["y"]), R_AP, fill=False, lw=1.6, color="k"))
        a.text(wd["x"], wd["y"] + R_AP + 2, wd["name"], ha="center", fontsize=8)
    a.set_xlabel("$v_\\phi$ [km/s]"); a.set_ylabel("$v_R$ [km/s]")
    a.set_title("a) Karte und vorab festgelegte Fenster (Kreise)")
    a.legend(loc="lower left", fontsize=8)

    a = ax[0, 1]
    a.hist(np.array(all_fracs) * 100, bins=40, color="0.6")
    a.axvline(p95_all * 100, color="k", ls="--", label=f"95 % aller Kontrollfenster ({p95_all*100:.1f} %)")
    for wd in windows:
        a.axvline(wd["frac0"] * 100, color="C3", lw=1)
        a.text(wd["frac0"] * 100, a.get_ylim()[1] * 0.95, " " + wd["name"], rotation=90, va="top",
               fontsize=8, color="C3")
    a.set_xlabel("Wavelet-Ueberschuss im Fenster [%]"); a.set_ylabel("Anzahl Kontrollfenster")
    a.set_title("b) Vorab-Test: Literaturfenster gegen zufaellige Fenster")
    a.legend(fontsize=8, loc="center right")

    a = ax[1, 0]
    for i, row in enumerate(points):
        col = "0.55" if row["control"] else f"C{i % 10}"
        for s, ls in zip(SIGMAS, ("-", "--")):
            a.plot(np.array(FRACS) * 100, np.array(row["response"][str(s)]) * 100, ls, color=col, marker="o",
                   ms=3, label=row["name"] if s == SIGMAS[0] and not row["control"] else None)
    thr = p95_all - float(np.median(all_fracs))
    a.axhline(thr * 100, color="k", ls="--", lw=1, label=f"Schwelle: 95 %-Quantil - Median ({thr*100:.1f} %)")
    a.plot([0, FRACS[-1] * 100], [0, FRACS[-1] * 100], color="k", lw=.6, alpha=.4)
    a.set_xlabel("eingesetzter Klumpen f [% der Sterne im Fenster]")
    a.set_ylabel("gemessener zusaetzlicher Ueberschuss [%]")
    a.set_title("c) Wie viel vom eingesetzten Klumpen kommt an? (durchgezogen σ=4, gestrichelt σ=8 km/s; grau = Kontrolle)")
    a.legend(fontsize=7, ncol=2)

    a = ax[1, 1]
    names = [r["name"] for r in points]
    for k, (s, off) in enumerate(zip(SIGMAS, (-0.2, 0.2))):
        vals = [r["f_sens"][str(s)] for r in points]
        y = [v * 100 if v is not None else FRACS[-1] * 100 * 1.6 for v in vals]
        bars = a.barh(np.arange(len(names)) + off, y, height=0.38, label=f"Klumpenbreite σ={s:.0f} km/s",
                      color=f"C{k}", alpha=.85)
        for b, v in zip(bars, vals):
            if v is None:
                b.set_hatch("//")
    a.set_yticks(np.arange(len(names))); a.set_yticklabels(names, fontsize=8)
    a.set_xscale("log")
    a.set_xlabel("noetige Klumpengroesse fuer Empfindlichkeit f_sens [%] (schraffiert: > groesster Testwert)")
    a.set_title("d) Empfindlichkeit: ab welcher Groesse hebt sich ein Klumpen ab?")
    a.legend(fontsize=8)
    fig.suptitle("Schritt 26 (lokal, Wavelet): vorab festgelegte Fenster und Empfindlichkeit", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    return fig


def main():
    t0 = time.time()
    SAMPLE = (os.environ.get("SAMPLE", "all") or "all").strip()
    suffix = "" if SAMPLE == "all" else f"_{SAMPLE}"
    out_base = os.path.join(nt.OUT_DIR, f"41_wavelet_calibration_local{suffix}")
    os.makedirs(nt.OUT_DIR, exist_ok=True)

    cols = ("vR", "vphi", "vz", "r_cyl_sun_pc")
    if SAMPLE == "all":
        df = nt.load_local_sample(columns=cols)
    else:
        try:
            import sample_select
        except ImportError as e:
            raise SystemExit(f"SAMPLE={SAMPLE!r} benoetigt scripts/sample_select.py, Import fehlgeschlagen: {e}")
        df = sample_select.load_local(SAMPLE)
    vphi = df["vphi"].to_numpy(dtype=float)
    vR = df["vR"].to_numpy(dtype=float)
    r = df["r_cyl_sun_pc"].to_numpy(dtype=float)
    w = nt.completeness_weights(r)
    log(f"Sample={SAMPLE}, Sterne={len(w):,}, Gewicht-Mittel={w.mean():.3f}")
    log(f"Gitter: nt {nt.BINS_VPHI}x{nt.BINS_VR}, erweitert {NX}x{NY} (PAD={PAD} Bins)")

    H0 = hist_ext(vphi, vR, w)
    c3f, Ef = transform(H0)
    c3c, Ec = crop(c3f), crop(Ef)
    fr_map = Ec / c3c

    windows, frozen = nt.load_windows()
    log(f"Vorab-Fenster eingefroren am: {frozen}; Radius R_AP={R_AP} km/s")
    for wd in windows:
        m = nt.aperture_mask(wd["x"], wd["y"], R_AP)
        wd["frac0"], wd["mu"] = stat(c3c, Ec, m)
        wd["logmu"] = float(np.log10(wd["mu"]))

    # Kontrollfenster
    xs = np.arange(nt.VPHI_RANGE[0] + CTRL_EDGE, nt.VPHI_RANGE[1] - CTRL_EDGE + 1e-9, CTRL_STEP)
    ys = np.arange(nt.VR_RANGE[0] + CTRL_EDGE, nt.VR_RANGE[1] - CTRL_EDGE + 1e-9, CTRL_STEP)
    ctrl = []
    n_cand = n_near = n_dens = 0
    for cx in xs:
        for cy in ys:
            n_cand += 1
            if any(math.hypot(cx - wd["x"], cy - wd["y"]) < CTRL_WIN_SEP for wd in windows):
                n_near += 1
                continue
            m = nt.aperture_mask(cx, cy, R_AP)
            frac, mu = stat(c3c, Ec, m)
            if mu < nt.MIN_NULL_MEAN:
                n_dens += 1
                continue
            ctrl.append({"x": float(cx), "y": float(cy), "frac": frac, "mu": mu, "logmu": float(np.log10(mu))})
    log(f"Kontrollkandidaten={n_cand}, verworfen nahe Fenster={n_near}, verworfen mu<{nt.MIN_NULL_MEAN:g}={n_dens}, "
        f"behalten={len(ctrl)}")
    all_fracs = np.array([c["frac"] for c in ctrl])
    p95_all = float(np.percentile(all_fracs, 95))
    log(f"Kontroll-Floor: Median={np.median(all_fracs)*100:.2f} %, 95%-Quantil alle={p95_all*100:.2f} %")

    for wd in windows:
        floor95, sel = nt.local_floor(ctrl, wd["logmu"])
        wd["floor95"] = floor95
        wd["n_sel"] = int(len(sel))
        wd["p"] = nt.p_emp(wd["frac0"], sel)
        log(f"  {wd['name']}: frac0={wd['frac0']*100:.2f} %, floor95={floor95*100:.2f} %, "
            f"p={wd['p']:.4f} (n_sel={len(sel)}, logmu={wd['logmu']:.2f})")

    # Ruhige Kontrollen: frac nahe Kontroll-Median, paarweise >= QUIET_SEP, >= QUIET_SEP von Fenstern
    med = float(np.median(all_fracs))
    quiet = []
    for c in sorted(ctrl, key=lambda c: abs(c["frac"] - med)):
        if len(quiet) >= N_QUIET:
            break
        if any(math.hypot(c["x"] - wd["x"], c["y"] - wd["y"]) < QUIET_SEP for wd in windows):
            continue
        if any(math.hypot(c["x"] - q["x"], c["y"] - q["y"]) < QUIET_SEP for q in quiet):
            continue
        quiet.append(c)
    if len(quiet) < N_QUIET:
        log(f"WARNUNG: nur {len(quiet)} ruhige Kontrollen gefunden")

    points = []
    for wd in windows:
        points.append({"name": wd["name"], "control": False, "x": wd["x"], "y": wd["y"], "frac0": wd["frac0"],
                       "logmu": wd["logmu"], "floor95": wd["floor95"], "p": wd["p"], "n_sel": wd["n_sel"]})
    for i, q in enumerate(quiet):
        floor95, sel = nt.local_floor(ctrl, q["logmu"])
        points.append({"name": f"Ruhe {i+1} ({q['x']:.0f}, {q['y']:.0f})", "control": True, "x": q["x"],
                       "y": q["y"], "frac0": q["frac"], "logmu": q["logmu"], "floor95": floor95,
                       "p": nt.p_emp(q["frac"], sel), "n_sel": int(len(sel))})
    log(f"Ruhige Kontrollen: " + ", ".join(f"({q['x']:.0f},{q['y']:.0f}) frac={q['frac']*100:.2f} %" for q in quiet))

    # Injektionen und Grenzen (nulltest.calib_limits)
    rng = np.random.default_rng(SEED)
    wmean = float(w.mean())
    for pt in points:
        x, y = pt["x"], pt["y"]
        inside = np.hypot(vphi - x, vR - y) < CLUMP_R
        R_real = float(w[inside].sum())
        m = nt.aperture_mask(x, y, R_AP)
        pt["R_real"] = R_real
        pt["response"] = {}
        pt["k"] = {}
        for s in SIGMAS:
            norm = 1.0 - math.exp(-CLUMP_R ** 2 / (2.0 * s * s))
            deltas, ks = [], []
            for f in FRACS:
                target = f * R_real / norm
                k = int(round(target / wmean))
                if k < 1:
                    k = 1
                    log(f"  Hinweis: k<1 bei {pt['name']}, f={f}, sigma={s}; k=1 gesetzt")
                px = rng.normal(x, s, k)
                py = rng.normal(y, s, k)
                donor = rng.choice(len(w), size=k, replace=False)
                wc = w[donor]
                wc = wc * (target / wc.sum())
                Hc = H0 + hist_ext(px, py, wc)
                c3i, Ei = transform(Hc)
                frac_i, _ = stat(crop(c3i), crop(Ei), m)
                deltas.append(frac_i - pt["frac0"])
                ks.append(k)
            pt["response"][str(s)] = deltas
            pt["k"][str(s)] = ks
        _, sel = nt.local_floor(ctrl, pt["logmu"])
        lim = {str(s): nt.calib_limits(FRACS, pt["response"][str(s)], pt["frac0"], sel) for s in SIGMAS}
        pt["median_sel"] = lim[str(SIGMAS[0])]["median"]
        pt["f_sens"] = {key: v["f_sens"] for key, v in lim.items()}
        pt["f_ul"] = {key: v["f_ul"] for key, v in lim.items()}
        log(f"{pt['name']}: f_sens sigma4={pt['f_sens']['4.0']}, sigma8={pt['f_sens']['8.0']}")

    for wd, pt in zip(windows, points):          # windows come first in points
        wd.update(median_sel=pt["median_sel"], f_sens=pt["f_sens"], f_ul=pt["f_ul"])

    # Ausgaben
    fig = plot(fr_map, c3c, ctrl, windows, points, all_fracs, p95_all)
    fig.savefig(out_base + ".png", dpi=130)
    plt.close(fig)

    runtime = time.time() - t0
    out = {
        "sample": SAMPLE,
        "n_stars": int(len(w)),
        "windows_frozen_on": frozen,
        "R_AP": R_AP,
        "pad_bins": PAD,
        "scales_J": SCALES_J,
        "sigmas": list(SIGMAS),
        "fracs": list(FRACS),
        "control_floor": {"n": len(ctrl), "median": float(np.median(all_fracs)), "p95_all": p95_all,
                          "candidates": n_cand, "dropped_near_windows": n_near, "dropped_low_density": n_dens},
        "windows": [{k: wd[k] for k in ("name", "x", "y", "frac0", "logmu", "mu", "floor95", "n_sel", "p",
                                        "median_sel", "f_sens", "f_ul")}
                    for wd in windows],
        "points": points,
        "control": [{k: c[k] for k in ("x", "y", "frac", "logmu")} for c in ctrl],
        "runtime_s": runtime,
    }
    with open(out_base + ".json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    with open(out_base + "_log.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")

    log("")
    log("Zusammenfassung f_sens (sigma 4 / sigma 8):")
    for pt in points:
        f4 = pt["f_sens"]["4.0"]; f8 = pt["f_sens"]["8.0"]
        log(f"  {pt['name']}: " + ("-" if f4 is None else f"{f4*100:.2f} %") + " / " +
            ("-" if f8 is None else f"{f8*100:.2f} %"))
    log(f"Laufzeit: {runtime:.1f} s")
    log(f"Ausgabe: {out_base}.png/.json/_log.txt")


if __name__ == "__main__":
    main()
