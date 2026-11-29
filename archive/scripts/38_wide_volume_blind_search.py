"""
Phase 10 - Blind substructure search in the wide (Lz, vR) volume

With all originally-flagged threads resolved (see FINDINGS_LOG.md's "FINAL
STATUS"), this script uses the now-validated toolkit for a genuinely BLIND
search, rather than testing a pre-specified literature position: does
anything ELSE, beyond the features already found/confirmed, show up as a
real (bias-corrected) excess anywhere in the wide-volume (Lz, vR) plane
built by 37_af06_lz_randomized_null.py?

Reuses the per-bin Z maps 37 already computed and cached (no new randomized
nulls needed -- this is pure re-analysis of existing results):
  outputs/37_af06_lz_randomized_null_real.npz   (real data, 2 schemes)
  outputs/37_af06_lz_randomized_null_mock.npz   (smooth 2-GMM mock, 2 schemes,
                                                  same pipeline, zero true
                                                  substructure by construction)

Both 37's own target aperture and 23's own investigation of this volume
showed that per-bin Z maps here are dominated by the disk's own asymmetric-
drift non-separability (the same bias documented for 27's schemes A-D, just
much stronger in this thick-disk-weighted volume) -- a raw Z map is NOT
usable on its own. 37 handled this for ONE aperture via real-minus-mock
bias correction; this script applies the same idea PER BIN across the whole
map: Zdiff = Z_real - Z_mock. Since the mock has no real substructure by
construction, its Z map is pure bias; subtracting it (bin by bin, same
pipeline, same RNG draws) removes that smooth bias additively in Z units.
This is a cruder analogue of 27/37's fractional real-minus-mock correction
(it does not also correct for a real/mock sigma_null mismatch), so results
here are a blind SCREEN for follow-up, not a final significance claim --
anything flagged would need its own targeted bias-corrected aperture test
(exactly as 37 did for AF06/g1) before being added to FINDINGS_LOG as a
detection.

Known literature positions in this plane (project Lz convention, prograde
negative; R0=8.122kpc, V_sun_phi=245.6km/s) are overplotted so any flagged
region can be checked against what is ALREADY explained before being
treated as new.

Run:
    python scripts/38_wide_volume_blind_search.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(HERE, "..", "outputs")

R0 = 8.122
V_SUN_PHI = 245.6

LZ_RANGE = (-2925.0, -500.0)
VR_RANGE = (-110.0, 110.0)
DLZ = 10.0
BINS_LZ = int(round((LZ_RANGE[1] - LZ_RANGE[0]) / DLZ))
BINS_VR = 180
DVR = (VR_RANGE[1] - VR_RANGE[0]) / BINS_VR

Z_THRESHOLD = 4.0
MIN_REGION_BINS = 20
MIN_SCHEME_MEAN = 25  # mirrors 27/37's MIN_NULL_MEAN validity floor


def vphi_from_V(V):
    return -(V_SUN_PHI + V)


# Known, already-explained features in this plane (project Lz convention).
KNOWN = {
    "disk peak": R0 * -230.0,
    "Hercules (proj.)": R0 * -185.0,
    "Hercules (KB19 V=-49)": R0 * vphi_from_V(-49.0),
    "Sirius-like": R0 * -248.0,
    "Hyades-Pleiades": R0 * -228.0,
    "Arcturus (classical)": R0 * -130.0,
    "AF06/g1": R0 * vphi_from_V(-91.0),
    "HR1614-like (23's own wavelet result)": -1467.0,  # recovered by 23_angular_momentum_wavelet.py itself
}
KNOWN_HALF_WIDTH_LZ = 60.0  # how close counts as "already explained" (~2 bins beyond a typical half-max span)


def load(tag):
    path = os.path.join(OUT_DIR, f"37_af06_lz_randomized_null_{tag}.npz")
    d = np.load(path)
    return {k: d[k] for k in d.files}


def find_regions(zmap, sign, xc, yc, thr=Z_THRESHOLD, min_bins=MIN_REGION_BINS):
    mask = (np.nan_to_num(sign * zmap, nan=0.0) > thr)
    labels, n = ndimage.label(mask)
    regs = []
    for rid in range(1, n + 1):
        m = labels == rid
        area = int(m.sum())
        if area < min_bins:
            continue
        vals = np.where(m, sign * zmap, -np.inf)
        pk = np.unravel_index(np.argmax(vals), vals.shape)
        ix, iy = np.where(m)
        regs.append({
            "sign": sign, "area": area, "peak_z": float(sign * zmap[pk]),
            "peak_lz": float(xc[pk[0]]), "peak_vr": float(yc[pk[1]]),
            "lz_span": (float(xc[ix].min()), float(xc[ix].max())),
            "vr_span": (float(yc[iy].min()), float(yc[iy].max())),
        })
    regs.sort(key=lambda r: -r["peak_z"])
    return regs


def nearest_known(lz):
    name, dist = min(((n, abs(lz - v)) for n, v in KNOWN.items()), key=lambda t: t[1])
    return name, dist


def main():
    real = load("real")
    mock = load("mock")

    xe = np.linspace(*LZ_RANGE, BINS_LZ + 1)
    ye = np.linspace(*VR_RANGE, BINS_VR + 1)
    xc, yc = 0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:])
    extent = [xe[0], xe[-1], ye[0], ye[-1]]

    schemes = ["B_Rstrat", "E_local_W80"]
    all_flagged = {}

    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    for col, name in enumerate(schemes):
        Zr, Zm = real[f"{name}_Z"], mock[f"{name}_Z"]
        Zdiff = Zr - Zm
        Zdiff[~np.isfinite(Zr) | ~np.isfinite(Zm)] = np.nan

        pos = find_regions(Zdiff, +1, xc, yc)
        neg = find_regions(Zdiff, -1, xc, yc)
        print(f"\n=== Scheme {name}: bias-corrected (real-mock) Z map ===")
        print(f"  {len(pos)} positive / {len(neg)} negative region(s) above |Zdiff|={Z_THRESHOLD}, "
              f">={MIN_REGION_BINS} bins")
        flagged = []
        for r in pos:
            nm, dist = nearest_known(r["peak_lz"])
            known = dist <= KNOWN_HALF_WIDTH_LZ
            tag = f"already known: {nm} ({dist:.0f} kpc km/s away)" if known else "** NOT already explained **"
            print(f"  POS peak Zdiff={r['peak_z']:+.1f} at (Lz={r['peak_lz']:.0f}, vR={r['peak_vr']:.0f}), "
                  f"area={r['area']} bins, Lz span {r['lz_span']}, vR span {r['vr_span']}  -> {tag}")
            if not known:
                flagged.append(r)
        all_flagged[name] = flagged

        axZ = axes[0, col]
        im = axZ.imshow(np.clip(Zdiff, -30, 30).T, origin="lower", extent=extent, aspect="auto",
                        cmap="RdBu_r", vmin=-30, vmax=30)
        fig.colorbar(im, ax=axZ, label="Z_real - Z_mock")
        for r in pos:
            axZ.plot(r["peak_lz"], r["peak_vr"], "x", color="lime" if r in flagged else "k", ms=8, mew=1.8)
        axZ.set_title(f"Scheme {name}: bias-corrected Z (blind screen)\n"
                     f"{len(pos)} pos / {len(neg)} neg region(s); lime x = not already explained", fontsize=9.5)

        axS = axes[1, col]
        axS.imshow(np.log1p(real["S_real"].T), origin="lower", extent=extent, aspect="auto", cmap="Greys")
        for nm, lz in KNOWN.items():
            axS.axvline(lz, color="darkorange", ls=":", lw=0.9, alpha=0.7)
            axS.text(lz, VR_RANGE[1] - 5, nm, color="saddlebrown", fontsize=6, rotation=90, va="top", ha="right")
        for r in pos:
            axS.plot(r["peak_lz"], r["peak_vr"], "x", color="lime" if r in flagged else "red", ms=8, mew=1.8)
        axS.set_title(f"Scheme {name}: density + literature markers (orange) + flagged peaks", fontsize=9.5)
        for ax in (axZ, axS):
            ax.set_xlabel("$L_z = R v_\\phi$ [kpc km/s]")
            ax.set_ylabel("$v_R$ [km/s]")

    fig.suptitle("Blind screen for NEW substructure in the wide (Lz,vR) volume: "
                 "real-minus-mock Z, both of 37's schemes\n"
                 "(a crude per-bin bias correction, re-using 37's already-computed nulls -- "
                 "any flagged region needs its own targeted aperture test before it counts as a detection)",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out_path = os.path.join(OUT_DIR, "38_wide_volume_blind_search.png")
    fig.savefig(out_path, dpi=140)
    print(f"\nSaved {out_path}")

    both = all_flagged["B_Rstrat"] and all_flagged["E_local_W80"]
    print("\n=== Summary ===")
    if not all_flagged["B_Rstrat"] and not all_flagged["E_local_W80"]:
        print("No unexplained positive region survives in either scheme: no evidence of further, "
              "as-yet-undetected substructure in this plane beyond what FINDINGS_LOG.md already covers.")
    else:
        print(f"Scheme B_Rstrat flagged {len(all_flagged['B_Rstrat'])} unexplained region(s); "
              f"E_local_W80 flagged {len(all_flagged['E_local_W80'])}.")
        if both:
            print("Candidates appearing in BOTH schemes (more credible -- worth a targeted follow-up test):")
            for rb in all_flagged["B_Rstrat"]:
                for re_ in all_flagged["E_local_W80"]:
                    if abs(rb["peak_lz"] - re_["peak_lz"]) < 100 and abs(rb["peak_vr"] - re_["peak_vr"]) < 20:
                        print(f"  Lz~{rb['peak_lz']:.0f}, vR~{rb['peak_vr']:.0f} "
                              f"(B: Zdiff={rb['peak_z']:+.1f}, E: Zdiff={re_['peak_z']:+.1f})")


if __name__ == "__main__":
    main()
