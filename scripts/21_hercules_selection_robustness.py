"""
Phase 4i - Selection-effect stress test of the Hercules colour-ratio result (script 20)

Script 20 found a bump in the redder/bluer (bp_rp median split) count ratio vs
vphi right at Hercules (vphi ~ -190 km/s). A literature pass flagged three
ways that could be (partly) a selection artifact rather than astrophysics:

  1. parallax_over_error > 5 allows ~20% distance errors -> velocity blurring.
  2. RVS selection (which stars HAVE a radial_velocity at all, plus the
     radial_velocity_error<5 cut, plus an uncorrected few-km/s RV bias for hot
     stars) is colour dependent.
  3. Raw (non-dereddened) bp_rp: dusty sky directions redden stars, and sky
     direction maps non-trivially into (vR, vphi).

This script re-runs EXACTLY script 20's ratio pipeline (same 500pc cylinder,
same shell completeness weights, same vR band, same binning + display
smoothing, same per-sample median colour split, same deg-3 baseline) on many
sub-samples / re-weightings, and measures the bump with a fixed metric:

  rel_resid(vphi) = (ratio - baseline) / baseline
  bump_peak  = max rel_resid inside the Hercules window [-215, -170] km/s
  bump_mean  = mean rel_resid inside the window
  sigma      = std of bump_peak over Poisson(1) bootstrap re-weightings

To keep the deg-3 baseline comparable across samples of very different size,
the fit is always done over the SAME vphi range (FIT_RANGE), intersected with
the bins that pass script 20's >50-count validity threshold.

Variant groups:
  A  parallax precision : poe>5 (=script 20), >50, >100, >200; d<200pc
  B  RV selection       : main-sequence & G<11 / G<12 (bright, RVS-near-
                          complete regime; plain G cuts are giant-dominated
                          in the red half and break the deg-3 baseline),
                          radial_velocity_error<2 (tighter, MORE colour-
                          dependent cut), main-sequence-only, spatially
                          matched re-weighting in (l, sin b, distance),
                          blue-bin RV shifted by +-5 km/s (exaggerated
                          hot-star bias)
  C  extinction proxy   : |b|>20, |b|>30, known molecular-cloud boxes removed,
                          plus sky-distribution comparison of Hercules-region
                          red vs blue stars

Run:
    python scripts/21_hercules_selection_robustness.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from _common import (BINS_VPHI, LOCAL_RADIUS_PC, OUT_DIR, VPHI_RANGE, box_blur,
                     completeness_weights, load_local_sample)

# ---- identical to script 20 ----
DISPLAY_SMOOTH_RADIUS = 2
DISPLAY_SMOOTH_PASSES = 2
VR_PROFILE_BAND = (-20, 60)
MIN_COUNT = 50

# ---- new, for comparable metrics ----
FIT_RANGE = (-300.0, -140.0)
HERC_WINDOW = (-215.0, -170.0)
# Off-window maximum excludes the core (-245..-215) and the Hercules window (-215..-170)
# plus a 10 km/s margin up to -160.
OFF_EXCLUDE = (-245.0, -160.0)
# Hercules-gap dip: (-230, -215), which lies between the core and the Hercules window and
# is disjoint from HERC_WINDOW (-215, -170) (the old (-220, -200) overlapped it).
GAP_WINDOW = (-230.0, -215.0)
N_BOOT = 30
RNG = np.random.default_rng(20261024)

# Rough boxes for the big dusty complexes within ~500pc (l, b centres, half-widths in deg)
DUST_BOXES = {
    "Taurus/Perseus": (165.0, -15.0, 20.0, 12.0),
    "Ophiuchus/Sco": (353.0, 17.0, 15.0, 12.0),
    "Orion": (209.0, -19.0, 15.0, 12.0),
    "Cepheus": (110.0, 15.0, 10.0, 8.0),
    "Chamaeleon": (300.0, -16.0, 8.0, 6.0),
    "Lupus": (339.0, 16.0, 8.0, 8.0),
}

COLS = ["vR", "vphi", "r_cyl_sun_pc", "bp_rp", "parallax", "parallax_error", "l", "b",
        "phot_g_mean_mag", "radial_velocity_error", "pmra", "pmdec", "R", "phi"]


PROFILE_BINS = np.linspace(VPHI_RANGE[0], VPHI_RANGE[1], BINS_VPHI + 1)
CENTERS = 0.5 * (PROFILE_BINS[:-1] + PROFILE_BINS[1:])


def _profile(vphi, w):
    c, _ = np.histogram(vphi, bins=PROFILE_BINS, weights=w)
    return box_blur(c[None, :], radius=DISPLAY_SMOOTH_RADIUS, passes=DISPLAY_SMOOTH_PASSES)[0]


def ratio_curve(vphi, vR, w, red_mask):
    """Script 20's ratio + deg-3 baseline, baseline fitted over FIT_RANGE.
    Returns rel_resid on the full CENTERS grid (NaN where invalid)."""
    band = (vR >= VR_PROFILE_BAND[0]) & (vR < VR_PROFILE_BAND[1])
    red = _profile(vphi[band & red_mask], w[band & red_mask])
    blue = _profile(vphi[band & ~red_mask], w[band & ~red_mask])
    valid = (blue > MIN_COUNT) & (red > MIN_COUNT)
    fit = valid & (CENTERS >= FIT_RANGE[0]) & (CENTERS <= FIT_RANGE[1])
    out = np.full_like(CENTERS, np.nan)
    if fit.sum() < 20:
        return out, out.copy(), fit
    ratio = np.where(valid, red / np.where(blue > 0, blue, 1), np.nan)
    coeffs = np.polyfit(CENTERS[fit], ratio[fit], deg=3)
    base = np.polyval(coeffs, CENTERS)
    out[fit] = (ratio[fit] - base[fit]) / base[fit]
    ratio_out = np.full_like(CENTERS, np.nan)
    ratio_out[fit] = ratio[fit]
    return out, ratio_out, fit


def bump_metrics(rel):
    win = (CENTERS >= HERC_WINDOW[0]) & (CENTERS <= HERC_WINDOW[1]) & np.isfinite(rel)
    if win.sum() < 5:
        return np.nan, np.nan, np.nan
    i = np.nanargmax(np.where(win, rel, -np.inf))
    return rel[i], CENTERS[i], np.nanmean(rel[win])


def run_variant(name, vphi, vR, r, bp_rp, extra_w=None, red_mask=None, n_boot=N_BOOT):
    # Completeness weights are recomputed for each variant's own subset: a selection such as
    # "main sequence, G<11" has its own distance profile, so weights from the full sample
    # would not correct its incompleteness.
    w = completeness_weights(r)
    if extra_w is not None:
        w = w * extra_w
    if red_mask is None:
        cut = float(np.median(bp_rp))
        red_mask = bp_rp >= cut
    else:
        cut = np.nan
    rel, ratio, fit = ratio_curve(vphi, vR, w, red_mask)
    peak, peak_loc, mean = bump_metrics(rel)
    boots = []
    for _ in range(n_boot):
        pw = RNG.poisson(1.0, size=len(vphi)).astype(float)
        rb, _, _ = ratio_curve(vphi, vR, w * pw, red_mask)
        boots.append(bump_metrics(rb)[0])
    sig = float(np.nanstd(boots))
    # off-window comparison: biggest positive excess in the fitted range OUTSIDE the
    # Hercules window (and outside the dominant |vphi+230|<15 core, where the ratio slope
    # is steep) -- tells us whether the Hercules bump is unique or just one wiggle of many
    off = np.isfinite(rel) & ~((CENTERS >= OFF_EXCLUDE[0]) & (CENTERS <= OFF_EXCLUDE[1]))
    off_max = float(np.nanmax(rel[off])) if off.any() else np.nan
    off_loc = float(CENTERS[np.nanargmax(np.where(off, rel, -np.inf))]) if off.any() else np.nan
    # Hercules-gap deficit: a real Hercules mode should come with a dip in the ratio at the
    # gap between Hercules and the main mode (GAP_WINDOW, disjoint from HERC_WINDOW)
    gap = (CENTERS > GAP_WINDOW[0]) & (CENTERS < GAP_WINDOW[1]) & np.isfinite(rel)
    gap_min = float(np.nanmin(rel[gap])) if gap.any() else np.nan
    res = dict(variant=name, N=len(vphi), N_red=int(red_mask.sum()), color_cut=cut,
               peak=peak, peak_vphi=peak_loc, window_mean=mean, boot_sigma=sig,
               snr=peak / sig if sig > 0 else np.nan, off_window_max=off_max,
               off_window_max_vphi=off_loc, gap_min=gap_min)
    print(f"  {name:38s} N={len(vphi):>9,}  cut={cut:5.3f}  peak={peak:+.4f} @ {peak_loc:7.1f}  "
          f"sigma={sig:.4f}  S/N={res['snr']:5.1f}  gap-dip={gap_min:+.4f}  "
          f"off-window max={off_max:+.4f} @ {off_loc:6.1f}")
    return res, rel, ratio


def shifted_rv_velocities(df, mask, d_rv):
    """Add d_rv km/s to the radial velocity of stars in `mask` and return the new
    (vR, vphi). Uses the line-of-sight unit vector in Galactic cartesian
    (x->GC, y->l=90, z->NGP), which matches astropy's Galactocentric frame to
    within the ~0.15 deg z_sun tilt; positions from the stored (R, phi), where
    script 11 shifted phi so the Sun sits at phi=0 (raw atan2 angle = phi+pi)."""
    l, b = np.radians(df["l"].to_numpy()), np.radians(df["b"].to_numpy())
    dvx = d_rv * np.cos(b) * np.cos(l)
    dvy = d_rv * np.cos(b) * np.sin(l)
    R = df["R"].to_numpy()
    phi_raw = df["phi"].to_numpy() + np.pi
    x, y = R * np.cos(phi_raw), R * np.sin(phi_raw)
    dvR = (x * dvx + y * dvy) / R
    dvphi = (x * dvy - y * dvx) / R
    vR = df["vR"].to_numpy() + np.where(mask, dvR, 0.0)
    vphi = df["vphi"].to_numpy() + np.where(mask, dvphi, 0.0)
    return vR, vphi


def spatial_match_weights(df, red_mask):
    """Re-weight each colour bin so that its distribution over (l, sin b, distance)
    cells matches the COMBINED sample's. Any colour-dependent selection that acts
    through sky position or distance (RVS magnitude horizon, rv_error cut,
    extinction in particular directions) is thereby removed from the comparison."""
    l = df["l"].to_numpy()
    sb = np.sin(np.radians(df["b"].to_numpy()))
    dist = 1000.0 / df["parallax"].to_numpy()
    il = np.clip((l / 15.0).astype(int), 0, 23)                     # 24 x 15 deg
    ib = np.clip(((sb + 1) / 2 * 12).astype(int), 0, 11)             # 12 equal-area bands
    idd = np.clip(np.digitize(dist, [100, 200, 300, 400, 500, 700]), 0, 6)  # 7 distance shells
    cell = (il * 12 + ib) * 7 + idd
    ncell = 24 * 12 * 7
    n_all = np.bincount(cell, minlength=ncell).astype(float)
    w = np.ones(len(df))
    for m in (red_mask, ~red_mask):
        n_m = np.bincount(cell[m], minlength=ncell).astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            f = (n_all / n_all.sum()) / (n_m / n_m.sum())
        f[~np.isfinite(f)] = 0.0
        f = np.clip(f, 0, 10)   # cap extreme weights from near-empty cells
        w[m] = f[cell[m]]
    return w


def in_dust_box(l, b):
    m = np.zeros(len(l), dtype=bool)
    for (lc, bc, hl, hb) in DUST_BOXES.values():
        dl = (l - lc + 180) % 360 - 180
        m |= (np.abs(dl) < hl) & (np.abs(b - bc) < hb)
    return m


def main():
    df = load_local_sample(columns=COLS)
    df = df[np.isfinite(df["bp_rp"].to_numpy())].reset_index(drop=True)
    r0 = df["r_cyl_sun_pc"].to_numpy()
    print(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc, finite bp_rp): {len(df):,} stars")

    poe = (df["parallax"] / df["parallax_error"]).to_numpy()
    dist = 1000.0 / df["parallax"].to_numpy()
    G = df["phot_g_mean_mag"].to_numpy()
    MG = G + 5 * np.log10(df["parallax"].to_numpy() / 100.0)
    bp_rp = df["bp_rp"].to_numpy()
    vR0, vphi0 = df["vR"].to_numpy(), df["vphi"].to_numpy()
    absb = np.abs(df["b"].to_numpy())
    vtan = 4.74 * np.hypot(df["pmra"], df["pmdec"]).to_numpy() / df["parallax"].to_numpy()
    sig_vtan_plx = vtan / poe

    print("\n[Check 1 context] parallax precision actually present in the 500pc sample:")
    print(f"  parallax_over_error percentiles 0.1/1/5/50%: "
          f"{np.percentile(poe, [0.1, 1, 5, 50]).round(1)}")
    for c in (5, 10, 20, 50, 100, 200):
        print(f"  poe > {c:>3}: {np.sum(poe > c):>9,} stars ({np.mean(poe > c):.1%})")
    print(f"  parallax-induced v_tan error (v_tan/poe): median {np.median(sig_vtan_plx):.2f}, "
          f"95% {np.percentile(sig_vtan_plx, 95):.2f}, 99.9% {np.percentile(sig_vtan_plx, 99.9):.2f} km/s")

    results, curves = [], {}

    def go(group, name, mask=None, **kw):
        if mask is None:
            mask = np.ones(len(df), bool)
        vphi = kw.pop("vphi", vphi0)[mask]
        vR = kw.pop("vR", vR0)[mask]
        if "extra_w" in kw and kw["extra_w"] is not None:
            kw["extra_w"] = kw["extra_w"][mask]
        if "red_mask" in kw and kw["red_mask"] is not None:
            kw["red_mask"] = kw["red_mask"][mask]
        res, rel, ratio = run_variant(name, vphi, vR, r0[mask], bp_rp[mask], **kw)
        res["group"] = group
        results.append(res)
        curves[name] = (group, rel)

    print("\n[A] parallax precision")
    go("A", "baseline (script 20: poe>5)")
    go("A", "poe > 50", poe > 50)
    go("A", "poe > 100", poe > 100)
    go("A", "poe > 200", poe > 200)
    go("A", "distance < 200 pc", dist < 200)

    print("\n[B] RV-selection / colour-dependent selection")
    ms = MG > 4.0 * bp_rp - 0.5   # crude main-sequence selection (removes red clump / RGB / subgiants)
    # NOTE: plain G<12 / G<11 cuts were tried first and are NOT interpretable with this
    # metric: at G<12 the red half is dominated by luminous, distant giants, so the red/blue
    # ratio climbs by a factor ~13 from the core to the lagging tail and a deg-3 baseline
    # cannot follow it (residuals of +-300%). Restricting the bright cuts to the main
    # sequence keeps the comparison dwarf-vs-dwarf, like Dehnen's original MS-only sample.
    go("B", "MS & G < 12 (bright)", ms & (G < 12))
    go("B", "MS & G < 11 (RVS near-complete)", ms & (G < 11))
    go("B", "rv_error < 2 km/s", df["radial_velocity_error"].to_numpy() < 2)
    go("B", "main sequence only", ms)
    go("B", "giants/subgiants removed, fixed cut 1.011", ms, red_mask=bp_rp >= 1.011)
    red_full = bp_rp >= np.median(bp_rp)
    go("B", "spatially matched (l, sin b, d)", extra_w=spatial_match_weights(df, red_full),
       red_mask=red_full)
    for d_rv in (+5.0, -5.0):
        vR_s, vphi_s = shifted_rv_velocities(df, ~red_full, d_rv)
        go("B", f"blue-bin RV shifted {d_rv:+.0f} km/s", vphi=vphi_s, vR=vR_s, red_mask=red_full)

    print("\n[C] extinction proxy")
    dusty = in_dust_box(df["l"].to_numpy(), df["b"].to_numpy())
    go("C", "|b| > 20 deg", absb > 20)
    go("C", "|b| > 30 deg", absb > 30)
    go("C", "dust-cloud boxes removed", ~dusty)
    go("C", "|b|>20 & no clouds & d<300", (absb > 20) & ~dusty & (dist < 300))

    res_df = pd.DataFrame(results)
    csv_path = os.path.join(OUT_DIR, "21_hercules_selection_robustness.csv")
    res_df.to_csv(csv_path, index=False)
    print(f"\nSaved {csv_path}")

    # ---- Check 2/3 diagnostics: who are the Hercules-region stars? ----
    band = (vR0 >= VR_PROFILE_BAND[0]) & (vR0 < VR_PROFILE_BAND[1])
    herc = band & (vphi0 >= HERC_WINDOW[0]) & (vphi0 <= HERC_WINDOW[1])
    core = band & (vphi0 >= -245) & (vphi0 <= -215)   # neighbouring, non-Hercules comparison
    red10 = bp_rp >= np.percentile(bp_rp, 90)
    groups = {
        "all stars": np.ones(len(df), bool),
        "Hercules-region, bluer": herc & ~red_full,
        "Hercules-region, redder": herc & red_full,
        "Hercules-region, reddest decile": herc & red10,
        "core-region, bluer": core & ~red_full,
        "core-region, redder": core & red_full,
        "reddest decile (all)": red10,
    }
    print("\n[Diagnostics] sky / distance / magnitude make-up of sub-groups")
    diag_rows = []
    for gname, m in groups.items():
        row = dict(group=gname, N=int(m.sum()),
                   median_abs_b=float(np.median(absb[m])),
                   frac_abs_b_lt10=float(np.mean(absb[m] < 10)),
                   frac_dust_boxes=float(np.mean(dusty[m])),
                   median_dist_pc=float(np.median(dist[m])),
                   median_G=float(np.nanmedian(G[m])),
                   frac_giant=float(np.mean(~ms[m])),
                   median_rv_err=float(np.median(df["radial_velocity_error"].to_numpy()[m])))
        diag_rows.append(row)
        print("  " + "  ".join(f"{k}={v:.3f}" if isinstance(v, float) else f"{k}={v}" for k, v in row.items()))
    for a, bname in [("Hercules-region, redder", "core-region, redder"),
                     ("Hercules-region, bluer", "core-region, bluer"),
                     ("Hercules-region, reddest decile", "reddest decile (all)")]:
        ks = stats.ks_2samp(absb[groups[a]], absb[groups[bname]])
        print(f"  KS |b|: {a} vs {bname}: D={ks.statistic:.4f}, p={ks.pvalue:.2g}")
    # the quantity that matters for the RATIO: does the red fraction in the Hercules
    # window vs the core window depend on sky region?
    print("\n  red fraction (Hercules-window / core-window) by sky region:")
    for rname, rm in [("|b|<10", absb < 10), ("10<|b|<30", (absb >= 10) & (absb < 30)),
                      ("|b|>30", absb >= 30), ("dust boxes", dusty), ("outside dust boxes", ~dusty)]:
        fh = red_full[herc & rm].mean()
        fc = red_full[core & rm].mean()
        print(f"    {rname:20s} red frac Herc={fh:.4f}  core={fc:.4f}  Herc/core={fh / fc:.4f}  "
              f"(N_herc={np.sum(herc & rm):,})")
    pd.DataFrame(diag_rows).to_csv(os.path.join(OUT_DIR, "21_hercules_selection_diagnostics.csv"), index=False)

    # ---- figure ----
    fig, axes = plt.subplots(4, 1, figsize=(13, 17), sharex=False)
    titles = {"A": "A. Parallax precision (poe = parallax_over_error)",
              "B": "B. RV / colour-dependent selection",
              "C": "C. Extinction proxy (low-dust sub-samples)"}
    for ax, g in zip(axes[:3], "ABC"):
        for name, (grp, rel) in curves.items():
            if grp != g:
                continue
            r = next(x for x in results if x["variant"] == name)
            lw = 2.4 if name.startswith("baseline") else 1.3
            col = "black" if name.startswith("baseline") else None
            ax.plot(CENTERS, rel, lw=lw, color=col,
                    label=f"{name}  (N={r['N']:,}; peak {r['peak']:+.3f}@{r['peak_vphi']:.0f}, S/N {r['snr']:.0f})")
        if g != "A":   # overlay baseline in every panel for reference
            ax.plot(CENTERS, curves["baseline (script 20: poe>5)"][1], color="black", lw=2.4, alpha=0.5)
        ax.axvspan(*HERC_WINDOW, color="crimson", alpha=0.08)
        ax.axvline(-185, color="crimson", ls="--", lw=1)
        ax.axvline(-130, color="gray", ls="--", lw=1)
        ax.axvline(-230, color="darkorange", ls=":", lw=1)
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_xlim(FIT_RANGE[0] - 5, FIT_RANGE[1] + 5)
        ax.set_ylim(-0.2, 0.2)   # small sub-samples have noisy low-count edges that would dominate
        ax.set_ylabel("(ratio - deg3 trend) / trend")
        ax.set_title(titles[g], fontsize=11)
        ax.legend(fontsize=7.5, loc="lower left", framealpha=0.9)
    axes[2].set_xlabel("$v_\\phi$ [km/s]   (red band: Hercules window; dashed: Hercules / Arcturus lit.; dotted: v_circ)")

    ax = axes[3]
    bins_b = np.linspace(0, 90, 46)
    for gname, st in [("all stars", dict(color="gray", lw=2)),
                      ("Hercules-region, bluer", dict(color="steelblue")),
                      ("Hercules-region, redder", dict(color="crimson")),
                      ("Hercules-region, reddest decile", dict(color="darkred", ls="--")),
                      ("core-region, redder", dict(color="orange", ls=":"))]:
        ax.hist(absb[groups[gname]], bins=bins_b, density=True, histtype="step",
                label=f"{gname} (N={groups[gname].sum():,})", **st)
    ax.set_xlabel("|b| [deg]")
    ax.set_ylabel("normalised density")
    ax.set_title("D. Galactic-latitude distribution: are Hercules-region red stars concentrated toward the (dusty) plane?",
                 fontsize=11)
    ax.legend(fontsize=8)
    fig.suptitle("Stress test of the Hercules red/blue colour-ratio bump (script 20) against selection effects\n"
                 "Each curve = script 20's pipeline on a sub-sample / re-weighting; y = fractional excess of the "
                 "red/blue ratio over its own deg-3 trend", fontsize=12)
    fig.tight_layout()
    out_path = os.path.join(OUT_DIR, "21_hercules_selection_robustness.png")
    fig.savefig(out_path, dpi=130)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
