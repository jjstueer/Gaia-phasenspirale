"""
Phase 5d - GES "chevron" check: vR sign-asymmetry and (vR,vz) shell structure

25_ges_wide_velocity_space.py confirmed GES kinematically (beta~0.84-0.85,
matching Lancaster+2019's 0.86), implicitly under the classical assumption
that it is ONE fully phase-mixed, ancient (~8-10 Gyr) merger (Helmi+2018,
Belokurov+2018). That script also printed a crude vR>0-vs-vR<0 count in the
low-rotation box, in three |vR| bins, but never saved or followed it up --
flagged as an open thread in FINDINGS_LOG.md ("GES chevron vR-asymmetry").

Why this is worth a proper look: a actively-debated alternative picture
(Donlon, Newberg & collaborators 2020-2023: arXiv:2002.10471, 2110.03693,
2302.12266) argues the Gaia Sausage/GES debris is NOT fully phase-mixed --
it is young enough (<3 Gyr, vs. the classical ~8-10 Gyr) that stars on
near-radial orbits still pile up at their turn-around points, producing
discrete "chevron"/shell ridges in the (vR,vz) plane. The direct, testable
signature: on an unmixed shell, whether a star is CURRENTLY moving outward
(vR>0) or inward (vR<0) is correlated with where it is (z), because that is
determined by orbital phase, not yet randomized. A smooth, vR-symmetric
halo blob with no such correlation supports the classical well-mixed
picture; a significant, z-dependent vR sign asymmetry would support
(not prove) the shell/partial-mixing picture.

Honesty check up front: this is a much lower-resolution test than the
papers above (500pc-local, RVS/GSP-Spec-selected, no orbit integration, no
chemistry here). This script only checks whether OUR data shows any hint
either way, as an exploratory diagnostic -- not a claim to arbitrate the
debate.

Method (same sample/weighting/cuts as 25_ges_wide_velocity_space.py):
  - r_cyl_sun_pc < 500pc local sample, completeness-weighted
    (compute_completeness_weights, copied verbatim).
  - Toomre halo cut |v-v_disk| > 210 km/s (same LOCAL_VCIRC=-230).
  - Low-rotation vphi box (-70,50) from 25/26, for a tighter comparison
    population (closer to what 26's chemistry test actually probed).
  - (vR, vz) completeness-weighted density maps for both populations --
    visual check for discrete ridges vs. one smooth blob.
  - A vR-mirror asymmetry map A(vR,vz) = [H(vR,vz)-H(-vR,vz)] /
    [H(vR,vz)+H(-vR,vz)] (mirrors vR only, keeps vz fixed -- NOT the
    point-reflection asymmetry_map() in _common.py, which mirrors both
    axes and is built for a different question). Masked where the pair
    weight is too low to trust.
  - The actual shell-specific test: vR>0 vs vR<0 weighted/raw counts in
    |vR| bins, split separately for z>0 and z<0. A sign flip or magnitude
    change in the asymmetry between z>0 and z<0 is the direct prediction
    of shell structure; none is the null result here.

Run:
    python scripts/32_ges_chevron_vr_asymmetry.py
"""
import glob
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _common import box_blur

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
OUT_DIR = os.path.join(HERE, "..", "outputs")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")
os.makedirs(OUT_DIR, exist_ok=True)

LOCAL_RADIUS_PC = 500.0
SHELL_WIDTH_PC = 20.0

VR_RANGE = (-450, 450)
VZ_RANGE = (-400, 400)
BIN_KMS = 8.0
BINS_VR = int(round((VR_RANGE[1] - VR_RANGE[0]) / BIN_KMS))
BINS_VZ = int(round((VZ_RANGE[1] - VZ_RANGE[0]) / BIN_KMS))
if BINS_VR % 2:
    BINS_VR += 1  # must be even for exact vR mirroring

DISPLAY_SMOOTH_RADIUS = 4
DISPLAY_SMOOTH_PASSES = 3
MIN_PAIR_WEIGHT = 12.0  # tuned for the halo subsample (~11.7k stars), much smaller than
                         # the full-disk sample _common.py's asymmetry_map was tuned for

LOCAL_VCIRC = -230.0
TOOMRE_HALO_CUT = 210.0
LOW_ROT_VPHI = (-70.0, 50.0)
VR_ASYM_BINS = [(100, 200), (200, 300), (300, 450)]

LOG_LINES = []


def log(msg=""):
    print(msg)
    LOG_LINES.append(str(msg))


def load_local_sample() -> pd.DataFrame:
    chunk_paths = sorted(glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")))
    if not chunk_paths:
        raise SystemExit(f"No transformed chunks in {PROCESSED_DIR} - run 11_transform_allsky.py first.")
    df = pd.read_parquet(PROCESSED_DIR, columns=["vR", "vphi", "vz", "z", "r_cyl_sun_pc"])
    return df[df["r_cyl_sun_pc"] < LOCAL_RADIUS_PC]


# --- copied verbatim from 16_spots_of_interest_weighted.py / 25 ---
def compute_completeness_weights(r: np.ndarray) -> np.ndarray:
    edges = np.arange(0, LOCAL_RADIUS_PC + SHELL_WIDTH_PC, SHELL_WIDTH_PC)
    shell_idx = np.clip(np.digitize(r, edges) - 1, 0, len(edges) - 2)
    counts = np.bincount(shell_idx, minlength=len(edges) - 1).astype(float)
    shell_area = edges[1:] ** 2 - edges[:-1] ** 2
    density = counts / shell_area
    reference_density = density[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        shell_weight = reference_density / density
    shell_weight = np.nan_to_num(shell_weight, nan=1.0, posinf=1.0)
    return shell_weight[shell_idx]
# --- end verbatim copy ---


def weighted_density(vR, vz, weight):
    H, _, _ = np.histogram2d(vR, vz, bins=[BINS_VR, BINS_VZ], range=[VR_RANGE, VZ_RANGE], weights=weight)
    return box_blur(H, radius=DISPLAY_SMOOTH_RADIUS, passes=DISPLAY_SMOOTH_PASSES)


def vr_mirror_asymmetry(vR, vz, weight):
    H = weighted_density(vR, vz, weight)
    H_mirror = H[::-1, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        asym = (H - H_mirror) / (H + H_mirror)
    pair = H + H_mirror
    asym[pair < MIN_PAIR_WEIGHT] = np.nan
    return H, asym


def vr_sign_asymmetry(label, mask, vR, zkpc, weight):
    log(f"\n{label}:")
    for lo, hi in VR_ASYM_BINS:
        for zlab, zmask in [("all z", np.ones_like(zkpc, dtype=bool)), ("z>0", zkpc > 0), ("z<0", zkpc < 0)]:
            m = mask & zmask
            pos = m & (vR > lo) & (vR < hi)
            neg = m & (vR < -lo) & (vR > -hi)
            npos, nneg = int(pos.sum()), int(neg.sum())
            if npos + nneg == 0:
                continue
            wpos, wneg = float(weight[pos].sum()), float(weight[neg].sum())
            sig = (nneg - npos) / np.sqrt(npos + nneg)
            log(f"  |vR| in [{lo:>3},{hi:>3}], {zlab:>5}: vR>0 N={npos:>5} (w={wpos:>7.0f})  "
                f"vR<0 N={nneg:>5} (w={wneg:>7.0f})  diff={sig:+.1f} sigma (raw-count Poisson)")


def main():
    df = load_local_sample()
    log(f"Local subsample (r_cyl_sun_pc < {LOCAL_RADIUS_PC:.0f}pc): {len(df):,} stars.")
    vR = df["vR"].to_numpy()
    vphi = df["vphi"].to_numpy()
    vz = df["vz"].to_numpy()
    zkpc = df["z"].to_numpy()
    r = df["r_cyl_sun_pc"].to_numpy()

    weight = compute_completeness_weights(r)

    v_rel = np.sqrt(vR ** 2 + (vphi - LOCAL_VCIRC) ** 2 + vz ** 2)
    is_halo = v_rel > TOOMRE_HALO_CUT
    in_box = (vphi > LOW_ROT_VPHI[0]) & (vphi < LOW_ROT_VPHI[1])
    log(f"Toomre-halo stars (|v-v_disk|>{TOOMRE_HALO_CUT:.0f}): {is_halo.sum():,}")
    log(f"Low-rotation box vphi in {LOW_ROT_VPHI}: {in_box.sum():,} stars")

    # ---------------- vR sign asymmetry, properly logged this time ----------------
    vr_sign_asymmetry(f"Toomre-halo (|v-v_disk|>{TOOMRE_HALO_CUT:.0f})", is_halo, vR, zkpc, weight)
    vr_sign_asymmetry(f"Low-rotation vphi box {LOW_ROT_VPHI}", in_box, vR, zkpc, weight)

    # ---------------- mundane-explanation check: is this just a non-zero mean(vR)? ----------------
    # A population with mean(vR) != 0 produces exactly this pattern (strong sign asymmetry near
    # the bulk of the distribution, vanishing in the far tails) with NO phase-space substructure
    # needed. Check before reading the above as evidence of anything.
    def wmean(x, w):
        return float(np.sum(w * x) / np.sum(w))

    def wstd(x, w):
        m = wmean(x, w)
        return float(np.sqrt(np.sum(w * (x - m) ** 2) / np.sum(w)))

    log("\nMundane-explanation check -- weighted mean(vR), both populations:")
    log(f"  Toomre-halo: mean(vR)={wmean(vR[is_halo], weight[is_halo]):+.1f} km/s, "
        f"std(vR)={wstd(vR[is_halo], weight[is_halo]):.1f} km/s (N={is_halo.sum():,})")
    log(f"  Low-rot box: mean(vR)={wmean(vR[in_box], weight[in_box]):+.1f} km/s, "
        f"std(vR)={wstd(vR[in_box], weight[in_box]):.1f} km/s (N={in_box.sum():,})")

    # ---------------- (vR,vz) maps ----------------
    H_halo, asym_halo = vr_mirror_asymmetry(vR[is_halo], vz[is_halo], weight[is_halo])
    H_box = weighted_density(vR[in_box], vz[in_box], weight[in_box])

    extent = [VR_RANGE[0], VR_RANGE[1], VZ_RANGE[0], VZ_RANGE[1]]

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))

    ax = axes[0]
    im = ax.imshow(np.log10(H_halo.T + 1), origin="lower", extent=extent, aspect="auto", cmap="inferno")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="log10(weighted counts + 1)")
    ax.set_title(f"(vR,vz) density, Toomre-halo (N={is_halo.sum():,})", fontsize=10)
    ax.set_xlabel(r"$v_R$ [km/s]"); ax.set_ylabel(r"$v_z$ [km/s]")
    ax.axvline(0, color="white", lw=0.5, alpha=0.5)

    ax = axes[1]
    im = ax.imshow(np.log10(H_box.T + 1), origin="lower", extent=extent, aspect="auto", cmap="inferno")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="log10(weighted counts + 1)")
    ax.set_title(f"(vR,vz) density, low-rot vphi box (N={in_box.sum():,})", fontsize=10)
    ax.set_xlabel(r"$v_R$ [km/s]"); ax.set_ylabel(r"$v_z$ [km/s]")
    ax.axvline(0, color="white", lw=0.5, alpha=0.5)

    ax = axes[2]
    im = ax.imshow(asym_halo.T, origin="lower", extent=extent, aspect="auto", cmap="RdBu_r", vmin=-0.4, vmax=0.4)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label=r"$A(v_R,v_z)=\frac{H(v_R)-H(-v_R)}{H(v_R)+H(-v_R)}$")
    ax.set_title("vR-mirror asymmetry, Toomre-halo\n(blank = too few stars to trust)", fontsize=10)
    ax.set_xlabel(r"$v_R$ [km/s]"); ax.set_ylabel(r"$v_z$ [km/s]")
    ax.axvline(0, color="black", lw=0.5, alpha=0.5)

    fig.suptitle(
        "GES \"chevron\" check: is the halo population's vR sign still correlated with position/vz,\n"
        "as expected for an unmixed near-radial merger (Donlon+ 2020-23), or symmetric as for a well-mixed one?",
        fontsize=11,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    out_path = os.path.join(OUT_DIR, "32_ges_chevron_vr_asymmetry.png")
    fig.savefig(out_path, dpi=150)
    log(f"\nSaved {out_path}")
    plt.close(fig)

    log_path = os.path.join(OUT_DIR, "32_ges_chevron_vr_asymmetry_log.txt")
    with open(log_path, "w", encoding="utf-8") as f:
        f.write("\n".join(LOG_LINES) + "\n")
    print(f"Saved {log_path}")


if __name__ == "__main__":
    main()
