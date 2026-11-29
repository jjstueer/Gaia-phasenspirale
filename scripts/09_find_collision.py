"""
Phase 4b - Finding the Collision Signature in the Data

The literature attributes this phase-space spiral to ONE specific known
event: the Sagittarius dwarf galaxy's last close passage through the
Milky Way disk. Multiple independent studies (Antoja et al. 2018; a
later wrap-counting follow-up; a 2025 study including disc self-gravity)
converge on roughly 300-900 Myr ago for when that perturbation happened
-- see the sources printed at the end of this script's docstring-adjacent
README section (also quoted to the user in chat).

This script looks for that signature directly in OUR data, using only
numbers we measure ourselves (no literature constants hard-coded as
ground truth):

1. Convert (z, v_z) into local phase-space POLAR coordinates. For a star
   oscillating in a near-harmonic vertical potential, z(t) and v_z(t)
   trace an ellipse at fixed angular rate omega_z; rescaling v_z by
   omega_z turns that ellipse into a circle, so
       w = v_z / omega_z          (has units of length, like z)
       r_phase  = sqrt(z^2 + w^2)        -- the oscillation amplitude
       theta_phase = atan2(w, z)         -- the oscillation PHASE
   An undisturbed, fully phase-mixed population is uniform in
   theta_phase at fixed r_phase. A coherent kick that hasn't fully
   phase-mixed yet shows up as a CLUMP at a specific theta_phase -- and
   because that phase advances at the same steady rate omega_z for every
   star in this approximation, the clump's angular position directly
   measures time elapsed since the kick (modulo a full wrap, 2*pi).

2. omega_z is estimated FROM OUR OWN SAMPLE, not assumed: for a harmonic
   oscillator, <v_z^2> = omega_z^2 * <z^2> in equilibrium, so
   omega_z ~= sigma_vz / sigma_z. The sigmas are robust (1.4826 * MAD)
   and taken inside the plot window |z| < 450 pc, |vz| < 150 km/s (the
   window used in 03/04/08), because plain standard deviations over the
   whole sample are inflated by halo tails. This is the same kind of local
   estimate used in the literature (e.g. via scale height + velocity
   dispersion); it's an approximation (real populations aren't perfectly
   harmonic or phase-mixed -- that's exactly what we're measuring the
   deviation from), so we report it explicitly rather than hiding it.

3. We bin stars by theta_phase (collapsing over a chosen r_phase annulus)
   and look for the clump directly: a residual / overdensity as a
   function of phase angle. Converting the clump's angle to a time (via
   t = theta_phase / omega_z, plus whichever whole number of extra wraps
   N makes physical sense) tells us whether what we see is consistent
   with the literature's ~300-900 Myr estimate.

Uses the cylinder-selected sample (r_cyl_sun_pc < 500pc), the same
selection-bias-corrected sample as 04 and 08.

Data: the all-sky table written by 11_transform_allsky.py, read through
_common.load_local_sample.

Run:
    python scripts/09_find_collision.py
"""
import os

import matplotlib.pyplot as plt
import numpy as np

from _common import LOCAL_RADIUS_PC, OUT_DIR, load_local_sample

RADIUS_PC = LOCAL_RADIUS_PC  # cylinder cut radius, same as 04/08
KPC_PER_KMS_TO_MYR = 977.79  # 1 kpc / (km/s) = 977.79 Myr (unit conversion, not a physical assumption)

N_R_ANNULI = 4            # split r_phase into this many amplitude bins
THETA_BINS = 72           # 5-degree bins in phase angle

SIGMA_Z_WINDOW_PC = 450      # |z| window used for the plots in 03/04/08
SIGMA_VZ_WINDOW_KMS = 150    # |vz| window used for the plots in 03/04/08
MAD_TO_SIGMA = 1.4826        # median absolute deviation -> standard deviation (Gaussian)


def robust_sigma(x):
    """1.4826 * median absolute deviation about the median."""
    return MAD_TO_SIGMA * np.median(np.abs(x - np.median(x)))


def main():
    df = load_local_sample(columns=("z", "vz"), radius_pc=RADIUS_PC)
    z_kpc = df["z"].to_numpy()
    vz = df["vz"].to_numpy()
    n = len(df)

    # old estimator, kept for comparison only: plain standard deviations over the
    # whole cylinder sample. Halo tails (far-|z| and large-|vz| stars) dominate these.
    sigma_z_std_pc = np.std(z_kpc) * 1000.0
    sigma_vz_std = np.std(vz)

    # robust estimator used downstream: 1.4826*MAD inside the plot window
    # |z| < 450 pc and |vz| < 150 km/s (both cuts applied to the same stars)
    z_pc_all = z_kpc * 1000.0
    in_window = (np.abs(z_pc_all) < SIGMA_Z_WINDOW_PC) & (np.abs(vz) < SIGMA_VZ_WINDOW_KMS)
    sigma_z_pc = robust_sigma(z_pc_all[in_window])
    sigma_vz = robust_sigma(vz[in_window])
    omega_z = sigma_vz / (sigma_z_pc / 1000.0)  # km/s / kpc
    T_z_myr = (2 * np.pi / omega_z) * KPC_PER_KMS_TO_MYR

    print(f"N = {n:,} stars (cylinder cut, r_cyl < {RADIUS_PC:.0f}pc); "
          f"{int(in_window.sum()):,} inside the |z|<{SIGMA_Z_WINDOW_PC}pc, |vz|<{SIGMA_VZ_WINDOW_KMS}km/s window")
    print(f"sigma_z  (old std, whole sample) = {sigma_z_std_pc:.2f} pc, "
          f"sigma_vz (old std, whole sample) = {sigma_vz_std:.3f} km/s")
    print(f"sigma_z  (1.4826*MAD, window)    = {sigma_z_pc:.2f} pc, "
          f"sigma_vz (1.4826*MAD, window)    = {sigma_vz:.3f} km/s  (used below)")
    print(f"=> omega_z ~= sigma_vz/sigma_z = {omega_z:.2f} km/s/kpc  "
          f"(this is OUR estimate from this sample, not a literature value)")
    print(f"=> vertical oscillation period T_z = 2*pi/omega_z = {T_z_myr:.1f} Myr")

    lit_lo, lit_hi = 300.0, 900.0  # Myr, literature range for the Sgr passage (see docstring)
    n_wraps_lo = lit_lo / T_z_myr
    n_wraps_hi = lit_hi / T_z_myr
    # Literature values for T_z used in the actual winding-time papers are
    # typically ~70-90 Myr (giving ~4-13 wraps for 300-900 Myr). The old std-based
    # ratio pushed omega_z up because halo tails inflate sigma_vz and sigma_z
    # unequally; the robust MAD estimate above removes most of that. What remains
    # is a single-frequency estimate: the sample still mixes thin- and thick-disk
    # stars with different vertical frequencies, and the real winding rate of the
    # SPIRAL depends on how omega_z varies with amplitude (anharmonicity), which
    # this ratio cannot capture. Treat T_z_myr as a rough, sample-specific estimate,
    # not a calibrated value.
    print(f"\nLiterature estimate for the Sagittarius passage: {lit_lo:.0f}-{lit_hi:.0f} Myr ago.")
    print(f"Using OUR T_z, that would be {n_wraps_lo:.1f}-{n_wraps_hi:.1f} oscillation periods -- "
          "much more winding than the ~1-2 arms actually described in the literature for this "
          "spiral. That mismatch is a real limitation of this simple estimator (see comment "
          "above), not evidence against the Sagittarius interpretation: a precise time "
          "calibration needs the actual anharmonic potential, not just sigma_vz/sigma_z.")

    # --- phase-space polar coordinates ---
    omega_z_per_kpc = omega_z  # km/s per kpc
    w_kpc = vz / omega_z_per_kpc  # km/s / (km/s/kpc) = kpc
    r_phase_pc = np.hypot(z_kpc, w_kpc) * 1000.0
    theta_phase = np.arctan2(w_kpc, z_kpc)  # radians, (-pi, pi]

    r_edges = np.linspace(0, np.percentile(r_phase_pc, 95), N_R_ANNULI + 1)
    theta_edges = np.linspace(-np.pi, np.pi, THETA_BINS + 1)
    theta_centers_deg = np.degrees(0.5 * (theta_edges[:-1] + theta_edges[1:]))

    fig, axes = plt.subplots(2, 2, figsize=(11, 8), subplot_kw={"projection": "polar"})
    axes = axes.ravel()

    for i in range(N_R_ANNULI):
        ax = axes[i]
        in_annulus = (r_phase_pc >= r_edges[i]) & (r_phase_pc < r_edges[i + 1])
        theta_sel = theta_phase[in_annulus]
        counts, _ = np.histogram(theta_sel, bins=theta_edges)
        n_annulus = int(counts.sum())   # stars in the plotted histogram
        mean_count = counts.mean() if counts.sum() else 1.0
        rel = counts / mean_count if mean_count > 0 else counts

        ax.bar(theta_edges[:-1], rel, width=np.diff(theta_edges), align="edge",
               color="#1f77b4", edgecolor="none", alpha=0.85)
        ax.set_title(f"r_phase in [{r_edges[i]:.0f}, {r_edges[i+1]:.0f}] pc, N = {n_annulus:,}",
                     fontsize=9)
        ax.set_theta_zero_location("E")
        ax.set_theta_direction(1)
        ax.set_ylabel("")

    fig.suptitle(
        "Phase-Winkel-Verteilung bei festem r_phase (Kollisions-Signatur)\n"
        f"omega_z (aus Daten) = {omega_z:.1f} km/s/kpc  =>  T_z = {T_z_myr:.0f} Myr   |   "
        "gleichmäßig verteilt = kein Signal, Klumpen = Kollisions-Phase",
        fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.92])

    out_path = os.path.join(OUT_DIR, "09_collision_phase_angle.png")
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    print(f"\nWrote {out_path}")

    # also: the (z, w) phase-space map itself, which is what the "spiral" actually
    # looks like once v_z is rescaled into the same units as z
    fig2, ax2 = plt.subplots(figsize=(6.5, 6.5))
    lim = np.percentile(r_phase_pc, 98)
    h, xedges, yedges = np.histogram2d(z_kpc * 1000.0, w_kpc * 1000.0, bins=140,
                                        range=[[-lim, lim], [-lim, lim]])
    n_map = int(h.sum())   # stars in the plotted map
    hm = np.ma.masked_where(h.T == 0, h.T)
    im = ax2.imshow(hm, origin="lower", extent=[-lim, lim, -lim, lim], cmap="viridis", aspect="equal")
    ax2.set_xlabel("z [pc]")
    ax2.set_ylabel(r"$v_z / \omega_z$ [pc]  (rescaled so the plane is isotropic)")
    ax2.set_title(f"Rescaled phase-space map (N = {n_map:,})\n"
                   f"omega_z = {omega_z:.1f} km/s/kpc (from this sample)", fontsize=9.5)
    fig2.colorbar(im, ax=ax2, label="Sterne / Bin")
    fig2.tight_layout()
    out_path2 = os.path.join(OUT_DIR, "09_rescaled_phase_space.png")
    fig2.savefig(out_path2, dpi=170)
    plt.close(fig2)
    print(f"Wrote {out_path2}")


if __name__ == "__main__":
    main()
