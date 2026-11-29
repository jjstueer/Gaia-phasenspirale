"""
Phase 2b - Where Is Our Sample, Relative to the Galaxy?

A sanity-check / orientation plot: shows the Galactic Center at the true
origin (0,0), the Sun on the positive x-axis at R = R0_KPC (8.122 kpc, by
construction, since 11_transform_allsky.py re-zeros phi so phi=0 points from
the center toward the Sun), and our local ~500pc sample as a tiny, zoomed-in
density patch right around the Sun's position. The main panel is a wide,
galaxy-scale view (the disk outline is schematic, not real survey data -- we
don't have a full-galaxy dataset, just this local sample); the inset is the
real data.

Uses the same galactocentric (R, phi) columns 11_transform_allsky.py writes,
converted to Cartesian in the Sun-aligned frame: x = R*cos(phi),
y = R*sin(phi). Processes the dataset in chunks (bounded-memory pattern) and
accumulates a 2D histogram instead of concatenating a giant scatter array.

Run:
    python scripts/05_galactic_position.py
"""
import glob
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, ConnectionPatch

from _common import OUT_DIR, PROCESSED_DIR, R0_KPC, require_chunks

SUN_R_KPC = R0_KPC          # solar galactocentric radius, frame set in 11_transform_allsky.py
ZOOM_HALF_WIDTH_KPC = 0.55  # inset covers Sun +/- this, in both x and y

BINS = 150


def main():
    require_chunks()
    chunk_paths = sorted(glob.glob(os.path.join(PROCESSED_DIR, "chunk_*.parquet")))

    x0, x1 = SUN_R_KPC - ZOOM_HALF_WIDTH_KPC, SUN_R_KPC + ZOOM_HALF_WIDTH_KPC
    y0, y1 = -ZOOM_HALF_WIDTH_KPC, ZOOM_HALF_WIDTH_KPC

    H = np.zeros((BINS, BINS))
    n_total = 0
    for chunk_path in chunk_paths:
        df = pd.read_parquet(chunk_path, columns=["R", "phi"])
        x = df["R"].to_numpy() * np.cos(df["phi"].to_numpy())
        y = df["R"].to_numpy() * np.sin(df["phi"].to_numpy())
        h, _, _ = np.histogram2d(x, y, bins=BINS, range=[[x0, x1], [y0, y1]])
        H += h
        n_total += len(df)
    # n_total is the whole all-sky catalog; the zoom panel only shows stars inside
    # the window, so report that count (histogram sum), not n_total.
    n = int(H.sum())
    print(f"Binned {n:,} stars into the zoomed panel (out of {n_total:,} in the full all-sky catalog)")

    fig = plt.figure(figsize=(11, 5.5))
    ax_main = fig.add_subplot(1, 2, 1)
    ax_zoom = fig.add_subplot(1, 2, 2)

    # --- main panel: schematic galaxy-scale view ---
    ax_main.set_aspect("equal")
    disk = Circle((0, 0), 15, facecolor="#f2f2f2", edgecolor="#999999",
                  linestyle="--", linewidth=1, label="Scheibe (schematisch, ~15 kpc)")
    ax_main.add_patch(disk)
    solar_circle = Circle((0, 0), SUN_R_KPC, facecolor="none", edgecolor="#bbbbbb", linewidth=0.8)
    ax_main.add_patch(solar_circle)
    ax_main.scatter([0], [0], marker="*", s=300, color="black", zorder=5, label="Galaktisches Zentrum")
    ax_main.scatter([SUN_R_KPC], [0], marker="o", s=60, color="#d62728", zorder=5, label="Sonne / Erde")
    ax_main.set_xlim(-17, 17)
    ax_main.set_ylim(-17, 17)
    ax_main.set_xlabel("x [kpc]  (phi = 0 Richtung)")
    ax_main.set_ylabel("y [kpc]")
    ax_main.set_title("Galaxie-Maßstab (schematisch)\nGalaktisches Zentrum bei (0,0,0)")
    ax_main.legend(loc="upper right", fontsize=8)

    zoom_box = Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor="none",
                          edgecolor="#d62728", linewidth=1.2, zorder=6)
    ax_main.add_patch(zoom_box)

    # --- zoomed panel: real data, local sample around the Sun ---
    extent = [x0, x1, y0, y1]
    Hm = np.ma.masked_where(H.T == 0, H.T)
    im = ax_zoom.imshow(Hm, origin="lower", extent=extent, aspect="equal", cmap="viridis")
    ax_zoom.scatter([SUN_R_KPC], [0], marker="o", s=70, color="#d62728",
                     edgecolor="white", linewidth=0.8, zorder=5, label="Sonne / Erde")
    ax_zoom.annotate("Richtung\nGalaktisches\nZentrum", xy=(x0 + 0.03, 0.0),
                      xytext=(SUN_R_KPC - 0.12, 0.22),
                      arrowprops=dict(arrowstyle="->", color="black"), fontsize=8, ha="center")
    ax_zoom.set_xlabel("x [kpc]")
    ax_zoom.set_ylabel("y [kpc]")
    ax_zoom.set_title(f"Unsere Stichprobe (N = {n:,})\nreale Daten, gezoomt auf die Sonnenumgebung")
    ax_zoom.legend(loc="upper right", fontsize=8)
    fig.colorbar(im, ax=ax_zoom, label="Sterne / Bin", shrink=0.8)

    # connect the zoom box in the main panel to the inset panel's corners
    for (mx, my), (zx, zy) in [((x1, y1), (0, 1)), ((x1, y0), (0, 0))]:
        con = ConnectionPatch(xyA=(mx, my), coordsA=ax_main.transData,
                               xyB=(zx, zy), coordsB=ax_zoom.transAxes,
                               color="#d62728", linewidth=0.8, linestyle=":")
        fig.add_artist(con)

    fig.suptitle("Position unserer Stichprobe relativ zum Galaktischen Zentrum\n"
                 "(R, phi, z) -- Zentrum bei (0,0,0), phi = 0 zeigt zur Sonne/Erde", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.92])

    out_path = os.path.join(OUT_DIR, "05_galactic_position.png")
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
