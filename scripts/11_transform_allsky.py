"""
Phase 2 (all-sky variant) - Coordinate Transformation

Same transform as 02_transform.py (galactocentric cylindrical position +
velocity: R, phi, z, vR, vphi, vz, plus r_cyl_sun_pc), applied to the
all-sky RVS-complete sample in data/gaia_dr3_6d_allsky instead of the local
300pc sphere. See 02_transform.py's docstring for the physical reasoning
behind each quantity -- it is not repeated here.

This script is safe to run WHILE 10_query_gaia_allsky.py is still
downloading in the background: each raw chunk file is only ever created by
a write-then-rename (see 10_query_gaia_allsky.py), so any chunk file that
exists under its final name is complete and safe to read. Chunks written
after this script's chunk_paths listing was taken simply aren't included
in this run -- re-run the script later (it skips chunks already
transformed) to pick up the rest once the download finishes.

Run:
    python scripts/11_transform_allsky.py
"""
import glob
import os

import numpy as np
import pandas as pd
import astropy.units as u
import astropy.coordinates as coord

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
RAW_DIR = os.path.join(DATA_DIR, "gaia_dr3_6d_allsky")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_allsky")

GALCEN_DISTANCE = 8.122 * u.kpc
Z_SUN = 20.8 * u.pc


def transform(df: pd.DataFrame) -> pd.DataFrame:
    distance = (df["parallax"].to_numpy() * u.mas).to(u.pc, equivalencies=u.parallax())

    icrs = coord.SkyCoord(
        ra=df["ra"].to_numpy() * u.deg,
        dec=df["dec"].to_numpy() * u.deg,
        distance=distance,
        pm_ra_cosdec=df["pmra"].to_numpy() * u.mas / u.yr,
        pm_dec=df["pmdec"].to_numpy() * u.mas / u.yr,
        radial_velocity=df["radial_velocity"].to_numpy() * u.km / u.s,
        frame="icrs",
    )

    galcen = icrs.transform_to(
        coord.Galactocentric(galcen_distance=GALCEN_DISTANCE, z_sun=Z_SUN)
    )

    x = galcen.x.to(u.kpc).value
    y = galcen.y.to(u.kpc).value
    z = galcen.z.to(u.kpc).value
    vx = galcen.v_x.to(u.km / u.s).value
    vy = galcen.v_y.to(u.km / u.s).value
    vz = galcen.v_z.to(u.km / u.s).value

    R = np.hypot(x, y)
    phi_raw = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    vphi = (x * vy - y * vx) / R

    sun_x = -galcen.galcen_distance.to(u.kpc).value
    sun_y = 0.0
    r_cyl_sun_pc = np.hypot(x - sun_x, y - sun_y) * 1000.0

    phi_sun = np.arctan2(sun_y, sun_x)
    phi = np.mod(phi_raw - phi_sun + np.pi, 2 * np.pi) - np.pi

    out = df.copy()
    out["R"], out["phi"], out["z"] = R, phi, z
    out["vR"], out["vphi"], out["vz"] = vR, vphi, vz
    out["r_cyl_sun_pc"] = r_cyl_sun_pc
    return out


def main():
    if not os.path.isdir(RAW_DIR) or not glob.glob(os.path.join(RAW_DIR, "chunk_*.parquet")):
        raise SystemExit(f"Missing chunk files in {RAW_DIR} - run 10_query_gaia_allsky.py first.")

    os.makedirs(PROCESSED_DIR, exist_ok=True)
    chunk_paths = sorted(glob.glob(os.path.join(RAW_DIR, "chunk_*.parquet")))

    total = 0
    sums = {"R": 0.0, "z": 0.0, "vR": 0.0, "vphi": 0.0, "vz": 0.0}
    skipped = 0
    for chunk_path in chunk_paths:
        name = os.path.basename(chunk_path)
        out_path = os.path.join(PROCESSED_DIR, name)
        if os.path.exists(out_path):
            skipped += 1
            continue  # already transformed in a previous (resumed) run

        df = pd.read_parquet(chunk_path)
        out = transform(df)

        tmp_path = out_path + ".tmp"
        out.to_parquet(tmp_path, index=False)
        os.replace(tmp_path, out_path)

        total += len(out)
        for col in sums:
            sums[col] += out[col].sum()

    print(f"Transformed {total:,} new stars across {len(chunk_paths) - skipped} new chunk file(s) "
          f"({skipped} already done) into {PROCESSED_DIR}")
    if total:
        print("Means over newly-transformed chunks:")
        for col, s in sums.items():
            print(f"  {col}: {s / total:.4f}")


if __name__ == "__main__":
    main()
