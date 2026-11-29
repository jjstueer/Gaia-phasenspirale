"""
Phase 2 - Coordinate Transformation

Converts the raw Gaia table (ra, dec, parallax, proper motion, radial
velocity) into galactocentric cylindrical position and velocity:
(R, phi, z) and (vR, vphi, vz). Fully vectorized: astropy and numpy
operate on a whole chunk's arrays at once, there is no per-star Python
loop.

Also computes r_cyl_sun_pc: each star's cylindrical radius around the
SUN's own vertical axis (not the Galactic center), i.e. its distance
from the Sun projected onto the Galactic plane. This is what lets later
scripts select a true 200pc CYLINDER around the Sun (every z sampled
equally) instead of a 200pc SPHERE (which is biased because the Sun
sits ~20.8pc above the midplane) -- see 04_compare_selection_bias.py.
It's derived here, after the exact astropy transform, rather than with
the flat-sky approximation distance*cos(b): we already have the precise
Galactocentric x,y,z for every star, so r_cyl_sun_pc = hypot(x-x_sun,
y-y_sun) is both more accurate and free (no extra trig call needed).

(R, phi, z) are full galactocentric cylindrical coordinates: (0, *, 0)
is the Galactic CENTER (R=0 means "on the rotation axis", regardless of
phi; z=0 is the plane through the center -- not through the Sun). phi
is shifted so phi=0 points from the Galactic center toward the Sun/Earth
(astropy's own Galactocentric convention puts the Sun at phi=180 deg,
which is an arbitrary reference direction with no physical meaning here,
so we re-zero it to the one direction that's actually meaningful for an
Earth-based survey). vphi (the physical tangential velocity, R*dphi/dt)
is unaffected by this re-zeroing: it's a rotation-invariant quantity.

Processes RAW_DIR chunk-by-chunk instead of loading the whole sample
into one pandas DataFrame: each input chunk (written by
01_query_gaia.py) is read, transformed, and written out as its own
output chunk under PROCESSED_DIR independently. For today's ~1-2M row
sample this would fit in memory either way, but doing it chunked means
this script's peak memory use stays flat (one chunk's worth) no matter
how large RAW_DIR eventually gets -- the same scaling principle as the
download step.

Run:
    python scripts/02_transform.py
"""
import glob
import os

import numpy as np
import pandas as pd
import astropy.units as u
import astropy.coordinates as coord

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
RAW_DIR = os.path.join(DATA_DIR, "gaia_dr3_6d_300pc")
PROCESSED_DIR = os.path.join(DATA_DIR, "gaia_dr3_galactocentric_300pc")

# Published Sun position/velocity (Gravity Collaboration 2021 / astropy defaults)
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
    # cylindrical velocity from Cartesian position + velocity (vectorized, O(N));
    # this is rotation-invariant, so it doesn't matter that phi gets re-zeroed below
    vR = (x * vx + y * vy) / R
    vphi = (x * vy - y * vx) / R

    # Sun's own Galactocentric (x, y): by the astropy Galactocentric
    # convention the Sun sits on the x-axis at x = -galcen_distance, y = 0
    # (z = z_sun, irrelevant for a horizontal-plane distance). Reading it
    # off the frame object itself (rather than hardcoding the sign) keeps
    # this correct even if the convention or galcen_distance changes.
    sun_x = -galcen.galcen_distance.to(u.kpc).value
    sun_y = 0.0
    r_cyl_sun_pc = np.hypot(x - sun_x, y - sun_y) * 1000.0

    # Re-zero phi so phi=0 points from the Galactic center toward the Sun
    # (see module docstring). Wrapped to (-pi, pi] rather than a plain
    # subtraction, which would leave values outside that range.
    phi_sun = np.arctan2(sun_y, sun_x)
    phi = np.mod(phi_raw - phi_sun + np.pi, 2 * np.pi) - np.pi

    out = df.copy()
    out["R"], out["phi"], out["z"] = R, phi, z
    out["vR"], out["vphi"], out["vz"] = vR, vphi, vz
    out["r_cyl_sun_pc"] = r_cyl_sun_pc
    return out


def main():
    if not os.path.isdir(RAW_DIR) or not glob.glob(os.path.join(RAW_DIR, "chunk_*.parquet")):
        raise SystemExit(f"Missing chunk files in {RAW_DIR} - run 01_query_gaia.py first.")

    os.makedirs(PROCESSED_DIR, exist_ok=True)
    chunk_paths = sorted(glob.glob(os.path.join(RAW_DIR, "chunk_*.parquet")))

    total = 0
    sums = {"R": 0.0, "z": 0.0, "vR": 0.0, "vphi": 0.0, "vz": 0.0}
    for chunk_path in chunk_paths:
        name = os.path.basename(chunk_path)
        out_path = os.path.join(PROCESSED_DIR, name)
        if os.path.exists(out_path):
            continue  # already transformed in a previous (resumed) run

        df = pd.read_parquet(chunk_path)
        out = transform(df)

        tmp_path = out_path + ".tmp"
        out.to_parquet(tmp_path, index=False)
        os.replace(tmp_path, out_path)

        total += len(out)
        for col in sums:
            sums[col] += out[col].sum()

    print(f"Transformed {total:,} new stars across {len(chunk_paths)} chunk file(s) "
          f"into {PROCESSED_DIR}")
    if total:
        print("Means over newly-transformed chunks:")
        for col, s in sums.items():
            print(f"  {col}: {s / total:.4f}")


if __name__ == "__main__":
    main()
