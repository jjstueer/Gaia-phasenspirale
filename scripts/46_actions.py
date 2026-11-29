"""Step 2 of the pre-registered phase-spiral pipeline: vertical action J_z, frequency Omega_z and
angle theta_z in the 1D vertical potential Phi_z(R, z) = Phi(R, z) - Phi(R, 0) at the star's
current R (vertical/"separable" approximation, standard in phase-spiral work).

Why not actionAngleStaeckel: galpy's C extension does not load under Python 3.14 here
(missing DLL dependency); pure-Python Staeckel is far too slow for 7.85M stars. Staeckel stays a
later systematic variant once a working C build exists. The potential itself is galpy's
(McMillan17 = V0, MWPotential2014 = V1), only evaluated on an (R, z) grid.

Angle convention: theta_z = 0 at z = 0 moving up (v_z > 0), increasing with time
(z ~ sin theta, v_z ~ cos theta in the harmonic limit). Checked in --test.
Units: J_z [kpc km/s], Omega_z [rad/Myr], theta_z [rad in 0..2pi].

Modes
  py scripts/46_actions.py --test --pot V0   build tables, harmonic-limit and orbit checks, speed
  py scripts/46_actions.py --pot V0          full sample -> data/spiral/<release>_actions_<pot>.parquet
"""
import argparse
import os
import time

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from spiral import (CFG, REL, SPIRAL_DIR, KPC_PER_KMS_TO_MYR, R_GRID, Z_FINE, ZMAX_GRID, ACT_INPUT, build_tables,
                    actions, actions_fingerprint, write_actions)


def test(potkey):
    t0 = time.time()
    tab = build_tables(potkey)
    print(f"[{potkey}] tables built in {time.time()-t0:.0f} s")
    R0 = CFG["frame"]["R0_kpc"]
    k = int(np.rint((R0 - R_GRID[0]) / (R_GRID[1] - R_GRID[0])))
    row = CubicSpline(Z_FINE, tab["phiz"][k])
    nu = np.sqrt(row(0.0, 2)) * 1.0227121650537077e-3              # sqrt(d2Phi/dz2) in rad/Myr
    print(f"  harmonic limit at R0: 2pi/nu = {2*np.pi/nu:.1f} Myr; table T_z(zmax=2pc) = {2*np.pi/tab['Omz'][k,0]:.1f} Myr")
    # orbit check in the 1D potential: integrate z'' = -dPhi_z/dz, compare period and angle advance
    for zmax in (0.2, 0.6, 1.2):
        E = row(zmax)
        y0 = [0.0, np.sqrt(2 * E)]                                   # start at z=0 moving up -> theta=0
        # units: z in kpc, vz in km/s, t in Myr: dz/dt = vz / 977.79; dvz/dt = -dPhi/dz [ (km/s)^2/kpc ] / 977.79
        g = lambda t, y: [y[1] / KPC_PER_KMS_TO_MYR, -np.sign(y[0]) * row(abs(y[0]), 1) / KPC_PER_KMS_TO_MYR]
        T_tab = 2 * np.pi / np.interp(np.log(zmax), np.log(ZMAX_GRID), tab["Omz"][k])
        sol = solve_ivp(g, [0, 0.37 * T_tab], y0, rtol=1e-10, atol=1e-12, dense_output=True)
        zt, vt = sol.y[0, -1], sol.y[1, -1]
        _, Om, th = actions(tab, np.array([R0]), np.array([zt]), np.array([vt]))
        print(f"  zmax={zmax:.1f} kpc: T_z(table)={T_tab:.1f} Myr; after t=0.37 T: theta={th[0]:.4f} rad, expected {2*np.pi*0.37:.4f}")
    df = pd.read_parquet(os.path.join(SPIRAL_DIR, f"{REL}_sample.parquet"), columns=["R", "z", "vz"])
    t0 = time.time()
    J, O, th = actions(tab, df.R.to_numpy(float), df.z.to_numpy(float), df.vz.to_numpy(float))
    dt = time.time() - t0
    print(f"  full sample: {len(df):,} stars in {dt:.0f} s; J_z median {np.median(J):.2f}, "
          f"in 2..50: {np.mean((J>=2)&(J<=50))*100:.1f} %; T_z median {np.median(2*np.pi/O):.0f} Myr")


def full(potkey):
    t0 = time.time()
    tab = build_tables(potkey)
    df = pd.read_parquet(os.path.join(SPIRAL_DIR, f"{REL}_sample.parquet"), columns=list(ACT_INPUT))
    J, O, th = actions(tab, df.R.to_numpy(float), df.z.to_numpy(float), df.vz.to_numpy(float))
    out = pd.DataFrame({"source_id": df.source_id.to_numpy(), "Jz": J.astype(np.float32),
                        "Omz": O.astype(np.float32), "thz": th.astype(np.float32)})
    fp = actions_fingerprint(df, potkey)               # spiral.load() refuses actions from another sample/table
    path = write_actions(out, potkey, fp)
    print(f"wrote {path}: {len(out):,} stars, fingerprint {fp[:12]}, {time.time()-t0:.0f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--pot", default="V0")
    a = ap.parse_args()
    test(a.pot) if a.test else full(a.pot)
