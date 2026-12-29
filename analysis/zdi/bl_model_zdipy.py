#!/usr/bin/env python3
"""B_l of the observed and ZDIpy-UR model Stokes V of LP 944-20, per profile and combined.

First moment as in the letter: lambda0 1246.02 nm, g0 1.315, over |v| <= 60 km/s of the rest frame, normalised by the
equivalent width of the observed Stokes I of the same profile (already divided by Ic_LSD). Observed profiles from
outObserved.dat (v, I, sigI, V, sigV; blocks separated by blank lines), model V from outLineModels.dat (#cycle blocks).

    python3 bl_model_zdipy.py runs/quick
    python3 bl_model_zdipy.py runs/feh --feh       # lambda0 and g0 of the FeH mask
"""
import os
import sys

import numpy as np

C_KMS = 299792.458
LAM0, G0 = 1246.024, 1.315
WIN = 60.0


def first_moment(v, V, sig, I):
    """B_l (G) and its error: first moment of V over |v| <= WIN, normalised by the equivalent width of I."""
    k = np.abs(v) <= WIN
    dv = np.median(np.diff(v))
    ew = np.sum((1 - I)[k]) * dv
    fac = -2.14e11 / (LAM0 * G0 * C_KMS * ew)
    return fac * np.sum((v * V)[k]) * dv, abs(fac) * sig * np.sqrt(np.sum(v[k] ** 2)) * dv


def read_obs(path):
    blocks, cur = [], []
    for line in open(path):
        if line.strip():
            cur.append([float(x) for x in line.split()])
        elif cur:
            blocks.append(np.array(cur))
            cur = []
    if cur:
        blocks.append(np.array(cur))
    return blocks


def read_models(path):
    blocks, cyc, cur = [], [], []
    for line in open(path):
        if line.startswith('#cycle'):
            if cur:
                blocks.append(np.array(cur))
            cyc.append(float(line.split()[1]))
            cur = []
        elif line.strip():
            cur.append([float(x) for x in line.split()])
    blocks.append(np.array(cur))
    return cyc, blocks


def main():
    global LAM0, G0
    run = sys.argv[1]
    if '--feh' in sys.argv[2:]:
        import lsd_profiles
        LAM0, G0 = lsd_profiles.feh_reference()
    obs = read_obs(os.path.join(run, 'outObserved.dat'))
    cyc, mod = read_models(os.path.join(run, 'outLineModels.dat'))
    print(f'{run}: B_l (G) over |v| <= 60 km/s, I and V / Ic_LSD; model V from outLineModels.dat')
    print(f"  {'cycle':>7s} {'phase':>5s} {'B_l obs':>14s} {'B_l model':>9s}")
    bo, eo, bm = [], [], []
    for c, o, m in zip(cyc, obs, mod):
        v, I, _, V, sV = o.T
        assert np.allclose(v, m[:, 0])
        b, e = first_moment(v, V, sV[0], I)
        bmod, _ = first_moment(v, m[:, 2], sV[0], I)
        bo.append(b), eo.append(e), bm.append(bmod)
        print(f'  {c:7.3f} {c % 1:5.2f} {b:+7.0f} ± {e:4.0f} {bmod:+9.0f}')
    bo, eo, bm = map(np.array, (bo, eo, bm))
    w = 1 / eo ** 2
    print(f'  weighted mean: observed {np.sum(w * bo) / w.sum():+.0f} ± {w.sum() ** -0.5:.0f} G, '
          f'model {np.sum(w * bm) / w.sum():+.0f} G; chi2 of obs - model {np.sum(w * (bo - bm) ** 2):.1f} '
          f'for {len(bo)} profiles')


if __name__ == '__main__':
    main()
