#!/usr/bin/env python3
"""Rest frame of the ZDI of LP 944-20: where the lines are centred in the LSD profiles (lsd_profiles.VC).

On the weighted means of the 20 nod profiles (setup_lp944.combine), velocities in the frame of the LSD profiles:
- the centroid of the atomic I (../lsd/LP944-20_vipere/summary.txt), the centre of the B_l window until 2026-12-29;
- the centre of the line model of the ZDI fitted to the core of the mean I (calibrate_zdipy.fit: kL and centre free),
  for the atomic lines (the adopted widths, 4.5 km/s and damping 3) and for the FeH lines of ../feh (LSD of atomic and
  FeH lines together; 4.5 km/s and damping 2, the best FeH shape, at the lambda0 and g0 of the FeH mask);
- the centre of antisymmetry of the mean V: the z that minimises sum_x [V(z + x) + V(z - x)]^2 for x = 0-48 km/s
  (3 km/s steps, z in 0.1 km/s steps), with the scatter over 300 draws of the noise.

The blends in the red wing of the atomic I move its centroid and its core; the FeH lines, and V of both, are centred
at about +1 km/s, which lsd_profiles.VC adopts. The centre of the FeH I moves by about 0.15 km/s with where the
3 km/s bins fall in the rest frame: +1.15 km/s for VC = 1.0, +0.91 for VC = 1.05.

    python3 rest_frame.py      # -> calib/rest_frame.txt (about 10 s)
"""
import os
import sys

import numpy as np

import calibrate_zdipy as C
import lsd_profiles as S
import setup_lp944 as SU

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'feh'))
import lsd_feh as X  # noqa: E402

OUT = os.path.join(HERE, 'calib', 'rest_frame.txt')
FEH_SHAPE = (4.5, 2.0)


def means():
    """Weighted means of the 20 nods (v, I, eI, V, eV, N, eN), atomic and FeH, in the LSD frame."""
    atoms = [SU.nod_ivn(*n.split('/')) for n in X.nods()]
    feh = []
    for n in X.nods():
        v, p = X.profiles(n)
        feh.append((v, *p[1]['I'], *p[1]['V'], *p[1]['N']))
    return SU.combine(atoms), SU.combine(feh)


def antisymmetry(v, V, eV, ndraw=300, seed=0):
    z = np.arange(-8.0, 14.01, 0.1)
    x = np.arange(0.0, 48.1, 3.0)

    def centre(y):
        return z[np.argmin([((np.interp(c + x, v, y) + np.interp(c - x, v, y)) ** 2).sum() for c in z])]

    rng = np.random.default_rng(seed)
    return centre(V), np.std([centre(V + rng.normal(0, eV)) for _ in range(ndraw)])


def line_centre(prof, name, shape, **line):
    """Centre (LSD frame) and kL of the line model fitted to the core of a mean I."""
    tmp = os.path.join(C.TMP, f'rest_{name}')
    os.makedirs(tmp, exist_ok=True)
    SU.write_lsd(os.path.join(tmp, 'mean.lsd'), prof, f'LP 944-20 mean {name}: v - {S.VC} km/s, / Ic_LSD', 1.0, 1.0)
    cfg = C.job_config(os.path.join(tmp, 'mean.lsd'), tmp, **line)
    r = C.fit(cfg, np.loadtxt(os.path.join(tmp, 'mean.lsd'), skiprows=2), *shape)
    return S.VC + r['shift'], r['kL'], r['chi2']


def main():
    atoms, feh = means()
    (la, ga), (lf, gf) = X.reference()
    rows = [('centroid of the atomic I (centre of the B_l window until 2026-12-29)', f'{S.VC_I:+.2f}')]
    c, kl, x2 = line_centre(atoms, 'atoms', C.ADOPTED)
    rows.append((f'atomic I, line model {C.ADOPTED[0]} km/s, damping {C.ADOPTED[1]} (kL {kl:.2f}, chi2_r {x2:.1f})',
                 f'{c:+.2f}'))
    c, kl, x2 = line_centre(feh, 'FeH', FEH_SHAPE, wavelength=round(lf, 3), lande_g=gf)
    rows.append((f'FeH I, line model {FEH_SHAPE[0]} km/s, damping {FEH_SHAPE[1]} (kL {kl:.2f}, chi2_r {x2:.1f})',
                 f'{c:+.2f}'))
    for name, p in (('atomic', atoms), ('FeH', feh)):
        z, e = antisymmetry(p[0], p[3], p[4])
        rows.append((f'centre of antisymmetry of the {name} V', f'{z:+.1f} +- {e:.1f}'))
    rows.append(('adopted rest frame (lsd_profiles.VC)', f'{S.VC:+.2f}'))
    with open(OUT, 'w') as f:
        f.write('# Line centres in the mean LSD profiles of LP 944-20 (20 nods), km/s in the frame of the LSD profiles '
                '(rest_frame.py)\n')
        for k, x in rows:
            f.write(f'{k:84s} {x}\n')
    print(open(OUT).read(), end='')


if __name__ == '__main__':
    main()
