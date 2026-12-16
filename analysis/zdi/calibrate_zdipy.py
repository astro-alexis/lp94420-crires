#!/usr/bin/env python3
"""Line-model calibration of ZDIpy-UR on the mean Stokes I profile of LP 944-20.

For each Doppler width and damping (lorentz_width = damping x gauss_width), the line strength kL is fitted to the core
of the mean I (|v| <= 30 km/s, zero field, i and v sin i of config_mean.yaml); chi2_r over the core ranks the shapes.
The wings carry blends (red wing to +55 km/s, blue pedestal). ZDIpy's own auto_estimate_strength
matches the equivalent width over its whole synthesis range, so the damping wings beyond +-60 km/s take part of it
and the core comes out too shallow (chi2_r 12.9 for the adopted widths, 4.5 km/s and 3.0, on the regularised
profiles of the first version).

The profile parameters are set in par.lineProfile (not with main()'s gauss_width/lorentz_width overrides, which
store lorentz_width in km/s where lineData expects lorentz/gauss).

    python3 calibrate_zdipy.py      # -> calib/calibration.txt, calibration.png; prints the best pair
"""
import contextlib
import io
import os

import numpy as np
from scipy.optimize import minimize_scalar

import core.mainFuncs as mf
import zdipy

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'calib')
CORE = 30.0
TMP = os.path.join(OUT, 'tmp')


def model(gw, damp, kl):
    par = mf.readParamsZDI(os.path.join(HERE, 'config_mean.yaml'))
    par.estimateStrenght = 0
    par.lineProfile = dict(par.lineProfile, gauss_width=gw, lorentz_width=damp * gw, strength=kl)
    with contextlib.redirect_stdout(io.StringIO()):
        zdipy.main(par=par, verbose=0, lineMode='UR', outdir=TMP)
    m = np.loadtxt(os.path.join(TMP, 'outLineModels.dat'), comments='#')
    return m[:, 0], m[:, 1]


def main():
    os.makedirs(TMP, exist_ok=True)
    os.chdir(HERE)
    o = np.loadtxt(os.path.join(HERE, 'data', 'mean.lsd'), skiprows=2)
    rows, best = [], None
    for gw in (3.5, 4.5, 5.5, 6.5, 8.0):
        for damp in (0.95, 1.5, 2.0, 3.0, 5.0):
            cache = {}

            def chi2(logk):
                v, Im = model(gw, damp, 10 ** logk)
                Io = np.interp(v, o[:, 0], o[:, 1])
                sig = np.interp(v, o[:, 0], o[:, 2])
                core = np.abs(v) <= CORE
                cache[logk] = (v, Im, Io, sig)
                return np.sum(((Io - Im) / sig)[core] ** 2) / (core.sum() - 1)

            r = minimize_scalar(chi2, bounds=(-1.0, 3.0), method='bounded', options={'xatol': 0.01})
            v, Im, Io, sig = cache[min(cache, key=lambda k: abs(k - r.x))]
            chi_all = np.sum(((Io - Im) / sig) ** 2) / (len(v) - 1)
            row = (gw, damp, 10 ** r.x, r.fun, 1 - Im.min(), chi_all)
            rows.append(row)
            print(f'gauss {gw:4.1f} km/s  damping {damp:4.2f}  ->  kL {10 ** r.x:8.3f}  chi2_r core {r.fun:6.2f}  '
                  f'depth {1 - Im.min():.4f}  all {chi_all:6.2f}')
            if best is None or r.fun < best[3]:
                best = row
    with open(os.path.join(OUT, 'calibration.txt'), 'w') as f:
        f.write(f'# ZDIpy-UR line-model calibration on the mean I of LP 944-20 (data/mean.lsd), zero field; observed '
                f'depth {1 - o[np.abs(o[:, 0]) <= CORE, 1].min():.4f}\n'
                f'# kL fitted to |v| <= {CORE:.0f} km/s (core); chi2_r all = +-60 km/s window, for reference\n'
                '# gauss (km/s)  damping  kL  chi2_r(core)  model depth  chi2_r(all)\n')
        for r in rows:
            f.write(f'  {r[0]:4.1f}  {r[1]:4.2f}  {r[2]:8.3f}  {r[3]:7.2f}  {r[4]:.4f}  {r[5]:7.2f}\n')
    print(f'best: gauss {best[0]} km/s, damping {best[1]} (lorentz {best[0] * best[1]:.2f} km/s), kL {best[2]:.3f}, '
          f'chi2_r core {best[3]:.2f}')

    import matplotlib.pyplot as plt
    plt.rcParams['pdf.fonttype'] = 42
    fig, ax = plt.subplots(figsize=(5, 3.4), layout='constrained')
    ax.errorbar(o[:, 0], o[:, 1], o[:, 2], fmt='.', color='k', ms=3, lw=0.6, label='mean LSD I')
    for gw, damp, kl, lab in ((best[0], best[1], best[2], f'best: {best[0]} km/s, a {best[1]}'),
                              (4.5, 3.0, [r for r in rows if r[0] == 4.5 and r[1] == 3.0][0][2],
                               'adopted widths: 4.5 km/s, a 3.0')):
        v, Im = model(gw, damp, kl)
        ax.plot(v, Im, lw=1.2, label=f'{lab}, kL {kl:.2f}')
    ax.axvspan(-CORE, CORE, color='0.93', zorder=0)
    ax.set_xlim(-80, 80)
    ax.set_xlabel('Velocity (km s$^{-1}$)')
    ax.set_ylabel('I / I$_c$')
    ax.legend(fontsize=7)
    fig.savefig(os.path.join(OUT, 'calibration.png'), dpi=180)


if __name__ == '__main__':
    main()
