#!/usr/bin/env python3
"""Line-model calibration of ZDIpy-UR on the mean Stokes I profile of LP 944-20.

For each Doppler width and damping (lorentz_width = damping x gauss_width), the line strength kL and the centre of the
line are fitted to the core of the mean I (|v| <= 30 km/s about that centre, zero field, i and v sin i of
config_mean.yaml); chi2_r over the core ranks the shapes. The centre is free because blends move the atomic I: its
core lies 4 km/s redward of the rest frame of the ZDI (+1.0 km/s in the LSD frame, lsd_profiles.VC), and its
centroid 6 km/s (+7.1 km/s; the red wing reaches +55 km/s, and there is a blue pedestal). kL hardly depends on it:
17.268 for the adopted widths with the centre fixed at the centroid, the rest frame until 2026-12-29.
ZDIpy's own auto_estimate_strength matches the equivalent width over its whole synthesis range, so the damping wings
beyond +-60 km/s take part of it and the core comes out too shallow (chi2_r 12.9 for the adopted widths, 4.5 km/s and
3.0, on the regularised profiles of the first version).

The profile parameters are set in par.lineProfile (not with main()'s gauss_width/lorentz_width overrides, which
store lorentz_width in km/s where lineData expects lorentz/gauss). Each fit runs on its own copy of the profile, as
ZDIpy writes <profile>.model next to it; the shapes run in parallel, one thread each. rest_frame.py uses fit() for
the FeH lines.

    python3 calibrate_zdipy.py      # -> calib/calibration.txt, calibration.png; prints the best and the adopted shape
    python3 calibrate_zdipy.py --lines feh      # the FeH profile (data_feh/mean.lsd) -> calib/calibration_feh.*
"""
import os

for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'LOKY_MAX_CPU_COUNT'):
    os.environ.setdefault(_k, '1')           # one thread per fit (ZDIpy's joblib included): the shapes run in parallel

import contextlib  # noqa: E402
import io  # noqa: E402
import shutil  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

import core.mainFuncs as mf  # noqa: E402
import lsd_profiles as S  # noqa: E402
import zdipy  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'calib')
TMP = os.path.join(OUT, 'tmp')
LINES = {'atoms': ('data', 'config_mean.yaml', (4.5, 3.0), 'calibration'),        # mean profile folder, config,
         'feh': ('data_feh', 'config_feh_mean.yaml', (4.5, 2.0), 'calibration_feh')}  # adopted shape, output name
MEAN = os.path.join(HERE, 'data', 'mean.lsd')          # written by setup_lp944.py, in the rest frame
CONFIG = os.path.join(HERE, 'config_mean.yaml')
CORE = 30.0                                            # km/s, half-width of the fitted core
SHIFTS = np.arange(-6.0, 12.01, 0.25)                  # km/s, observed line centre relative to the rest frame
SHAPES = [(gw, damp) for gw in (3.5, 4.5, 5.5, 6.5, 8.0) for damp in (0.95, 1.5, 2.0, 3.0, 5.0)]
ADOPTED = (4.5, 3.0)                                   # the widths of the ZDI (setup_lp944.py)
NAME = 'calibration'
WORKERS = 8


def job_config(profile, tmp, **line):
    """config_mean.yaml for a copy of one profile in its own folder; line: entries of line.profile to change."""
    os.makedirs(tmp, exist_ok=True)
    shutil.copy(profile, os.path.join(tmp, 'profile.lsd'))
    with open(CONFIG) as f:
        c = yaml.safe_load(f)
    c['observations']['profiles'] = [dict(c['observations']['profiles'][0], filename=os.path.join(tmp, 'profile.lsd'))]
    c['line']['profile'].update({k: float(x) for k, x in line.items()})
    path = os.path.join(tmp, 'config.yaml')
    with open(path, 'w') as f:
        yaml.safe_dump(c, f, sort_keys=False)
    return path


def model(config, gw, damp, kl):
    """Zero-field model I of the profile of config, on its velocity grid (rest frame, +-60 km/s)."""
    par = mf.readParamsZDI(config)
    par.estimateStrenght = 0
    par.lineProfile = dict(par.lineProfile, gauss_width=gw, lorentz_width=damp * gw, strength=kl)
    tmp = os.path.dirname(config)
    with contextlib.redirect_stdout(io.StringIO()):
        zdipy.main(par=par, verbose=0, lineMode='UR', outdir=tmp)
    m = np.loadtxt(os.path.join(tmp, 'outLineModels.dat'), comments='#')
    return m[:, 0], m[:, 1]


def centre(v, Im, o):
    """chi2_r of the core, and the centre dv of the observed line (o: v, I, sigma) relative to the model's."""
    core = np.abs(v) <= CORE

    def chi2(dv):
        Io, sig = (np.interp(v + dv, o[:, 0], o[:, j]) for j in (1, 2))
        return np.sum(((Io - Im) / sig)[core] ** 2) / (core.sum() - 2)

    grid = np.array([chi2(dv) for dv in SHIFTS])
    k = int(np.argmin(grid))
    r = minimize_scalar(chi2, bounds=(SHIFTS[max(k - 1, 0)], SHIFTS[min(k + 1, len(SHIFTS) - 1)]),
                        method='bounded', options={'xatol': 0.005})
    return (r.fun, float(r.x)) if r.fun < grid[k] else (grid[k], float(SHIFTS[k]))


def fit(config, o, gw, damp):
    """kL and line centre fitted to the core of the observed I o (columns v, I/Ic, sigma, in the rest frame)."""
    cache = {}

    def chi2(logk):
        v, Im = model(config, gw, damp, 10 ** logk)
        cache[logk] = (v, Im, *centre(v, Im, o))
        return cache[logk][2]

    r = minimize_scalar(chi2, bounds=(-1.0, 3.0), method='bounded', options={'xatol': 0.01})
    v, Im, x2, dv = cache[min(cache, key=lambda k: abs(k - r.x))]
    Io, sig = (np.interp(v + dv, o[:, 0], o[:, j]) for j in (1, 2))
    return dict(gauss=gw, damping=damp, kL=10 ** r.x, chi2=x2, shift=dv, depth=1 - Im.min(),
                chi2_all=np.sum(((Io - Im) / sig) ** 2) / (len(v) - 2), v=v, I=Im)


def calibrate(shape):
    tmp = os.path.join(TMP, '{}_{}_{}'.format(NAME, *shape))
    return fit(job_config(MEAN, tmp), np.loadtxt(MEAN, skiprows=2), *shape)


def main():
    global MEAN, CONFIG, ADOPTED, NAME
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--lines', default='atoms', choices=tuple(LINES))
    folder, config, ADOPTED, NAME = LINES[ap.parse_args().lines]
    MEAN, CONFIG = os.path.join(HERE, folder, 'mean.lsd'), os.path.join(HERE, config)
    o = np.loadtxt(MEAN, skiprows=2)
    with ProcessPoolExecutor(min(WORKERS, os.cpu_count())) as ex:
        rows = list(ex.map(calibrate, SHAPES))
    for r in rows:
        print(f'gauss {r["gauss"]:4.1f} km/s  damping {r["damping"]:4.2f}  ->  kL {r["kL"]:8.3f}  '
              f'chi2_r core {r["chi2"]:6.2f}  centre {S.VC + r["shift"]:+6.2f} km/s  depth {r["depth"]:.4f}  '
              f'all {r["chi2_all"]:6.2f}')
    best = min(rows, key=lambda r: r['chi2'])
    adopted = next(r for r in rows if (r['gauss'], r['damping']) == ADOPTED)
    with open(os.path.join(OUT, f'{NAME}.txt'), 'w') as f:
        f.write(f'# ZDIpy-UR line-model calibration on the mean I of LP 944-20 ({folder}/mean.lsd), zero field; observed '
                f'depth {1 - o[np.abs(o[:, 0]) <= 60, 1].min():.4f}\n'
                f'# kL and line centre fitted to the core (|v| <= {CORE:.0f} km/s about the centre); chi2_r all = the '
                f'+-60 km/s window, for reference\n'
                f'# centre: in the LSD frame; the rest frame of the ZDI is {S.VC:+.2f} km/s (lsd_profiles.VC)\n'
                '# gauss (km/s)  damping  kL  chi2_r(core)  centre (km/s)  model depth  chi2_r(all)\n')
        for r in rows:
            f.write(f'  {r["gauss"]:4.1f}  {r["damping"]:4.2f}  {r["kL"]:8.3f}  {r["chi2"]:7.2f}  '
                    f'{S.VC + r["shift"]:+6.2f}  {r["depth"]:.4f}  {r["chi2_all"]:7.2f}\n')
    for lab, r in (('best', best), ('adopted', adopted)):
        print(f'{lab}: gauss {r["gauss"]} km/s, damping {r["damping"]} (lorentz {r["gauss"] * r["damping"]:.2f} km/s), '
              f'kL {r["kL"]:.3f}, chi2_r core {r["chi2"]:.2f}, centre {S.VC + r["shift"]:+.2f} km/s')

    import matplotlib.pyplot as plt
    plt.rcParams['pdf.fonttype'] = 42
    fig, ax = plt.subplots(figsize=(5, 3.4), layout='constrained')
    ax.errorbar(o[:, 0], o[:, 1], o[:, 2], fmt='.', color='k', ms=3, lw=0.6, label='mean LSD I')
    for r, lab in ((best, f'best: {best["gauss"]} km/s, a {best["damping"]}'),
                   (adopted, f'adopted: {ADOPTED[0]} km/s, a {ADOPTED[1]}')):
        ax.plot(r['v'] + r['shift'], r['I'], lw=1.2,
                label=f'{lab}, kL {r["kL"]:.2f}, centre {S.VC + r["shift"]:+.1f}')
    ax.axvspan(adopted['shift'] - CORE, adopted['shift'] + CORE, color='0.93', zorder=0)
    ax.axvline(0, color='0.4', lw=0.6, ls=':')
    ax.set_xlim(-80, 80)
    ax.set_xlabel(f'Velocity − {S.VC:.2f} (rest frame, dotted) [km s$^{{-1}}$]')
    ax.set_ylabel('I / I$_c$')
    ax.legend(fontsize=7, title='centres in the LSD frame (km/s)', title_fontsize=7)
    fig.savefig(os.path.join(OUT, f'{NAME}.png'), dpi=180)


if __name__ == '__main__':
    main()
