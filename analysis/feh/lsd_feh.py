#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy"]
# ///
"""LSD of LP 944-20 with two simultaneous mean profiles: the atomic lines of the letter and FeH.

Same spectra, velocity grid (+-201 km/s, 3 km/s steps) and settings (no regularisation) as the letter's LSD
(../lsd/lsd_bd.py --vipere), and the same normalisation, B_l window (+-60 km/s around +1.0 km/s) and detection criterion (lsd_bd.stats).
pyLSD solves for one mean profile per weight column of the mask, so blends between atomic and FeH lines are shared
out between the two.

Mask: the letter's atomic lines, unchanged, in the first column; in the second the FeH lines of feh_lines.py deeper
than DMIN for an LTE layer at TEMP with a peak optical depth TAU, J'' <= 25.5. Weights as in the letter: d/d0 for I,
d lambda g / (d0 lambda0 g0) for V and N, with d0 and lambda0 the means over the FeH lines and g0 = 0.5. Half of the
lines have a negative effective Lande factor. TEMP and TAU only set the relative depths of the lines (feh_lines.depths):
the 1200 K layer matched the relative depths of the FeH lines in the observed I best among 1000-2500 K, and is not
the temperature of the photosphere. The result hardly depends on them: at 1200 K, TAU 2-6 and DMIN
0.03-0.1 give S/N 34-35 in V and B_l 461-481 G for the mean spectrum; hotter layers match I less well and give a
shallower I profile (1600 K: S/N 33, 528 G; 2200 K: S/N 29, 640 G). These numbers are from the window used until
2026-12-29: S/N within +-45 km/s and B_l within +-80 km/s of the I centroid.

Input : ../lsd/LP944-20_vipere/{mean,{set}/{A,B}}/stokes{I,V,N}.ascii, ../lsd/LP944-20_vipere/masks/*.lin
Output: lsd/masks/feh_{I,Zeeman}.lin, feh_mask.json (lambda0, g0, d0, number of lines)
        lsd/{mean,{set}/{A,B}}/stokes{I,V,N}.{cfg,lsd,pylsd.log}     two profiles per .lsd file: atoms, then FeH
        lsd/summary.txt                      B_l, N_l and FAPs per nod and for the mean; rotational modulation of V

Usage: uv run lsd_feh.py [--steps mask,run,collect] [--jobs 8]       (needs the pylsd command, as lsd_bd.py)
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

import feh_lines as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lsd'))
import lsd_bd  # noqa: E402

RUN = os.path.join(HERE, '..', 'lsd', 'LP944-20_vipere')              # the letter's LSD run: spectra, masks, phases
OUT = os.path.join(HERE, 'lsd')
MASKS = os.path.join(OUT, 'masks')
TEMP, TAU, DMIN, G0 = 1200.0, 3.0, 0.03, 0.5
ATOMS = (1246.0, 1.315)                                               # lambda0 (nm) and g0 of the letter's mask
lsd_bd.LINE_HALF = lsd_bd.TARGETS['LP944-20']['window']                # km/s, B_l window of the letter: +-60 km/s
lsd_bd.LINE_CENTRE = lsd_bd.TARGETS['LP944-20']['centre']              # around +1.0 km/s


def nods():
    """The 20 nods as '{set}/{A,B}', in time order."""
    return [os.path.join(*d.split(os.sep)[-2:]) for d in sorted(glob.glob(os.path.join(RUN, 'LP_944-20_J1228_*', '[AB]')))]


def build_mask():
    os.makedirs(MASKS, exist_ok=True)
    L = F.lines(TEMP)
    d = F.depths(L, TAU)
    k = (d > DMIN) & (L['Jl'] <= F.JMAX)
    d, lam, g = d[k], L['lam'][k], L['g'][k]
    d0, lam0 = d.mean(), lam.mean()
    for name, weight in (('I', d / d0), ('Zeeman', d * lam * g / (d0 * lam0 * G0))):
        wa, a = np.loadtxt(os.path.join(RUN, 'masks', f't2500g4.5.sel_atmo_{name}.lin')).T
        rows = np.r_[np.c_[wa, a, 0 * a], np.c_[lam, 0 * lam, weight]]
        np.savetxt(os.path.join(MASKS, f'feh_{name}.lin'), rows[np.argsort(rows[:, 0])], fmt='%15.6f %14.8f %14.8f')
    info = dict(lambda0_nm=round(lam0 / 10, 3), g0=G0, d0=round(d0, 4), lines=int(k.sum()), negative_g=int((g < 0).sum()),
                median_abs_g=round(float(np.median(np.abs(g))), 3), T=TEMP, tau=TAU, depth_min=DMIN)
    with open(os.path.join(MASKS, 'feh_mask.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    print('mask:', info)


def run(jobs):
    cfgs = []
    for name in ['mean'] + nods():
        d = os.path.join(OUT, name)
        os.makedirs(d, exist_ok=True)
        for k in 'IVN':
            spec = os.path.relpath(os.path.join(RUN, name, f'stokes{k}.ascii'), d)
            mask = os.path.relpath(os.path.join(MASKS, f"feh_{'I' if k == 'I' else 'Zeeman'}.lin"), d)
            cfgs.append(os.path.join(d, f'stokes{k}.cfg'))
            with open(cfgs[-1], 'w') as fh:
                fh.write(f"'{spec}'\t\t\tobserved spectrum\n'{mask}'\t\t\tline list, columns: atoms, FeH\n"
                         '-201.0, 201.0, 3,\t\t\tminimum and maximum velocity, step\n'
                         f"{int(k != 'I')}\t\t\t1 for polarization spectra, 0 for intensity\n0\n")
    lsd_bd.run_lsd(cfgs, jobs)
    for c in cfgs:                                                    # large, and not used
        for ext in ('mod', 'wln'):
            if os.path.exists(c[:-3] + ext):
                os.remove(c[:-3] + ext)


def read_lsd(path):
    """Velocities, and (profile, error) of each mean profile, of an .lsd file with several profiles."""
    rows = [r.split() for r in open(path)][1:]
    a = np.array([[float(x) for x in r] for r in rows if len(r) == 3])       # the headers have fewer or more fields
    n = len(np.unique(a[:, 0]))
    return a[:n, 0], [(p[:, 1], p[:, 2]) for p in a.reshape(-1, n, 3)]


def profiles(name):
    """Velocities and {'I', 'V', 'N': (value, error)} of the atoms and of FeH; name: 'mean' or '{set}/{A,B}'."""
    out = [{}, {}]
    for k in 'IVN':
        v, p = read_lsd(os.path.join(OUT, name, f'stokes{k}.lsd'))
        for o, (y, e) in zip(out, p):
            o[k] = (1 - y if k == 'I' else y, e)
    return v, out


def reference():
    """lambda0 (nm) and g0 of the atoms and of FeH."""
    with open(os.path.join(MASKS, 'feh_mask.json')) as fh:
        m = json.load(fh)
    return ATOMS, (m['lambda0_nm'], m['g0'])


def phases():
    with open(os.path.join(RUN, 'phase', 'phases.json')) as fh:
        sets = json.load(fh)['sets']
    return np.array([sets[n.split('/')[0]][n.split('/')[1]] for n in nods()])


def signal_to_noise(v, p, k='V'):
    """S/N of the signal in profile k ('V' or 'N') in the B_l window: sqrt(chi2 - n) of the n bins."""
    y, e = lsd_bd.normalised(v, p)[k]
    q = np.abs(v - lsd_bd.LINE_CENTRE) < lsd_bd.LINE_HALF
    return np.sqrt(max((y[q]**2 / e[q]**2).sum() - q.sum(), 0))


def modulation(j):
    """Amplitude of V in each nod, in units of the V profile of the mean spectrum (least squares over the line; it does
    not depend on Stokes I) in the B_l window, and the fit a0 + a1 cos(2 pi (phase - phi)). j: 0 atoms, 1 FeH."""
    v, prof = profiles('mean')
    t = lsd_bd.normalised(v, prof[j])['V'][0]
    q = np.abs(v - lsd_bd.LINE_CENTRE) < lsd_bd.LINE_HALF
    y, e = np.empty(20), np.empty(20)
    for i, name in enumerate(nods()):
        V, eV = lsd_bd.normalised(v, profiles(name)[1][j])['V']
        w = 1 / eV[q]**2
        y[i], e[i] = (w * t[q] * V[q]).sum() / (w * t[q]**2).sum(), (w * t[q]**2).sum()**-0.5
    x = 2 * np.pi * phases()
    A = np.c_[np.ones(20), np.cos(x), np.sin(x)] / e[:, None]
    cov = np.linalg.inv(A.T @ A)
    c = cov @ A.T @ (y / e)
    a = np.hypot(c[1], c[2])
    u = np.array([0, c[1], c[2]]) / a                                 # along the amplitude; across it: the phase
    p = np.array([0, -c[2], c[1]]) / a
    mean = np.average(y, weights=e**-2)
    return dict(y=y, e=e, rel=a / c[0], e_rel=np.sqrt(u @ cov @ u) / c[0], phase=np.arctan2(c[2], c[1]) / 2 / np.pi % 1,
                e_phase=np.sqrt(p @ cov @ p) / a / 2 / np.pi, chi2_const=(((y - mean) / e)**2).sum(),
                chi2=((y / e - A @ c)**2).sum())


def collect():
    ref, ph = reference(), phases()
    head = ['# LSD of LP 944-20 with two simultaneous mean profiles, atoms (the mask of the letter) and FeH (lsd_feh.py)',
            f'# lambda0, g0: atoms {ref[0]}, FeH {ref[1]}; B_l, N_l, FAPs over +-{lsd_bd.LINE_HALF:.0f} km/s around {lsd_bd.LINE_CENTRE:+.1f} km/s, as summary.txt of the letter',
            f'{"nod":36s} {"phase":>5s} {"lines":5s} {"depth":>5s} {"vc":>5s} {"B_l":>7s} {"err":>5s} {"N_l":>7s} {"err":>5s} '
            f'{"FAP_V":>8s} {"FAP_N":>8s} {"chiV":>5s} {"chiN":>5s} det']
    rows = [[], []]
    for name, p in zip(nods() + ['mean'], list(ph) + [np.nan]):
        v, prof = profiles(name)
        for j, lab in enumerate(('atoms', 'FeH')):
            r = lsd_bd.stats(v, prof[j], *ref[j])
            rows[j].append(f'{name:36s} {p:5.2f} {lab:5s} {r["depth"]:5.3f} {r["vc"]:+5.1f} {r["V_l"]:+7.1f} {r["eV_l"]:5.1f} '
                           f'{r["N_l"]:+7.1f} {r["eN_l"]:5.1f} {r["fap_V"]:8.1e} {r["fap_N"]:8.1e} {r["chi_out_V"]:5.2f} '
                           f'{r["chi_out_N"]:5.2f} {r["det"]}')
    foot = []
    for lab, rr in zip(('atoms', 'FeH'), rows):
        det = [x.split()[-1] for x in rr[:-1]]
        v, prof = profiles('mean')
        foot.append(f'# {lab}: ' + ', '.join(f'{det.count(d)} {d}' for d in ('DD', 'MD', 'ND')) + ' of the 20 nods; S/N of '
                    + ' and '.join(f'{signal_to_noise(v, prof[len(foot)], k):.1f} ({k})' for k in 'VN') + ' in the mean')
    for j, lab in enumerate(('atoms', 'FeH')):
        m = modulation(j)
        foot.append(f'# {lab}: V varies by {100 * m["rel"]:.0f} +- {100 * m["e_rel"]:.0f} % with the rotation, strongest at phase '
                    f'{m["phase"]:.2f} +- {m["e_phase"]:.2f}; chi2 {m["chi2"]:.0f} for 17 dof (constant V: {m["chi2_const"]:.0f} for 19)')
    text = '\n'.join(head + rows[0] + rows[1] + foot) + '\n'
    with open(os.path.join(OUT, 'summary.txt'), 'w') as fh:
        fh.write(text)
    print(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--steps', default='mask,run,collect')
    ap.add_argument('--jobs', type=int, default=8)
    a = ap.parse_args()
    for step in a.steps.split(','):
        {'mask': build_mask, 'run': lambda: run(a.jobs), 'collect': collect}[step]()


if __name__ == '__main__':
    main()
