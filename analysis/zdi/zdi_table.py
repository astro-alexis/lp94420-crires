#!/usr/bin/env python3
"""Properties of the LP 944-20 ZDIpy-UR map, as in the RU Lup paper's table -> ../../paper/tab_zdi.tex.

One column per run in RUNS: runs/quick (potential poloidal plus toroidal field), the letter's map; add quick_full
(poloidal field free to depart from a potential field) for a comparison column. Rows as in the RU Lup paper, plus <B>,
which the letter quotes. Field strengths and energy fractions are ZDIpy's own (comp-ana.py, run in each run folder):
B_max, <B>, <B^2>^1/2 = (<B^2_pol> + <B^2_tor>)^1/2 over the whole surface; poloidal and toroidal fractions of the
total energy; dipole, quadrupole and octupole fractions of the poloidal energy; axisymmetric (m = 0) fractions of the
poloidal and of the total energy. The dipole comes from the l = 1 coefficients alone: B_r of a dipole is
B_dip (n . r_hat), so its values at the pole and at two equatorial points give B_dip, the obliquity (the colatitude of
the positive pole) and the rotational phase of that pole (1 - longitude / 360 deg).

    python3 zdi_table.py      # -> ../../paper/tab_zdi.tex rows; prints the values
"""
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core.magneticGeom as MG  # noqa: E402

RUNS = ('quick',)
OUT = os.path.join(HERE, '..', '..', 'paper', 'tab_zdi.tex')


def dipole(run):
    h = MG.magSphHarmoicsFromFile(os.path.join(run, 'outMagCoeff.dat'))
    m = MG.magSphHarmoics(h.nl)
    keep = (np.asarray(h.l) == 1)
    m.alpha, m.beta, m.gamma = (np.where(keep, x, 0) for x in (h.alpha, h.beta, h.gamma))
    m.initMagGeom(np.array([np.pi / 2, np.pi / 2, 1e-6]), np.array([0.0, np.pi / 2, 0.0]))
    br = m.getAllMagVectors()[0]
    v = np.array(br, float)                                  # (n_x, n_y, n_z) B_dip
    bdip = np.linalg.norm(v)
    colat = np.degrees(np.arccos(v[2] / bdip))
    lon = np.degrees(np.arctan2(v[1], v[0])) % 360
    assert colat < 90, 'positive pole in the southern hemisphere: define the obliquity from the negative pole'
    return bdip, colat, (1 - lon / 360) % 1


def comp_ana(run):
    out = subprocess.run([sys.executable, os.path.join(HERE, 'comp-ana.py')], cwd=run, capture_output=True,
                         text=True, check=True).stdout
    g = lambda pat: float(re.search(pat, out, re.M).group(1))
    pol2, tor2 = g(r'<B\^2_poloidal> ([\d.]+)'), g(r'<B\^2_toroidal> ([\d.]+)')
    return {'bmax': g(r'^Bmax = +([\d.]+)'), 'bmean': g(r'^Bmean = +([\d.]+)'), 'brms': np.sqrt(pol2 + tor2),
            'pol': g(r'^poloidal: +([\d.]+)%'), 'tor': g(r'^toroidal: +([\d.]+)%'), 'dip': g(r'^dipole: +([\d.]+)%'),
            'quad': g(r'^quadrupole: +([\d.]+)%'), 'oct': g(r'^octopole: +([\d.]+)%'),
            'axi_pol': g(r'^poloidal axisymmetric: +([\d.]+)%'), 'axi_tot': g(r'^axisymmetric: +([\d.]+)%')}


def main():
    vals = []
    for run in RUNS:
        d = comp_ana(os.path.join(HERE, 'runs', run))
        d['bdip'], d['obl'], d['phase'] = dipole(os.path.join(HERE, 'runs', run))
        vals.append(d)
        print(run, {k: round(float(v), 3) for k, v in d.items()})
    rows = [(r'$B_{\rm dip}$ (G)', 'bdip', '{:.0f}'), (r'$\beta$ ($^\circ$)', 'obl', '{:.0f}'),
            (r'$\phi_{\rm dip}$ (cycle)', 'phase', '{:.2f}'), (r'$B_{\rm max}$ (G)', 'bmax', '{:.0f}'),
            (r'$\langle B\rangle$ (G)', 'bmean', '{:.0f}'), (r'$\langle B^2\rangle^{1/2}$ (G)', 'brms', '{:.0f}'),
            (r'$E_{\rm pol}$ (\% tot)', 'pol', '{:.0f}'), (r'$E_{\rm tor}$ (\% tot)', 'tor', '{:.0f}'),
            (r'$E_{\rm dip}$ (\% pol)', 'dip', '{:.0f}'), (r'$E_{\rm quad}$ (\% pol)', 'quad', '{:.0f}'),
            (r'$E_{\rm oct}$ (\% pol)', 'oct', '{:.0f}'), (r'$E_{\rm axi}$ (\% pol)', 'axi_pol', '{:.0f}'),
            (r'$E_{\rm axi}$ (\% tot)', 'axi_tot', '{:.0f}')]
    lines = [f'{name:34s} & ' + ' & '.join(fmt.format(v[key]) for v in vals) + r' \\' for name, key, fmt in rows]
    open(OUT, 'w').write('\n'.join(lines) + '\n')
    print(f'wrote {OUT}')


if __name__ == '__main__':
    main()
