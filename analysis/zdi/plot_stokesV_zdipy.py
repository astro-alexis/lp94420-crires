#!/usr/bin/env python3
"""Observed and ZDIpy-UR model Stokes I and V of LP 944-20, stacked by rotation cycle.

Observed profiles from outObserved.dat, the ZDIpy model from outLineModels.dat of the run. Stokes I is not fitted
(uniform brightness): its model is the calibrated line at the fitted field. The bar left of each V profile is the
+-1 sigma per 3 km/s bin used in the fit. Right: cycle (phase) of the middle of the nod; left: chi2_r of V.

    python3 plot_stokesV_zdipy.py runs/quick        # -> figures/stokesIV_<run>.{pdf,png}
    python3 plot_stokesV_zdipy.py runs/quick --letter
        # -> ../../paper/figures/lp944_zdipy_fits.pdf: about 7 cm wide, in the style of the RU Lup paper
        #    (~/research/RULup/analysis/zdi/plot_stokesIV.py): observed purple, model green, cycles only
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.ticker import AutoMinorLocator
from matplotlib.transforms import blended_transform_factory

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bl_model_zdipy import read_obs, read_models  # noqa: E402

plt.rcParams['font.family'] = 'ABC Favorit Edu'
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['font.size'] = 13
plt.rcParams['mathtext.fontset'] = 'custom'
plt.rcParams['mathtext.rm'] = 'ABC Favorit Edu'
plt.rcParams['mathtext.it'] = 'ABC Favorit Edu:italic'
plt.rcParams['mathtext.default'] = 'it'

I_COLOR, V_COLOR = 'k', cm.gnuplot(0.4)
MOD_COLOR = plt.cm.viridis(0.7)
VLIM = 70.0                         # km/s: x axes of the letter figure; the profiles end at +-58.5 (the fitted window)


def plot_letter(obs, cyc, mod, out, vamp, offset):
    """The letter's figure, as RU Lup's stokesIV_epoch*.pdf: one ladder for I and V, observation k at -k*offset."""
    obs_c, mod_c = plt.cm.viridis(0.0), plt.cm.viridis(0.7)
    with plt.rc_context({'font.size': 8}):        # the font is the one set at the top of the file
        fig, (axI, axV) = plt.subplots(1, 2, figsize=(3.3, 6.4), sharey=True)   # about 7 cm wide once cropped
        tr = blended_transform_factory(axV.transAxes, axV.transData)
        for row, j in enumerate(np.argsort(cyc)):
            v, I, _, V, sV = obs[j].T
            m = mod[j]
            base = -row * offset
            for ax in (axI, axV):
                ax.axhline(base, color='0.8', lw=0.3, zorder=0)
            axI.plot(v, I - 1 + base, '-o', color=obs_c, lw=0.4, ms=1.4, mew=0)
            axI.plot(m[:, 0], m[:, 1] - 1 + base, '-', color=mod_c, lw=1.0)
            axV.plot(v, V * vamp + base, '-o', color=obs_c, lw=0.4, ms=1.4, mew=0)
            axV.plot(m[:, 0], m[:, 2] * vamp + base, '-', color=mod_c, lw=1.0)
            axV.errorbar(v[0] - 6.0, base, yerr=sV[0] * vamp, fmt='none', ecolor=obs_c, elinewidth=0.7,
                         capsize=1.2, capthick=0.7)
            axV.text(1.34, base, f'{cyc[j]:.2f}'.replace('-', '−'), fontsize=7.5, ha='right', va='center',
                     clip_on=False, transform=tr)
        for ax in (axI, axV):
            ax.set_xlim(-VLIM, VLIM)
            ax.xaxis.set_minor_locator(AutoMinorLocator())   # x only: the y axes carry no ticks
        axV.set_ylim(-(len(cyc) - 1) * offset - 0.1, 0.1)
        for ax in (axI, axV):
            ax.set_xlabel('Velocity [km s$^{-1}$]')
            ax.tick_params(left=False, labelleft=False)
        axI.set_title('$I/I_c$')
        axV.set_title(f'$V/I_c$ $\\times${vamp:g}')
        fig.tight_layout(w_pad=0.4, rect=(0, 0, 0.87, 1))
        fig.savefig(out, bbox_inches='tight')
    plt.close(fig)
    print(f'wrote {out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('run', help='ZDIpy run folder, e.g. runs/quick')
    ap.add_argument('--vamp', type=float, default=20.0)
    ap.add_argument('--offset', type=float, default=0.06)
    ap.add_argument('--letter', action='store_true', help='the letter figure -> ../../paper/figures/lp944_zdipy_fits.pdf')
    args = ap.parse_args()
    obs = read_obs(os.path.join(args.run, 'outObserved.dat'))
    cyc, mod = read_models(os.path.join(args.run, 'outLineModels.dat'))
    if args.letter:
        plot_letter(obs, cyc, mod, os.path.join(HERE, '..', '..', 'paper', 'figures', 'lp944_zdipy_fits.pdf'),
                    args.vamp, args.offset)
        return
    order = np.argsort(cyc)
    n = len(cyc)
    fig, (axI, axV) = plt.subplots(1, 2, figsize=(7.0, max(6.0, 0.42 * n + 1.2)), sharey=True)
    tr = blended_transform_factory(axV.transAxes, axV.transData)
    print(f'{"cycle":>7s} {"phase":>5s} {"chi2_r V ZDIpy":>14s} {"null V=0":>8s}')
    tot = np.zeros(2)
    for row, j in enumerate(order):
        v, I, _, V, sV = obs[j].T
        m = mod[j]
        assert np.allclose(v, m[:, 0])
        base = -row * args.offset
        chi = [np.mean(((V - m[:, 2]) / sV) ** 2), np.mean((V / sV) ** 2)]
        tot += np.array(chi) * len(v)
        print(f'{cyc[j]:7.3f} {cyc[j] % 1:5.2f} {chi[0]:14.2f} {chi[1]:8.2f}')
        axI.axhline(base, color='0.85', lw=0.4, zorder=0)
        axI.plot(v, I - 1 + base, '-o', color=I_COLOR, lw=0.6, ms=2.4, mew=0)
        axI.plot(v, m[:, 1] - 1 + base, '-', color=MOD_COLOR, lw=1.6)
        axV.axhline(base, color='0.85', lw=0.4, zorder=0)
        axV.plot(v, V * args.vamp + base, '-o', color=V_COLOR, lw=0.6, ms=2.4, mew=0)
        axV.plot(v, m[:, 2] * args.vamp + base, '-', color=MOD_COLOR, lw=1.6)
        axV.errorbar(v[0] - 3.5, base, yerr=sV[0] * args.vamp, fmt='none', ecolor=V_COLOR, elinewidth=1.0,
                     capsize=1.5, capthick=1.0)
        axV.text(1.04, base, f'{cyc[j]:.2f} ({cyc[j] % 1:.2f})', fontsize=9, va='center', clip_on=False, transform=tr)
        axV.text(-0.02, base + 0.012, f'{chi[0]:.1f}', fontsize=7.5, ha='right', va='bottom', clip_on=False,
                 transform=tr, color='0.3')
    npts = sum(len(o) for o in obs)
    print(f'all: chi2_r ZDIpy {tot[0] / npts:.3f}, zero field {tot[1] / npts:.3f}')
    for ax in (axI, axV):
        ax.set_xlabel('Velocity [km s$^{-1}$]')
        ax.set_xlim(-62, 62)
        ax.tick_params(left=False, labelleft=False)
    axI.set_title('$I/I_c$')
    axV.set_title(f'$V/I_c$ $\\times${args.vamp:g}')
    handles = [plt.Line2D([], [], color=V_COLOR, marker='o', ms=3, lw=0.6, label='observed'),
               plt.Line2D([], [], color=MOD_COLOR, lw=1.6, label='ZDIpy-UR')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=10, frameon=False)
    axV.text(-0.02, 1.0, '$\\chi^2_r$', fontsize=7.5, ha='right', va='bottom', color='0.3',
             transform=axV.transAxes, clip_on=False)
    fig.tight_layout(w_pad=1.6, rect=(0, 0, 0.9, 0.97))
    os.makedirs(os.path.join(HERE, 'figures'), exist_ok=True)
    out = os.path.join(HERE, 'figures', f'stokesIV_{os.path.basename(os.path.abspath(args.run))}.pdf')
    fig.savefig(out, bbox_inches='tight')
    fig.savefig(out[:-4] + '.png', bbox_inches='tight', dpi=110)
    print(f'wrote {out} and .png')


if __name__ == '__main__':
    main()
