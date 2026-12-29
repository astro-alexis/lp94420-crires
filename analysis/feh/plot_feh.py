#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy", "matplotlib"]
# ///
"""FeH in the Stokes spectra of LP 944-20: the LSD profiles of the atomic and FeH lines of the mean spectrum.

Stokes I, V and N from the simultaneous LSD of atomic and FeH lines (lsd_feh.py), each relative to the continuum of
its own Stokes I profile, with their 1 sigma band; the legend gives the S/N of the V signal.

Output: figures/feh_lsd.{pdf,png}
Usage: uv run plot_feh.py       (after lsd_feh.py; font ABC Favorit Edu, as the letter's figures)
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import lsd_feh as X

HERE = os.path.dirname(os.path.abspath(__file__))
FONT = 'ABC Favorit Edu'
INK, MUTED, LINE = '#191919', '#666666', '#c9c9c9'
ATOMS, FEH = '#f47230', '#257de0'

plt.rcParams.update({'pdf.fonttype': 42, 'font.family': FONT, 'mathtext.fontset': 'custom', 'mathtext.rm': FONT,
                     'mathtext.it': f'{FONT}:italic', 'font.size': 9, 'axes.linewidth': 0.6, 'axes.edgecolor': MUTED,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.labelcolor': INK, 'text.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})


def main():
    fig, ax = plt.subplots(3, 1, figsize=(3.5, 4.8), sharex=True,
                           gridspec_kw=dict(height_ratios=(1, 1.35, 0.8), hspace=0.1, left=0.2, right=0.97, top=0.98,
                                            bottom=0.09))
    v, prof = X.profiles('mean')
    for p, color, lab in zip(prof, (ATOMS, FEH), ('atoms', 'FeH')):
        q = X.lsd_bd.normalised(v, p)
        for a, k, f in zip(ax, 'IVN', (1, 1e3, 1e3)):
            y, e = q[k]
            a.fill_between(v, f * (y - e), f * (y + e), color=color, alpha=0.18, lw=0)
            a.plot(v, f * y, color=color, lw=1.6, label=f'{lab}, S/N {X.signal_to_noise(v, p):.0f}')
    ax[0].set(xlim=(-130, 140), ylim=(0.925, 1.04))
    ax[1].set_ylim(-1.7, 1.9)
    ax[2].set_ylim(-0.9, 0.9)
    ax[0].legend(loc='lower left', handlelength=1.4, borderaxespad=0, labelspacing=0.25)
    ax[2].set_xlabel('Velocity (km s$^{-1}$)')
    for a in ax[1:]:
        a.axhline(0, color=LINE, lw=0.7, zorder=0)
    for a, t in zip(ax, ('Stokes $I/I_c$', 'Stokes $V/I_c$ (10$^{-3}$)', 'Null $N/I_c$ (10$^{-3}$)')):
        a.set_ylabel(t)
    fig.align_ylabels(ax)
    os.makedirs(os.path.join(HERE, 'figures'), exist_ok=True)
    for ext in ('pdf', 'png'):
        fig.savefig(os.path.join(HERE, 'figures', f'feh_lsd.{ext}'), dpi=200)
    print('wrote figures/feh_lsd.pdf/.png')


if __name__ == '__main__':
    main()
