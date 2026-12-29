#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy", "matplotlib"]
# ///
"""FeH in the Stokes spectra of LP 944-20: the LSD profiles, and the mean spectrum around five FeH lines.

Left: Stokes I, V and N from the simultaneous LSD of atomic and FeH lines of the mean spectrum (lsd_feh.py), each
relative to the continuum of its own Stokes I profile, with their 1 sigma band. Middle and right: the mean spectrum
(../lsd/LP944-20_vipere/mean) around three Q4 and two P4 lines of the 0-1 band, smoothed to 12 km/s, with its 1 sigma
band; no model. Each marked line is an e/f pair (MoLLIST vacuum wavelengths), at the rest frame of the ZDI (VC); their
effective Lande factors are 0.59-1.15 (Afram et al. 2008), all positive, as the mean over the FeH mask.

Output: figures/feh_lsd_lines.{pdf,png}; with --letter, ../../paper/figures/lp944_feh_lsd_lines.pdf, the letter's
Fig. C.1 (full text width; the axes of its Fig. 1)
Usage: uv run plot_feh.py [--letter]      (after lsd_feh.py; font ABC Favorit Edu, as the letter's figures)
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import feh_lines as F
import lsd_feh as X

HERE = os.path.dirname(os.path.abspath(__file__))
FONT = 'ABC Favorit Edu'
INK, MUTED, LINE = '#191919', '#666666', '#c9c9c9'
ATOMS, FEH = '#257de0', '#f47230'                     # blue for the atoms, as in the letter's Fig. 1
VC = 1.0                                              # km/s, rest frame of the lines (../zdi/lsd_profiles.VC)
SMOOTH = 12.0                                         # km/s, FWHM of the smoothing of the spectrum
PANELS = (('FeH Q$_4$ lines', (12214.5, 12236.0), {'Q$_4$(5.5)': 12219.35, 'Q$_4$(4.5)': 12225.05,
                                                     'Q$_4$(3.5)': 12230.53}),
          ('FeH P$_4$ lines', (12330.2, 12350.5), {'P$_4$(7.5)': 12334.58, 'P$_4$(8.5)': 12346.86}))

plt.rcParams.update({'pdf.fonttype': 42, 'font.family': FONT, 'mathtext.fontset': 'custom', 'mathtext.rm': FONT,
                     'mathtext.it': f'{FONT}:italic', 'font.size': 9, 'legend.frameon': False})
STYLE = {False: {'axes.linewidth': 0.6, 'axes.edgecolor': MUTED, 'xtick.color': MUTED, 'ytick.color': MUTED,
                 'axes.labelcolor': INK, 'text.color': INK, 'axes.spines.top': False, 'axes.spines.right': False},
         True: {'axes.linewidth': 0.8, 'axes.edgecolor': 'black', 'xtick.color': 'black', 'ytick.color': 'black',
                'axes.labelcolor': 'black', 'text.color': 'black'}}


def spectrum(k):
    """Mean Stokes k on the 1 km/s grid of feh_lines, and its weight (1/sigma^2; 0 where there are no data)."""
    w, y, e = np.loadtxt(os.path.join(X.RUN, 'mean', f'stokes{k}.ascii')).T
    i = np.floor((np.log(w) - F.LN0) * F.C / F.STEP).astype(int)
    out = np.zeros((2, F.NGRID))
    out[:, i] = y, 1 / e**2
    return out


def smoothed(k):
    """Mean Stokes k and its error after smoothing; NaN where fewer than a third of the usual weight is left."""
    y, w = spectrum(k)
    g = F.gauss(SMOOTH)
    s = np.convolve(w, g, 'same')
    s[s < 0.3 * np.median(w[w > 0])] = np.nan
    return np.convolve(y * w, g, 'same') / s, np.sqrt(np.convolve(w, g**2, 'same')) / s


def figure(letter):
    with plt.rc_context(STYLE[letter]):
        fig, ax = plt.subplots(3, 3, figsize=(7.0, 3.9) if letter else (10.2, 5.4), sharex='col',
                               gridspec_kw=dict(width_ratios=(1, 1.2, 1.15), height_ratios=(1.2, 1, 1), hspace=0.08,
                                                wspace=0.24, left=0.075, right=0.99, top=0.88, bottom=0.11))
        v, prof = X.profiles('mean')
        for p, color, lab in zip(prof, (ATOMS, FEH), ('atomic lines', 'FeH lines')):
            q = X.lsd_bd.normalised(v, p)
            for a, k in zip(ax[:, 0], 'IVN'):
                y, e = q[k]
                f = 1 if k == 'I' else 1e3
                a.fill_between(v, f * (y - e), f * (y + e), color=color, alpha=0.25, lw=0)
                a.plot(v, f * y, color=color, lw=0.8 if letter else 1.4,
                       label=lab if letter else f'{lab}, S/N {X.signal_to_noise(v, p):.0f}')
        ax[0, 0].set(xlim=(-130, 140), ylim=(0.925, 1.04))
        ax[2, 0].legend(loc='upper right', fontsize=8, handlelength=1.4, borderaxespad=0.3, labelspacing=0.25)
        ax[2, 0].set_xlabel('Velocity [km s$^{-1}$]')
        data = {k: smoothed(k) for k in 'IVN'}
        for a, (title, (lo, hi), labels) in zip(ax.T[1:], PANELS):
            q = (F.GRID > lo) & (F.GRID < hi)
            for p, k in zip(a, 'IVN'):
                f = 1 if k == 'I' else 1e3
                y, e = (f * d[q] for d in data[k])
                p.fill_between(F.GRID[q], y - e, y + e, color='0.6', alpha=0.35, lw=0)
                p.plot(F.GRID[q], y, color=INK, lw=0.8 if letter else 1.2)
                for lam in labels.values():
                    p.axvline(lam * (1 + VC / F.C), color=LINE, lw=0.7, zorder=0)
            for name, lam in labels.items():
                a[0].text(lam * (1 + VC / F.C), 1.05, name, ha='center', va='bottom', fontsize=8)
            a[0].set(xlim=(lo, hi), ylim=(0.65, 1.04))
            a[2].set_xlabel('Vacuum wavelength [Å]')
            a[2].xaxis.set_major_locator(plt.MultipleLocator(5))
        for c, lim in zip(range(3), (1.8, 9.5, 9.5)):          # V and N on the same scale in each column, as Fig. 1
            for a in ax[1:, c]:
                a.set_ylim(-lim, lim)
                a.axhline(0, color='0.55' if letter else LINE, lw=0.5, zorder=0)
        for a, t in zip(ax[:, 0], ('$I/I_c$', '$V/I_c$ ($10^{-3}$)', '$N/I_c$ ($10^{-3}$)')):
            a.set_ylabel(t)
        for a, t in zip(ax[0], ('LSD profiles', PANELS[0][0], PANELS[1][0])):
            a.set_title(t, loc='left', fontsize=9, pad=16)
        if letter:
            for a in ax.flat:
                a.minorticks_on()
        fig.align_ylabels(ax[:, 0])
        if letter:
            out = os.path.join(HERE, '..', '..', 'paper', 'figures', 'lp944_feh_lsd_lines.pdf')
            fig.savefig(out, bbox_inches='tight')
            print(f'wrote {os.path.relpath(out, HERE)}')
        else:
            os.makedirs(os.path.join(HERE, 'figures'), exist_ok=True)
            for ext in ('pdf', 'png'):
                fig.savefig(os.path.join(HERE, 'figures', f'feh_lsd_lines.{ext}'), dpi=200)
            print('wrote figures/feh_lsd_lines.pdf/.png')
    plt.close(fig)


if __name__ == '__main__':
    figure('--letter' in sys.argv[1:])
