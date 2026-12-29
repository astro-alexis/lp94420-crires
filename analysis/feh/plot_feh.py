#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy", "matplotlib"]
# ///
"""FeH in the Stokes spectra of LP 944-20: the LSD profiles, and the mean spectrum around five FeH lines.

Left: Stokes I, V and N of the mean spectrum from the simultaneous LSD of atomic and FeH lines (lsd_feh.py), with the
S/N of V. Middle and right: the mean spectrum smoothed to 12 km/s with its 1 sigma error band, and the FeH model of
direct_feh.py (T = 1200 K), which is fixed by Stokes I; the field, fitted to all FeH lines at once, scales V. In
Stokes I the model is offset to the observed level, because the FeH continuum is not known.

Output: figures/feh_lsd_lines.{pdf,png}
Usage: uv run plot_feh.py       (after lsd_feh.py; font ABC Favorit Edu, as the letter's figures)
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import direct_feh as D
import feh_lines as F
import lsd_feh as X

HERE = os.path.dirname(os.path.abspath(__file__))
FONT = 'ABC Favorit Edu'
INK, MUTED, LINE = '#191919', '#666666', '#c9c9c9'
ATOMS, FEH = '#f47230', '#257de0'
T, TAU = 1200, 4
PANELS = (('FeH Q lines', (12214.5, 12236.0), {'Q$_4$(5.5)': 12219.35, 'Q$_4$(4.5)': 12225.05, 'Q$_4$(3.5)': 12230.53}),
          ('FeH P lines', (12330.2, 12350.5), {'P$_4$(7.5)': 12334.58, 'P$_4$(8.5)': 12346.86}))

plt.rcParams.update({'pdf.fonttype': 42, 'font.family': FONT, 'mathtext.fontset': 'custom', 'mathtext.rm': FONT,
                     'mathtext.it': f'{FONT}:italic', 'font.size': 9, 'axes.linewidth': 0.6, 'axes.edgecolor': MUTED,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.labelcolor': INK, 'text.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})


def smoothed(k, fwhm=12.0):
    """Mean Stokes k and its error after smoothing; NaN where fewer than a third of the usual weight is left."""
    y, w = D.spectrum(k)
    g = F.gauss(fwhm)
    s = np.convolve(w, g, 'same')
    s[s < 0.3 * np.median(w[w > 0])] = np.nan
    return np.convolve(y * w, g, 'same') / s, np.sqrt(np.convolve(w, g**2, 'same')) / s


def feh_model():
    """Stokes I, Stokes V per gauss (smoothed as the data) and the field that fits V away from the atomic lines."""
    (I, _), (V, wV) = D.spectrum('I'), D.spectrum('V')
    free = D.free_points(I, wV)
    w = free * 1.0
    mI, mV = (np.roll(q, D.SHIFT) for q in F.model(F.lines(T), TAU))
    scale = D.fit(D.highpass(mI, w), np.clip(D.highpass(I, w), -0.5, 0.3), w)[0]
    b = D.fit(mV * scale, V, wV * free)[0]
    g = F.gauss(12.0)
    return np.convolve(1 + scale * (mI - 1), g, 'same'), np.convolve(scale * mV, g, 'same'), b


def main():
    fig, ax = plt.subplots(3, 3, figsize=(10.2, 5.4), sharex='col',
                           gridspec_kw=dict(width_ratios=(1, 1.2, 1.15), height_ratios=(1, 1.35, 0.8), hspace=0.1,
                                            wspace=0.21, left=0.078, right=0.985, top=0.9, bottom=0.085))
    v, prof = X.profiles('mean')
    for p, color, lab in zip(prof, (ATOMS, FEH), ('atoms', 'FeH')):
        q = X.lsd_bd.normalised(v, p)
        for a, k, f in zip(ax[:, 0], 'IVN', (1, 1e3, 1e3)):
            y, e = q[k]
            a.fill_between(v, f * (y - e), f * (y + e), color=color, alpha=0.18, lw=0)
            a.plot(v, f * y, color=color, lw=1.6, label=f'{lab}, S/N {X.signal_to_noise(v, p):.0f}')
    ax[0, 0].set(xlim=(-130, 140), ylim=(0.925, 1.04))
    ax[1, 0].set_ylim(-1.7, 1.9)
    ax[2, 0].set_ylim(-0.9, 0.9)
    ax[0, 0].legend(loc='upper left', handlelength=1.4, borderaxespad=0, labelspacing=0.25)
    ax[2, 0].set_xlabel('Velocity (km s$^{-1}$)')

    data = {k: smoothed(k) for k in 'IVN'}
    mI, mV, b = feh_model()
    b = 10 * round(b / 10)
    for a, (_, (lo, hi), labels) in zip(ax.T[1:], PANELS):
        q = (F.GRID > lo) & (F.GRID < hi)
        off = np.nanmedian(data['I'][0][q] - mI[q])
        for p, k, f, m in zip(a, 'IVN', (1, 1e3, 1e3), (mI + off, mV * b, None)):
            y, e = (f * d[q] for d in data[k])
            p.fill_between(F.GRID[q], y - e, y + e, color=INK, alpha=0.16, lw=0)
            p.plot(F.GRID[q], y, color=INK, lw=1.4, label='observed')
            if m is not None:
                p.plot(F.GRID[q], f * m[q], color=FEH, lw=1.6, label=f'FeH model, {b} G')
            for lam in labels.values():
                p.axvline(lam * (1 + D.SHIFT / F.C), color=LINE, lw=0.7, zorder=0)
        for name, lam in labels.items():
            a[0].text(lam * (1 + D.SHIFT / F.C), 1.05, name, ha='center', va='bottom', color=MUTED)
        a[0].set(xlim=(lo, hi), ylim=(0.65, 1.04))
        a[1].set_ylim(-9.5, 9.5)
        a[2].set(ylim=(-4, 4), xlabel='Vacuum wavelength, stellar rest frame (Å)')
        a[2].xaxis.set_major_locator(plt.MultipleLocator(5))
    ax[1, 1].legend(loc='lower left', handlelength=1.4, borderaxespad=0, labelspacing=0.25)
    for a in ax[1:].flat:
        a.axhline(0, color=LINE, lw=0.7, zorder=0)
    for a, t in zip(ax[:, 0], ('Stokes $I/I_c$', 'Stokes $V/I_c$ (10$^{-3}$)', 'Null $N/I_c$ (10$^{-3}$)')):
        a.set_ylabel(t)
    for a, t in zip(ax[0], ('LSD of the mean spectrum', PANELS[0][0], PANELS[1][0])):
        a.set_title(t, loc='left', fontsize=10, pad=19)
    fig.align_ylabels(ax[:, 0])
    os.makedirs(os.path.join(HERE, 'figures'), exist_ok=True)
    for ext in ('pdf', 'png'):
        fig.savefig(os.path.join(HERE, 'figures', f'feh_lsd_lines.{ext}'), dpi=200)
    print(f'wrote figures/feh_lsd_lines.pdf/.png (model field {b} G)')


if __name__ == '__main__':
    main()
