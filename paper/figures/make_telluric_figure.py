#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy", "matplotlib"]
# ///
"""Stokes I of LP 944-20 before and after the vipere telluric correction, where the spectrum shows it best.

Spectrum: nod B of the sequence of 2025-11-30 01:24 UT, the nod of highest mean S/N (72 per pixel over its 24
segments) and lowest LSD noise. Window: the blue 3.8 nm of segment 3-07 (detector 3, order 7), the segment of this
nod where the correction is cleanest (qc_vipere.py: resid 1.16, the scatter left in the telluric pixels relative to
clean ones, and gain 5.28, the structure removed there): five telluric lines 30-70% deep, and the broad molecular
features of the star, which the correction keeps.

Processing as lsd_bd.py --vipere for this segment: I = INTENS/CONTINUUM ("reduced"), divided by vipere's telluric model
("corrected"); both divided by the upper envelope of the corrected one; vacuum wavelengths in the stellar rest frame
(RV 7.43 km/s and the BERV of the nod).

Input : ../../data/reduced/{set}/cr2res_obs_pol_demodulated.fits, ../../data/vipere/{set}/tell_B.fits, qc_B.txt
Output: lp944_telluric.pdf

Usage: uv run make_telluric_figure.py   (from paper/figures/)
"""
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.ndimage import binary_dilation, median_filter
from scipy.signal import find_peaks

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'analysis', 'lsd'))
import lsd_bd as L                                              # noqa: E402  cleaning constants and helpers

SET, NOD, DET, ORDER = 'LP_944-20_J1228_20251130T012436_s0', 'B', 3, 7
WINDOW = (1181.55, 1188.1)          # nm, stellar rest frame
C = 299792.458

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams.update({'font.family': 'ABC Favorit Edu', 'mathtext.fontset': 'custom', 'mathtext.rm': 'ABC Favorit Edu',
                     'mathtext.it': 'ABC Favorit Edu:italic', 'mathtext.bf': 'ABC Favorit Edu:bold', 'font.size': 10})
BLUE, GREY = 'C0', 'C1'

# ---------------------------------------------------------------- the segment, cleaned as lsd_bd.py --vipere
qc = os.path.join(ROOT, 'data', 'vipere', SET, f'qc_{NOD}.txt')
qcrow = {l.split()[0]: l.split() for l in open(qc) if not l.startswith('#')}[f'{DET}:{ORDER:02d}']
assert qcrow[-1] == 'ok', 'the segment fails qc_vipere.py: lsd_bd.py uses the SkyCalc mask there'
with fits.open(os.path.join(ROOT, 'data', 'reduced', SET, 'cr2res_obs_pol_demodulated.fits')) as h:
    hdr, t = h[0].header, h[1].data
    m = (t['DET'] == DET) & (t['ORDER'] == ORDER)
    col = {c: np.array(t[f'{c}_{NOD}'][m], float)
           for c in ('WL', 'INTENS', 'ERR', 'CONTINUUM', 'STOKES', 'ERR_STOKES', 'NULL', 'ERR_NULL')}
    nrow = len(t)
tv = fits.getdata(os.path.join(ROOT, 'data', 'vipere', SET, f'tell_{NOD}.fits'), 1)
assert len(tv) == nrow, 'vipere table does not match the set rows'
w = col['WL'] * 10.0                                            # A, vacuum, observatory frame
iobs, ei = col['INTENS'] / col['CONTINUUM'], col['ERR'] / col['CONTINUUM']
T = np.array(tv['TELL'][m], float)
T = np.where(np.isfinite(T) & (T > 0), T, np.nan)
icor, eic = iobs / T, ei / T
vi, evi, ni, eni = col['STOKES'], col['ERR_STOKES'], col['NULL'], col['ERR_NULL']
with np.errstate(invalid='ignore'):
    good = (np.isfinite(w) & np.isfinite(icor) & np.isfinite(vi) & np.isfinite(ni)
            & (eic > 0) & (evi > 0) & (eni > 0) & (icor > 0))
bad_tell = binary_dilation(~(T >= L.VIPERE_TMIN), iterations=L.TELL_GROW)
filled = np.where(good & ~bad_tell, icor, np.nanmedian(icor[good]))
z = (icor - median_filter(filled, size=L.SPIKE_WIN, mode='nearest')) / eic
bad_spike = binary_dilation(good & (np.abs(z) > L.SPIKE_SIG * L.robust_std(z[good & ~bad_tell])),
                            iterations=L.SPIKE_GROW)
zv, zn = (vi - np.nanmedian(vi[good])) / evi, (ni - np.nanmedian(ni[good])) / eni
with np.errstate(invalid='ignore'):
    bad_pol = good & ((np.abs(zv) > L.POL_SIG * L.robust_std(zv[good])) | (np.abs(zn) > L.POL_SIG * L.robust_std(zn[good])))
keep = good & ~bad_tell & ~bad_spike & ~bad_pol
env = L.upper_envelope(w, icor, keep)                           # continuum of the whole segment, as lsd_bd.py
I_red, I_cor = iobs / env, icor / env
berv = L.berv_kms(hdr, hdr[f'MJD_MEAN_{NOD}'])
lam = w * (1 + (berv - L.TARGETS['LP944-20']['rv']) / C) / 10.0   # nm, vacuum, stellar rest frame

win = (lam >= WINDOW[0]) & (lam <= WINDOW[1])
peaks, _ = find_peaks(1 - np.nan_to_num(T, nan=1.0), height=0.1, distance=30)
peaks = peaks[win[peaks]]
print(f'{SET} {NOD}, segment {DET}-{ORDER:02d}, {WINDOW[0]}-{WINDOW[1]} nm: S/N {np.nanmedian((icor / eic)[keep & win]):.0f}, '
      f'BERV {berv:+.2f} km/s; qc_vipere resid {qcrow[6]}, gain {qcrow[7]}')
print('  telluric lines deeper than 10%:', ', '.join(f'{lam[i]:.2f} ({1 - T[i]:.0%})' for i in peaks))
print(f'  masked (T < {L.VIPERE_TMIN}, grown): {bad_tell[win].mean():.1%} of the window')

# ---------------------------------------------------------------- figure
# 3.44 in + the tight bbox = one A&A column (90 mm): the letter includes it at 100%
fig, ax = plt.subplots(figsize=(3.44, 2), layout='constrained')

ax.plot(lam[win], I_red[win], color=GREY, lw=0.6,linestyle='dashed', label='reduced spectrum')
ax.plot(lam[win], I_cor[win], color=BLUE, lw=0.6,  label='corrected with vipère')

ax.legend(loc='lower right', frameon=False,
          fontsize=8.5, handlelength=1.4)
ax.hlines(1,*WINDOW, linewidth=0.5, color='#aaaaaa', linestyle='dotted', zorder=0)
ax.set_xlim(*WINDOW)
ax.set_ylim(0.0, 1.12)
ax.minorticks_on()                   # 0.1 nm on x, 0.05 on y (AutoMinorLocator)
ax.set_xlabel('Wavelength [nm]')
ax.set_ylabel('$I/I_c$')

fig.savefig(os.path.join(HERE, 'lp944_telluric.pdf'), bbox_inches='tight')
print('wrote lp944_telluric.pdf')
