#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy"]
# ///
"""Mean observed Stokes I, V and N spectra of LP 944-20: the inverse-variance weighted mean of the 20 nod spectra.

The inputs are the spectra lsd_bd.py wrote for pyLSD (telluric cores and outliers masked, stellar rest frame), not the
LSD profiles. Every pixel of every nod goes into one bin of 1 km/s, close to the detector pixel (0.94 km/s), without
interpolation, so the noise of neighbouring points is independent. Bins without data are left out. The error is about
0.33 % per point: the Zeeman signatures in V (up to 0.8 %) only show after smoothing, e.g. to 12 km/s.

Input : LP944-20_vipere/{set}/{A,B}/stokes{I,V,N}.ascii
Output: LP944-20_vipere/mean/stokes{I,V,N}.ascii, in the same format (pyLSD reads them): wavelength [A, vacuum, stellar
        rest frame], value / Ic, error

Usage: uv run mean_spectrum.py
"""
import glob
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(HERE, 'LP944-20_vipere')
OUT = os.path.join(RUN, 'mean')
C = 299792.458
STEP = 1.0                                   # km/s, bin width
LN0 = np.log(11150.0)                        # start of the grid, A


def main():
    nods = sorted(glob.glob(os.path.join(RUN, 'LP_944-20_J1228_*', '[AB]')))
    os.makedirs(OUT, exist_ok=True)
    for k in 'IVN':
        w, y, e = np.concatenate([np.loadtxt(os.path.join(d, f'stokes{k}.ascii')).T for d in nods], axis=1)
        b = np.floor((np.log(w) - LN0) * C / STEP).astype(int)
        sw, swy = np.bincount(b, 1 / e**2), np.bincount(b, y / e**2)
        i = np.flatnonzero(sw)
        wl, err = np.exp(LN0 + (i + 0.5) * STEP / C), sw[i]**-0.5
        np.savetxt(os.path.join(OUT, f'stokes{k}.ascii'), np.stack([wl, swy[i] / sw[i], err]).T, fmt='%.6f %.8e %.8e')
        print(f'{k}: {len(nods)} nods, {len(wl)} points, {wl[0]:.1f}-{wl[-1]:.1f} A, median error {np.median(err):.2e}')


if __name__ == '__main__':
    main()
