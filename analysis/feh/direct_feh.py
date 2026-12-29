#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy"]
# ///
"""FeH in the mean Stokes V spectrum of LP 944-20, without LSD: V against the FeH model of feh_lines.py.

The model is fixed by Stokes I alone, so the only free parameter for V is the longitudinal field:
- points: the mean spectrum (../lsd/LP944-20_vipere/mean/, 1 km/s bins) further than 60 km/s from the atomic lines of
  the letter's mask, 250 km/s from K I and 150 km/s from Na I;
- I: for each temperature, the peak optical depth with the best correlation with the observed I (both high-pass
  filtered at 400 km/s), and the scale of the model that fits I (its continuum is not known);
- V = B_l x model: weighted least squares over the same points. The formal error only counts photon noise; the scatter
  of the same fit with the model shifted by 300-4000 km/s also includes the other lines, and is the fairer measure;
- the null spectrum N gets the same fit.
The model is shifted by +3 km/s, where the LSD V profile changes sign.

The fields of the separate branches (P, Q, R) and Omega, fitted together with the 1200 K model, show how well the Lande
factors and the relative depths hold: they should agree.

Then the 13 features of Zeeman shape seen by eye in the mean V spectrum: observed and predicted amplitude (half of the
difference between the lobes at -17 and +17 km/s), B_l from +-45 km/s, and the FeH lines within 50 km/s with the largest
depth x |g_eff|. Two of the features (11945.4 and 11966.5 A) lie between R4 lines with negative factors: the facing
lobes of the two neighbours add up.

Output: direct.txt
Usage: uv run direct_feh.py
"""
import os

import numpy as np

import feh_lines as F

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(HERE, '..', 'lsd', 'LP944-20_vipere')
SHIFT = 3                                                             # km/s = bins
KI = (11690.22, 11769.64, 11772.84, 12432.27, 12522.13)               # A, air
NAI = (11381.45, 11403.78)
FEATURES = (11945.4, 11966.5, 12219.5, 12225.0, 12230.6, 12264.6, 12267.2, 12276.5, 12290.8, 12311.8, 12318.5, 12334.6,
            12347.0)                                                  # A, vacuum, stellar rest frame


def vacuum(l):
    return l * (1 + 0.05792105 / (238.0185 - (1e4 / l)**2) + 0.00167917 / (57.362 - (1e4 / l)**2))


def spectrum(k):
    """Mean Stokes k on the grid of feh_lines, and its weight (1/sigma^2, 0 where there are no data)."""
    w, y, e = np.loadtxt(os.path.join(RUN, 'mean', f'stokes{k}.ascii')).T
    i = np.floor((np.log(w) - F.LN0) * F.C / F.STEP).astype(int)
    out = np.zeros((2, F.NGRID))
    out[:, i] = y, 1 / e**2
    return out


def highpass(y, w, fwhm=400.0):
    g = F.gauss(fwhm)
    s = np.convolve(w, g, 'same')
    return np.where(w > 0, y - np.convolve(w * y, g, 'same') / np.where(s > 1e-9, s, np.inf), 0)


def free_points(I, weight):
    """Points with data, away from the atomic lines."""
    atom = np.zeros(F.NGRID, bool)
    mask = np.loadtxt(os.path.join(RUN, 'masks', 't2500g4.5.sel_atmo_Zeeman.lin'))[:, 0]
    for lam, half, v0 in ([(l, 60, 4) for l in mask] + [(vacuum(l), 250, 0) for l in KI] + [(vacuum(l), 150, 0) for l in NAI]):
        atom |= np.abs((F.GRID / lam - 1) * F.C - v0) < half
    return (weight > 0) & ~atom & (np.abs(I - 1) < 0.8)


def fit(x, y, w):
    """Slope of y = b x and its formal error."""
    s = (w * x * x).sum()
    return (w * x * y).sum() / s, s**-0.5


def corr(x, y, w):
    return (w * x * y).sum() / np.sqrt((w * x * x).sum() * (w * y * y).sum())


def main():
    (I, _), (V, wV), (N, wN) = (spectrum(k) for k in 'IVN')
    free = free_points(I, wV)
    w1 = free * 1.0
    Ih = np.clip(highpass(I, w1), -0.5, 0.3)
    far = np.r_[np.arange(-4000, -300, 26), np.arange(300, 4000, 26)]
    out = ['# FeH in the mean Stokes V spectrum of LP 944-20, without LSD (direct_feh.py)',
           f'# {free.sum()} points of 1 km/s away from atomic lines, of {(wV > 0).sum()}',
           '# T (K), tau: layer of the FeH model; corr_I, scale: correlation with the observed I and scale of the model that fits it',
           '# B_l (G) +- formal error; formal: B_l / error; shifts: B_l / error over its scatter at 300-4000 km/s; null: B_l of N',
           f'{"T":>5s} {"tau":>4s} {"corr_I":>6s} {"scale":>5s} {"B_l":>6s} {"err":>4s} {"formal":>6s} {"shifts":>6s} {"null":>5s}']
    best = {}
    for T in (1000, 1200, 1400, 1600, 1800, 2000, 2200, 2500):
        L = F.lines(T)
        trial = []
        for tau in (0.5, 1, 1.5, 2, 3, 4, 6, 8):
            mI, mV = (np.roll(q, SHIFT) for q in F.model(L, tau))
            h = highpass(mI, w1)
            trial.append((corr(h, Ih, w1), tau, fit(h, Ih, w1)[0], mV))
        c, tau, scale, mV = max(trial, key=lambda t: t[0])
        x, wv, wn = mV * scale, wV * free, wN * free
        b, e = fit(x, V, wv)
        wrong = np.array([(lambda q: q[0] / q[1])(fit(np.roll(x, k), V, wv)) for k in far]).std()
        best[T] = L, tau, scale
        out.append(f'{T:5d} {tau:4.1f} {c:6.3f} {scale:5.2f} {b:+6.0f} {e:4.0f} {b / e:6.1f} {b / e / wrong:6.1f} '
                   f'{fit(x, N, wn)[0]:+5.0f}')

    T = 1200
    L, tau, scale = best[T]
    d = F.depths(L, tau)
    x = np.roll(F.model(L, tau)[1], SHIFT) * scale
    groups = [(dJ, om) for om in (3.5, 2.5, 1.5, 0.5) for dJ in (-1, 0, 1)]
    A = np.array([np.roll(F.model({**L, 'g': L['g'] * ((L['Ju'] - L['Jl'] == dJ) & (L['Ol'] == om) & (L['Ou'] == om))}, tau)[1],
                          SHIFT) * scale for dJ, om in groups]).T
    cov = np.linalg.inv((A * (wV * free)[:, None]).T @ A)
    b, bn = (cov @ (A.T @ (w * free * y)) for w, y in ((wV, V), (wN, N)))
    out += ['', f'# B_l (G) by branch, fitted together, {T} K; formal errors, those above 150 G left out; null in brackets',
            '# ' + ', '.join(f"{'PQR'[dJ + 1]}{om + 0.5:.0f} {x:+.0f} +- {s:.0f} ({n:+.0f})"
                             for (dJ, om), x, s, n in zip(groups, b, np.diag(cov)**0.5, bn) if s < 150)]
    smooth = F.gauss(12.0)
    out += ['', f'# The 13 features of the mean V spectrum, against the {T} K model (tau {tau}); amplitudes in % of Ic, predicted for 400 G',
            f'{"lambda":>8s} {"V_obs":>6s} {"V_400G":>6s} {"B_l":>6s} {"err":>4s} {"corr":>5s}  main FeH lines (offset in km/s, depth, g_eff)']
    for lam in FEATURES:
        u = (F.GRID / lam - 1) * F.C
        lobes = [(np.abs(u - s) < 7) & (wV > 0) for s in (-17, 17)]
        amp = [50 * np.subtract(*(np.average(y[q], weights=wV[q]) for q in lobes)) for y in (V, 400 * x)]
        q = (np.abs(u) < 45) & (wV > 0)
        b, e = fit(x[q], V[q], wV[q])
        r = np.corrcoef(np.convolve(x, smooth, 'same')[q], np.convolve(V, smooth, 'same')[q])[0, 1]
        dv = (L['lam'] * (1 + SHIFT / F.C) / lam - 1) * F.C
        i = np.flatnonzero(np.abs(dv) < 50)
        i = i[np.argsort(-d[i] * np.abs(L['g'][i]))][:3]
        out.append(f'{lam:8.1f} {amp[0]:+6.2f} {amp[1]:+6.2f} {b:+6.0f} {e:4.0f} {r:+5.2f}  '
                   + ', '.join(f"{F.name(L, k)} {dv[k]:+.0f} {d[k]:.2f} {L['g'][k]:+.2f}" for k in i))
    text = '\n'.join(out) + '\n'
    with open(os.path.join(HERE, 'direct.txt'), 'w') as fh:
        fh.write(text)
    print(text)


if __name__ == '__main__':
    main()
