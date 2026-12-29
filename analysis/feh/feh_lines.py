#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy"]
# ///
"""FeH lines (F4Delta-X4Delta) in the J1228 setting: wavelengths, strengths, effective Lande factors, one-layer model.

Line list: MoLLIST for 56Fe1H in ExoMol format (linelist/; Dulick et al. 2003, ApJ 594, 651; Wende et al. 2010, A&A
523, A58; Bernath 2020, JQSRT 240, 106687), the copy of Zenodo 10.5281/zenodo.5362929 (CC-BY 4.0). Vacuum, A.

Lande factors: Afram et al. (2008, A&A 482, 387), measured in sunspot spectra (0-0 band, and R lines of 0-1):
- level factors, their Table 1: g = C0 + C1/[J(J+1)] + C2/[J(J+1)]^2 for J >= 3.5. Below that Hund's case (a), the
  limit they give for small J (5 % of the line depth in the mask);
- P and R lines with J'' >= 5.5 and Omega' = Omega'': the effective factors of their Table 3, interpolated in J''.
  The table has no signs; the sign is that of the level factors. The level factors reproduce Table 3 for the Q lines
  but not for these (P4(8.5): 0.59 against 0.85), which come from the fits to the line profiles;
- J'' <= 25.5, the range of their tables: lines beyond it are in Stokes I only.
The factors are taken to be the same in all vibrational levels.

Branch names as in Afram et al.: the index is Omega + 1/2 (Q4: Omega = 7/2).

Usage: uv run feh_lines.py      (checks the factors against Tables 2 and 3 of the paper)
"""
import bz2
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LIST = os.path.join(HERE, 'linelist', '56Fe-1H__MoLLIST')
C, C2, GS = 299792.458, 1.438777, 2.00232             # km/s, cm K, electron g factor
CZ = 4.67e-13                                         # Zeeman shift = CZ g lambda^2 B (A, G)
JMAX = 25.5

# Afram et al. (2008), Table 1: C0, C1, C2 of the levels, by Omega; F upper state, X lower state
LEVEL = {'F': {0.5: (-0.116283, -1.63587, 8.12147), 1.5: (-0.0234703, 2.20951, -0.902763),
               2.5: (0.00472052, 8.96560, -6.21278), 3.5: (0.0215877, 19.1359, -21.3215)},
         'X': {0.5: (-0.114846, -1.13826, 5.05882), 1.5: (-0.0248106, 0.959292, 13.7502),
               2.5: (0.0623232, 10.3752, -23.8621), 3.5: (0.134884, 20.1569, -66.0804)}}
# Table 3: |g_eff| of the P (-1) and R (+1) lines at the lower-level J of the first row
TABLE3 = {-1: ((5.5, 8.5, 13.5, 18.5, 23.5), {0.5: (0.09, 0.10, 0.12, 0.14, 0.15), 1.5: (0.17, 0.16, 0.14, 0.14, 0.14),
                                              2.5: (0.41, 0.43, 0.41, 0.43, 0.46), 3.5: (0.50, 0.85, 1.00, 1.16, 1.34)}),
          +1: ((5.5, 10.5, 15.5, 20.5, 25.5), {0.5: (0.19, 0.15, 0.13, 0.12, 0.11), 1.5: (0.04, 0.02, 0.06, 0.10, 0.12),
                                               2.5: (0.27, 0.34, 0.41, 0.48, 0.52), 3.5: (0.48, 0.69, 0.83, 0.97, 1.05)})}

# wavelength grid of the models: bins of 1 km/s, those of ../lsd/mean_spectrum.py
STEP, LN0 = 1.0, np.log(11150.0)
NGRID = int((np.log(13450.0) - LN0) * C / STEP) + 2
GRID = np.exp(LN0 + (np.arange(NGRID) + 0.5) * STEP / C)


def level_g(state, J, omega):
    """Lande factor of the levels of state 'F' or 'X'."""
    x = J * (J + 1)
    c = np.array([LEVEL[state][o] for o in omega]).T
    case_a = (2 + GS * (omega - 2)) * omega / x                        # Lambda = 2, Sigma = Omega - 2
    return np.where(J >= 3.5, c[0] + c[1] / x + c[2] / x**2, case_a)


def effective_g(Ju, Jl, Ou, Ol, table3=True):
    """Effective Lande factor of the lines; 0 for J'' > JMAX (no measurement)."""
    gu, gl = level_g('F', Ju, Ou), level_g('X', Jl, Ol)
    g = 0.5 * (gu + gl) + 0.25 * (gu - gl) * (Ju * (Ju + 1) - Jl * (Jl + 1))
    if table3:
        for dJ, (J, rows) in TABLE3.items():
            for om, values in rows.items():
                s = (Ju - Jl == dJ) & (Ol == om) & (Ou == om) & (Jl >= 5.5)
                g[s] = np.sign(g[s]) * np.interp(Jl[s], J, values)
    return np.where(Jl <= JMAX, g, 0.0)


def lines(T, wmin=11120.0, wmax=13480.0, table3=True):
    """FeH lines between wmin and wmax (A): dict with lam, LTE strength at temperature T, g, and the quantum numbers."""
    levels = {}
    for row in bz2.open(LIST + '.states.bz2', 'rt'):
        s = row.split()                                               # id, E, gtot, J, v, Omega, parity, state
        levels[int(s[0])] = (float(s[1]), float(s[3]), int(s[4]), float(s[5]), s[6])
    up, lo, A, nu = np.array([[float(x) for x in row.split()] for row in bz2.open(LIST + '.trans.bz2', 'rt')]).T
    nu = np.maximum(nu, 1.0)                                          # cm-1
    k = np.flatnonzero((nu > 1e8 / wmax) & (nu < 1e8 / wmin) & (A > 0))
    nu, A = nu[k], A[k]
    Eu, Ju, vu, Ou = np.array([levels[int(i)][:4] for i in up[k]]).T
    El, Jl, vl, Ol = np.array([levels[int(i)][:4] for i in lo[k]]).T
    lam = 1e8 / nu
    strength = (2 * Ju + 1) * A * lam**3 * np.exp(-C2 * El / T) * (1 - np.exp(-C2 * nu / T))
    return dict(lam=lam, s=strength, g=effective_g(Ju, Jl, Ou, Ol, table3), Ju=Ju, Jl=Jl, vu=vu, vl=vl, Ou=Ou, Ol=Ol,
                par=np.array([levels[int(i)][4] for i in lo[k]]))


def name(L, i):
    """Name of line i, e.g. '0-1 Q4(3.5)e'."""
    return (f"{L['vu'][i]:.0f}-{L['vl'][i]:.0f} {'PQR'[int(L['Ju'][i] - L['Jl'][i]) + 1]}{int(L['Ol'][i] + 0.5)}"
            f"({L['Jl'][i]:g}){L['par'][i]}")


def gauss(fwhm):
    """Gaussian of unit area on the velocity step of the grid; fwhm in km/s."""
    x = np.arange(-int(3 * fwhm), int(3 * fwhm) + 1) * STEP
    k = np.exp(-4 * np.log(2) * (x / fwhm)**2)
    return k / k.sum()


def rotation(vsini, eps=0.4):
    """Rotation profile of unit area with linear limb darkening eps."""
    x = np.arange(-np.ceil(vsini), np.ceil(vsini) + 1) * STEP / vsini
    q = np.clip(1 - x**2, 0, None)
    k = 2 * (1 - eps) * np.sqrt(q) + 0.5 * np.pi * eps * q
    return k / k.sum()


def deposit(lam, value):
    """Sum of the values in the bins of GRID, shared linearly between the two nearest bins."""
    x = (np.log(lam) - LN0) * C / STEP - 0.5
    i = np.floor(x).astype(int)
    f, ok = x - i, (i >= 0) & (i < NGRID - 1)
    return (np.bincount(i[ok], (value * (1 - f))[ok], NGRID) + np.bincount(i[ok] + 1, (value * f)[ok], NGRID))


def depths(L, tau, local=6.0):
    """Central depth of each line on its own, for a peak optical depth tau of the whole blended spectrum."""
    k = gauss(local)
    return 1 - np.exp(-tau * L['s'] * k.max() / np.convolve(deposit(L['lam'], L['s']), k, 'same').max())


def model(L, tau, vsini=30.8, local=6.0, instrument=6.0):
    """Disc-averaged Stokes I/Ic, and V/Ic per gauss of longitudinal field, on GRID (stellar rest frame).

    One absorbing layer, I = exp(-t), with t scaled to a peak of tau; local and instrument are Gaussian FWHM (km/s).
    Weak field: V = -CZ B g lambda^2 dI/dlambda, where g is the mean over the blended lines weighted by their opacity."""
    k = gauss(local)
    t = np.convolve(deposit(L['lam'], L['s']), k, 'same')
    f = tau / t.max()
    tg = f * np.convolve(deposit(L['lam'], L['s'] * L['g']), k, 'same')
    disc = np.convolve(rotation(vsini), gauss(instrument))
    I = np.exp(-f * t)
    V = CZ * C * GRID * I * np.gradient(tg, STEP)
    return np.convolve(I, disc, 'same'), np.convolve(V, disc, 'same')


def main():
    def level(state, om, J):
        return level_g(state, np.array([J]), np.array([om]))[0]

    def line(dJ, om, J, table3):
        return effective_g(*(np.array([x]) for x in (J + dJ, J, om, om)), table3=table3)[0]
    print('Table 2 of Afram et al. (2008), level factors: here / printed')
    for s, om, J, g in (('F', 3.5, 3.5, 1.151), ('F', 2.5, 8.5, 0.115), ('F', 0.5, 10.5, -0.129), ('X', 3.5, 7.5, 0.435),
                        ('X', 2.5, 10.5, 0.147), ('X', 1.5, 5.5, 0.013), ('X', 0.5, 20.5, -0.117)):
        print(f'  {s} Omega {om} J {J:4.1f}: {level(s, om, J):+.3f} / {g:+.3f}')
    print("Table 3, effective factors: from the level factors / printed (no sign in the paper)")
    for dJ, om, J, g in ((0, 3.5, 3.5, 1.16), (0, 3.5, 8.5, 0.31), (0, 2.5, 8.5, 0.15), (-1, 3.5, 8.5, 0.85),
                         (-1, 2.5, 8.5, 0.43), (-1, 1.5, 8.5, 0.16), (1, 3.5, 10.5, 0.69), (1, 0.5, 5.5, 0.19)):
        print(f"  {'PQR'[dJ + 1]}{int(om + 0.5)}({J}): {line(dJ, om, J, False):+.2f} / {g:.2f}")
        assert dJ == 0 or abs(abs(line(dJ, om, J, True)) - g) < 1e-9


if __name__ == '__main__':
    main()
