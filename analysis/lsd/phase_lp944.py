#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy", "matplotlib"]
# ///
"""Rotational phases of the LP 944-20 Stokes V sequences, and B_l against phase.

Period: P = 3.8356 +- 0.0010 h (TESS sectors 4 and 31, Miles-Páez et al. 2023, MNRAS 521, 952), the most precise of
the three published values; it agrees with 3.8411 +- 0.0044 h (SPIRIT zYJ, Janó-Muñoz et al. 2026, arXiv:2610.19902;
used here until 2026-12-28) and with the TESS 3.8446 (+0.0065 -0.0096) h of Lambier et al. (2025, AJ 170, 168). Phases
are not connected to those epochs (years earlier: thousands of cycles), so phase 0 is the middle of the first
sequence. Times are BJD_TDB at the middle of each exposure (raw headers: MJD-OBS + EXPTIME/2), for nod A (exposures
1-4) and nod B (5-8) of each sequence.

B_l and N_l per sequence (A+B) and per nod come from LP944-20_vipere/summary.txt (lsd_bd.py, I normalised to its
LSD continuum). Each is fitted with a constant and with c0 + c1 cos(2 pi phi) + c2 sin(2 pi phi); an F test gives
the probability that the sinusoid improves the fit by chance, and p_chi2 the same with the errors taken as known (the
chi2 distribution, two degrees of freedom, of the decrease of chi2; the letter's p for B_l per nod).

Input : ../../data/reduced/{set}/rawhdr/*.fits, LP944-20_vipere/summary.txt
Output: LP944-20_vipere/phase/phases.txt, phases.json (for the letter), bl_phase.{png,pdf}

Usage: uv run phase_lp944.py [--period 3.8356] [--eperiod 0.0010]
"""
import argparse
import glob
import os

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from scipy.stats import chi2 as chi2dist, f as fdist

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'reduced')
RUN = os.path.join(HERE, 'LP944-20_vipere')
OUT = os.path.join(RUN, 'phase')
P_ALT = 3.8446                               # h, Lambier et al. 2025 (TESS)


def bjd(mjd_utc, hdr):
    loc = EarthLocation.from_geodetic(hdr['ESO TEL GEOLON'] * u.deg, hdr['ESO TEL GEOLAT'] * u.deg,
                                      hdr['ESO TEL GEOELEV'] * u.m)
    t = Time(mjd_utc, format='mjd', scale='utc', location=loc)
    target = SkyCoord(hdr['RA'] * u.deg, hdr['DEC'] * u.deg)
    return (t.tdb + t.light_travel_time(target, 'barycentric')).jd


def summary_rows(path):
    rows = {}
    for line in open(path):
        p = line.split()
        if not p or line.startswith('#') or p[0] in ('set', 'all'):
            continue
        rows[(p[0], p[1])] = dict(bl=float(p[7]), ebl=float(p[8]), nl=float(p[9]), enl=float(p[10]), det=p[15])
    return rows


def fit_sine(phi, y, e):
    """Weighted constant and first-harmonic fits; returns a dict of chi2, F-test probability, the probability p_chi2 of
    the decrease of chi2 with known errors, amplitude, phase of max."""
    w = 1 / e ** 2
    c = np.sum(w * y) / np.sum(w)
    chi_c = np.sum(w * (y - c) ** 2)
    A = np.stack([np.ones_like(phi), np.cos(2 * np.pi * phi), np.sin(2 * np.pi * phi)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    coef = cov @ (A.T @ (w * y))
    chi_s = np.sum(w * (y - A @ coef) ** 2)
    n = len(y)
    F = ((chi_c - chi_s) / 2) / (chi_s / (n - 3))
    amp = np.hypot(coef[1], coef[2])
    # error on the amplitude (linearised)
    g = np.array([0, coef[1] / amp, coef[2] / amp]) if amp > 0 else np.zeros(3)
    eamp = np.sqrt(g @ cov @ g)
    return dict(const=c, econst=np.sum(w) ** -0.5, chi_c=chi_c, chi_s=chi_s, n=n, F=F, p=fdist.sf(F, 2, n - 3),
                p_chi2=chi2dist.sf(chi_c - chi_s, 2),
                amp=amp, eamp=eamp, phimax=(np.arctan2(coef[2], coef[1]) / (2 * np.pi)) % 1, mean=coef[0])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--period', type=float, default=3.8356, help='rotation period (h)')
    ap.add_argument('--eperiod', type=float, default=0.0010, help='its uncertainty (h)')
    args = ap.parse_args()
    P, eP = args.period / 24, args.eperiod / 24
    sets = sorted(os.path.basename(d) for d in glob.glob(os.path.join(RUN, 'LP_944-20_J1228_*')))
    res = summary_rows(os.path.join(RUN, 'summary.txt'))

    seq = []
    for s in sets:
        frames = []
        for fn in sorted(glob.glob(os.path.join(DATA, s, 'rawhdr', '*.fits'))):
            h = fits.getheader(fn)
            mjd0 = h['MJD-OBS']
            frames.append(dict(nod=h['ESO SEQ NODPOS'], t0=mjd0, t1=mjd0 + h['EXPTIME'] / 86400.0, hdr=h))
        hdr = frames[0]['hdr']
        b = lambda m: float(bjd(m, hdr))
        start, end = b(min(f['t0'] for f in frames)), b(max(f['t1'] for f in frames))
        nods = {n: [f for f in frames if f['nod'] == n] for n in 'AB'}
        mid_nod = {n: b(np.mean([(f['t0'] + f['t1']) / 2 for f in nods[n]])) for n in 'AB'}
        range_nod = {n: (b(min(f['t0'] for f in nods[n])), b(max(f['t1'] for f in nods[n]))) for n in 'AB'}
        seq.append(dict(set=s, start=start, end=end, mid=0.5 * (mid_nod['A'] + mid_nod['B']), nod=mid_nod,
                        nod_range=range_nod))
    T0 = seq[0]['mid']
    ph = lambda t, per=P: ((t - T0) / per) % 1.0
    ncyc = lambda t: (t - T0) / P

    lines = [f'# LP 944-20: rotational phases of the ten CRIRES+ J1228 sequences, P = {args.period:.4f} ± {args.eperiod:.4f} h '
             f'(Miles-Páez et al. 2023); phase 0 = middle of the first sequence, BJD_TDB {T0:.5f}',
             f'# phase uncertainty grows as n_cycles x sigma_P / P; with P = {P_ALT} h (Lambier et al. 2025) the phases shift '
             f'by dphi given in the last column',
             f"# {'sequence':34s} {'BJD_mid-2461000':>15s} {'cycles':>7s} {'phi_start':>9s} {'phi_mid':>8s} {'phi_end':>8s} "
             f"{'width':>6s} {'phi_A':>6s} {'phi_B':>6s} {'sig_phi':>7s} {'dphi':>6s} {'B_l (G)':>11s} {'N_l (G)':>11s} det"]
    tab = []
    for q in seq:
        n = ncyc(q['mid'])
        r = res[(q['set'], 'A+B')]
        dphi = ((q['mid'] - T0) / (P_ALT / 24) - n)
        row = dict(set=q['set'], mid=q['mid'], n=n, start=ph(q['start']), phmid=ph(q['mid']), end=ph(q['end']),
                   width=(q['end'] - q['start']) / P, A=ph(q['nod']['A']), B=ph(q['nod']['B']),
                   sig=n * eP / P, dphi=dphi, **r)
        tab.append(row)
        lines.append(f"  {q['set']:34s} {q['mid'] - 2461000:15.5f} {n:7.2f} {row['start']:9.3f} {row['phmid']:8.3f} "
                     f"{row['end']:8.3f} {row['width']:6.3f} {row['A']:6.3f} {row['B']:6.3f} {row['sig']:7.3f} "
                     f"{dphi:+6.3f} {r['bl']:+6.0f} ± {r['ebl']:2.0f} {r['nl']:+6.0f} ± {r['enl']:2.0f} {r['det']}")
    # phase coverage: union of the intervals [start, end] on the circle
    grid = np.linspace(0, 1, 2000, endpoint=False)
    cov = np.zeros_like(grid, bool)
    for t in tab:
        a, w = t['start'], t['width']
        cov |= ((grid - a) % 1.0) <= w
    lines.append(f'# phase coverage of the ten sequences: {cov.mean():.0%} of the rotation; widest gap '
                 f'{max_gap(grid, cov):.2f} in phase')

    # B_l and N_l against phase: per sequence and per nod
    def arrays(kind):
        if kind == 'sequence':
            phi = np.array([t['phmid'] for t in tab])
            vals = [res[(t['set'], 'A+B')] for t in tab]
        else:
            phi = np.array([t[n] for t in tab for n in 'AB'])
            vals = [res[(t['set'], n)] for t in tab for n in 'AB']
        return (phi, np.array([v['bl'] for v in vals]), np.array([v['ebl'] for v in vals]),
                np.array([v['nl'] for v in vals]), np.array([v['enl'] for v in vals]))
    fits_ = {}
    for kind in ('sequence', 'nod'):
        phi, bl, ebl, nl, enl = arrays(kind)
        for lab, y, e in (('B_l', bl, ebl), ('N_l', nl, enl)):
            r = fit_sine(phi, y, e)
            fits_[(kind, lab)] = r
            lines.append(f"# {lab} per {kind:8s} (n = {r['n']:2d}): constant {r['const']:+6.1f} ± {r['econst']:4.1f} G, "
                         f"chi2 {r['chi_c']:5.1f}/{r['n'] - 1}; sinusoid: amplitude {r['amp']:5.1f} ± {r['eamp']:4.1f} G, "
                         f"max at phase {r['phimax']:.2f}, chi2 {r['chi_s']:5.1f}/{r['n'] - 3}, F-test p = {r['p']:.2f}, p_chi2 = {r['p_chi2']:.3f}")
    os.makedirs(OUT, exist_ok=True)
    import json
    gap = max_gap(grid, cov)
    js = {'period_h': args.period, 'eperiod_h': args.eperiod, 'T0_bjd_tdb': T0, 'coverage': float(cov.mean()),
          'widest_gap': gap, 'n_cycles': float(tab[-1]['n']), 'sig_phi_last': float(tab[-1]['sig']),
          'dphi_lambier_last': float(tab[-1]['dphi']),
          'sets': {t['set']: {k: float(t[k]) for k in ('start', 'phmid', 'end', 'width', 'A', 'B', 'sig', 'n')} for t in tab},
          'fits': {f'{k[0]}_{k[1]}': {kk: float(vv) for kk, vv in r.items()} for k, r in fits_.items()}}
    open(os.path.join(OUT, 'phases.json'), 'w').write(json.dumps(js, indent=1) + '\n')
    txt = '\n'.join(lines)
    open(os.path.join(OUT, 'phases.txt'), 'w').write(txt + '\n')
    print(txt)
    plot(tab, arrays, fits_, args.period)


def max_gap(grid, cov):
    if cov.all():
        return 0.0
    c = np.concatenate([cov, cov])
    best = run = 0
    for x in c:
        run = 0 if x else run + 1
        best = max(best, run)
    return min(best, len(grid)) / len(grid)


def plot(tab, arrays, fits_, period):
    import matplotlib.pyplot as plt
    plt.rcParams['pdf.fonttype'] = 42
    plt.rcParams.update({'font.family': 'Roboto', 'font.size': 8})
    fig, ax = plt.subplots(2, 1, figsize=(3.46, 3.6), sharex=True, layout='constrained',
                           gridspec_kw={'height_ratios': [1, 2.2]})
    for i, t in enumerate(tab):
        a, w = t['start'], t['width']
        for lo in (a, a - 1):
            ax[0].plot([lo, lo + w], [i, i], color='#104281', lw=2.2, solid_capstyle='butt')
    ax[0].set_ylim(len(tab) - 0.4, -0.6)
    ax[0].set_yticks(range(len(tab)), [t['set'].split('_')[3][4:8] + '/' + t['set'].split('_')[3][9:13] for t in tab],
                     fontsize=5.5)
    ax[0].set_ylabel('Sequence', fontsize=7)
    phi_n, bl_n, ebl_n, nl_n, enl_n = arrays('nod')
    phi_s, bl_s, ebl_s, nl_s, enl_s = arrays('sequence')
    ax[1].axhline(0, color='0.55', lw=0.5)
    for k in (0, 1):
        ax[1].errorbar(phi_n + k, bl_n, ebl_n, fmt='o', ms=2.2, color='#86b6ef', lw=0.6, label='$B_\\ell$, nod' if k == 0 else None)
        ax[1].errorbar(phi_s + k, bl_s, ebl_s, fmt='o', ms=3.5, color='#104281', lw=0.9, label='$B_\\ell$, sequence' if k == 0 else None)
        ax[1].errorbar(phi_s + k, nl_s, enl_s, fmt='s', ms=2.5, color='0.45', mfc='white', lw=0.7, label='$N_\\ell$, sequence' if k == 0 else None)
    r = fits_[('sequence', 'B_l')]
    ax[1].axhspan(r['const'] - r['econst'], r['const'] + r['econst'], color='#86b6ef', alpha=0.4, lw=0)
    ax[1].set_xlim(0, 2)
    ax[1].set_xlabel(f'Rotational phase (P = {period:.4f} h)')
    ax[1].set_ylabel('Field (G)')
    ax[1].legend(fontsize=6, ncol=3, loc='lower center', frameon=False)
    ax[0].set_xlim(0, 2)
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(OUT, f'bl_phase.{ext}'), dpi=200)
    print('->', os.path.join(OUT, 'bl_phase.png'))


if __name__ == '__main__':
    main()
