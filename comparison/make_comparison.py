#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy", "matplotlib", "pandas"]
# ///
"""Figures and tables comparing the paper's reduction (../../lp94420-crires, branch main) with the EDPS reduction
of this worktree (cr2re tmarquar-dev 86226cf, CRIRES-POL-MF demodulation, same vipere/pyLSD analysis).

Usage: uv run make_comparison.py   (writes fig_*.png and tables.md next to this script)
"""
import glob
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import uniform_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
NEW = os.path.dirname(HERE)
PAPER = os.path.join(os.path.dirname(NEW), 'lp94420-crires')
LSD = 'analysis/lsd/LP944-20_vipere'
C = 299792.458
COL = {'paper': '#555555', 'new': '#1b9e77'}
LAB = {'paper': 'paper (CRIRES-POL-MF, cr2res 2.0.0)', 'new': 'new (EDPS, cr2re tmarquar-dev)'}
ROOTS = {'paper': PAPER, 'new': NEW}

sys.path.insert(0, os.path.join(NEW, 'analysis', 'lsd'))
import lsd_bd  # noqa: E402  (combine, normalised, lsd_continuum, load_lsd)

rs = lambda x: 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))
SETS = sorted(os.path.basename(d) for d in glob.glob(os.path.join(PAPER, 'data/reduced/LP_*')))
short = lambda s: f'{s[16:20]}-{s[20:22]}-{s[22:24]} {s[25:27]}:{s[27:29]}'


def read_summary(root):
    rows = []
    for line in open(os.path.join(root, LSD, 'summary.txt')):
        if line.startswith('#') or line.startswith('set '):
            continue
        x = line.split()
        if x[0] == 'all':
            x = ['ALL', 'A+B', '0', '0', '0'] + x[3:]
        rows.append(dict(set=x[0], nod=x[1], mjd=float(x[2]), vc=float(x[6]), Bl=float(x[7]), eBl=float(x[8]),
                         Nl=float(x[9]), eNl=float(x[10]), fapV=float(x[11]), chiV=float(x[13]), chiN=float(x[14]),
                         det=x[15], sigV=float(x[16])))
    return pd.DataFrame(rows)


def profiles(root):
    """Per-nod LSD profiles, and the combination of all sets as in lsd_bd.collect()."""
    per = {}
    for s in SETS:
        for nod in 'AB':
            d = os.path.join(root, LSD, s, nod)
            v, dep, edep = lsd_bd.load_lsd(os.path.join(d, 'stokesI.lsd'))
            per[(s, nod)] = {'I': (1 - dep, edep), 'V': lsd_bd.load_lsd(os.path.join(d, 'stokesV.lsd'))[1:],
                             'N': lsd_bd.load_lsd(os.path.join(d, 'stokesN.lsd'))[1:]}
    allp = lsd_bd.combine([lsd_bd.combine([per[(s, 'A')], per[(s, 'B')]]) for s in SETS])
    return v, per, allp


def demod(root, s):
    return fits.getdata(os.path.join(root, 'data/reduced', s, 'cr2res_obs_pol_demodulated.fits'), 1)


def segments(t):
    return sorted({(int(d), int(o)) for d, o in zip(t['DET'], t['ORDER'])})


S = {k: read_summary(r) for k, r in ROOTS.items()}
phases = json.load(open(os.path.join(PAPER, LSD, 'phase', 'phases.json')))['sets']
tables = []

# ---------------------------------------------------------------- 1. combined LSD profiles
fig, ax = plt.subplots(3, 1, figsize=(7, 8), sharex=True, layout='constrained')
for k, root in ROOTS.items():
    v, per, allp = profiles(root)
    ic, _ = lsd_bd.lsd_continuum(v, allp['I'][0])
    p = lsd_bd.normalised(v, allp)
    a = S[k][S[k].set == 'ALL'].iloc[0]
    for i, lab in enumerate('IVN'):
        y, e = p[lab]
        f = 1 if lab == 'I' else 1e4
        ax[i].fill_between(v, (y - e) * f, (y + e) * f, color=COL[k], alpha=0.25, lw=0)
        ax[i].plot(v, y * f, color=COL[k], lw=1, label=f'{LAB[k]}: $B_\\ell$ = {a.Bl:+.0f} ± {a.eBl:.0f} G' if i == 1 else None)
    ax[0].axvline(a.vc, color=COL[k], ls=':', lw=0.8)
for a_ in ax[1:]:
    a_.axhline(0, color='0.6', lw=0.5)
ax[0].set_ylabel('$I/I_c$'); ax[1].set_ylabel('$V/I_c$ ($10^{-4}$)'); ax[2].set_ylabel('$N/I_c$ ($10^{-4}$)')
ax[2].set_xlabel('velocity (km s$^{-1}$)'); ax[1].legend(fontsize=8, loc='lower left')
ax[0].set_title('LSD profiles of all 20 polarimetric sequences combined (dotted: centroid $v_c$)', fontsize=9)
fig.savefig(os.path.join(HERE, 'fig1_lsd_combined.png'), dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 2. B_l and N_l per nod
fig, ax = plt.subplots(2, 2, figsize=(12, 7), layout='constrained', width_ratios=[1.6, 1])
for j, (k, d) in enumerate(S.items()):
    x = d[d.nod.isin(['A', 'B'])].reset_index(drop=True)
    idx = np.arange(len(x)) + (j - 0.5) * 0.25
    ph = np.array([phases[s][n] for s, n in zip(x.set, x.nod)])
    for row, (q, e) in enumerate((('Bl', 'eBl'), ('Nl', 'eNl'))):
        ax[row, 0].errorbar(idx, x[q], x[e], fmt='o', ms=4, color=COL[k], capsize=2, label=LAB[k])
        ax[row, 1].errorbar(ph + (j - 0.5) * 0.008, x[q], x[e], fmt='o', ms=4, color=COL[k], capsize=2)
        a = d[d.set == 'ALL'].iloc[0]
        for c in (0, 1):
            ax[row, c].axhspan(a[q] - a[e], a[q] + a[e], color=COL[k], alpha=0.15, lw=0)
    if j == 0:
        ax[1, 0].set_xticks(np.arange(len(x)), [f'{short(s)} {n}' for s, n in zip(x.set, x.nod)], rotation=70, fontsize=7)
for c in (0, 1):
    ax[1, c].axhline(0, color='0.6', lw=0.5)
ax[0, 0].set_xticks([]); ax[0, 0].legend(fontsize=8)
ax[0, 0].set_ylabel('$B_\\ell$ (G)'); ax[1, 0].set_ylabel('$N_\\ell$ (G)')
ax[1, 1].set_xlabel('rotational phase (P = 3.8411 h)'); ax[0, 1].set_title('per nod vs phase', fontsize=9)
ax[0, 0].set_title('per nod, chronological; bands: combined value ±1σ', fontsize=9)
fig.savefig(os.path.join(HERE, 'fig2_bl_per_nod.png'), dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 3. noise: B_l errors and null spectra
P, N = [d[d.nod.isin(['A', 'B'])].reset_index(drop=True) for d in (S['paper'], S['new'])]
rows = []
for s in SETS:
    tp, tn = demod(PAPER, s), demod(NEW, s)
    for det, o in segments(tp):
        mp = (tp['DET'] == det) & (tp['ORDER'] == o); mn = (tn['DET'] == det) & (tn['ORDER'] == o)
        if mn.sum() == 0:
            continue
        for nod in 'AB':
            dp = np.diff(np.asarray(tp['NULL_' + nod][mp], float)) / np.sqrt(2)
            dn = np.diff(np.asarray(tn['NULL_' + nod][mn], float)) / np.sqrt(2)
            rows.append(dict(set=s, nod=nod, det=det, order=o, wl=np.nanmedian(tp['WL_A'][mp]), sp=rs(dp), sn=rs(dn),
                             zp=rs(dp) / np.nanmedian(tp['ERR_NULL_' + nod][mp]), zn=rs(dn) / np.nanmedian(tn['ERR_NULL_' + nod][mn])))
NS = pd.DataFrame(rows); NS['r'] = NS.sn / NS.sp
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), layout='constrained')
ax[0].plot(N.eBl / P.eBl, 'o', color=COL['new'], label='$B_\\ell$ error')
ax[0].plot(N.sigV / P.sigV, 's', mfc='none', color='k', label='LSD $V$ error per bin')
ax[0].axhline(1, color='0.6', lw=0.5); ax[0].set_ylim(0.5, 1.15)
ax[0].set_xticks(np.arange(len(P)), [f'{short(s)} {n}' for s, n in zip(P.set, P.nod)], rotation=70, fontsize=7)
ax[0].set_ylabel('new / paper'); ax[0].legend(fontsize=8); ax[0].set_title('LSD uncertainties per nod', fontsize=9)
g = NS.groupby(['det', 'order'])
med = g.r.median(); lo = g.r.quantile(0.16); hi = g.r.quantile(0.84); wl = g.wl.median()
for det, mk in ((1, 'o'), (2, 's'), (3, '^')):
    m = med.index.get_level_values(0) == det
    ax[1].errorbar(wl[m], med[m], [med[m] - lo[m], hi[m] - med[m]], fmt=mk, color=COL['new'], capsize=2, label=f'detector {det}')
ax[1].axhline(1, color='0.6', lw=0.5); ax[1].set_ylim(0.6, 1.2)
ax[1].set_xlabel('wavelength (nm)'); ax[1].set_ylabel('null-spectrum noise, new / paper')
ax[1].set_title('per segment: median and 16–84% over the 20 nods (point-to-point scatter of N/I)', fontsize=9)
ax[1].legend(fontsize=8)
fig.savefig(os.path.join(HERE, 'fig3_noise.png'), dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 4. wavelengths against SkyCalc tellurics
sk = fits.getdata(sorted(glob.glob(os.path.join(PAPER, 'analysis/lsd/telluric/*.fits')))[0])
sl, sr = np.array(sk['lam'], float), np.array(sk['trans'], float)


def tshift(w, y):
    ok = np.isfinite(w) & np.isfinite(y) & (y > 0); w, y = w[ok], y[ok]
    if w.size < 500:
        return np.nan, 0.0
    v = np.log(w / np.median(w)) * C; g = np.arange(v.min() + 20, v.max() - 20, 0.75)
    yy = np.interp(g, v, y); yy = yy / uniform_filter1d(yy, 150) - 1
    ref = np.interp(np.exp(g / C) * np.median(w), sl, sr); ref = ref / uniform_filter1d(ref, 150) - 1
    if np.std(ref) < 0.05:
        return np.nan, np.std(ref)
    grid = np.arange(-4, 4.01, 0.05); chi = []
    for s_ in grid:
        r = np.interp(g - s_, g, ref); A = np.vstack([r, np.ones_like(r)]).T
        co, *_ = np.linalg.lstsq(A, yy, rcond=None); chi.append(((yy - A @ co) ** 2).sum())
    return grid[int(np.argmin(chi))], np.std(ref)


rows = []
for s in SETS:
    for k, root in ROOTS.items():
        t = demod(root, s)
        for det, o in segments(t):
            m = (t['DET'] == det) & (t['ORDER'] == o)
            for nod in 'AB':
                sh, dep = tshift(np.asarray(t['WL_' + nod][m], float), np.asarray(t['INTENS_' + nod][m], float))
                rows.append(dict(red=k, set=s, nod=nod, det=det, order=o, wl=np.nanmedian(t['WL_A'][m]), shift=sh, depth=dep))
TW = pd.DataFrame(rows).dropna()
fig, ax = plt.subplots(figsize=(9, 4.2), layout='constrained')
for j, k in enumerate(ROOTS):
    g = TW[TW.red == k].groupby(['det', 'order'])
    med, lo, hi, wl = g['shift'].median(), g['shift'].quantile(0.16), g['shift'].quantile(0.84), g.wl.median()
    for det, mk in ((1, 'o'), (2, 's'), (3, '^')):
        m = med.index.get_level_values(0) == det
        ax.errorbar(wl[m] + (j - 0.5) * 0.8, med[m], [med[m] - lo[m], hi[m] - med[m]], fmt=mk, color=COL[k], capsize=2,
                    mfc=COL[k] if det == 2 else 'none', label=f'{k}, detector {det}')
ax.axhline(0, color='0.6', lw=0.5); ax.set_xlabel('wavelength (nm)'); ax.set_ylabel('shift against SkyCalc (km s$^{-1}$)')
ax.set_title('Wavelength solution checked on telluric lines (segments with telluric rms ≥ 0.05); filled: detector 2', fontsize=9)
ax.legend(fontsize=7, ncol=2)
fig.savefig(os.path.join(HERE, 'fig4_wavelength.png'), dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 5. nod A/B flux consistency
rows = []
for s in SETS:
    for k, root in ROOTS.items():
        t = demod(root, s)
        for det in (1, 2, 3):
            r = [np.nanmedian(t['INTENS_A'][(t['DET'] == det) & (t['ORDER'] == o)]) /
                 np.nanmedian(t['INTENS_B'][(t['DET'] == det) & (t['ORDER'] == o)]) for o in (4, 5, 6)]
            rows.append(dict(red=k, set=s, det=det, ab=np.median(r)))
AB = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(9, 3.8), layout='constrained')
for j, k in enumerate(ROOTS):
    for det, mk in ((1, 'o'), (2, 's'), (3, '^')):
        x = AB[(AB.red == k) & (AB.det == det)]
        ax.plot(np.arange(len(x)) + (j - 0.5) * 0.3 + (det - 2) * 0.08, x.ab, mk, color=COL[k], label=f'{k}, det {det}')
ax.set_xticks(np.arange(len(SETS)), [short(s) for s in SETS], rotation=40, fontsize=7)
ax.set_ylabel('flux nod A / nod B (orders 4–6)'); ax.legend(fontsize=7, ncol=2)
ax.set_title('Nod A/B flux ratio per detector: must agree between detectors (same star, same time)', fontsize=9)
fig.savefig(os.path.join(HERE, 'fig5_ab_flux.png'), dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 6. example spectra
s, det, o, rng = 'LP_944-20_J1228_20251203T032722_s0', 2, 5, (1227.0, 1230.0)
fig, ax = plt.subplots(3, 2, figsize=(13, 8), sharex=True, layout='constrained', height_ratios=[1, 1.3, 1.3])
for c, nod in enumerate('AB'):
    for j, (k, root) in enumerate(ROOTS.items()):
        t = demod(root, s); m = (t['DET'] == det) & (t['ORDER'] == o)
        w = np.asarray(t['WL_' + nod][m], float); sel = (w > rng[0]) & (w < rng[1])
        ic = np.asarray(t['INTENS_' + nod][m] / t['CONTINUUM_' + nod][m], float)
        off = (1 - j) * 10
        ax[0, c].plot(w[sel], ic[sel], color=COL[k], lw=0.7, label=LAB[k])
        ax[1, c].plot(w[sel], 100 * np.asarray(t['STOKES_' + nod][m], float)[sel] + off, color=COL[k], lw=0.6)
        ax[2, c].plot(w[sel], 100 * np.asarray(t['NULL_' + nod][m], float)[sel] + off, color=COL[k], lw=0.6)
        for r in (1, 2):
            ax[r, c].axhline(off, color='0.75', lw=0.4)
    ax[0, c].set_title(f'{short(s)}, nod {nod}, detector {det}, order {o}', fontsize=9)
    ax[2, c].set_xlabel('wavelength (nm)')
ax[0, 0].set_ylabel('$I/I_c$'); ax[1, 0].set_ylabel('$V/I$ (%), paper offset +10'); ax[2, 0].set_ylabel('$N/I$ (%), paper offset +10')
ax[0, 0].legend(fontsize=8, loc='lower left')
fig.savefig(os.path.join(HERE, 'fig6_spectra.png'), dpi=150); plt.close(fig)

# ---------------------------------------------------------------- tables
a = {k: d[d.set == 'ALL'].iloc[0] for k, d in S.items()}
tables.append('## Combined LSD\n\n| | paper | new |\n|---|---|---|')
for lab, f in (('B_l (G)', lambda r: f'{r.Bl:+.1f} ± {r.eBl:.1f}'), ('N_l (G)', lambda r: f'{r.Nl:+.1f} ± {r.eNl:.1f}'),
               ('FAP(V)', lambda r: f'{r.fapV:.1e}'), ('v_c (km/s)', lambda r: f'{r.vc:+.1f}'),
               ('chi2_r of V outside line', lambda r: f'{r.chiV:.2f}'), ('chi2_r of N outside line', lambda r: f'{r.chiN:.2f}'),
               ('LSD V error per bin (1e-4)', lambda r: f'{r.sigV:.2f}')):
    tables.append(f'| {lab} | {f(a["paper"])} | {f(a["new"])} |')
cnt = lambda x: f"{(x.det == 'DD').sum()} / {(x.det == 'MD').sum()} / {(x.det == 'ND').sum()}"
tables.append(f'| single nods DD / MD / ND | {cnt(P)} | {cnt(N)} |')
tables.append(f'| nods with B_l > 0 | {(P.Bl > 0).sum()} / 20 | {(N.Bl > 0).sum()} / 20 |')
chi = lambda x, c: ((x.Bl - c.Bl) ** 2 / x.eBl ** 2).sum()
tables.append(f'| chi2 of the 20 B_l about the combined value (19 dof) | {chi(P, a["paper"]):.1f} | {chi(N, a["new"]):.1f} |')
tables.append(f'\nB_l error new/paper per nod: median {np.median(N.eBl / P.eBl):.2f}, range {np.min(N.eBl / P.eBl):.2f}–{np.max(N.eBl / P.eBl):.2f}; '
              f'LSD V error per bin: median {np.median(N.sigV / P.sigV):.2f}.')
tables.append(f'Null-spectrum noise new/paper over {len(NS)} segment-nods: median {NS.r.median():.3f}; '
              f'noise/formal error: new {NS.zn.median():.3f}, paper {NS.zp.median():.3f}.')
tables.append('\n## Per nod\n\n| sequence | nod | B_l paper (G) | B_l new (G) | det paper | det new | FAP paper | FAP new |\n|---|---|---|---|---|---|---|---|')
for (_, p), (_, n) in zip(P.iterrows(), N.iterrows()):
    tables.append(f'| {short(p.set)} | {p.nod} | {p.Bl:+.0f} ± {p.eBl:.0f} | {n.Bl:+.0f} ± {n.eBl:.0f} | {p.det} | {n.det} | {p.fapV:.1e} | {n.fapV:.1e} |')
tables.append('\n## Wavelength shift against SkyCalc (km/s), median over nods, segments with telluric rms ≥ 0.1\n\n| segment | nm | paper | new |\n|---|---|---|---|')
g = TW[TW.depth >= 0.1].groupby(['det', 'order', 'red'])['shift'].median().unstack()
wl = TW.groupby(['det', 'order']).wl.median()
for (det, o), r in g.iterrows():
    tables.append(f'| {det}:{o:02d} | {wl[(det, o)]:.0f} | {r["paper"]:+.2f} | {r["new"]:+.2f} |')
tables.append('\n## Nod A/B flux ratio (orders 4–6), detectors 1 / 2 / 3\n\n| sequence | paper | new |\n|---|---|---|')
for s in SETS:
    f = lambda k: ' / '.join(f'{x:.2f}' for x in AB[(AB.red == k) & (AB.set == s)].ab)
    tables.append(f'| {short(s)} | {f("paper")} | {f("new")} |')
open(os.path.join(HERE, 'tables.md'), 'w').write('\n'.join(tables) + '\n')
print('\n'.join(tables))
