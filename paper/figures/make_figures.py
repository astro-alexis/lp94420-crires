#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "astropy", "matplotlib"]
# ///
"""The LSD figure, table rows and key numbers of the LP 944-20 letter, from the vipere-mode LSD outputs.

Input : ../../analysis/lsd/LP944-20_vipere/   lsd_bd.py --target LP944-20 --vipere (summary.txt,
                       {set}/{A,B}/stokes*.lsd, {set}/set_info.json, {set}/qc_segments.txt, masks/)
        ../../data/reduced/{set}/             CRIRES-POL-MF sets (headers, rawhdr/)
        ../../analysis/lsd/LP944-20_vipere/phase/phases.json   phase_lp944.py: rotational phases
        ../../analysis/zdi/lsd_profiles.py                     cycles(): phase span of each nod, as for Fig. 3
Profiles are divided by Ic_LSD, the continuum of their LSD Stokes I profile, as B_l in lsd_bd.py (lsd_continuum).
Output: lp944_lsd_mean.pdf   Stokes I, V and N LSD profiles, the 20 polarimetric sequences combined
        ../tab_sets.tex      rows of Table 1, one per polarimetric sequence (nod A or B of a nodding cycle)
        ../numbers.txt       numbers quoted in the text: per nodding cycle (per_set_*) and per polarimetric sequence

Usage: uv run make_figures.py   (from paper/figures/)
"""
import glob
import json
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
LSD = os.path.join(ROOT, 'analysis', 'lsd')                    # lsd_bd.py and the LSD runs
DATA = os.path.join(ROOT, 'data', 'reduced')                   # CRIRES-POL-MF sets
sys.path.insert(0, LSD)
from lsd_bd import normalised, TARGETS                          # noqa: E402  the B_l convention of lsd_bd.py
RUN = os.path.join(LSD, 'LP944-20_vipere')
C = 299792.458
LINE_HALF, LINE_CENTRE = TARGETS['LP944-20']['window'], TARGETS['LP944-20']['centre']   # km/s: the B_l window

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams.update({'font.family': 'ABC Favorit Edu', 'mathtext.fontset': 'custom', 'mathtext.rm': 'ABC Favorit Edu',
                     'mathtext.it': 'ABC Favorit Edu:italic', 'mathtext.bf': 'ABC Favorit Edu:bold', 'font.size': 9})
BLUE, LIGHT, GREY = '#104281', '#86b6ef', '0.55'


def load(path):
    a = np.loadtxt(path, skiprows=1)
    return a[:, 0], a[:, 1], a[:, 2]


def combine(profiles):
    out = {}
    for k in 'IVN':
        y = np.array([p[k][0] for p in profiles])
        w = 1 / np.array([p[k][1] for p in profiles]) ** 2
        out[k] = ((y * w).sum(0) / w.sum(0), 1 / np.sqrt(w.sum(0)))
    return out


def set_profiles(setdir):
    prof = {}
    for nod in 'AB':
        v, dep, edep = load(os.path.join(setdir, nod, 'stokesI.lsd'))
        prof[nod] = {'I': (1 - dep, edep), 'V': load(os.path.join(setdir, nod, 'stokesV.lsd'))[1:],
                     'N': load(os.path.join(setdir, nod, 'stokesN.lsd'))[1:]}
    return v, combine([prof['A'], prof['B']])


def summary(path):
    rows = {}
    for line in open(path):
        if line.startswith('#') or line.startswith('set '):
            continue
        p = line.split()
        if p[0] == 'all':
            rows['all'] = dict(vc=float(p[4]), bl=float(p[5]), ebl=float(p[6]), nl=float(p[7]), enl=float(p[8]),
                               fapv=float(p[9]), fapn=float(p[10]), det=p[13], sigv=float(p[14]), ic=float(p[15]))
        else:                               # nodding cycle (A+B), keyed by set; polarimetric sequence, by (set, nod)
            r = dict(mjd=float(p[2]), vc=float(p[6]), bl=float(p[7]), ebl=float(p[8]), nl=float(p[9]),
                     enl=float(p[10]), fapv=float(p[11]), fapn=float(p[12]), det=p[15], sigv=float(p[16]),
                     ic=float(p[17]))
            if p[1] == 'A+B':
                rows[p[0]] = r
            else:
                rows[(p[0], p[1])] = dict(r, lines=int(p[4]))
    return rows


def fap_tex(fap):
    if fap <= 0:
        return '<10^{-300}'
    if fap >= 1e-2:
        return f'{fap:.2f}'
    return f'{fap:.1e}'.replace('e-0', 'e-').replace('e-', r'\times10^{-') + '}'     # 2 digits: 1.1e-3 is not 1e-3


sets = sorted(d for d in os.listdir(RUN) if d.startswith('LP_944-20_J1228_'))
res = summary(os.path.join(RUN, 'summary.txt'))
profiles = {s: set_profiles(os.path.join(RUN, s)) for s in sets}
v = profiles[sets[0]][0]
allp = normalised(v, combine([profiles[s][1] for s in sets]))
vc = res['all']['vc']

# ---------------------------------------------------------------- fig:mean, combined profiles
fig, ax = plt.subplots(3, 1, figsize=(3.46, 3.9), sharex=True, layout='constrained',
                       gridspec_kw={'height_ratios': [1.2, 1, 1]})
for a, k, sc, lab in zip(ax, 'IVN', (1, 1e4, 1e4), ('$I/I_c$', '$V/I_c$ ($10^{-4}$)', '$N/I_c$ ($10^{-4}$)')):
    y, e = allp[k]
    a.axvspan(LINE_CENTRE - LINE_HALF, LINE_CENTRE + LINE_HALF, color='0.93', lw=0, zorder=0)
    a.fill_between(v, (y - e) * sc, (y + e) * sc, color=LIGHT, lw=0)
    a.plot(v, y * sc, color=BLUE, lw=0.8)
    if k != 'I':
        a.axhline(0, color=GREY, lw=0.5)
    a.set_ylabel(lab)
lim = max(np.abs(ax[1].get_ylim()).max(), np.abs(ax[2].get_ylim()).max())
for a in ax[1:]:
    a.set_ylim(-lim, lim)
ax[1].text(0.02, 0.93, f"$B_\\ell = {res['all']['bl']:+.0f} \\pm {res['all']['ebl']:.0f}$ G", transform=ax[1].transAxes,
           va='top', fontsize=8)
ax[2].set_xlabel('Velocity [km s$^{-1}$]')
ax[2].set_xlim(v[0], v[-1])
for a in ax:
    a.minorticks_on()
fig.savefig(os.path.join(HERE, 'lp944_lsd_mean.pdf'), bbox_inches='tight')

# ---------------------------------------------------------------- table rows and numbers
mjd = np.array([res[s]['mjd'] for s in sets])
bl, ebl = np.array([res[s]['bl'] for s in sets]), np.array([res[s]['ebl'] for s in sets])
nl, enl = np.array([res[s]['nl'] for s in sets]), np.array([res[s]['enl'] for s in sets])
phases = json.load(open(os.path.join(RUN, 'phase', 'phases.json')))      # phase_lp944.py
sys.path.insert(0, os.path.join(ROOT, 'analysis', 'zdi'))
from lsd_profiles import cycles                                 # noqa: E402  span of a nod's exposures, in rotations
seqs = [(s, n) for s in sets for n in 'AB']                      # the 20 polarimetric sequences
rows, mid = [], []
for s in sets:
    h = fits.getheader(os.path.join(DATA, s, 'cr2res_obs_pol_demodulated.fits'))
    raw = [fits.getheader(f) for f in sorted(glob.glob(os.path.join(DATA, s, 'rawhdr', '*.fits')))]
    for n in 'AB':
        fr = [x for x in raw if x['ESO SEQ NODPOS'] == n]
        am = [x for r in fr for x in (r['ESO TEL AIRM START'], r['ESO TEL AIRM END'])]
        ut = min(x['DATE-OBS'] for x in fr)
        c0, c1 = cycles(s, n)
        mid.append(0.5 * (c0 + c1) % 1)
        r = res[(s, n)]                                          # MJD: the middle of the four exposures (MJD_MEAN)
        rows.append(f"{ut[:10]} {ut[11:16]} & {n} & {r['mjd']:.4f} & {c0 % 1:.2f}--{c1 % 1:.2f} & "
                    f"${len(fr)}\\times{h['ESO DET SEQ1 DIT']:.0f}$ & {min(am):.2f}--{max(am):.2f} & "
                    f"${r['bl']:+.0f}\\pm{r['ebl']:.0f}$ & "
                    f"${fap_tex(r['fapv'])}$ & {r['det']} \\\\")
open(os.path.join(HERE, '..', 'tab_sets.tex'), 'w').write('\n'.join(rows) + '\n')
qbl, qebl = np.array([res[k]['bl'] for k in seqs]), np.array([res[k]['ebl'] for k in seqs])
qnl, qenl = np.array([res[k]['nl'] for k in seqs]), np.array([res[k]['enl'] for k in seqs])
qdet = [res[k]['det'] for k in seqs]
per_sequence = {
    'n': len(seqs), 'n_DD': qdet.count('DD'), 'n_MD': qdet.count('MD'), 'n_ND': qdet.count('ND'),
    'fapv_nd': sorted(float(res[k]['fapv']) for k in seqs if res[k]['det'] == 'ND'),
    'bl_min': [float(qbl.min()), float(qebl[qbl.argmin()])], 'bl_max': [float(qbl.max()), float(qebl[qbl.argmax()])],
    'n_bl_negative': int((qbl < 0).sum()),
    'chi2_bl_about_all': float(np.sum(((qbl - res['all']['bl']) / qebl) ** 2)), 'dof_bl': len(seqs) - 1,
    'max_dev_sigma': float(np.max(np.abs(qbl - res['all']['bl']) / qebl)),
    'chi2_nl_about_zero': float(np.sum((qnl / qenl) ** 2)), 'dof_nl': len(seqs),
    'nl_range': [float(qnl.min()), float(qnl.max())],
    'mid_phases_sorted': sorted(round(float(x), 3) for x in mid),
}

snr = []
for s in sets:
    for line in open(os.path.join(RUN, s, 'qc_segments.txt')):
        p = line.split()
        if line.startswith('  ') and 'used' in line:
            snr.append(float(p[4]))
nlines = [res[(s, n)]['lines'] for s in sets for n in 'AB' if (s, n) in res]
tab = fits.getdata(glob.glob(os.path.join(RUN, 'masks', '*_atmo.fits'))[0], 1)
chi2_sets = float(np.sum(((bl - res['all']['bl']) / ebl) ** 2))
sigv_sets = np.array([res[s]['sigv'] for s in sets])
q = [l for s in sets for l in open(os.path.join(RUN, s, 'qc_segments.txt')) if l.startswith('  ')]
nums = {
    'n_sets': len(sets), 'mask_lines': len(tab), 'lambda0_nm': float(np.mean(tab['Wavelength'])),
    'g0': float(np.mean(tab['Lande g_eff'])), 'mean_depth': float(np.mean(tab['Depresion'])),
    'lines_used_per_nod': [min(nlines), max(nlines)], 'snr_pix_nod_used_segments': [float(np.percentile(snr, 5)), float(np.percentile(snr, 95))],
    'segments_vipere': sum('used (vipere)' in l for l in q), 'segments_skycalc': sum('used (skycalc)' in l for l in q),
    'segments_dropped': sum('dropped' in l for l in q), 'segment_nods': len(q),
    'all_sets': res['all'], 'centroid_kms': float(vc), 'bl_window_kms': {'centre': LINE_CENTRE, 'half_width': LINE_HALF},
    'per_set_bl_range': [float(bl.min()), float(bl.max())], 'n_DD': sum(res[s]['det'] == 'DD' for s in sets),
    'n_MD': sum(res[s]['det'] == 'MD' for s in sets), 'per_set_chi2_about_all': chi2_sets,
    'per_set_max_dev_sigma': float(np.max(np.abs(bl - res['all']['bl']) / ebl)),
    'per_set_bl_err_range': [float(ebl.min()), float(ebl.max())],
    'per_set_fapv_nd': sorted(float(res[s]['fapv']) for s in sets if res[s]['det'] == 'ND'),
    'per_set_nl_range': [float(nl.min()), float(nl.max())], 'per_set_sigv_1e-4': [float(sigv_sets.min()), float(sigv_sets.max())],
    'mjd_range': [float(mjd.min()), float(mjd.max())],
    'phases': {k: v for k, v in phases.items() if k != 'sets'},
    'per_sequence': per_sequence,
}
open(os.path.join(HERE, '..', 'numbers.txt'), 'w').write(json.dumps(nums, indent=1) + '\n')
print(json.dumps(nums, indent=1))
