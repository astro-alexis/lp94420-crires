#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy"]
# ///
"""Per-segment QC of the vipere telluric correction (tell_vipere.py outputs).

For each set in ../../data/vipere/ with tell_{nod}.fits, and each segment (detector:order), from the telluric model T
(vipere's _TELL), the observed I/Ic and the corrected spectrum:
  cont   95th percentile of T. The model's continuum should sit at 1; Oleg saw offsets.
  f<0.5  fraction of pixels with T < 0.5, masked by lsd_bd.py --vipere
  f<0.95 fraction of pixels with T < 0.95, a measure of how telluric the segment is
  norm   median of corrected / observed where T > 0.98. With -keep_norm it should be 1.
  resid  robust scatter of the corrected spectrum minus a 25-pixel running median, in telluric pixels
         (0.5 < T < 0.9) over that in clean pixels (T > 0.98). Near 1 if the lines are removed, high if
         residuals are left; stellar line cores and sky-emission spikes also raise it.
  gain   the same high-pass scatter in the telluric pixels, observed over corrected: > 1 if vipere removed
         structure there, < 1 if it added some.
  f_sky  fraction of pixels with T_SkyCalc < 0.95: the line transmission lsd_bd.py uses for the set's
         airmass and IWV (telluric/ cache)
flag: cont < 0.97, |norm - 1| > 0.03, gain < 1, or resid > 1.5 with gain < 1.5; 'missed' when SkyCalc
      predicts lines (f_sky > 0.10) but vipere's model has few (f<0.95 < 0.3 f_sky), as in SIMP 0136's
      orders 02-04 where it returns T = 1.
Output: ../../data/vipere/{set}/qc_{nod}.txt and ../../data/vipere/qc_summary.txt (flags per segment over all sets).

Usage: uv run qc_vipere.py
"""
import collections
import glob
import os

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'reduced')
OUT = os.path.join(HERE, '..', '..', 'data', 'vipere')


PWV_GRID = (0.05, 0.1, 0.25, 0.5, 1.0, 1.5, 2.5, 3.5, 5.0, 7.5, 10.0, 20.0, 30.0)


def skycalc_line(setname):
    """(lambda nm, line transmission) of the cached SkyCalc model lsd_bd.py uses for this set, or None."""
    from scipy.ndimage import maximum_filter1d
    fn = os.path.join(DATA, setname, 'cr2res_obs_pol_demodulated.fits')
    raw = sorted(glob.glob(os.path.join(DATA, setname, 'rawhdr', '*.fits')))
    hdrs = [fits.getheader(f) for f in raw] or [fits.getheader(fn)]
    am = max(max(h['ESO TEL AIRM START'], h['ESO TEL AIRM END']) for h in hdrs)
    iwv = max(h['ESO TEL AMBI IWV START'] for h in hdrs)
    am = np.ceil(round(am * 10, 6)) / 10
    pwv = min(p for p in PWV_GRID if p >= iwv)
    t = fits.getdata(fn, 1)
    lo, hi = min(np.nanmin(t['WL_A']), np.nanmin(t['WL_B'])), max(np.nanmax(t['WL_A']), np.nanmax(t['WL_B']))
    lo, hi = np.floor((lo - 10) / 10) * 10, np.ceil((hi + 10) / 10) * 10
    path = os.path.join(HERE, 'telluric', f'skycalc_am{am:.1f}_pwv{pwv}_{lo:.0f}-{hi:.0f}.fits')
    if not os.path.exists(path):
        return None
    st = fits.getdata(path)
    tr = np.array(st['trans'], float)
    return np.array(st['lam'], float), tr / maximum_filter1d(tr, int(200000 * 2.0 / 1250.0) | 1)


def robust_std(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if x.size else np.nan


def qc(setname, nod):
    obs = fits.getdata(os.path.join(DATA, setname, 'cr2res_obs_pol_demodulated.fits'), 1)
    tc = fits.getdata(os.path.join(OUT, setname, f'tell_{nod}.fits'), 1)
    rows = []
    det, order = np.array(tc['DET'], int), np.array(tc['ORDER'], int)
    sky = skycalc_line(setname)
    for d, o in sorted(set(zip(det, order)), key=lambda s: np.nanmedian(tc['WL'][(det == s[0]) & (order == s[1])])):
        m = (det == d) & (order == o)
        T = np.array(tc['TELL'][m], float)
        iobs = np.array(obs[f'INTENS_{nod}'][m], float) / np.array(obs[f'CONTINUUM_{nod}'][m], float)
        icor = np.array(tc['SPEC'][m], float)
        ok = np.isfinite(T) & np.isfinite(iobs) & np.isfinite(icor) & (iobs > 0)
        if ok.sum() < 100:
            rows.append((f'{d}:{o:02d}', np.nanmedian(tc['WL'][m]), np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan,
                     'no data'))
            continue
        cont = np.percentile(T[ok], 95)
        clean, tel = ok & (T > 0.98), ok & (T > 0.5) & (T < 0.9)
        norm = np.median(icor[clean] / iobs[clean]) if clean.sum() > 50 else np.nan
        filled = np.where(ok, icor, np.median(icor[ok]))
        hp = icor - median_filter(filled, 25, mode='nearest')
        hpo = iobs - median_filter(np.where(ok, iobs, np.median(iobs[ok])), 25, mode='nearest')
        resid = robust_std(hp[tel]) / robust_std(hp[clean]) if tel.sum() > 50 and clean.sum() > 50 else np.nan
        gain = robust_std(hpo[tel]) / robust_std(hp[tel]) if tel.sum() > 50 else np.nan
        flags = []
        if cont < 0.97:
            flags.append('cont')
        if np.isfinite(norm) and abs(norm - 1) > 0.03:
            flags.append('norm')
        f_sky = np.mean(np.interp(tc['WL'][m][ok], *sky) < 0.95) if sky is not None else np.nan
        if np.isfinite(f_sky) and f_sky > 0.10 and np.mean(T[ok] < 0.95) < 0.3 * f_sky:
            flags.append('missed')
        if np.isfinite(gain) and gain < 1:
            flags.append('gain')
        elif np.isfinite(resid) and resid > 1.5 and gain < 1.5:
            flags.append('resid')
        rows.append((f'{d}:{o:02d}', np.nanmedian(tc['WL'][m]), cont, np.mean(T[ok] < 0.5), np.mean(T[ok] < 0.95),
                     norm, resid, gain, f_sky, ','.join(flags) or 'ok'))
    with open(os.path.join(OUT, setname, f'qc_{nod}.txt'), 'w') as fh:
        fh.write(f'# {setname} nod {nod}: vipere QC per segment (see qc_vipere.py)\n')
        fh.write('# seg   wl_nm   cont  f<0.5 f<0.95  norm  resid   gain  f_sky  flag\n')
        for r in rows:
            fh.write(f'{r[0]}  {r[1]:7.1f}  {r[2]:5.3f}  {r[3]:5.2f}  {r[4]:5.2f}  {r[5]:5.3f}  {r[6]:5.2f}  {r[7]:5.2f}  '
                     f'{r[8]:5.2f}  {r[9]}\n')
    return rows


def main():
    done = sorted(d for d in os.listdir(OUT) if all(os.path.exists(os.path.join(OUT, d, f'tell_{n}.fits')) for n in 'AB'))
    per_seg = collections.defaultdict(lambda: collections.defaultdict(list))   # target -> seg -> flags
    lines = ['# vipere QC over all sets: per target and segment, number of nods flagged / total, with the reasons;',
             '# then the median of each metric over the nods (see qc_vipere.py for the definitions)']
    metrics = collections.defaultdict(lambda: collections.defaultdict(list))
    for setname in done:
        target = setname.rsplit('_', 2)[0]
        for nod in 'AB':
            for seg, wl, cont, f05, f95, norm, resid, gain, fsky, flag in qc(setname, nod):
                per_seg[target][seg].append(flag)
                metrics[target][seg].append((wl, cont, f05, f95, norm, resid, gain, fsky))
    for target in sorted(per_seg):
        n_sets = len([d for d in done if d.startswith(target)])
        lines.append(f'\n## {target}: {n_sets} sets')
        lines.append(f'{"seg":5s} {"wl_nm":>7s} {"flagged":>8s}  {"cont":>5s} {"f<0.5":>5s} {"f<0.95":>6s} {"norm":>5s} '
                     f'{"resid":>5s} {"gain":>5s} {"f_sky":>5s}  reasons')
        for seg in sorted(per_seg[target], key=lambda k: np.nanmedian([x[0] for x in metrics[target][k]])):
            flags = per_seg[target][seg]
            bad = [f for f in flags if f != 'ok']
            with np.errstate(all='ignore'):
                med = np.nanmedian(np.array(metrics[target][seg], float), axis=0)
            reasons = dict(collections.Counter(r for f in bad for r in f.split(',')))
            lines.append(f'{seg:5s} {med[0]:7.1f} {len(bad):3d}/{len(flags):<4d}  {med[1]:5.3f} {med[2]:5.2f} {med[3]:6.2f} '
                         f'{med[4]:5.3f} {med[5]:5.2f} {med[6]:5.2f} {med[7]:5.2f}  {reasons if reasons else ""}')
    with open(os.path.join(OUT, 'qc_summary.txt'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
