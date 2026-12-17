#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "astropy", "matplotlib"]
# ///
"""Telluric correction of the CRIRES-POL-MF Stokes I spectra with vipere (~/research/vipere, branch uppsala).

vipere reads cr2res extracted spectra (one extension per detector, NN_01_WL/SPEC/ERR columns). The sets in
../../data/reduced/ are CRIRES-POL-MF tables (one row per pixel, with DET and ORDER columns). Per set and nod:
  export : ../../data/reduced/{set}/cr2res_obs_pol_demodulated.fits -> ../../data/vipere/{set}/{nod}.fits
           SPEC = INTENS/CONTINUUM (normalised, as Oleg's recipe assumes), ERR = ERR/CONTINUUM, WL in nm.
           ESO PRO CATG = OBS_NODDING_EXTRACT_COMB and ESO DRS TMID = MJD_MEAN_{nod}, so vipere computes
           the BERV at the nod's mid-time.
  run    : Oleg Kochukhov's Y1029 recipe (email of 2026-04-15), adapted: one global fit over every segment
           but those of the reddest order, then that order on its own, with -global_atm only if it has
           more than 3 segments (-global_atm fails on few orders). Same split for J1228 and K2166:
             -tellfit yes -deg_norm 1 -tellcut 0.10 -vcut 10 -keep_norm [-global_atm] -plot 2
  import : ../../data/vipere/{set}/{nod}_tpl.fits -> tell_{nod}.fits in the same folder, one row per row of the set file:
           DET, ORDER, WL (nm, nod grid), TELL (vipere's pure telluric model), SPEC (corrected I/Ic), ERR
  plot   : ../../data/vipere/{set}/tell_{nod}.png, observed I/Ic, telluric model and corrected spectrum per segment
Safeguards: vipere exits 0 when a global fit fails, so a call that leaves segments without _TELL is redone
with local fits, and so is a global fit still running after GLOBAL_TIMEOUT. --local skips the global fit
(SIMP 0136: the global fits of the T dwarf take > 30 CPU-min or fail; local ones take ~1 min per nod).
No stellar template: vipere fits the tellurics against a flat star, so stellar lines that coincide with
telluric ones can be partly fitted away. A synthetic template (tplname argument of vipere) would fix that.

Usage: uv run tell_vipere.py SET [SET ...] [--nod A,B] [--steps export,run,import,plot]
       SET is a directory name in ../../data/reduced/, e.g. LP_944-20_J1228_20251124T004851_s0
"""
import argparse
import os
import subprocess
import time

import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'reduced')
OUT = os.path.join(HERE, '..', '..', 'data', 'vipere')
VIPERE = 'vipere'
RECIPE = ['-tellfit', 'yes', '-deg_norm', '1', '-tellcut', '0.10', '-vcut', '10', '-keep_norm', '-plot', '2']
GLOBAL_TIMEOUT = 1200      # s; a global fit still running after this is killed and redone with local fits
THREADS = '2'              # BLAS threads per vipere process, so that parallel runs do not oversubscribe


def segments(t):
    """(det, order) pairs of a CRIRES-POL-MF table, in the order of its rows."""
    seen = []
    for d, o in zip(t['DET'].astype(int), t['ORDER'].astype(int)):
        if not seen or seen[-1] != (d, o):
            seen.append((d, o))
    return seen


def export(setname, nod):
    src = os.path.join(DATA, setname, 'cr2res_obs_pol_demodulated.fits')
    dst = os.path.join(OUT, setname, f'{nod}.fits')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with fits.open(src) as h:
        hdr = h[0].header.copy()
        t = h[1].data
        hdr['HIERARCH ESO PRO CATG'] = 'OBS_NODDING_EXTRACT_COMB'
        hdr['HIERARCH ESO DRS TMID'] = (hdr[f'MJD_MEAN_{nod}'], f'MJD at the middle of nod {nod}')
        hdus = [fits.PrimaryHDU(header=hdr)]
        for det in (1, 2, 3):
            cols = []
            for d, o in segments(t):
                if d != det:
                    continue
                m = (t['DET'] == d) & (t['ORDER'] == o)
                cont = np.array(t[f'CONTINUUM_{nod}'][m], float)
                cols += [fits.Column(name=f'{o:02d}_01_SPEC', format='D', array=np.array(t[f'INTENS_{nod}'][m], float) / cont),
                         fits.Column(name=f'{o:02d}_01_ERR', format='D', array=np.array(t[f'ERR_{nod}'][m], float) / cont),
                         fits.Column(name=f'{o:02d}_01_WL', format='D', array=np.array(t[f'WL_{nod}'][m], float))]
            ext = fits.BinTableHDU.from_columns(cols)
            ext.header['EXTNAME'] = f'CHIP{det}.INT1'
            hdus.append(ext)
    fits.HDUList(hdus).writeto(dst, overwrite=True)
    print(f'{setname} {nod}: exported {dst}')
    return dst


def run(setname, nod, local=False):
    wdir = os.path.join(OUT, setname)
    with fits.open(os.path.join(DATA, setname, 'cr2res_obs_pol_demodulated.fits')) as h:
        segs = segments(h[1].data)
    last = min(o for _, o in segs)                       # reddest order: cr2res numbers orders blue to red
    first = sorted([s for s in segs if s[1] != last], key=lambda s: (-s[1], s[0]))
    second = sorted([s for s in segs if s[1] == last], key=lambda s: s[0])
    oset = lambda ss: ','.join(f'{d}:{o:02d}' for d, o in ss)
    calls = [[VIPERE, f'{nod}.fits', '-oset', oset(first)] + RECIPE + ['-global_atm', '-o', nod],
             [VIPERE, f'{nod}_tpl.fits', '-oset', oset(second)] + RECIPE
             + (['-global_atm'] if len(second) > 3 else []) + ['-o', nod]]
    if local:                                            # one call, every segment fitted on its own
        first = sorted(segs, key=lambda s: (-s[1], s[0]))
        second = []
        calls = [[VIPERE, f'{nod}.fits', '-oset', oset(first)] + RECIPE + ['-o', nod]]
    env = dict(os.environ, MPLBACKEND='Agg', OPENBLAS_NUM_THREADS=THREADS, OMP_NUM_THREADS=THREADS,
               MKL_NUM_THREADS=THREADS)
    with open(os.path.join(wdir, f'vipere_{nod}.log'), 'w') as log:
        for cmd, segs in zip(calls, (first, second)):
            for attempt in ('global', 'local'):
                t0 = time.time()
                log.write('$ ' + ' '.join(cmd) + '\n')
                log.flush()
                try:
                    r = subprocess.run(cmd, cwd=wdir, stdout=log, stderr=subprocess.STDOUT, env=env,
                                       timeout=GLOBAL_TIMEOUT if '-global_atm' in cmd else None)
                except subprocess.TimeoutExpired:
                    log.write(f'# global fit still running after {GLOBAL_TIMEOUT} s: killed\n')
                    print(f'{setname} {nod}: global fit timed out, rerunning with local fits')
                    cmd = [c for c in cmd if c != '-global_atm']
                    continue
                log.write(f'# exit {r.returncode} after {time.time() - t0:.0f} s\n')
                log.flush()
                print(f'{setname} {nod}: vipere -oset {cmd[3][:30]}... exit {r.returncode} ({time.time() - t0:.0f} s)')
                if r.returncode:
                    raise SystemExit(f'vipere failed, see {log.name}')
                missing = missing_tell(os.path.join(wdir, f'{nod}_tpl.fits'), segs)
                if not missing or '-global_atm' not in cmd:
                    break
                # vipere exits 0 when the global fit fails, leaving those segments without a model:
                # redo the call with local (per-segment) fits
                log.write(f'# global fit left {len(missing)} segments without _TELL: rerunning without -global_atm\n')
                print(f'{setname} {nod}: global fit failed, rerunning with local fits')
                cmd = [c for c in cmd if c != '-global_atm']
            if missing:
                log.write(f'# still without _TELL: {missing}\n')
                print(f'{setname} {nod}: no telluric model for {missing}')


def missing_tell(tpl, segs):
    """Segments (det, order) of segs without a _TELL column in vipere's output."""
    if not os.path.exists(tpl):
        return list(segs)
    with fits.open(tpl) as h:
        return [(d, o) for d, o in segs if f'{o:02d}_01_TELL' not in h[d].columns.names]


def import_tell(setname, nod):
    wdir = os.path.join(OUT, setname)
    with fits.open(os.path.join(DATA, setname, 'cr2res_obs_pol_demodulated.fits')) as h:
        t = h[1].data
        det, order = np.array(t['DET'], int), np.array(t['ORDER'], int)
        wl = np.array(t[f'WL_{nod}'], float)
    tell, spec, err = np.full(len(wl), np.nan), np.full(len(wl), np.nan), np.full(len(wl), np.nan)
    with fits.open(os.path.join(wdir, f'{nod}_tpl.fits')) as h:
        for d in (1, 2, 3):
            names = h[d].columns.names
            for o in sorted(set(order[det == d])):
                m = (det == d) & (order == o)
                if f'{o:02d}_01_TELL' in names:
                    tv = np.asarray(h[d].data[f'{o:02d}_01_TELL'], float)
                    # vipere's uppsala branch (b2b7526) stores the model as one vector in the first row
                    tell[m] = tv[0] if tv.ndim == 2 else tv
                spec[m] = h[d].data[f'{o:02d}_01_SPEC']
                err[m] = h[d].data[f'{o:02d}_01_ERR']
    cols = [fits.Column(name='DET', format='J', array=det), fits.Column(name='ORDER', format='J', array=order),
            fits.Column(name='WL', format='D', unit='nm', array=wl), fits.Column(name='TELL', format='D', array=tell),
            fits.Column(name='SPEC', format='D', array=spec), fits.Column(name='ERR', format='D', array=err)]
    out = os.path.join(wdir, f'tell_{nod}.fits')
    fits.BinTableHDU.from_columns(cols).writeto(out, overwrite=True)
    print(f'{setname} {nod}: telluric model on {np.isfinite(tell).sum()}/{len(tell)} pixels -> {out}')


def plot(setname, nod):
    import matplotlib.pyplot as plt
    plt.rcParams['pdf.fonttype'] = 42
    wdir = os.path.join(OUT, setname)
    obs = fits.getdata(os.path.join(DATA, setname, 'cr2res_obs_pol_demodulated.fits'), 1)
    tc = fits.getdata(os.path.join(wdir, f'tell_{nod}.fits'), 1)
    segs = sorted(segments(obs), key=lambda s: np.nanmedian(tc['WL'][(tc['DET'] == s[0]) & (tc['ORDER'] == s[1])]))
    ncol = 3
    nrow = int(np.ceil(len(segs) / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(11, 1.5 * nrow), layout='constrained')
    for a, (d, o) in zip(ax.flat, segs):
        m = (tc['DET'] == d) & (tc['ORDER'] == o)
        w = tc['WL'][m]
        a.plot(w, obs[f'INTENS_{nod}'][m] / obs[f'CONTINUUM_{nod}'][m], color='0.6', lw=0.4, label='observed I/Ic')
        a.plot(w, tc['TELL'][m], color='#c0392b', lw=0.4, label='vipere telluric')
        a.plot(w, tc['SPEC'][m] - 0.5, color='#104281', lw=0.4, label='corrected - 0.5')
        a.set_ylim(-0.1, 1.25)
        a.text(0.01, 0.04, f'{d}:{o:02d}', transform=a.transAxes, fontsize=7)
        a.tick_params(labelsize=6)
    for a in ax.flat[len(segs):]:
        a.axis('off')
    ax.flat[0].legend(fontsize=6, loc='lower right', ncol=3)
    fig.suptitle(f'{setname}, nod {nod}: vipere telluric correction (wavelength in nm)', fontsize=8)
    out = os.path.join(wdir, f'tell_{nod}.png')
    fig.savefig(out, dpi=150)
    print(f'{setname} {nod}: {out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('sets', nargs='+', help='set directories in data/')
    ap.add_argument('--nod', default='A,B')
    ap.add_argument('--steps', default='export,run,import,plot')
    ap.add_argument('--local', action='store_true', help='fit every segment on its own (no -global_atm)')
    args = ap.parse_args()
    steps = args.steps.split(',')
    for setname in args.sets:
        setname = os.path.basename(setname.rstrip('/'))
        for nod in args.nod.split(','):
            if 'export' in steps:
                export(setname, nod)
            if 'run' in steps:
                run(setname, nod, local=args.local)
            if 'import' in steps:
                import_tell(setname, nod)
            if 'plot' in steps:
                plot(setname, nod)


if __name__ == '__main__':
    main()
