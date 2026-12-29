#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "astropy", "matplotlib"]
# ///
"""LSD of the CRIRES+ Stokes V sets of the ultracool dwarfs in ../../data/reduced/: one profile per set and nod.

Targets (--target; ../../data/reduced/ holds their CRIRES-POL-MF sets; RVs from SIMBAD; this repository has
only the LP 944-20 sets, and only their --vipere run):
  LP944-20   LP 944-20        116.2918  J1228   RV  7.43 km/s   B_l window +-60 km/s around +1.0 km/s
  LSRJ1835   LSR J1835+3259   115.2882  K2166   RV  8.4  km/s   B_l window +-90 km/s around the I centroid
  SIMP0136   SIMP J0136+0933  114.27J2  K2166   RV 11.5  km/s   B_l window +-90 km/s around the I centroid
SIMP 0136 is a T2.5 dwarf near 1200 K: the refractory atomic lines of a 2500 K mask should not be in
its spectrum, so its LSD is a null test rather than a measurement.

Follows the HIP 67522 recipe in ~/research/HIP67522/SCIENCE, applied to each set instead of to one
master spectrum:
  lsd/v1/create-linemask-from-vald-linelist-2-drs.py   -> step 'mask'
  master/lsd_clean_input.py                             -> step 'inputs'
  pylsd <cfg>  (~/research/pyLSD)                       -> step 'run'
  master/lsd_v2_plot.py                                 -> step 'collect'

Paths are relative to this folder (analysis/lsd/).
Input : ../../data/reduced/{set}/cr2res_obs_pol_demodulated.fits   CRIRES-POL-MF sets (V/I, N/I, I; vacuum, observatory frame)
        t2500g4.5.sel                                         VALD extract stellar, short format (MARCS 2500 K, log g 4.5)
        pylsd                                                 ~/research/pyLSD, installed as a uv tool (editable)
Output: {target}/masks/{sel}_atmo.fits, _I.lin, _Zeeman.lin    line masks over the setting's range
        telluric/skycalc_am{X}_pwv{Y}_{wmin}-{wmax}.fits       SkyCalc transmission at R = 50 000, fetched once
        {target}/{set}/{A,B}/stokes{I,V,N}.ascii               wavelength [A, vacuum, stellar rest frame], value, sigma
        {target}/{set}/{A,B}/stokes{I,V,N}.cfg                 iLSD-format configurations
        {target}/{set}/{A,B}/stokes{I,V,N}.{lsd,mod,wln}, .pylsd.log   pyLSD outputs
        {target}/{set}/qc_segments.txt, set_info.json          per-segment decisions; MJD and BERV per nod
        {target}/summary.txt              I depth, B_l, N_l and FAPs per set (A, B, A+B) and for all sets
        {target}/lsd_IVN.{png,pdf}        A+B profiles of each set and of all sets

Departures from the HIP 67522 recipe:
  - Mask: the setting's range, same element list (H, He, Na, K, Ca), but matched exactly (the original
    matches substrings, so 'H' there also drops Hf and Ho). For LP 944-20, keeping K I (--exclude H,He)
    puts the pressure-broadened K I wings past +-150 km/s and B_l does not converge with the window.
  - Tellurics: a SkyCalc transmission per set instead of the vipere model, at the set's highest airmass
    and IWV over its raw frames (rawhdr/), rounded up to 0.1 and to the SkyCalc PWV grid, smoothed to
    R = 50 000 (0.4" slit) and divided by its local continuum, so lines deeper than 5% are masked.
    Tellurics are masked, not corrected: shallower lines stay in I (V/I and N/I do not depend on them).
  - MIN_SNR = 20 instead of 100; no orders flagged a priori; Paschen beta and Brackett gamma masked.
  - --vipere (output {target}_vipere): I divided by the vipere telluric model of tell_vipere.py, only
    cores below 50% transmission masked; uses the sets that have ../../data/vipere/{set}/tell_{A,B}.fits.
    Segments that fail qc_vipere.py for a nod (../../data/vipere/{set}/qc_{nod}.txt) get the SkyCalc mask
    instead.
  - --full (output {target}_full): the full spectrum, for the best V sensitivity. No telluric mask
    and no segment dropped for tellurics or S/N (V/I and N/I do not depend on tellurics, and the errors
    weight the poor pixels); only spikes, V/N outliers, Pa beta/Br gamma and corrupted segments go.
  - Velocity grid -201.6..201.6 km/s in 1.8 km/s steps; B_l, N_l and FAPs over the target's window around its
    line centre, or around the I centroid if it has none. LP 944-20: +-60 km/s around +1.0 km/s, where the mean V is
    antisymmetric and the FeH lines are centred (../zdi/rest_frame.py): the frame and the fitted window of its ZDI,
    which V fills. Blends move the I centroid to +7.1 km/s. Until 2026-12-29 the window was +-80 km/s around the I
    centroid; its bins beyond 60 km/s from +1.0 km/s carry no V signal, but the first moment weights their noise by
    the largest lever arms. The narrower window gives +239 +- 14 G for all sets (was +254 +- 21 G), 4 definite and
    5 marginal detections in the 20 nods (was 2 and 4), and B_l > 3 sigma in 15 nods (was 7); B_l is lower because
    the wings of V beyond 60 km/s are left out.
  - LP 944-20 (J1228 through the 0.4" slit, R ~ 50 000): 3 km/s steps (Nyquist at 6 km/s resolution) and no
    regularisation (--vstep / --regularization override the target's values). The recipe's 1.8 km/s with a
    Tikhonov regularisation of 1 correlates neighbouring bins: their formal errors exceed the scatter (chi2_r
    0.6 outside the line) while the first-moment errors, which ignore the correlations, came out 1.8x too small
    (N_l of the 20 nods: chi2 48 for 20). Unregularised at 3 km/s: chi2_r 1.0 outside the line, N_l chi2 15/20.
  - B_l and N_l: I, V and N are divided by Ic_LSD, the continuum of the LSD I profile (the median of I at
    |v - vc| > CONT_V), as specpolFlow's calc_bz(norm='auto'), and vc is the centroid of max(1 - I/Ic_LSD, 0). The HIP 67522
    recipe divides by 1. For a late-M dwarf the LSD continuum sits ~4% below 1 (molecular lines and noise between the
    mask lines lie below the upper envelope), and that pedestal entered the equivalent width: for LP 944-20 it was
    60% of int(1 - I) over +-80 km/s and B_l came out 2.7x low. The plotted profiles are divided by Ic_LSD too.
    pyLSD instead of jLSD (same configuration files and outputs, ~30x faster).
Kept from it: per-segment cleaning, I renormalised by an upper-envelope cubic, V and N medians removed,
errors rescaled so that N/sigma_N has unit robust scatter, line 5 of the cfg = 1 (iLSD, jLSD and pyLSD
read it as a Tikhonov regularisation of 1 x the mean diagonal, as in the HIP 67522 runs).

Usage: uv run lsd_bd.py [--target all|LP944-20|LSRJ1835|SIMP0136] [--sel t2500g4.5.sel]
                        [--steps mask,inputs,run,collect] [--jobs 8] [--exclude H,He,Na,K,Ca]
                        [--window KMS] [--centre KMS] [--out DIR] [--sets GLOB] [--vstep KMS] [--regularization R]
e.g.   uv run lsd_bd.py                                                         (all targets)
       uv run lsd_bd.py --target LP944-20 --exclude H,He --out LP944-20_withK       (keep K I, Ca I)
       uv run lsd_bd.py --target LP944-20 --steps collect --window 100          (only recompute B_l etc.)
       uv run lsd_bd.py --full                                                  (full spectrum, all targets)
"""
import argparse
import glob
import json
import os
import re
import subprocess
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))           # analysis/lsd: these scripts and the LSD runs
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DATA = os.path.join(ROOT, 'data', 'reduced')                 # CRIRES-POL-MF sets
VIPERE_DIR = os.path.join(ROOT, 'data', 'vipere')            # tell_vipere.py outputs
OUT = HERE
LSD_CMD = 'pylsd'                       # ~/research/pyLSD; drop-in for iLSD/jLSD config files
C = 299792.458

# targets: set directories in data/, radial velocity (SIMBAD, km/s), half-width of the B_l window (km/s) and its
# centre (km/s; without one, the centroid of I);
# LSD velocity step (km/s) and regularisation where they differ from VSTEP and REGULARIZATION
TARGETS = {
    'LP944-20': dict(sets='LP_944-20_J1228_*', rv=7.43, window=60.0, centre=1.0, vstep=3.0, regularization=0.0),
    'LSRJ1835': dict(sets='LSR_J1835+3259_K2166_*', rv=8.4, window=90.0),
    'SIMP0136': dict(sets='SIMP_J013656.5+093347.3_K2166_*', rv=11.5, window=90.0),
}
RV_STAR = None                          # km/s, set per target in run_target()
FULL = False                            # --full: no telluric mask, no segment dropped for tellurics or S/N
VIPERE = False                          # --vipere: divide I by vipere's telluric model (../../data/vipere/{set}/tell_{nod}.fits)
VIPERE_TMIN = 0.5                       # --vipere: mask only telluric cores below this transmission
SKY_WMIN = SKY_WMAX = None              # nm, SkyCalc range: the data coverage, set per target

# mask, as create-linemask-from-vald-linelist-2-drs.py
WMIN = WMAX = None                      # A, vacuum: the data coverage +- 30 A, set per target
MIN_DEPTH, MIN_GEFF = 0.02, 0.0
MAX_DEPTH = np.inf                      # lsd_spirou.py --depth-max (disjoint depth bins)
EXCLUDE_ELEMENTS = ('H', 'He', 'Na', 'K', 'Ca')   # as the HIP 67522 masks

# cleaning, as lsd_clean_input.py
TELL_MIN, TELL_GROW = 0.95, 4
R_INSTR = 50000
SPIKE_WIN, SPIKE_SIG, SPIKE_GROW = 25, 5.0, 2
POL_SIG = 5.0
MIN_KEEP, MIN_SNR = 0.5, 20.0
MAX_ERR_SCALE = 5.0
VN_MAX = 1.5
EXCLUDE_LINES = [(12821.59, 200.0), (21661.2, 200.0)]   # Paschen beta, Brackett gamma: vacuum A, half-width km/s

# LSD configuration (defaults; per target in TARGETS, or --vstep and --regularization)
VSTEP = 1.8                              # km/s
VRANGE = '-201.6, 201.6, 1.8,'           # a whole number of steps, so the grid is symmetric and has v = 0
REGULARIZATION = 1

# collect, as lsd_v2_plot.py
LINE_HALF = None                         # km/s, half-width of the line region for B_l, N_l and FAPs (per target)
LINE_CENTRE = None                       # km/s, its centre and that of the first moments (per target; None: vc)
CONT_V = 100.0                           # km/s, the I centroid is taken over |v| <= CONT_V

TELL_DIR = os.path.join(HERE, 'telluric')   # SkyCalc cache, shared by all output directories
SKYCALC_API = 'https://etimecalret-002.eso.org/observing/etc/api/skycalc'
SKYCALC_TMP = 'https://etimecalret-002.eso.org/observing/etc/tmp'
SKYCALC_RES = 200000
PWV_GRID = (0.05, 0.1, 0.25, 0.5, 1.0, 1.5, 2.5, 3.5, 5.0, 7.5, 10.0, 20.0, 30.0)


def robust_std(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if x.size else np.nan


def air2vac(w_air):
    s = 1e4 / w_air
    n = (1. + 0.00008336624212083 + 0.02408926869968 / (130.1065924522 - s ** 2)
         + 0.0001599740894897 / (38.92568793293 - s ** 2))
    return w_air * n


# ---------------------------------------------------------------- mask

def mask_paths(sel):
    base = os.path.join(OUT, 'masks', os.path.basename(sel) + '_atmo')
    return base + '.fits', base + '_I.lin', base + '_Zeeman.lin'


def build_mask(sel):
    with open(sel, errors='replace') as f:
        nlin = int(f.readline().replace(' ', '').split(',')[2])
        f.readline()
        f.readline()
        rows = [f.readline().strip().replace(' ', '').replace("'", '').split(',') for _ in range(nlin)]
        tail = f.read()
    model = re.search(r"[ps](\d+)_g([+-]?[\d.]+)_\S*\.krz", tail)
    teff, logg = (float(model.group(1)), float(model.group(2))) if model else (np.nan, np.nan)

    species = np.array([r[0] for r in rows])
    wave = air2vac(np.array([float(r[1]) for r in rows]))
    lande = np.array([float(r[8]) for r in rows])
    depth = np.array([float(r[9]) for r in rows])
    element = np.array([re.sub(r'\d+$', '', s) for s in species])
    molecule = np.array([sum(c.isupper() for c in s) > 1 for s in species])
    keep = ((wave >= WMIN) & (wave <= WMAX) & (lande != 99) & (lande >= MIN_GEFF) & (depth > MIN_DEPTH) & (depth <= MAX_DEPTH)
            & ~molecule & ~np.isin(element, EXCLUDE_ELEMENTS))
    sp, w, g, d = species[keep], wave[keep], lande[keep], depth[keep]
    w_i = d / d.mean()
    w_z = d * w * g / (d.mean() * w.mean() * g.mean())

    f_fits, f_i, f_z = mask_paths(sel)
    os.makedirs(os.path.dirname(f_fits), exist_ok=True)
    hdr = fits.Header()
    hdr['TEFF'] = (teff, 'Effective T of the stellar model')
    hdr['LOG_G'] = (logg, 'Log g')
    hdr['METAL'] = (0.0, 'Metallicity')
    hdr['SOURCE'] = (os.path.basename(sel), 'Name of source file')
    cols = [fits.Column(name='Wavelength', format='D', unit='nm', array=w / 10.0),
            fits.Column(name='Atomic Species', format='7A', unit='Z', array=sp),
            fits.Column(name='Depresion', format='D', unit='continuum', array=d),
            fits.Column(name='Lande g_eff', format='D', unit='', array=g),
            fits.Column(name='Use it Flag', format='D', unit='', array=np.ones(len(d)))]
    fits.HDUList([fits.PrimaryHDU(header=hdr), fits.BinTableHDU.from_columns(cols)]).writeto(f_fits, overwrite=True)
    np.savetxt(f_i, np.stack((w, w_i)).T, fmt='    %.6f   %.10f')
    np.savetxt(f_z, np.stack((w, w_z)).T, fmt='    %.6f   %.10f')

    counts = dict(zip(*np.unique(sp, return_counts=True)))
    print(f'mask from {os.path.basename(sel)} (Teff {teff:.0f} K, log g {logg}): {len(d)} lines, '
          f'<depth> = {d.mean():.3f}, <g_eff> = {g.mean():.3f}, <lambda> = {w.mean() / 10:.1f} nm')
    print('   ' + ', '.join(f'{k} {v}' for k, v in sorted(counts.items(), key=lambda kv: -kv[1])))


def mask_lambda0_g0(sel):
    tab = fits.getdata(mask_paths(sel)[0], 1)
    return np.mean(tab['Wavelength']), np.mean(tab['Lande g_eff'])     # nm, -


# ---------------------------------------------------------------- inputs

def set_files(pattern):
    return sorted(glob.glob(os.path.join(DATA, pattern, 'cr2res_obs_pol_demodulated.fits')))


def set_conditions(fn):
    """Highest airmass and IWV over the raw frames of a set (rawhdr/), else from the product header."""
    raw = sorted(glob.glob(os.path.join(os.path.dirname(fn), 'rawhdr', '*.fits')))
    hdrs = [fits.getheader(f) for f in raw] or [fits.getheader(fn)]
    airmass = max(max(h['ESO TEL AIRM START'], h['ESO TEL AIRM END']) for h in hdrs)
    iwv = max(h['ESO TEL AMBI IWV START'] for h in hdrs)
    return airmass, iwv


def telluric(airmass, iwv):
    """SkyCalc transmission (A, vacuum, observatory frame) at the airmass rounded up to 0.1 and the next
    PWV grid value at or above the IWV."""
    airmass = np.ceil(round(airmass * 10, 6)) / 10
    pwv = min(p for p in PWV_GRID if p >= iwv)
    fn = os.path.join(TELL_DIR, f'skycalc_am{airmass:.1f}_pwv{pwv}_{SKY_WMIN:.0f}-{SKY_WMAX:.0f}.fits')
    if not os.path.exists(fn):
        os.makedirs(os.path.dirname(fn), exist_ok=True)
        p = {"airmass": float(airmass), "pwv_mode": "pwv", "season": 0, "time": 0, "pwv": pwv, "msolflux": 130.0,
             "incl_moon": "Y", "moon_sun_sep": 90.0, "moon_target_sep": 45.0, "moon_alt": 45.0, "moon_earth_dist": 1.0,
             "incl_starlight": "Y", "incl_zodiacal": "Y", "ecl_lon": 135.0, "ecl_lat": 90.0, "incl_loweratm": "Y",
             "incl_upperatm": "Y", "incl_airglow": "Y", "incl_therm": "N", "therm_t1": 0.0, "therm_e1": 0.0,
             "therm_t2": 0.0, "therm_e2": 0.0, "therm_t3": 0.0, "therm_e3": 0.0, "vacair": "vac",
             "wmin": float(SKY_WMIN), "wmax": float(SKY_WMAX), "wgrid_mode": "fixed_spectral_resolution", "wdelta": 0.1,
             "wres": SKYCALC_RES, "lsf_type": "none", "lsf_gauss_fwhm": 5.0, "lsf_boxcar_fwhm": 5.0,
             "observatory": "paranal"}
        req = urllib.request.Request(SKYCALC_API, data=json.dumps(p).encode(), headers={'Content-Type': 'application/json'})
        d = json.loads(urllib.request.urlopen(req, timeout=300).read())
        if d.get('status') != 'success':
            raise RuntimeError(f'SkyCalc failed: {d}')
        tmp = fn + '.part'
        urllib.request.urlretrieve(f"{SKYCALC_TMP}/{d['tmpdir']}/skytable.fits", tmp)
        t = fits.getdata(tmp)
        lam, tr = np.array(t['lam'], float), np.array(t['trans'], float)
        os.remove(tmp)
        # the grid is uniform in log(lambda) with step 1/SKYCALC_RES: smooth to the instrument resolution
        from scipy.ndimage import gaussian_filter1d
        tr = gaussian_filter1d(tr, SKYCALC_RES / R_INSTR / 2.3548)
        hdr = fits.Header()
        hdr['AIRMASS'], hdr['PWV'], hdr['RES'] = airmass, pwv, R_INSTR
        fits.BinTableHDU.from_columns([fits.Column(name='lam', format='D', unit='nm', array=lam),
                                       fits.Column(name='trans', format='D', array=tr)], header=hdr).writeto(fn)
        print(f'SkyCalc transmission (airmass {airmass:.1f}, PWV {pwv} mm) -> {fn}')
    t = fits.getdata(fn)
    lam, tr = np.array(t['lam'], float), np.array(t['trans'], float)
    # line transmission: divide out the smooth extinction (Rayleigh, aerosols; ~2% in J) with a running
    # maximum over ~480 km/s (2 nm in J), so that TELL_MIN cuts on line depth as with the vipere model of HIP 67522
    from scipy.ndimage import maximum_filter1d
    tr = tr / maximum_filter1d(tr, int(SKYCALC_RES * 2.0 / 1250.0) | 1)
    return lam * 10.0, tr


def berv_kms(hdr, mjd):
    import astropy.units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    loc = EarthLocation.from_geodetic(lon=hdr['ESO TEL GEOLON'] * u.deg, lat=hdr['ESO TEL GEOLAT'] * u.deg,
                                      height=hdr['ESO TEL GEOELEV'] * u.m)
    corr = SkyCoord(hdr['RA'] * u.deg, hdr['DEC'] * u.deg).radial_velocity_correction(
        kind='barycentric', obstime=Time(mjd, format='mjd', scale='utc'), location=loc)
    return corr.to(u.km / u.s).value


def upper_envelope(w, y, good, deg=3, niter=15):
    x = (w - w.mean()) / np.ptp(w)
    m = good.copy()
    for _ in range(niter):
        c = np.polyfit(x[m], y[m], deg)
        r = y - np.polyval(c, x)
        s = robust_std(r[m])
        m = good & (r > -1.0 * s) & (r < 3.0 * s)
    return np.polyval(c, x)


def write_inputs(fn, sel):
    from scipy.interpolate import interp1d
    from scipy.ndimage import binary_dilation, median_filter

    name = os.path.basename(os.path.dirname(fn))
    setdir = os.path.join(OUT, name)
    with fits.open(fn) as h:
        hdr = h[0].header.copy()
        t = h[1].data
        cols = {c: np.array(t[c], float) for c in t.columns.names if not c[-1].isdigit()}
    _, f_i, f_z = mask_paths(sel)
    airmass, iwv = set_conditions(fn)
    vtell, vflag = {}, {}
    if VIPERE:
        for nod in 'AB':
            tv = fits.getdata(os.path.join(VIPERE_DIR, name, f'tell_{nod}.fits'), 1)
            assert len(tv) == len(cols['DET']), 'vipere table does not match the set rows'
            vtell[nod] = np.array(tv['TELL'], float)
            # segments that fail qc_vipere.py fall back to the SkyCalc mask
            qcf = os.path.join(VIPERE_DIR, name, f'qc_{nod}.txt')
            vflag[nod] = {l.split()[0] for l in open(qcf) if not l.startswith('#') and l.split()[-1] != 'ok'} \
                if os.path.exists(qcf) else set()
    if FULL and not VIPERE:
        tell_at = np.ones_like
    else:
        tell = telluric(airmass, iwv)
        tell_at = interp1d(tell[0], tell[1], bounds_error=False, fill_value=1.0)

    qc = [f'# {name}: LSD input per segment. kept = fraction of pixels used; drop reason if any.',
          (f'# tellurics: I divided by the vipere model, cores below {VIPERE_TMIN} masked; segments failing '
           f'qc_vipere.py: SkyCalc mask (airmass {airmass:.2f}, IWV {iwv:.2f} mm)' if VIPERE else
           '# full spectrum (--full): no telluric mask, no segment dropped for tellurics or S/N' if FULL else
           f'# tellurics: SkyCalc for airmass {airmass:.2f} and IWV {iwv:.2f} mm (highest over the raw frames)'),
          '# nod seg   lam_min   lam_max    S/N  tell  spike  pol  excl  kept  err_scale  status']
    info = {'set': name, 'object': hdr['OBJECT'], 'setting': hdr['ESO INS WLEN ID'], 'rv': RV_STAR,
            'dit': hdr['ESO DET SEQ1 DIT'], 'airmass_max': airmass,
            'iwv_max': iwv}
    segments = sorted(set(zip(cols['DET'].astype(int), cols['ORDER'].astype(int))),
                      key=lambda s: np.nanmedian(cols['WL_A'][(cols['DET'] == s[0]) & (cols['ORDER'] == s[1])]))
    for nod in 'AB':
        rundir = os.path.join(setdir, nod)
        os.makedirs(rundir, exist_ok=True)
        mjd = hdr[f'MJD_MEAN_{nod}']
        berv = berv_kms(hdr, mjd)
        shift = 1 + (berv - RV_STAR) / C                    # observed -> stellar rest frame
        out = {k: [] for k in 'wIVN'}
        err = {k: [] for k in 'IVN'}
        nused = 0
        for det, order in segments:
            lab = f'{det}-{order:02d}'
            m = (cols['DET'] == det) & (cols['ORDER'] == order)
            w = cols[f'WL_{nod}'][m] * 10.0                 # nm -> A (observatory frame, vacuum)
            cont = cols[f'CONTINUUM_{nod}'][m]
            inten, ei = cols[f'INTENS_{nod}'][m] / cont, cols[f'ERR_{nod}'][m] / cont
            use_vipere = VIPERE and f'{det}:{order:02d}' not in vflag[nod]
            if use_vipere:                                   # telluric-corrected I; V/I and N/I need nothing
                tv = np.where(np.isfinite(vtell[nod][m]) & (vtell[nod][m] > 0), vtell[nod][m], np.nan)
                inten, ei = inten / tv, ei / tv
            vi, evi = cols[f'STOKES_{nod}'][m], cols[f'ERR_STOKES_{nod}'][m]
            ni, eni = cols[f'NULL_{nod}'][m], cols[f'ERR_NULL_{nod}'][m]
            with np.errstate(invalid='ignore'):
                good = (np.isfinite(w) & np.isfinite(inten) & np.isfinite(vi) & np.isfinite(ni)
                        & (ei > 0) & (evi > 0) & (eni > 0) & (inten > 0))
            npix = good.sum()
            if npix < 50:
                qc.append(f'  {nod}  {lab}  {"":>8s}  {"":>8s}  {"":>5s}  {"":>4s}  {"":>5s}  {"":>4s}  {"":>4s}  '
                          f'{0:4.2f}  {np.nan:9.2f}  dropped: {npix} valid pixels')
                continue
            snr = np.nanmedian((inten / ei)[good])

            # telluric absorption (observatory frame): SkyCalc lines deeper than 1 - TELL_MIN, or vipere cores
            if use_vipere:
                bad_tell = binary_dilation(~(tv >= VIPERE_TMIN), iterations=TELL_GROW)
            else:
                bad_tell = binary_dilation(tell_at(w) < TELL_MIN, iterations=TELL_GROW)

            # features in I narrower than any stellar line: OH emission, hot and dead pixels
            filled = np.where(good & ~bad_tell, inten, np.nanmedian(inten[good]))
            z = (inten - median_filter(filled, size=SPIKE_WIN, mode='nearest')) / ei
            s = robust_std(z[good & ~bad_tell])
            bad_spike = binary_dilation(good & (np.abs(z) > SPIKE_SIG * s), iterations=SPIKE_GROW)

            # outliers in V and N
            zv, zn = (vi - np.nanmedian(vi[good])) / evi, (ni - np.nanmedian(ni[good])) / eni
            with np.errstate(invalid='ignore'):
                bad_pol = good & ((np.abs(zv) > POL_SIG * robust_std(zv[good]))
                                  | (np.abs(zn) > POL_SIG * robust_std(zn[good])))

            # broad lines, in the stellar rest frame
            ws = w * shift
            bad_excl = np.zeros_like(good)
            for lam0, hw in EXCLUDE_LINES:
                bad_excl |= np.abs((ws / lam0 - 1) * C) < hw

            keep = good & ~bad_tell & ~bad_spike & ~bad_pol & ~bad_excl
            frac = keep.sum() / max(npix, 1)
            status = 'used'
            if snr < MIN_SNR:
                status = f'dropped: S/N < {MIN_SNR:.0f}'
            elif frac < MIN_KEEP:
                status = f'dropped: kept < {MIN_KEEP:.0%}'

            scale = np.nan
            if status == 'used':
                inten_n = inten / upper_envelope(w, inten, keep)
                # saturated telluric cores, or a continuum fit gone wrong in a heavily absorbed segment
                keep = keep & np.isfinite(inten_n) & (inten_n > 0.05)
                ei_n = ei * inten_n / inten
                vic, nic = vi * inten_n, ni * inten_n                     # V/Ic, N/Ic
                vic -= np.median(vic[keep])
                nic -= np.median(nic[keep])
                evic, enic = evi * inten_n, eni * inten_n
                scale = max(1.0, robust_std((nic / enic)[keep]))          # null -> unit scatter
                if scale > MAX_ERR_SCALE:
                    status = f'dropped: err scale > {MAX_ERR_SCALE:.0f}'
            if status == 'used':
                vn = robust_std((vic / evic)[keep]) / robust_std((nic / enic)[keep])
                if not 1 / VN_MAX < vn < VN_MAX:
                    status = f'dropped: V/N scatter {vn:.1f}'
            if status == 'used':
                nused += 1
                out['w'].append(ws[keep])
                out['I'].append(inten_n[keep])
                out['V'].append(vic[keep])
                out['N'].append(nic[keep])
                err['I'].append(scale * ei_n[keep])
                err['V'].append(scale * evic[keep])
                err['N'].append(scale * enic[keep])
            f = lambda b: (b & good).sum() / max(npix, 1)
            qc.append(f'  {nod}  {lab}  {np.nanmin(w):8.1f}  {np.nanmax(w):8.1f}  {snr:5.0f}  '
                      f'{f(bad_tell):4.2f}  {f(bad_spike):5.2f}  {f(bad_pol):4.2f}  {f(bad_excl):4.2f}  '
                      f'{frac:4.2f}  {scale:9.2f}  {status}'
                      + ((' (vipere)' if use_vipere else ' (skycalc)') if VIPERE else ''))

        wl = np.concatenate(out['w'])
        order = np.argsort(wl)
        for k in 'IVN':
            data = np.stack([wl[order], np.concatenate(out[k])[order], np.concatenate(err[k])[order]]).T
            np.savetxt(os.path.join(rundir, f'stokes{k}.ascii'), data, fmt='%.6f %.8e %.8e')
            lin = os.path.relpath(f_i if k == 'I' else f_z, rundir)
            with open(os.path.join(rundir, f'stokes{k}.cfg'), 'w') as fh:
                fh.write(f"'stokes{k}.ascii'\t\t\tobserved spectrum\n'{lin}'\t\t\tline list\n"
                         f"{VRANGE}\t\t\tminimum and maximum velocity, step\n"
                         f"{0 if k == 'I' else 1}\t\t\t1 for polarization spectra, 0 for intensity\n"
                         f"{REGULARIZATION:g}\n")
        info[nod] = {'mjd': mjd, 'berv': berv, 'pixels': int(len(wl)), 'segments': nused}
        print(f'{name} nod {nod}: BERV {berv:+6.2f} km/s, {len(wl)} pixels from {nused}/{len(segments)} segments')

    with open(os.path.join(setdir, 'qc_segments.txt'), 'w') as fh:
        fh.write('\n'.join(qc) + '\n')
    with open(os.path.join(setdir, 'set_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)


# ---------------------------------------------------------------- run

def run_lsd(cfgs, jobs):
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')

    def one(cfg):
        rundir, name = os.path.split(cfg)
        with open(os.path.join(rundir, name.replace('.cfg', '.pylsd.log')), 'w') as fh:
            r = subprocess.run([LSD_CMD, name], cwd=rundir, stdout=fh, stderr=subprocess.STDOUT, env=env)
        return cfg, r.returncode

    failed = []
    with ThreadPoolExecutor(jobs) as ex:
        for cfg, rc in ex.map(one, cfgs):
            if rc:
                failed.append(cfg)
    print(f'pyLSD: {len(cfgs) - len(failed)}/{len(cfgs)} runs done')
    for cfg in failed:
        print(f'   FAILED: {cfg} (see its .pylsd.log)')


# ---------------------------------------------------------------- collect

def load_lsd(path):
    a = np.loadtxt(path, skiprows=1)
    return a[:, 0], a[:, 1], a[:, 2]


def combine(profiles):
    """Inverse-variance combination of {'I','V','N': (y, e)} profiles on the same velocity grid."""
    out = {}
    for k in 'IVN':
        y = np.array([p[k][0] for p in profiles])
        wt = 1 / np.array([p[k][1] for p in profiles]) ** 2
        out[k] = ((y * wt).sum(0) / wt.sum(0), 1 / np.sqrt(wt.sum(0)))
    return out


def lsd_continuum(v, I):
    """Continuum of an LSD Stokes I profile: the median of I at |v - vc0| > CONT_V, with vc0 the centroid of 1 - I
    over |v| <= CONT_V. Returns (Ic_LSD, vc0)."""
    inner = np.abs(v) <= CONT_V
    d0 = 1 - I
    vc0 = np.sum(v * d0 * inner) / np.sum(d0 * inner)
    return np.median(I[np.abs(v - vc0) > CONT_V]), vc0


def normalised(v, p):
    """The I, V and N profiles divided by the LSD continuum of I."""
    ic, _ = lsd_continuum(v, p['I'][0])
    return {k: (p[k][0] / ic, p[k][1] / ic) for k in 'IVN'}


def stats(v, p, lam0, g0):
    """B_l, N_l (first moments about v0), FAPs and centroid vc of one set of I, V, N profiles, all divided by Ic_LSD.
    The line region is |v - v0| < LINE_HALF, with v0 = LINE_CENTRE, or vc if there is none."""
    from scipy.stats import chi2
    ic, vc0 = lsd_continuum(v, p['I'][0])
    p = normalised(v, p)
    I, eI = p['I']
    depth = 1 - I
    # centroid of the positive part: noise below the continuum would otherwise move it off a weak or absent line
    wgt = np.clip(depth, 0, None) * (np.abs(v) <= CONT_V)
    vc = np.sum(v * wgt) / np.sum(wgt) if np.sum(wgt) > 0 else vc0
    v0 = vc if LINE_CENTRE is None else LINE_CENTRE
    line = np.abs(v - v0) < LINE_HALF
    dv = np.gradient(v)
    ew = np.sum(depth * dv * line)
    k = 2.14e11 / (lam0 * g0 * C * ew) if ew > 0 else np.nan        # no line in I: no B_l
    res = {'depth': depth[line].max(), 'vc': vc, 'v0': v0, 'ic': ic, 'ew': ew, 'sigV': np.median(p['V'][1][line])}
    for lab in 'VN':
        y, e = p[lab]
        res[f'{lab}_l'] = -k * np.sum((v - v0) * y * dv * line)
        res[f'e{lab}_l'] = k * np.sqrt(np.sum(((v - v0) * e * dv * line) ** 2))
        c_in = np.sum((y[line] / e[line]) ** 2)
        res[f'fap_{lab}'] = chi2.sf(c_in, line.sum())
        res[f'chi_out_{lab}'] = np.sum((y[~line] / e[~line]) ** 2) / (~line).sum()
    res['det'] = 'DD' if res['fap_V'] < 1e-5 else ('MD' if res['fap_V'] < 1e-3 else 'ND')
    return res


def collect(sel, names):
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    lam0, g0 = mask_lambda0_g0(sel)
    sets = []
    for name in names:
        setdir = os.path.join(OUT, name)
        if not os.path.exists(os.path.join(setdir, 'set_info.json')):
            print(f'{name}: no LSD inputs, skipped')
            continue
        with open(os.path.join(setdir, 'set_info.json')) as fh:
            info = json.load(fh)
        prof, nlines = {}, {}
        for nod in 'AB':
            files = [os.path.join(setdir, nod, f'stokes{k}.lsd') for k in 'IVN']
            if not all(os.path.exists(f) for f in files):
                break
            v, dep, edep = load_lsd(files[0])
            prof[nod] = {'I': (1 - dep, edep), 'V': load_lsd(files[1])[1:], 'N': load_lsd(files[2])[1:]}
            with open(os.path.join(setdir, nod, 'stokesV.pylsd.log')) as fh:
                mm = re.search(r'(\d+) lines are used', fh.read())
            nlines[nod] = int(mm.group(1)) if mm else -1
        if len(prof) < 2:
            print(f'{info["set"]}: incomplete LSD output, skipped')
            continue
        prof['A+B'] = combine([prof['A'], prof['B']])
        sets.append({'info': info, 'v': v, 'prof': prof, 'nlines': nlines})
    if not sets:
        raise SystemExit('nothing to collect: run the inputs and run steps first')
    v = sets[0]['v']
    allp = combine([s['prof']['A+B'] for s in sets])
    objname, setting = sets[0]['info']['object'], sets[0]['info'].get('setting', '')

    rows = [f'# LSD of {objname} ({setting}), mask {os.path.basename(sel)} without {",".join(EXCLUDE_ELEMENTS)}: '
            f'lambda0 = {lam0:.1f} nm, g0 = {g0:.3f}; '
            f'line region |v - v0| < {LINE_HALF:.0f} km/s, '
            + ('v0 = vc' if LINE_CENTRE is None else f'v0 = {LINE_CENTRE:+.1f} km/s'),
            '# B_l, N_l in G from the first moment about v0 (Rees & Semel 1979); FAP from chi2 of V (N) in the line region;',
            '# det: DD FAP < 1e-5, MD 1e-5..1e-3, ND otherwise (Donati et al. 1997). chi_out: reduced chi2 outside the line.',
            '# sigV: median error of the LSD V profile per 1.8 km/s bin in the line region, in 1e-4 Ic.',
            f'# I, V, N divided by Ic_LSD, the median of the LSD I profile at |v - vc| > {CONT_V:.0f} km/s (specpolFlow '
            f'calc_bz norm=auto); depth = max(1 - I/Ic_LSD); vc = centroid of max(1 - I/Ic_LSD, 0); Ic = the {CONT_V:.0f} km/s continuum.',
            f'{"set":34s} {"nod":3s} {"MJD":>11s} {"BERV":>6s} {"lines":>5s} {"depth":>5s} {"vc":>5s} '
            f'{"B_l":>7s} {"err":>5s} {"N_l":>7s} {"err":>5s} {"FAP_V":>8s} {"FAP_N":>8s} {"chiV":>5s} {"chiN":>5s} det '
            f'{"sigV(1e-4)":>10s} {"Ic":>6s}']
    for s in sets:
        info = s['info']
        for nod in ('A', 'B', 'A+B'):
            r = stats(v, s['prof'][nod], lam0, g0)
            mjd = info[nod]['mjd'] if nod in info else 0.5 * (info['A']['mjd'] + info['B']['mjd'])
            berv = info[nod]['berv'] if nod in info else 0.5 * (info['A']['berv'] + info['B']['berv'])
            nl = s['nlines'].get(nod, -1)
            rows.append(f'{info["set"]:34s} {nod:3s} {mjd:11.5f} {berv:+6.2f} {nl:5d} {r["depth"]:5.3f} {r["vc"]:+5.1f} '
                        f'{r["V_l"]:+7.1f} {r["eV_l"]:5.1f} {r["N_l"]:+7.1f} {r["eN_l"]:5.1f} {r["fap_V"]:8.1e} '
                        f'{r["fap_N"]:8.1e} {r["chi_out_V"]:5.2f} {r["chi_out_N"]:5.2f} {r["det"]}  {r["sigV"] * 1e4:9.2f} '
                        f'{r["ic"]:6.4f}')
            if nod == 'A+B':
                s['stats'] = r
    r = stats(v, allp, lam0, g0)
    rows.append(f'{"all sets":34s} {"A+B":3s} {"":>11s} {"":>6s} {"":>5s} {r["depth"]:5.3f} {r["vc"]:+5.1f} '
                f'{r["V_l"]:+7.1f} {r["eV_l"]:5.1f} {r["N_l"]:+7.1f} {r["eN_l"]:5.1f} {r["fap_V"]:8.1e} '
                f'{r["fap_N"]:8.1e} {r["chi_out_V"]:5.2f} {r["chi_out_N"]:5.2f} {r["det"]}  {r["sigV"] * 1e4:9.2f} '
                f'{r["ic"]:6.4f}')
    with open(os.path.join(OUT, 'summary.txt'), 'w') as fh:
        fh.write('\n'.join(rows) + '\n')
    print('\n'.join(rows))

    # figure: A+B profiles of each set, then all sets
    plt.rcParams['pdf.fonttype'] = 42
    font_manager.fontManager.ttflist = [f for f in font_manager.fontManager.ttflist
                                        if not (f.name == 'FreeSans' and f.fname.endswith('.otf'))]
    plt.rcParams.update({'font.family': 'FreeSans', 'mathtext.fontset': 'custom', 'mathtext.rm': 'FreeSans',
                         'mathtext.it': 'FreeSans:italic', 'font.size': 7})
    def label(name):
        ts = re.search(r'\d{8}T\d{6}', name).group(0)             # e.g. 20251123T004322
        return f'{ts[:4]}-{ts[4:6]}-{ts[6:8]} {ts[9:11]}:{ts[11:13]}'
    panels = [(label(s['info']['set']), normalised(v, s['prof']['A+B']), s['stats']) for s in sets]
    panels.append(('all sets', normalised(v, allp), r))
    err_med = np.median(np.concatenate([p[1]['V'][1] for p in panels[:-1]]))
    ex = int(np.floor(np.log10(err_med)))
    sc = 10.0 ** -ex
    fig, ax = plt.subplots(len(panels), 3, figsize=(7.1, 0.75 * len(panels) + 0.6), sharex=True,
                           layout='constrained')
    for i, (lab, p, st) in enumerate(panels):
        for j, k in enumerate('IVN'):
            y, e = p[k]
            f = 1 if k == 'I' else sc
            a = ax[i, j]
            a.fill_between(v, (y - e) * f, (y + e) * f, color='#86b6ef', lw=0)
            a.plot(v, y * f, color='#104281', lw=0.7)
            a.axvspan(st['v0'] - LINE_HALF, st['v0'] + LINE_HALF, color='0.94', lw=0, zorder=0)
            if k != 'I':
                a.axhline(0, color='0.5', lw=0.4)
        ax[i, 0].set_ylabel(lab, fontsize=6)
        ax[i, 1].text(0.01, 0.95, f'$B_\\ell$ = {st["V_l"]:+.0f} ± {st["eV_l"]:.0f} G, FAP {st["fap_V"]:.0e}',
                      transform=ax[i, 1].transAxes, va='top', fontsize=5.5)
        ax[i, 2].text(0.01, 0.95, f'$N_\\ell$ = {st["N_l"]:+.0f} ± {st["eN_l"]:.0f} G, FAP {st["fap_N"]:.0e}',
                      transform=ax[i, 2].transAxes, va='top', fontsize=5.5)
    for j in (1, 2):
        lim = max(np.abs(ax[i, j].get_ylim()).max() for i in range(len(panels) - 1))
        for i in range(len(panels) - 1):
            ax[i, j].set_ylim(-lim, lim)
        lim = np.abs(ax[-1, j].get_ylim()).max()
        ax[-1, j].set_ylim(-lim, lim)
    ax[0, 0].set_title('Stokes I/I$_c$ (I$_c$: LSD continuum)', fontsize=7, loc='left')
    ax[0, 1].set_title(f'V/I$_c$ (×10$^{{{ex}}}$)', fontsize=7, loc='left')
    ax[0, 2].set_title(f'N/I$_c$ (×10$^{{{ex}}}$)', fontsize=7, loc='left')
    for j in range(3):
        ax[-1, j].set_xlabel('Velocity (km s$^{-1}$, stellar frame)')
    fig.suptitle(f'{objname}, CRIRES+ {setting}, A+B per set (UT start); mask {os.path.basename(sel)} '
                 f'without {",".join(EXCLUDE_ELEMENTS)}', fontsize=7)
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(OUT, f'lsd_IVN.{ext}'), dpi=200, bbox_inches='tight')
    print(f'wrote {OUT}/summary.txt and lsd_IVN.png/.pdf')


# ---------------------------------------------------------------- main

def data_range(files):
    """Wavelength coverage of the sets, in nm."""
    lo, hi = np.inf, -np.inf
    for fn in files:
        t = fits.getdata(fn, 1)
        for c in ('WL_A', 'WL_B'):
            lo, hi = min(lo, np.nanmin(t[c])), max(hi, np.nanmax(t[c]))
    return lo, hi


def run_target(key, args):
    global OUT, EXCLUDE_ELEMENTS, LINE_HALF, LINE_CENTRE, RV_STAR, WMIN, WMAX, SKY_WMIN, SKY_WMAX, FULL, MIN_KEEP, MIN_SNR, VIPERE
    global VRANGE, REGULARIZATION
    tgt = TARGETS[key]
    vstep = args.vstep if args.vstep is not None else tgt.get('vstep', VSTEP)
    n = int(201.6 / vstep + 1e-6)                        # whole steps within +-201.6 km/s, symmetric about v = 0
    VRANGE = f'{-n * vstep:.1f}, {n * vstep:.1f}, {vstep:g},'
    REGULARIZATION = args.regularization if args.regularization is not None else tgt.get('regularization', 1.0)
    FULL = args.full
    VIPERE = args.vipere
    if FULL:
        MIN_KEEP, MIN_SNR = 0.0, 0.0
    OUT = os.path.abspath(args.out) if args.out else os.path.join(
        HERE, key + ('_vipere' if VIPERE else '_full' if FULL else ''))
    LINE_HALF = args.window if args.window else tgt['window']
    LINE_CENTRE = args.centre if args.centre is not None else tgt.get('centre')
    RV_STAR = tgt['rv']
    EXCLUDE_ELEMENTS = tuple(x for x in args.exclude.split(',') if x)
    pattern = args.sets or tgt['sets']
    files = set_files(pattern)
    if VIPERE:                                           # only the sets vipere has corrected (both nods)
        files = [f for f in files if all(os.path.exists(os.path.join(
            VIPERE_DIR, os.path.basename(os.path.dirname(f)), f'tell_{n}.fits')) for n in 'AB')]
    names = [os.path.basename(os.path.dirname(f)) for f in files]
    around = 'the I centroid' if LINE_CENTRE is None else f'{LINE_CENTRE:+.1f} km/s'
    print(f'== {key}: {len(files)} sets matching {pattern}, RV {RV_STAR} km/s, window +-{LINE_HALF:.0f} km/s around '
          f'{around} -> {OUT}')
    if not files:
        return
    lo, hi = data_range(files)
    WMIN, WMAX = lo * 10 - 30.0, hi * 10 + 30.0
    SKY_WMIN, SKY_WMAX = np.floor((lo - 10) / 10) * 10, np.ceil((hi + 10) / 10) * 10
    steps = args.steps.split(',')
    sel = os.path.abspath(args.sel)
    if 'mask' in steps:
        build_mask(sel)
    if 'inputs' in steps:
        for fn in files:
            write_inputs(fn, sel)
    if 'run' in steps:
        cfgs = sorted(c for n in names for c in glob.glob(os.path.join(OUT, n, '[AB]', 'stokes[IVN].cfg')))
        run_lsd(cfgs, args.jobs)
    if 'collect' in steps:
        collect(sel, names)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--target', default='all', choices=list(TARGETS) + ['all'])
    ap.add_argument('--sel', default=os.path.join(HERE, 't2500g4.5.sel'), help='VALD extract-stellar list (short format)')
    ap.add_argument('--steps', default='mask,inputs,run,collect')
    ap.add_argument('--jobs', type=int, default=8, help='parallel pyLSD runs')
    ap.add_argument('--sets', default=None, help="glob of set directories in ../../data/reduced/ (default: the target's)")
    ap.add_argument('--exclude', default=','.join(EXCLUDE_ELEMENTS),
                    help='elements left out of the mask (default: the HIP 67522 list)')
    ap.add_argument('--out', default=None, help='output directory (default: {target}/ next to this script)')
    ap.add_argument('--full', action='store_true',
                    help='full spectrum for V sensitivity: no telluric mask, no segment dropped for tellurics or S/N')
    ap.add_argument('--vipere', action='store_true',
                    help='divide I by the vipere telluric model (tell_vipere.py) and mask only its deep cores')
    ap.add_argument('--window', type=float, default=None,
                    help="half-width (km/s) of the line region (default: the target's)")
    ap.add_argument('--centre', type=float, default=None,
                    help="centre (km/s) of the line region and of the first moments (default: the target's, else the "
                         "centroid of I)")
    ap.add_argument('--vstep', type=float, default=None,
                    help="LSD velocity step, km/s (default: the target's, else 1.8; the grid spans the whole steps "
                         "within +-201.6 km/s)")
    ap.add_argument('--regularization', type=float, default=None,
                    help="Tikhonov regularisation, line 5 of the pyLSD cfg (default: the target's, else 1: 1 x the "
                         "mean diagonal; 0: none)")
    args = ap.parse_args()
    keys = list(TARGETS) if args.target == 'all' else [args.target]
    if len(keys) > 1 and (args.out or args.sets):
        ap.error('--out and --sets need a single --target')
    for key in keys:
        run_target(key, args)


if __name__ == '__main__':
    main()
