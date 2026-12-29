#!/usr/bin/env python3
"""The LSD profiles of LP 944-20 for ZDI: per-nod profiles, rest frame, window and rotation cycles (for setup_lp944.py).

From the vipere-mode LSD run of the letter (../lsd/LP944-20_vipere/{set}/{A,B}/stokes{I,V,N}.lsd, lsd_bd.py --vipere:
3 km/s steps, no regularisation), and for FeH from the LSD of atomic and FeH lines together (../feh/lsd, same spectra,
grid and settings; feh_profile):
- normalisation: profiles are divided by Ic_LSD, the continuum of each profile's own LSD Stokes I
  (lsd_bd.lsd_continuum, as for B_l);
- rest frame: velocities minus VC = +1.0 km/s, the centre of the FeH lines (../feh) in the mean I (+0.9 to +1.15 km/s,
  with the binning) and V (+1.0 +- 0.5), and of the atomic lines in the mean V (+1.6 +- 1.0; rest_frame.py).
  The centroid of the combined atomic I (VC_I, +7.1 km/s, summary.txt), the rest frame until 2026-12-29, is moved
  to the red by blends;
- window: |v - VC| <= VWIN;
- rotation cycles E = (BJD_TDB - T0)/P with the ephemeris of ../lsd/phase_lp944.py (P = 3.8356 h, phase 0 at the
  middle of the first sequence, BJD 2461002.5490), from the raw headers of each nod's exposures.
"""
import glob
import json
import os
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time

HERE = os.path.dirname(os.path.abspath(__file__))
LSD = os.path.join(os.path.dirname(HERE), 'lsd')                               # analysis/lsd
FEH = os.path.join(os.path.dirname(HERE), 'feh')                               # analysis/feh
DATA = os.path.abspath(os.path.join(HERE, '..', '..', 'data', 'reduced'))     # CRIRES-POL-MF sets
sys.path.insert(0, LSD)
from lsd_bd import lsd_continuum  # noqa: E402,F401  (the B_l convention of lsd_bd.py; used by setup_lp944.py)

RUN = os.path.join(LSD, 'LP944-20_vipere')
EPHEM = json.load(open(os.path.join(RUN, 'phase', 'phases.json')))
P_DAYS = EPHEM['period_h'] / 24.0
T0 = EPHEM['T0_bjd_tdb']
MASK = fits.getdata(glob.glob(os.path.join(RUN, 'masks', '*_atmo.fits'))[0], 1)
LINE_CENTRE = float(np.mean(MASK['Wavelength']))     # nm, 1246.02 (lambda0 of the B_l normalisation)
SPECTRAL_R = 47000.0                                  # 0.4" slit, 6.8 px (letter)
VC_I = next(float(l.split()[4]) for l in open(os.path.join(RUN, 'summary.txt'))
            if l.startswith('all '))                  # km/s, centroid of the combined atomic I (summary.txt): +7.1
VC = 1.0                                              # km/s, rest frame: centre of the FeH lines and of V (rest_frame.py)
VWIN = 60.0                                           # km/s


def load(path):
    a = np.loadtxt(path, skiprows=1)
    return a[:, 0], a[:, 1], a[:, 2]


def nod_profile(setname, nod):
    """I (not depth), V and errors of one nod, raw (divided by the spectrum continuum)."""
    d = os.path.join(RUN, setname, nod)
    v, dep, edep = load(os.path.join(d, 'stokesI.lsd'))
    vv, V, eV = load(os.path.join(d, 'stokesV.lsd'))
    assert np.allclose(v, vv)
    return v, 1.0 - dep, edep, V, eV


def _lsd_feh():
    if FEH not in sys.path:
        sys.path.insert(0, FEH)
    import lsd_feh
    return lsd_feh


def feh_profile(setname, nod):
    """v, I (not depth), eI, V, eV, N, eN of the FeH profile of one nod, raw (divided by the spectrum continuum)."""
    v, p = _lsd_feh().profiles(f'{setname}/{nod}')
    return (v, *p[1]['I'], *p[1]['V'], *p[1]['N'])


def feh_reference():
    """lambda0 (nm) and g0 of the FeH mask, the normalisation of its LSD profiles."""
    return _lsd_feh().reference()[1]


def bjd(mjd_utc, hdr):
    loc = EarthLocation.from_geodetic(hdr['ESO TEL GEOLON'] * u.deg, hdr['ESO TEL GEOLAT'] * u.deg,
                                      hdr['ESO TEL GEOELEV'] * u.m)
    t = Time(mjd_utc, format='mjd', scale='utc', location=loc)
    return float((t.tdb + t.light_travel_time(SkyCoord(hdr['RA'] * u.deg, hdr['DEC'] * u.deg), 'barycentric')).jd)


def cycles(setname, nods):
    """Start and end of the exposures of the given nods, in rotation cycles."""
    frames = []
    for fn in sorted(glob.glob(os.path.join(DATA, setname, 'rawhdr', '*.fits'))):
        h = fits.getheader(fn)
        if h['ESO SEQ NODPOS'] in nods:
            frames.append((h['MJD-OBS'], h['MJD-OBS'] + h['EXPTIME'] / 86400.0, h))
    start = bjd(min(f[0] for f in frames), frames[0][2])
    end = bjd(max(f[1] for f in frames), frames[0][2])
    return (start - T0) / P_DAYS, (end - T0) / P_DAYS
