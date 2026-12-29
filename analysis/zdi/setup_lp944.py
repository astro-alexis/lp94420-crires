#!/usr/bin/env python3
"""LP 944-20 LSD profiles -> ZDIpy-UR input (Donati-format .lsd files) and config.

ZDIpy-UR here is the merged version of C. P. Folsom's ZDIpy (maximum entropy, Skilling & Bryan 1984) with the
Unno-Rachkovsky local profiles of his older Python-2 ZDI-UR, as of ~/research/RULup commit a5d2f87 (2026-01-12,
analysis/ZDIUR; later commits replaced the MEM fitter by Tikhonov / Levenberg-Marquardt and the folder was deleted
in 323ca0e). Restored unchanged into this folder (zdipy.py, core/, utils/, plot*.py).

Data (lsd_profiles.py):
- profiles: the 20 per-nod LSD profiles of the letter (vipere run, 3 km/s steps, no regularisation), I, V and N
  divided by Ic_LSD of each profile;
- rest frame: v - VC, the centre of the FeH lines and of the mean V of the atomic and FeH lines (+1.0 km/s,
  rest_frame.py; until 2026-12-29 the centroid of the combined I, +7.1 km/s, which blends move to the red); ZDIpy keeps |v| <= 60 km/s (velocity_start/end), 40 bins per profile;
- errors: one value per profile, the median error within +-60 km/s, divided by the S/N factor (default 0.935: the
  null profiles of the EDPS reduction have chi2_r = 1.144 with the formal errors, 1.000 with them x 1.07; those of
  the earlier cr2res v2.0.0 reduction needed 1.0, and its regularised 1.8 km/s profiles 1.26);
- phases: ZDIpy has no exposure smearing, so each nod is placed at the middle of its exposures (BJD_TDB), with the
  letter ephemeris (P = 3.8356 h, T0 = BJD 2461002.5490); the exposures of a nod span 0.09-0.13 cycle.
Line model: gauss_width = Doppler width 4.5 km/s and lorentz_width = damping 3.0 x 4.5 = 13.5 km/s (the widths of
the earlier zdipot map, see README.md), limb darkening 0.4, g 1.315, lambda0 1246.024 nm, R 47 000, and the line strength
kL = 17.191 fitted to the core of the mean I by calibrate_zdipy.py, with the line centre free (+5.43 km/s: the
blends move the I profile 4.4 km/s redward of the rest frame; chi2_r 2.4 over |v| <= 30 km/s). ZDIpy-UR has no
f_I (Stokes I always sees the full field; only V is fitted here) and f_V = 1.

Writes data/<set>_<nod>.lsd, data/mean.lsd, config_lp944.yaml (20 nods) and config_mean.yaml (the mean profile, no
fit: line-model check).

    python3 setup_lp944.py [--incl 55] [--lmax 5] [--rings 52] [--sn-scale 0.935] [--chi2 1.00]
"""
import argparse
import glob
import os
import sys

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lsd_profiles as S  # noqa: E402  (LSD profiles, ephemeris, rest frame, window and nod timing)

DATA = os.path.join(HERE, 'data')


def nod_ivn(setname, nod):
    d = os.path.join(S.RUN, setname, nod)
    v, I, eI, V, eV = S.nod_profile(setname, nod)
    vn, N, eN = S.load(os.path.join(d, 'stokesN.lsd'))
    assert np.allclose(v, vn)
    return v, I, eI, V, eV, N, eN


def combine(profs):
    v = profs[0][0]
    out = [v]
    for k in (1, 3, 5):
        y = np.array([p[k] for p in profs])
        w = 1 / np.array([p[k + 1] for p in profs]) ** 2
        out += [(y * w).sum(0) / w.sum(0), 1 / np.sqrt(w.sum(0))]
    return tuple(out)


def write_lsd(path, prof, header, sn_I, sn_V):
    v, I, eI, V, eV, N, eN = prof
    ic, _ = S.lsd_continuum(v, I)
    vr = v - S.VC
    k = np.abs(vr) <= S.VWIN
    sI, sV, sN = (np.median(e[k]) / ic / s for e, s in ((eI, sn_I), (eV, sn_V), (eN, sn_V)))
    cols = np.column_stack([vr, I / ic, np.full_like(v, sI), V / ic, np.full_like(v, sV), N / ic,
                            np.full_like(v, sN)])
    with open(path, 'w') as f:
        f.write(f'{header}\n{len(v)} 6\n')
        np.savetxt(f, cols, fmt='%9.3f %12.6e %12.6e %13.6e %12.6e %13.6e %12.6e')
    return ic, sI, sV


def config(profiles, incl, lmax, rings, iters, fit=True, gauss=4.5, damping=3.0, strength=None, geometry='PotTor',
           chi2=1.00):
    return {
        'stellar': {'inclination': incl, 'vsini': 30.8, 'period': float(S.P_DAYS), 'dOmega': 0.0, 'mass': 0.0,
                    'radius': 0.0},
        'grid': {'num_rings': rings},
        'fitting': {'target_type': 'chi2', 'target_value': chi2, 'max_iterations': iters if fit else 0,
                    'test_aim': 1.0e-4},
        'magnetic': {'fit': 1 if fit else 0, 'lmax': lmax, 'entropy_slope': 1000.0, 'geometry': geometry,
                     'init_from_file': 0, 'init_file': 'outMagCoeff.dat'},
        'brightness': {'fit': 0, 'chi2_scaling': 1.0, 'entropy_scaling': 1.0, 'entropy_type': 1,
                       'default_brightness': 1.0, 'limiting_brightness': 1.01, 'init_from_file': 0,
                       'init_file': 'outBrightMap.dat'},
        'line': {'auto_estimate_strength': 0 if strength else 1, 'resolution': S.SPECTRAL_R,
                 'velocity_start': -S.VWIN,
                 'velocity_end': S.VWIN,
                 'profile': {'wavelength': round(S.LINE_CENTRE, 3), 'strength': strength or 2.0,
                             'gauss_width': gauss, 'lorentz_width': round(damping * gauss, 4),
                             'lande_g': 1.315, 'limb_darkening': 0.4,
                             'gravity_darkening': 0.0, 'beta': 0.0, 'filling_factor_I': 1.0,
                             'filling_factor_V': 1.0}},
        'observations': {'jd_cycle_zero': float(S.T0), 'profiles': profiles},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--incl', type=float, default=55.0)
    ap.add_argument('--lmax', type=int, default=5)
    ap.add_argument('--rings', type=int, default=52, help='colatitude rings (52: ~3000 cells)')
    ap.add_argument('--iters', type=int, default=40)
    ap.add_argument('--chi2', type=float, default=1.00,
                    help='target reduced chi2 (1.00: the null profiles, with the S/N factor; 1.05 is that plus 1 sigma '
                         'for 800 points; README.md has the scan of targets)')
    ap.add_argument('--sn-scale', type=float, default=0.935,
                    help='S/N factor of V and N (0.935: null profiles at chi2_r = 1.00, from 1.144 with the formal errors)')
    ap.add_argument('--exclude', nargs='*', default=(), help='sequences to leave out (substring of the set name)')
    ap.add_argument('--gauss', type=float, default=4.5, help='Doppler width, km/s')
    ap.add_argument('--damping', type=float, default=3.0, help='lorentz_width / gauss_width')
    ap.add_argument('--strength', type=float, default=17.191,
                    help='line strength kL fitted to the core of the mean I (calibrate_zdipy.py); 0: ZDIpy\'s '
                         'auto_estimate_strength (equivalent width over the whole synthesis range)')
    ap.add_argument('--geometry', default='PotTor', choices=('PotTor', 'Full', 'Poloidal', 'Potential'),
                    help='PotTor (beta = alpha): potential poloidal + toroidal field; Full frees beta, which the '
                         'entropy then pulls to 0 (weak meridional field)')
    ap.add_argument('-o', '--output', default='config_lp944.yaml')
    args = ap.parse_args()
    os.makedirs(DATA, exist_ok=True)
    sets = sorted(os.path.basename(d) for d in glob.glob(os.path.join(S.RUN, 'LP_944-20_J1228_*')))
    used = [s for s in sets if not any(x in s for x in args.exclude)]
    profiles, allp = [], []
    print(f'{"profile":34s} {"cycle mid":>9s} {"width":>6s} {"Ic_LSD":>7s} {"sig_I":>8s} {"sig_V":>8s}')
    for s in sets:
        for nod in 'AB':
            p = nod_ivn(s, nod)
            allp.append(p)
            c0, c1 = S.cycles(s, nod)
            fn = f'data/{s.replace("LP_944-20_J1228_", "")}_{nod}.lsd'
            ic, sI, sV = write_lsd(os.path.join(HERE, fn), p,
                                   f'LP 944-20 {s} nod {nod}: v - {S.VC} km/s, I V N / Ic_LSD, uniform errors '
                                   f'(median in +-{S.VWIN:.0f} km/s; S/N factor {args.sn_scale} on V, N)',
                                   1.0, args.sn_scale)
            if s in used:
                profiles.append({'filename': fn, 'julian_date': round(float(S.T0 + S.P_DAYS * 0.5 * (c0 + c1)), 6),
                                 'center_velocity': 0.0})
            print(f'{fn:34s} {0.5 * (c0 + c1):9.4f} {c1 - c0:6.3f} {ic:7.4f} {sI:8.2e} {sV:8.2e}'
                  f'{"" if s in used else "  (excluded)"}')
    write_lsd(os.path.join(DATA, 'mean.lsd'), combine(allp), f'LP 944-20 mean of the 20 nods: v - {S.VC} km/s, / Ic_LSD',
              1.0, args.sn_scale)
    with open(os.path.join(HERE, args.output), 'w') as f:
        f.write(f'# LP 944-20 ZDIpy-UR (setup_lp944.py {" ".join(sys.argv[1:])}): {len(profiles)} nod profiles\n')
        yaml.safe_dump(config(profiles, args.incl, args.lmax, args.rings, args.iters, gauss=args.gauss,
                              damping=args.damping, strength=args.strength, geometry=args.geometry, chi2=args.chi2), f,
                       sort_keys=False)
    with open(os.path.join(HERE, 'config_mean.yaml'), 'w') as f:
        f.write('# LP 944-20 ZDIpy-UR line-model check: the mean profile, zero field, no fit\n')
        yaml.safe_dump(config([{'filename': 'data/mean.lsd', 'julian_date': float(S.T0), 'center_velocity': 0.0}],
                              args.incl, args.lmax, args.rings, 0, fit=False), f, sort_keys=False)
    print(f'wrote {args.output} ({len(profiles)} profiles) and config_mean.yaml; P = {S.P_DAYS:.6f} d, T0 = {S.T0}')


if __name__ == '__main__':
    main()
