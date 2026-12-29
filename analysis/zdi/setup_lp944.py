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
- errors: one value per profile, the median error within +-60 km/s, divided by the S/N factor that puts the null
  profiles of the window at chi2_r = 1.000 (sn_factor: 0.960 for the atoms, their nulls being at 1.084 with the
  formal errors of the EDPS reduction; 0.935 in the window of the earlier rest frame; the earlier cr2res v2.0.0
  reduction needed 1.0, and its regularised 1.8 km/s profiles 1.26);
- phases: ZDIpy has no exposure smearing, so each nod is placed at the middle of its exposures (BJD_TDB), with the
  letter ephemeris (P = 3.8356 h, T0 = BJD 2461002.5490); the exposures of a nod span 0.09-0.13 cycle.
Line model: gauss_width = Doppler width 4.5 km/s and lorentz_width = damping 3.0 x 4.5 = 13.5 km/s (the widths of
the earlier zdipot map, see README.md), limb darkening 0.4, g 1.315, lambda0 1246.024 nm, R 47 000, and the line strength
kL = 17.191 fitted to the core of the mean I by calibrate_zdipy.py, with the line centre free (+5.43 km/s: the
blends move the I profile 4.4 km/s redward of the rest frame; chi2_r 2.4 over |v| <= 30 km/s). ZDIpy-UR has no
f_I (Stokes I always sees the full field; only V is fitted here) and f_V = 1.

Writes data/<set>_<nod>.lsd, data/mean.lsd, config_lp944.yaml (20 nods) and config_mean.yaml (the mean profile, no
fit: line-model check). With --lines feh, the FeH profiles of ../feh/lsd (LSD of the atomic and FeH lines together)
instead -> data_feh/, config_feh.yaml and config_feh_mean.yaml: lambda0 1242.189 nm and g 0.5 of the FeH mask,
Doppler width 4.5 km/s and damping 2.0, kL 6.469 (calibrate_zdipy.py --lines feh), S/N factor 0.915 from its nulls.

    python3 setup_lp944.py [--lines feh] [--incl 55] [--lmax 5] [--rings 52] [--sn-scale S] [--chi2 1.00]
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

LINES = {                    # per line set: folders and files, line model, chi2 target (README.md)
    'atoms': dict(data='data', config='config_lp944.yaml', mean='config_mean.yaml', gauss=4.5, damping=3.0,
                  strength=17.191, chi2=1.00),
    'feh': dict(data='data_feh', config='config_feh.yaml', mean='config_feh_mean.yaml', gauss=4.5, damping=2.0,
                strength=6.469, chi2=1.00),
}


def nod_ivn(setname, nod, lines='atoms'):
    """v, I, eI, V, eV, N, eN of one nod, raw: the letter's atomic profile, or the FeH profile of ../feh."""
    if lines == 'feh':
        return S.feh_profile(setname, nod)
    d = os.path.join(S.RUN, setname, nod)
    v, I, eI, V, eV = S.nod_profile(setname, nod)
    vn, N, eN = S.load(os.path.join(d, 'stokesN.lsd'))
    assert np.allclose(v, vn)
    return v, I, eI, V, eV, N, eN


def sn_factor(profs):
    """The S/N factor that puts the null profiles at chi2_r = 1 within the window, with the uniform errors of write_lsd."""
    q = []
    for v, I, eI, V, eV, N, eN in profs:
        k = np.abs(v - S.VC) <= S.VWIN
        q.append((N[k] / np.median(eN[k])) ** 2)
    return float(np.mean(np.concatenate(q)) ** -0.5)


def chi2_v_outside(profs, sn, vmin=45.0):
    """chi2_r of V at vmin <= |v| <= VWIN of the rest frame, with the errors of write_lsd (a check of the V noise)."""
    q = []
    for v, I, eI, V, eV, N, eN in profs:
        vr = v - S.VC
        k, out = np.abs(vr) <= S.VWIN, (np.abs(vr) >= vmin) & (np.abs(vr) <= S.VWIN)
        q.append((V[out] / (np.median(eV[k]) / sn)) ** 2)
    return float(np.mean(np.concatenate(q)))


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
           chi2=1.00, wavelength=None, lande_g=1.315):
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
                 'profile': {'wavelength': wavelength or round(S.LINE_CENTRE, 3), 'strength': strength or 2.0,
                             'gauss_width': gauss, 'lorentz_width': round(damping * gauss, 4),
                             'lande_g': lande_g, 'limb_darkening': 0.4,
                             'gravity_darkening': 0.0, 'beta': 0.0, 'filling_factor_I': 1.0,
                             'filling_factor_V': 1.0}},
        'observations': {'jd_cycle_zero': float(S.T0), 'profiles': profiles},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--lines', default='atoms', choices=tuple(LINES),
                    help="atoms: the letter's profiles -> data/, config_lp944.yaml, config_mean.yaml; feh: the FeH "
                         "profiles of ../feh -> data_feh/, config_feh.yaml, config_feh_mean.yaml")
    ap.add_argument('--incl', type=float, default=55.0)
    ap.add_argument('--lmax', type=int, default=5)
    ap.add_argument('--rings', type=int, default=52, help='colatitude rings (52: ~3000 cells)')
    ap.add_argument('--iters', type=int, default=40)
    ap.add_argument('--chi2', type=float, default=None,
                    help='target reduced chi2 (1.00: the null profiles, with the S/N factor; 1.05 is that plus 1 sigma '
                         'for 800 points; README.md has the scan of targets)')
    ap.add_argument('--sn-scale', type=float, default=None,
                    help='S/N factor of V and N; default: the factor that puts the null profiles at chi2_r = 1.00 in '
                         'the window (0.960 for the atoms, 0.915 for FeH)')
    ap.add_argument('--exclude', nargs='*', default=(), help='sequences to leave out (substring of the set name)')
    ap.add_argument('--gauss', type=float, default=None, help='Doppler width, km/s (4.5)')
    ap.add_argument('--damping', type=float, default=None, help='lorentz_width / gauss_width (atoms 3.0, FeH 2.0)')
    ap.add_argument('--strength', type=float, default=None,
                    help='line strength kL fitted to the core of the mean I (calibrate_zdipy.py); 0: ZDIpy\'s '
                         'auto_estimate_strength (equivalent width over the whole synthesis range)')
    ap.add_argument('--geometry', default='PotTor', choices=('PotTor', 'Full', 'Poloidal', 'Potential'),
                    help='PotTor (beta = alpha): potential poloidal + toroidal field; Full frees beta, which the '
                         'entropy then pulls to 0 (weak meridional field)')
    ap.add_argument('-o', '--output', default=None, help='config file (config_lp944.yaml, config_feh.yaml)')
    args = ap.parse_args()
    L = LINES[args.lines]
    gauss = L['gauss'] if args.gauss is None else args.gauss
    damping = L['damping'] if args.damping is None else args.damping
    strength = L['strength'] if args.strength is None else args.strength
    chi2 = L['chi2'] if args.chi2 is None else args.chi2
    output = args.output or L['config']
    wavelength, lande_g = (round(S.LINE_CENTRE, 3), 1.315) if args.lines == 'atoms' else S.feh_reference()
    tag = '' if args.lines == 'atoms' else ', FeH lines'
    os.makedirs(os.path.join(HERE, L['data']), exist_ok=True)
    sets = sorted(os.path.basename(d) for d in glob.glob(os.path.join(S.RUN, 'LP_944-20_J1228_*')))
    used = [s for s in sets if not any(x in s for x in args.exclude)]
    allp = {(s, nod): nod_ivn(s, nod, args.lines) for s in sets for nod in 'AB'}
    sn = args.sn_scale or sn_factor([p for (s, _), p in allp.items() if s in used])
    profiles = []
    print(f'{"profile":38s} {"cycle mid":>9s} {"width":>6s} {"Ic_LSD":>7s} {"sig_I":>8s} {"sig_V":>8s}')
    for (s, nod), p in allp.items():
        c0, c1 = S.cycles(s, nod)
        fn = f'{L["data"]}/{s.replace("LP_944-20_J1228_", "")}_{nod}.lsd'
        ic, sI, sV = write_lsd(os.path.join(HERE, fn), p,
                               f'LP 944-20 {s} nod {nod}{tag}: v - {S.VC} km/s, I V N / Ic_LSD, uniform errors '
                               f'(median in +-{S.VWIN:.0f} km/s; S/N factor {sn:.3f} on V, N)', 1.0, sn)
        if s in used:
            profiles.append({'filename': fn, 'julian_date': round(float(S.T0 + S.P_DAYS * 0.5 * (c0 + c1)), 6),
                             'center_velocity': 0.0})
        print(f'{fn:38s} {0.5 * (c0 + c1):9.4f} {c1 - c0:6.3f} {ic:7.4f} {sI:8.2e} {sV:8.2e}'
              f'{"" if s in used else "  (excluded)"}')
    used_p = [p for (s, _), p in allp.items() if s in used]
    print(f'S/N factor {sn:.3f}: nulls at chi2_r {sn_factor(used_p) ** -2 * sn ** 2:.3f}; V at 45-{S.VWIN:.0f} km/s '
          f'from the line centre at chi2_r {chi2_v_outside(used_p, sn):.2f}')
    write_lsd(os.path.join(HERE, L['data'], 'mean.lsd'), combine(list(allp.values())),
              f'LP 944-20 mean of the 20 nods{tag}: v - {S.VC} km/s, / Ic_LSD', 1.0, sn)
    with open(os.path.join(HERE, output), 'w') as f:
        f.write(f'# LP 944-20 ZDIpy-UR (setup_lp944.py {" ".join(sys.argv[1:])}): {len(profiles)} nod profiles\n')
        yaml.safe_dump(config(profiles, args.incl, args.lmax, args.rings, args.iters, gauss=gauss, damping=damping,
                              strength=strength, geometry=args.geometry, chi2=chi2, wavelength=wavelength,
                              lande_g=lande_g), f, sort_keys=False)
    with open(os.path.join(HERE, L['mean']), 'w') as f:
        f.write(f'# LP 944-20 ZDIpy-UR line-model check{tag}: the mean profile, zero field, no fit\n')
        yaml.safe_dump(config([{'filename': f'{L["data"]}/mean.lsd', 'julian_date': float(S.T0), 'center_velocity': 0.0}],
                              args.incl, args.lmax, args.rings, 0, fit=False, wavelength=wavelength, lande_g=lande_g), f,
                       sort_keys=False)
    print(f'wrote {output} ({len(profiles)} profiles) and {L["mean"]}; P = {S.P_DAYS:.6f} d, T0 = {S.T0}')


if __name__ == '__main__':
    main()
