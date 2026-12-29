# Zeeman-Doppler imaging of LP 944-20 with ZDIpy-UR

Map of the large-scale field from the 20 per-nod Stokes V LSD profiles of the letter (`../lsd/LP944-20_vipere/`).

## Code

ZDIpy-UR v0.5.0: C. P. Folsom's ZDIpy (Python 3, maximum entropy after Skilling & Bryan 1984, `core/memSimple3.py`)
merged in January 2026 with the Unno-Rachkovsky local profiles of his older Python-2 ZDI-UR
(`core/lineprofileUnnoR.py`). It was never on disk outside `~/research/RULup` (analysis/ZDIUR, deleted in 323ca0e).
Restored here unchanged from **commit a5d2f87 (2026-01-12)**, the last version with the MEM fitter. b50fb21 and
f9a6bb3 replaced it by Tikhonov (L-BFGS-B) and Levenberg-Marquardt fitters, and 8c0a2d5 removed MEM; the UR line
profile is the same in all of them. Files: `zdipy.py`, `core/`, `utils/`, `plotBright.py`, `plotIV.py`, `plotMag.py`,
`comp-ana.py`, `LICENSE`, `pyproject.toml`, `requirements.txt`, and the package's own README as `README_ZDIpy-UR.md`;
`config_RULup_reference.yaml` is the RU Lup config of that commit, for the key names.

Run from this folder: `python3 zdipy.py --config config_lp944.yaml --outdir runs/<name>` (Python 3 with numpy, scipy,
pyyaml and joblib; `setup_lp944.py` also needs astropy). About 1.5 s per iteration for 3448 cells, 20 profiles and
lmax 5: `runs/quick` takes about 15 s.

## Set-up (`setup_lp944.py`, with `lsd_profiles.py`)

- Data: the 20 per-nod LSD profiles (the polarimetric sequences, nods A and B of the ten nodding cycles; 3 km/s
  steps, no regularisation), I, V and N divided by the continuum of each profile's own LSD Stokes I (Ic_LSD, as for
  B_l), in the rest frame v - 1.0 km/s (`lsd_profiles.VC`, see Rest frame), window +-60 km/s (40 bins), as Donati-format `.lsd` files in `data/`. One error per profile, the median in the window, divided by the
  S/N factor that puts the null profiles of the window at chi2_r = 1.000 (`setup_lp944.sn_factor`): 0.960, the nulls
  being at 1.084 with the formal errors of the EDPS reduction (0.935 in the earlier window around +7.1 km/s, where
  they were at 1.144). The null level depends on the bins: 0.99-1.25 in other velocity ranges. (The cr2res v2.0.0 reduction needed no scaling, its nulls at 1.003; its regularised 1.8 km/s
  profiles, whose bins were correlated, needed the V and N errors divided by 1.26 to bring the nulls from 0.63 to 1.)
- Rest frame: v - 1.0 km/s, where the lines are centred (`rest_frame.py` -> `calib/rest_frame.txt`): the mean V is
  antisymmetric about +1.6 +- 1.0 km/s for the atomic lines and +1.0 +- 0.5 km/s for the FeH lines of `../feh/`, and
  the line model fitted to the mean FeH I is centred at +0.9 to +1.15 km/s (with where the 3 km/s bins fall). Blends
  in the red wing move the atomic I: its core is at +5.4 km/s (Line, below) and its centroid, the centre of the B_l
  window and the rest frame until 2026-12-29, at +7.1 km/s. A frame too far to the red displaces the V signature from the model
  line, and the map absorbs the offset with a toroidal field: with `lsd_profiles.VC` = -1, +1.05, +3, +5.4 and
  +7.1 km/s (kL 17.268, S/N factor 0.935, target 1.00), the toroidal energy is 0.2, 0.3, 1.4, 3.5 and 5.5 %, the entropy at the target
  -522, -500, -653, -763 and -757, the dipole 673, 659, 738, 760 and 731 G and the phase of its positive pole 0.10,
  0.12, 0.13, 0.15 and 0.16; the tilt stays at 14-16 deg. B_l does not depend on the frame (253-258 G over
  +-80 km/s around centres from +1.05 to +7.1 km/s).
- Phases: P = 3.8356 h (TESS, Miles-Páez et al. 2023), T0 = BJD_TDB 2461002.5490, the middle of the first sequence
  (`../lsd/LP944-20_vipere/phase/phases.json`). ZDIpy has no phase smearing, so each nod is placed at the middle of
  its four exposures, which span 0.09 (300 s) or 0.13 (450 s) of a rotation. The nodding cycles cover 75 % of the
  rotation, but nine of the ten are centred between phases 0.00 and 0.33; only the 2025-11-24 01:51 cycle samples
  0.46-0.64, and 0.64-0.89 is not observed.
- Star: i 55 deg (Doppler imaging, Barnes et al. 2015), v sin i 30.8 km/s, solid body, 52 colatitude rings
  (3448 cells), uniform brightness, V only.
- Field: lmax 5, entropy slope 1000, chi2 target 1.00 (see below), test_aim 1e-4. Geometry **PotTor** (beta = alpha: potential
  poloidal + toroidal) by default; **Full** (alpha, beta, gamma free) as a check, where the entropy pulls beta to 0.
- Line (`calibrate_zdipy.py`, `calib/`): Doppler width 4.5 km/s and damping 3.0 (lorentz_width 13.5 km/s), limb
  darkening 0.4 (beta 0.67), g 1.315, lambda0 1246.024 nm (the means of the LSD mask), R 47 000, and the line
  strength kL = 17.191 fitted to the core of the mean I together with the line centre (|v| <= 30 km/s about the
  centre, +5.43 km/s, 4.4 km/s redward of the rest frame; with the centre fixed at the I centroid, kL was 17.268):
  chi2_r 2.4. The mean I is V-shaped and asymmetric (red wing to +55 km/s, blue pedestal: blends), and only broad,
  damping-dominated local profiles fit it: the (width, damping) pairs form a valley, chi2_r 1.6-1.7 for 3.5/5, 5.5/3,
  6.5/3 and 8/2, 2.1 for 4.5/5 and 2.4 for 4.5/3 (`calib/calibration.txt`; 2.4-2.6 and 3.4 with the centre fixed at
  the centroid; 2.0-2.5 including 4.5/3 with the v2.0.0 reduction, kL 15.755). The widths 4.5 km/s and 3.0 were adopted from the earlier zdipot map (see History).
- Target chi2_r 1.00, the level of the null profiles with these errors (V gives chi2_r 1.62 without field; 800
  points of noise alone give 1.00 +- 0.05; V at 45-60 km/s from the line centre is at 1.23). PotTor maps for a
  range of targets: 1.20: entropy -156, <|B|> 246 G; 1.15: -225, 299 G; 1.10: -332, 370 G; 1.06: -478, 449 G; 1.05:
  -532, 475 G (5 iterations; dipole 680 G, model B_l 58 % of the observed); 1.04: -598, 503 G; 1.03: -681, 535 G;
  1.02: -790, 570 G; 1.01: -940, 612 G; 1.00: -1156, 661 G (7 iterations; dipole 907 G, model B_l 75 % of the
  observed). The entropy cost of each 0.01 grows smoothly, from 54 (1.06 to 1.05) to 216 (1.01 to 1.00), with no knee, and the maps at 1.05 under-fit B_l, so the
  target is the noise level of the nulls. With the v2.0.0 profiles the cost doubled below 1.05, which set the
  target at 1.05 until 2026-12-17 (1.15: -326, 366 G; 1.10: -528, 474 G; 1.06: -934, 623 G; 1.05: -1159, 680 G;
  1.04: -1539, 754 G; 1.03: -2322, 862 G; 1.02: -4310, 1034 G; 1.01: -9389, 1344 G; 1.00: no convergence,
  1.9 kG). With the formal errors of the EDPS reduction (S/N factor 1.0), 1.05 is below the noise of the nulls
  and does not converge (40 iterations, 2.4 kG).

Quirks of ZDIpy-UR found on the way (not changed in the code):
- `auto_estimate_strength` matches the equivalent width over the whole synthesis range, so the damping wings beyond
  +-60 km/s take part of it and the core comes out too shallow (chi2_r 12.9 on the regularised profiles of the
  first version): hence the calibrated kL.
- main()'s `--gauss-width` / `--lorentz-width` overrides store lorentz_width in km/s where lineData expects
  lorentz/gauss; set widths in the config (or `par.lineProfile`), as calibrate_zdipy.py does.
- `filling_factor_I` is read but never used (Stokes I always sees the full field); `filling_factor_V` only divides
  the Zeeman splitting. Neither matters for V-only fits with f_V = 1.

## Results

| Run | iterations (time) | dipole B_p | tilt, longitude | <\|B\|> | max \|B\| | poloidal | axisymmetric | dipole share | model / observed B_l |
|---|---|---|---|---|---|---|---|---|---|
| PotTor, `runs/quick` | 7 | 907 G | 13.8 deg, 319 deg | 661 G | 1056 G | 98.9 % | 93 % | 90 % of poloidal | +178 / +238 G |
| Full, `runs/quick_full` | 4 | 458 G | 15.6 deg, 311 deg | 256 G | 523 G | 99.8 % | 90 % | 96 % of poloidal | +175 / +238 G |
| FeH, PotTor, `runs/feh` | 8 | 1473 G | 12.5 deg, 339 deg | 1026 G | 1748 G | 98.8 % | 94 % | 98 % of poloidal | +341 / +434 G |

All reach chi2_r = 1.00 (1.62 without field for the atoms, 2.67 for FeH). Diagnostics from `comp-ana.py` (run in the run folder), B_l from
`bl_model_zdipy.py` (first moment over +-60 km/s, the window of the letter's B_l since 2026-12-29: +239 G). Stokes V fits
(`plot_stokesV_zdipy.py runs/quick` -> `figures/stokesIV_quick.png`): the worst nod is at cycle 0.23 (chi2_r 1.39;
observed B_l +328 +- 62 G). `runs/smoke` was the first short test (regularised profiles of the first version), and
`runs/mean_check` is the line model on the mean profile (`config_mean.yaml`, no fit).

The field is a dipole of 0.91 kG, tilted by 13.8 deg towards longitude 319 deg (phase 0.11), positive at the
visible pole, poloidal and mostly axisymmetric, as with the S/N factor of the earlier window (0.935: 0.66 kG,
15.3 deg, phase 0.12), in the earlier rest frame (0.73 kG, 14.6 deg, phase 0.16, with 6 % of toroidal energy;
History), with the v2.0.0 profiles at target 1.05 (0.93 kG, 11.5 deg, 328 deg; <|B|> 680 G) and in the first
version (regularised profiles at chi2_r 1.000: 939 G and 506 G). The model recovers 75 % of the observed B_l (58 %
at target 1.05): maximum-entropy maps underestimate the field at this S/N, so the field strengths are lower limits,
and the strength depends on the target and on the noise level, which the nulls fix to a few per cent only (<|B|>
0.66 kG at 1.00, 0.48 kG at 1.05; the S/N factor 0.935 instead of 0.960, 2.7 %, takes the dipole from 907 to
662 G). It also depends on the assumed poloidal geometry (a 0.46 kG dipole when the meridional field is left free
and penalised), which a ZDI paper has to state; the topology does not. The line strength matters less: with the v2.0.0 line strength (kL 15.755), <|B|> at target 1.05 was 434 G
instead of 403 G (both at P = 3.8411 h, in the earlier rest frame).

### FeH map (`runs/feh`)

The FeH profiles of `../feh/lsd/` (LSD of the atomic and FeH lines together), with `setup_lp944.py --lines feh` ->
`data_feh/`, `config_feh.yaml`: the rest frame, window, phases, star and field of the atoms. Line: lambda0
1242.189 nm and g 0.5 (the normalisation of the FeH mask), Doppler width 4.5 km/s and damping 2.0, the best shape of
`calibrate_zdipy.py --lines feh` (chi2_r 5.4 over the core, `calib/calibration_feh.txt`), kL 6.469, line centre
+1.15 km/s. S/N factor 0.915 (nulls at 1.195 with the formal errors), target 1.00; V at 45-60 km/s from the line
centre is at 1.21, as for the atoms. Targets: 1.50: entropy -463, <|B|> 407 G (dipole 588 G); 1.30: -777, 543 G
(785 G); 1.20: -1028, 637 G (921 G); 1.15: -1200, 696 G (1007 G); 1.10: -1429, 770 G (1114 G); 1.05: -1772, 870 G
(1257 G); 1.00: -2476, 1026 G (1473 G; model B_l 79 % of the observed). The geometry is that of the atomic map
(tilt 12.5 deg, against 13.8; phase 0.06, against 0.11, and 0.09-0.13 for FeH at targets 1.05-1.20), and the field
is 1.6 times stronger, as B_l (+433 against +237 G over +-60 km/s around +1.0 km/s, `../feh/lsd/summary.txt`): both scale with the
inverse depth of the LSD I profile, which for FeH relies on the relative depths of the mask lines
(`../feh/README.md`). Figures: `figures/{ortho,polar,stokesIV}_feh.*` (worst nod at cycle 20.10, chi2_r 1.44);
`plot_ortho.py --letter feh` -> `../../paper/figures/lp944_zdipy_ortho_feh.pdf`, the letter's Fig. C.2.

## Files

| File | What it does |
|---|---|
| `lsd_profiles.py` | reads the LSD profiles of `../lsd/LP944-20_vipere/`, and the FeH profiles of `../feh/lsd/` (`feh_profile`): normalisation, rest frame, window, ephemeris and nod timing |
| `setup_lp944.py` | writes `data/*.lsd`, `config_lp944.yaml` (20 nods, PotTor) and `config_mean.yaml`, with the S/N factor of the nulls; `--geometry Full -o config_full.yaml` for the check; `--lines feh`: the FeH profiles -> `data_feh/`, `config_feh.yaml`, `config_feh_mean.yaml` |
| `calibrate_zdipy.py` | line-model calibration on the mean I (kL and line centre) -> `calib/calibration.{txt,png}`; `--lines feh` -> `calib/calibration_feh.*` |
| `rest_frame.py` | line centres in the mean atomic and FeH profiles (centroid and line-model fit of I, antisymmetry of V) -> `calib/rest_frame.txt` |
| `bl_model_zdipy.py` | B_l of the observed and model V, per nod and combined; `--feh` for the FeH map |
| `plot_stokesV_zdipy.py` | observed and model I and V -> `figures/stokesIV_<run>.{pdf,png}`; `--letter` -> `../../paper/figures/lp944_zdipy_fits.pdf` (the letter's Fig. 2, in the style of the RU Lup paper) |
| `plot_hammer.py` | field maps in Hammer projection (ZDIpy's `utils/plotMagHammer.py`) -> `figures/hammer_<run>.{png,pdf}`; `--letter` -> `../../paper/figures/lp944_zdipy_hammer.pdf` |
| `plot_polar.py` | field maps in flattened polar projection, in the style of the RU Lup paper -> `figures/polar_<run>.{png,pdf}`; defines the colour scale of all maps (RdBu, 250 G bins centred on multiples of 250 G, to +-1.875 kG) |
| `plot_ortho.py` | field maps in orthographic projection, the star at i = 55 deg at phases 0, 0.25, 0.5 and 0.75 -> `figures/ortho_<run>.{png,pdf}`; `--letter` -> `../../paper/figures/lp944_zdipy_ortho.pdf` (the letter's Fig. 3); `--letter feh` -> `lp944_zdipy_ortho_feh.pdf` (Fig. C.2) |
| `plot_vector.py` | the same views as a vector field, in the style of O. Kochukhov's spherical plots: arrows of length proportional to \|B\| (1 kG = 0.25 R), red outward and blue inward, on a ZDIpy grid of 30 rings -> `figures/vector_<run>.{png,pdf}` (a test, not in the letter) |
| `zdi_table.py` | properties of the map as in the RU Lup paper (dipole strength, obliquity and phase; B_max, <B>, <B^2>^1/2; energy fractions), from `comp-ana.py` and the l = 1 coefficients -> `../../paper/tab_zdi.tex` (the letter's `tab:zdi`) |

## History

ZDIpy-UR started (2026-12-15) as a cross-check of a first map made with zdipot, a Python version of J.-F. Donati's
ZDI code, with the same data, i, v sin i, lmax and S/N factor; the line widths and the PotTor geometry were chosen
to match it. That map was in Appendix B of the letter (Figs. B.1 and B.2) until 2026-12-16; zdipot is not in
this repository (it stays in `~/playzone/bd/zdi/`, its figures in `~/playzone/bd/letter/figures/`). On the same grid the two maps correlated at +0.98 (radial), +0.94 (meridional)
and +0.89 (azimuthal), with a dipole of 0.90 kG tilted by 12 deg for zdipot.

On 2026-12-16 the letter's LSD changed to 3 km/s steps without regularisation (R ~ 50 000 with the 0.4" slit; the
regularised 1.8 km/s profiles had correlated bins, formal errors 1.27x too large per bin and first-moment errors
1.8x too small). The ZDI was redone on those profiles: errors no longer rescaled, centroid +4.7 km/s, kL
recalibrated (15.823 -> 15.755), and the chi2 target raised from 1.00 to 1.05 (Set-up). The maps changed little.

On 2026-12-17 the data were re-reduced with EDPS and the cr2res development branch (T. Marquart, PR #1: new vipere,
LSD and phases; B_l of the combined profile +268 -> +254 G). The ZDI was redone on those profiles: centroid +4.7 ->
+7.1 km/s, kL recalibrated (15.755 -> 17.268), errors scaled by 1.07 (the nulls at chi2_r 1.144 with the formal
errors). The topology is the same and the field weaker: at target 1.05 the dipole went from 0.93 to 0.57 kG and
<|B|> from 680 to 403 G. As the new profiles have no knee in the entropy and the maps under-fit B_l, the target
was then lowered to 1.00 (dipole 0.75 kG, <|B|> 544 G; Results).

On 2026-12-28 the period changed from 3.8411 +- 0.0044 h (Janó-Muñoz et al. 2026) to 3.8356 +- 0.0010 h (TESS sectors
4 and 31, Miles-Páez et al. 2023), the most precise published value. By the end of the run the phases are later by
0.09 and known to 0.016 instead of 0.07; the coverage drops from 80 to 75 %. The map hardly changes: the dipole went
from 749 to 731 G, its tilt from 13.5 to 14.6 deg, <|B|> from 544 to 533 G and the phase of the positive pole from
0.11 to 0.16, of which 0.04 only because phase 0 is fixed to the first sequence (the data are on average 27 rotations
later). A scan of `--period` at fixed `--entropy-target` gives 3.837 +- 0.005 h for PotTor (entropy -766.3) and
3.833 +- 0.003 h for Full (-270.2; delta chi2 = 1): 3.8356 h is within 1 sigma of both, 3.8411 h is 0.8 and 2.5 sigma
off. The scan of chi2 targets was redone at the new period, the rest-frame and line-strength tests were not.

On 2026-12-29 the rest frame moved from the centroid of the atomic I (+7.1 km/s) to +1.0 km/s, where the FeH lines
of `../feh/` are centred and the mean V of the atomic and FeH lines is antisymmetric (`rest_frame.py`, Set-up): blends
in the red wing had moved the centroid. The calibration now fits the line centre with kL (17.268 -> 17.191). The 6 %
of toroidal energy came from the offset between the model line and the V signature and is gone (0.3 %); the dipole
went from 731 to 662 G, the phase of its positive pole from 0.16 to 0.12 and <|B|> from 533 to 461 G, and the tilt
hardly changed (14.6 -> 15.3 deg). The scan of chi2 targets was redone (in the earlier frame: 1.05: entropy -402,
394 G; 1.00: -757, 533 G; cost of each 0.01 from 38 to 108). An earlier test (target 1.05, P = 3.8411 h, frames
from -5 to +1 km/s about the centroid, `center_velocity`) had already found the entropy at the target highest
towards the blue (-293 at -5 km/s, -352 at -4.1, -412 at 0, -435 at +1).

Later on 2026-12-29 the S/N factor was recomputed for the window of the new rest frame: 0.935 had been set by the
nulls of the window around +7.1 km/s, and left the nulls of the new window at chi2_r 0.948. `setup_lp944.py` now
computes it from the nulls (0.960). The map at target 1.00 became stronger and slightly more complex: dipole 662 ->
907 G, <|B|> 461 -> 661 G, tilt 15.3 -> 13.8 deg, phase 0.12 -> 0.11, quadrupole 1 -> 8 % of the poloidal energy.
The FeH map was added (Results), and all maps got one colour scale (`plot_polar.py`) instead of the RU Lup paper's
(bwr, +-1 kG in uneven bins), on which the atomic map used few levels and the FeH map saturated.
