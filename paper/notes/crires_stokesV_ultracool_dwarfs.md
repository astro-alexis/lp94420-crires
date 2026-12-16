# CRIRES+ Stokes V observations of ultracool dwarfs in the ESO archive

*Compiled 2026-12-11.*

- **Archive metadata:** ESO TAP `ist.crires`, queried on 2026-12-11.
- **Object data:** SIMBAD (Harvard mirror), the UltracoolSheet v2.1.0, VizieR (CfA mirror) and ADS.
- **Publication check:** done on 2026-12-09.

Bracketed keys such as [G17] refer to the reference list at the end.

## Summary

- **Only three targets.** The archive holds CRIRES+ Stokes V spectropolarimetry of three ultracool dwarfs. All come from one team (PI Miles-Páez, CoI Hussain), and none has been published.
- **They span the substellar mass range:**
  - SIMP J0136+0933 is a free-floating planetary-mass T dwarf.
  - LP 944-20 is a brown dwarf, confirmed by its lithium.
  - LSR J1835+3259 sits at the hydrogen-burning limit.
- **Shared properties:** all three are within 6.5 pc, rotate in 2.4–3.7 h and emit in the radio. SIMP 0136 and LSR J1835 are established auroral radio sources.
- **Data volume:** the complete Stokes V sets total 19.1 h of exposure, of which 17.4 h are public. The rest (1.7 h on LP 944-20) stays proprietary until 2027-02-28.
- **Target swap:** 116.2918 observed LP 944-20 in J1228, although its abstract proposes LSPM J0036+1821 (L3.5) in K band.

## Programmes

| Prog ID | PI / CoI | Target | Setting | Complete V sets | Exposure in complete sets | Nights (UT) | Access on 2026-12-11 |
|---|---|---|---|---|---|---|---|
| 114.27J2.001 | Miles-Páez / Hussain | SIMP J0136+0933 | K2166 | 7 | 8.7 h | 2024-10-27, 2024-12-24, 2024-12-25 | public; released 2025-10-27 and 2025-12-24/25 |
| 115.2882.001 | Miles-Páez / Hussain | LSR J1835+3259 | K2166 | 2 | 1.1 h | 2025-07-21 | public; released 2026-07-21 |
| 116.2918.001 | Miles-Páez / Hussain | LP 944-20 | J1228 | 12 | 9.3 h | 2025-11-23, 11-24, 11-26, 11-30, 12-03; 2026-02-28 | 10 sets (7.7 h) public, released 2026-11-23 to 12-03; 2 sets (1.7 h) proprietary until 2027-02-28 |

All three are Normal programmes, each with a single run. Titles:

- **114.27J2:** "Detecting magnetic fields & mapping the surface of a 1300K planetary-mass object via CRIRES spectropolarimetry."
- **115.2882:** "Detecting magnetic fields & mapping the surface of a radio-loud ultra-cool dwarf via CRIRES spectropolarimetry."
- **116.2918:** "Mapping magnetic fields and surface features of a radio-loud L dwarf with CRIRES spectropolarimetry"

Setup common to all programmes:

- template `CRIRES_pol_obs_AutoNodOnSlit`, Stokes V only;
- 8 exposures per template, with one complete template giving one V set;
- NDIT = 1;
- 0.4″ slit, no AO (loop open).

## Observing log

How to read the tables:

- Dates and times are UT.
- Airmass and seeing are the range over each template. Seeing is `TEL.AMBI.FWHM` in arcsec.
- IWV is the precipitable water vapour at template start, in mm.
- *Frames* gives exposures taken out of exposures planned.

### 114.27J2.001: SIMP J0136+0933, K2166

| Template start | Object | OB | Frames | DIT × NDIT (s) | Airmass | Seeing | IWV | Release |
|---|---|---|---|---|---|---|---|---|
| 2024-10-21 03:39 | SIMP 0136 | SIMPJ0136+18_2 | 3/8 (aborted) | 600 × 1 | 1.21–1.23 | 0.60–0.81 | 0.9 | 2025-10-21 |
| 2024-10-27 02:06 | SIMP 0136 | SIMPJ0136+18_2 | 8/8 | 600 × 1 | 1.22–1.38 | 0.61–0.94 | 0.7 | 2025-10-27 |
| 2024-10-27 03:28 | SIMP 0136 | SIMPJ0136+18_2 | 8/8 | 600 × 1 | 1.21–1.25 | 0.41–0.64 | 1.3 | 2025-10-27 |
| 2024-12-24 00:28 | SIMP 0136 | SIMPJ0136+18_1 | 8/8 | 600 × 1 | 1.22–1.36 | 0.45–0.59 | 0.9 | 2025-12-24 |
| 2024-12-24 01:51 | SIMP 0136 | SIMPJ0136+18_1 | 8/8 | 450 × 1 | 1.36–1.66 | 0.45–1.02 | 0.9 | 2025-12-24 |
| 2024-12-24 02:53 | SIMP 0136 | SIMPJ0136+18_1 | 8/8 | 450 × 1 | 1.66–2.38 | 0.72–0.95 | 0.8 | 2025-12-24 |
| 2024-12-24 04:01 | HD 19698 (telluric std) | STD_TELL | 8/8 | 60 × 1 | 1.56–1.62 | 0.73–0.96 | 0.8 | 2025-12-24 |
| 2024-12-24 04:18 | τ Cet (unpolarised std) | STD_NOPOL | 48/48 | 3 × 1 | 1.87–2.03 | 0.57–0.80 | 0.8 | 2025-12-24 |
| 2024-12-24 04:37 | V DO Eri (polarised std) | STD_POL | 8/8 | 60 × 1 | 1.21–1.24 | 0.47–0.63 | 0.8 | 2025-12-24 |
| 2024-12-25 00:13 | SIMP 0136 | SIMPJ0136+18_3 | 8/8 | 600 × 1 | 1.21–1.32 | 0.58–0.95 | 1.6 | 2025-12-25 |
| 2024-12-25 01:35 | SIMP 0136 | SIMPJ0136+18_3 | 8/8 | 600 × 1 | 1.33–1.72 | 0.50–0.65 | 1.1 | 2025-12-25 |

- One set is 60 min (450 s DIT) or 80 min (600 s DIT) of exposure, which is 0.4–0.6 of the 2.41 h rotation. Each V spectrum is therefore heavily phase-smeared for Doppler imaging. Each night covers about one rotation.
- The 3 frames of the aborted 2024-10-21 template do not make a full set.

### 115.2882.001: LSR J1835+3259, K2166

| Template start | Object | OB | Frames | DIT × NDIT (s) | Airmass | Seeing | IWV | Release |
|---|---|---|---|---|---|---|---|---|
| 2025-07-21 03:45 | LSR J1835 | LSRJ1835+32_3 | 8/8 | 240 × 1 | 1.88–1.95 | 0.49–0.62 | 0.8 | 2026-07-21 |
| 2025-07-21 04:19 | LSR J1835 | LSRJ1835+32_3 | 8/8 | 240 × 1 | 1.95–2.10 | 0.50–0.61 | 0.8 | 2026-07-21 |
| 2025-07-21 04:57 | HD 176871 (telluric std) | HD176871_TELL | 8/8 | 45 × 1 | 1.69–1.71 | 0.53–0.62 | 0.8 | 2026-07-21 |

- Only OB `LSRJ1835+32_3` was executed.
- At δ = +33° the target never gets below airmass ≈ 1.87 from Paranal.
- One set is 32 min of exposure, ≈ 0.2 of the 2.84 h rotation.
- There is a telluric standard but no polarimetric standard.

### 116.2918.001: LP 944-20, J1228

| Template start | Object | OB | Frames | DIT × NDIT (s) | Airmass | Seeing | IWV | Release |
|---|---|---|---|---|---|---|---|---|
| 2025-11-23 00:43 | LP 944-20 | LP944-20_2 | 8/8 | 300 × 1 | 1.26–1.44 | 0.65–1.34 | 2.2 | 2026-11-23 |
| 2025-11-23 01:25 | LP 944-20 | LP944-20_2 | 8/8 | 300 × 1 | 1.14–1.26 | 0.59–0.85 | 2.0 | 2026-11-23 |
| 2025-11-23 02:12 | τ Cet (unpolarised std) | STD_NOPOL | 48/48 | 3 × 1 | 1.01 | 0.56 | 1.7 | 2026-11-23 |
| 2025-11-24 00:48 | LP 944-20 | LP944-20_3 | 8/8 | 450 × 1 | 1.17–1.39 | 0.47–0.78 | 1.2 | 2026-11-24 |
| 2025-11-24 01:51 | LP 944-20 | LP944-20_3 | 8/8 | 300 × 1 | 1.09–1.17 | 0.52–0.68 | 1.3 | 2026-11-24 |
| 2025-11-26 05:59 | LP 944-20 | LP944-20_1 | 8/8 | 300 × 1 | 1.13–1.24 | 0.44–0.55 | 1.6 | 2026-11-26 |
| 2025-11-26 06:42 | LP 944-20 | LP944-20_1 | 8/8 | 300 × 1 | 1.24–1.41 | 0.51–0.71 | 1.7 | 2026-11-26 |
| 2025-11-26 07:28 | V DO Eri (polarised std) | STD_POL | 8/8 | 75 × 1 | 1.47–1.55 | 0.56 | 1.7 | 2026-11-26 |
| 2025-11-30 01:24 | LP 944-20 | LP944-20_4 | 8/8 | 450 × 1 | 1.06–1.18 | 0.68–0.91 | 2.0 | 2026-11-30 |
| 2025-11-30 02:26 | LP 944-20 | LP944-20_4 | 8/8 | 300 × 1 | 1.03–1.06 | 0.63–0.86 | 2.1 | 2026-11-30 |
| 2025-12-03 02:24 | LP 944-20 | LP944-20_5 | 8/8 | 450 × 1 | 1.02–1.05 | 0.57–0.77 | 2.2 | 2026-12-03 |
| 2025-12-03 03:27 | LP 944-20 | LP944-20_5 | 8/8 | 300 × 1 | 1.02–1.03 | 0.58–0.82 | 2.1 | 2026-12-03 |
| 2026-02-28 00:10 | LP 944-20 | LP944-20_6 | 6/8 (aborted) | 450 × 1 | 1.18–1.33 | 0.55–0.79 | 3.9 | 2027-02-28 |
| 2026-02-28 01:04 | LP 944-20 | LP944-20_6 | 8/8 | 450 × 1 | 1.37–1.77 | 0.44–0.60 | 3.7 | 2027-02-28 |
| 2026-02-28 02:07 | LP 944-20 | LP944-20_6 | 8/8 | 300 × 1 | 1.77–2.28 | 0.49–1.78 | 3.9 | 2027-02-28 |

- **Target swap.** All six OBs (`_1` to `_6`) were executed on LP 944-20 in J1228. The proposal abstract and title instead describe LSPM J0036+1821, an L3.5 dwarf, observed in K band.
- **No polarimetry of LSPM J0036.** CRIRES+ has only Stokes I spectra of it, in 109.22YQ, 110.23RW and 114.27HY.
- **Set length.** One set is 40 min (300 s DIT) or 60 min (450 s DIT) of exposure. That is 0.2–0.4 of the rotation period, which is only known to lie between 2.5 and 3.7 h.
- **Standards.** τ Cet (unpolarised) and V DO Eri (polarised), both in J1228. There is no separate telluric standard.
- **2026-02-28 night.** It has the highest IWV (3.7–3.9 mm). Its last set reached airmass 2.28 with seeing up to 1.8″.

## Target properties

| | SIMP J0136+0933 | LSR J1835+3259 | LP 944-20 |
|---|---|---|---|
| Other names | SIMP J013656.5+093347.3; 2MASS J01365662+0933473 | LSPM J1835+3259; 2MASS J18353790+3259545 | BRI B0337−3535; 2MASS J03393521−3525440 |
| SIMBAD main type | BD* (brown dwarf) | PM* (high-proper-motion star); BD* also listed | LM* (low-mass star) |
| Class | free-floating planetary-mass object at the L/T transition | at the hydrogen-burning limit; a brown dwarf only if young | brown dwarf (lithium detected) |
| Spectral type | T2.5 (IR) [Ar06]; T2 (optical) | M8.5 [D12] | M9β (optical) [Fa16]; L0 FLD-G (IR) [AL13] |
| Distance (Gaia DR3) | 6.12 pc | 5.69 pc | 6.43 pc |
| 2MASS J / Ks | 13.46 / 12.56 | 10.27 / 9.17 | 10.73 / 9.55 |
| log L_bol/L☉ | −4.76 ± 0.05 [S23] | −3.50 [F15] | −3.56 ± 0.02 [S23] |
| Age | ~200 Myr, Carina-Near member [G17] | field age; 22 ± 4 Myr if young [B17] | young from β gravity (F15 adopts 10–150 Myr); ~320 Myr from Castor moving group [R03]; 475–650 Myr [T98] (see notes) |
| Mass | 12.7 ± 1.0 M_Jup [G17]; 13.9 ± 1.2 [S23]; 15 ± 3 [N25] | 77 ± 10 M_Jup at field age [F15]; 55 ± 4 if young [B17] | ~20–60 M_Jup (see notes) |
| Radius | 1.20 R_Jup [S23]; ≥ 1.01 ± 0.02 from v sin i and P [G17] | 1.07 ± 0.05 R_Jup at field age [F15] | ≈ 1.4 R_Jup if young [F15, S23]; ≈ 1.0 if older |
| T_eff | 1077 ± 12 K (evolutionary) [S23]; 1243–1248 K (JWST retrieval) [N25] | 2316 ± 51 K [F15]; 2400 K [Ra18]; 2800 K [B17] | if young: 1942 ± 144 K [F15], 1950 ± 96 K [S23]; if older: ≈ 2300 K (estimated here) |
| log g | 4.40 ± 0.05 [S23] | 5.22 ± 0.11 [F15]; 5.0 [Ra18]; 4.5 [B17] | if young: 4.48 ± 0.41 [F15], 4.39 ± 0.28 [S23]; if older: ≈ 5.15 (estimated here) |
| Rotation period | 2.406 ± 0.008 h [C16] | 2.84 ± 0.01 h [H08] | 2.5–3.7 h, uncertain [M06] |
| v sin i | 50.9 ± 0.8 km/s [G17] | 37.6 ± 5.0 km/s [D12]; 49.2 ± 4.9 km/s [Re18] | ~30 km/s |
| Magnetic activity | pulsed auroral radio emission [Ka16]; JWST sees CH₄ turn to emission at ≲ 100 mbar [P26] and a ~250 K inversion above 10 mbar [N25], both read as auroral heating | fully circularly polarised radio pulses [H08]; optical and radio aurorae [H15]; resolved radiation belt [K23, C23]; B ≥ 5.1 kG [B17], ~5 kG [Ku17] | first brown dwarf detected in radio [Be01]; Chandra X-ray flare [Ru00]; Doppler images of starspots [Ba15] |

### SIMP J0136+0933

- Its full kinematics make it a likely (> 99.9 %) member of the ~200 Myr Carina-Near moving group, so it has planetary mass [G17].
- It was the first L/T-transition dwarf found with large-amplitude rotational variability [Ar09]. It is now a benchmark for JWST variability monitoring [N25, P26].
- Its evolutionary T_eff (1077 K) is ~170 K below the JWST retrieval (1245 K) and ~220 K below a BT-Settl fit (1300 K). Such an offset is known at the L/T transition. The proposal title uses 1300 K.

### LSR J1835+3259

- It is the archetypal auroral ultracool dwarf.
- Its v sin i and period imply a large radius. Either it is young, or the evolutionary models underestimate radii [H08].
- [B17] modelled Na I 819 nm Stokes profiles and found 2800 K and log g 4.5. From these they place it at 55 ± 4 M_Jup and 22 ± 4 Myr.
- No ADS abstract reports lithium or membership of a young moving group. The young age therefore rests on the radius argument.
- At a field age it is a ~77 M_Jup object at the hydrogen-burning limit [F15].

### LP 944-20

- **Brown-dwarf status is secure.** Its lithium makes it substellar [T98].
- **The mass and age are uncertain:**
  - [T98] derived 0.056–0.064 M☉ (59–67 M_Jup) and 475–650 Myr, assuming the lithium was partly depleted.
  - [P07] measured log N(Li) = 3.25 ± 0.25, which is essentially undepleted. This favours a younger, lower-mass object.
- **The gravity indicators disagree.** The optical spectrum has β (intermediate) gravity [Fa16], but the near-IR spectrum has field gravity [AL13].
- **Kinematics** suggest the Castor moving group, ~320 Myr [R03].
- **Young-age solution.** Analyses of the spectral energy distribution that adopt a young age give R ≈ 1.4 R_Jup, 20–30 M_Jup and ~1950 K [F15, S23].
- **Older-age solution.** The "older" T_eff and log g in the table come from log L = −3.56, assuming R = 1.0 R_Jup and M = 60 M_Jup. They are estimates made for this note, not published values.

### LSPM J0036+1821 (proposed for 116.2918, not observed)

- L3.5 dwarf at 8.74 pc.
- Radio pulses with a 3.08 h period [H08], and a Jupiter-like radio aurora [MC26].
- CRIRES+ has only Stokes I data of it (109.22YQ, 110.23RW, 114.27HY).

## Publication status (checked 2026-12-09)

- **telbib:** no entries for 114.27J2, 115.2882 or 116.2918. The query was validated on 111.254J, which has entries.
- **ADS full text:** no hits on the three programme IDs.
- **ADS and arXiv:** no CRIRES+ spectropolarimetry paper on ultracool dwarfs.
- **Closest paper:** Martín-Carrero et al. 2026 [MC26], on the radio aurora of LSPM J0036+1821. Miles-Páez is a co-author.

## How the archive was searched

- **Template and Stokes parameter.** In ESO TAP `ist.crires` the only polarimetric science template is `CRIRES_pol_obs_AutoNodOnSlit`. The Stokes parameter is stored in `ins_pol_type`.
- **Search result.** Selecting `ins_pol_type = 'V'` and `dp_cat = 'SCIENCE'` gives 2957 frames of 36 targets. Only three of them are ultracool dwarfs.
- **The other 33 targets** are:
  - Kochukhov's M dwarfs;
  - Ap, RS CVn and T Tauri stars;
  - HIP 67522 and WASP-18;
  - standards and technical time.
- **Latest data.** The last Stokes V science frame is from 2026-08-16. Through 2026-11-23 there are only polarimetric calibrations and one acquisition.
- **Nearest analogue that is not an ultracool dwarf.** 116.28NZ (PI Alvarado-Gómez) has 15.6 h of Stokes V on WASP-18 (HD 10069, whose planet b has ≈ 10 M_Jup) in Y1029. It has been public since 2026-09-13/21.
- **Frame-level query:**

```sql
SELECT * FROM ist.crires
WHERE (prog_id LIKE '114.27J2%' OR prog_id LIKE '115.2882%' OR prog_id LIKE '116.2918%')
  AND dp_cat = 'SCIENCE'
```

This returns 305 frames: targets and standards, all `CRIRES_pol_obs_AutoNodOnSlit`.

## Notes

- **Reduction.** None of the three programmes is in CRIRES-POL-MF's `PROGRAMMES`, and K2166 is not one of its settings.
- **Mirrors used.** At CDS, SIMBAD returned 404 on 2026-12-09 and 2026-12-11, and VizieR on 2026-12-11. SIMBAD values come from the Harvard mirror, Filippazzo et al. 2015 from the CfA VizieR mirror, and the Sanghi et al. 2023 values from the UltracoolSheet `FundamentalProperties.csv` (Zenodo, v2.1.0).

## References

- [AL13] Allers & Liu 2013, ApJ 772, 79
- [Ar06] Artigau et al. 2006, ApJ 651, L57
- [Ar09] Artigau et al. 2009, ApJ 701, 1534
- [B17] Berdyugina et al. 2017, ApJ 847, 61
- [Ba15] Barnes et al. 2015, ApJ 812, 42
- [Be01] Berger et al. 2001, Nature 410, 338
- [C16] Croll et al. 2016, arXiv:1609.03587
- [C23] Climent et al. 2023, Science 381, 1120
- [D12] Deshpande et al. 2012, AJ 144, 99
- [F15] Filippazzo et al. 2015, ApJ 810, 158 (VizieR J/ApJ/810/158)
- [Fa16] Faherty et al. 2016, ApJS 225, 10
- [G17] Gagné et al. 2017, ApJ 841, L1
- [H08] Hallinan et al. 2008, ApJ 684, 644
- [H15] Hallinan et al. 2015, Nature 523, 568
- [K23] Kao et al. 2023, Nature 619, 272
- [Ka16] Kao et al. 2016, ApJ 818, 24
- [Ku17] Kuzmychov et al. 2017, ApJ 847, 60
- [M06] Martín et al. 2006, ApJ 644, L75
- [MC26] Martín-Carrero et al. 2026, A&A 715, A365
- [N25] Nasedkin et al. 2025, A&A 702, A1
- [P07] Pavlenko et al. 2007, MNRAS 380, 1285
- [P26] Plummer et al. 2026, AJ 171, 195
- [R03] Ribas 2003, A&A 400, 297
- [Ra18] Rajpurohit et al. 2018, A&A 620, A180
- [Re18] Reiners et al. 2018, A&A 612, A49
- [Ru00] Rutledge et al. 2000, ApJ 538, L141
- [S23] Sanghi et al. 2023, ApJ 959, 63; values taken from the UltracoolSheet v2.1.0 (doi:10.5281/zenodo.4169084)
- [T98] Tinney 1998, MNRAS 296, L42
