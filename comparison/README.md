# LP 944-20: EDPS reduction with cr2re tmarquar-dev vs the paper's reduction

2026-12-17. The same 20 polarimetric sequences (programme 116.2918, J1228, 10 nodding cycles) reduced again from
the raw frames, and taken through the paper's analysis (vipere tellurics, pyLSD, B_l, phases) unchanged.
`make_comparison.py` makes the figures and `tables.md` (all numbers below come from it).

**Result: the detection stands, with ~13 % smaller B_l errors. Combined B_l = +254 ± 21 G (paper: +268 ± 24 G).**

## What was reduced, and how

| | paper | new |
|---|---|---|
| pipeline | CRIRES-POL-MF, cr2res 2.0.0 | EDPS `crires.crires_wkf`, cr2re `tmarquar-dev` 86226cf (github.com/ivh/cr2re-pipe) |
| calibrations | util cascade (Alexis), one per night, 11-22 for 11-23 | EDPS: darks, flats, FPET+U-Ne per night (4 nights; 11-30 uses 12-03) |
| science BPM | dark BPM | flat BPM, OUTOFORDER bit ignored |
| dark on science | none | none (nodded pol: the other nod is the background) |
| extraction | `cr2res_obs_pol` --extract_height=20 --extract_oversample=12 --extract_swath_width=2048 --save_group=1 | same parameters |
| demodulation | `crires_pol_mf.cr2res_demodulate --norm` (blaze from the cascade's flat) | same code, blaze from the EDPS flat |
| tellurics, LSD | vipere (Alexis's local version), pyLSD | vipere `uppsala` b2b7526, pyLSD 355c61d, same scripts |

Detector 2 order 1 (a beam runs off the detector, I/Ic ~ 0.4) was removed from the new tables, so both have the
same 25 segments.

**Control:** the paper's own tables run through the same vipere b2b7526 and pyLSD reproduce the paper exactly:
combined B_l +268.0 ± 24.0 G, the same 107 vipere-QC flags; single nods move by ≤ 29 G (≤ 0.3σ). The differences
below therefore come from the reduction, not from the analysis tools. (`../../lp94420-crires-papervip`)

## Pipeline problems found and fixed on the way

1. **Inter-order background fit never ran** (PIPE-13205, comment of 2026-12-03). Since 5f7bb02 the science frames
   get `CAL_FLAT_BPM`, which flags every inter-order pixel (bit 8, `CR2RES_BPM_OUTOFORDER`); the fit only uses pixels
   that are rejected in the flat but valid in the image, so it found none in all 2039 columns. A detector-level
   pedestal between the A and B frames (+12–15 ADU/pixel) then stayed in: it inflated nod A and ate nod B, so the
   A/B flux ratio differed between detectors by factors of 2–13 and blue orders went negative.
   Fix: **61189aa** — `cr2res_bpm_set_and_correct_image()` clears the OUTOFORDER bit before thresholding.
2. **The fit then doubled the noise**, because the science frames (300/450 s) got the 1.43 s flat dark scaled by
   ~210. It cancels in the nod subtraction, but the background is fitted per frame, before that subtraction, and
   the column level of (huge scaled-dark structure + frame noise) is not linear in the noise: 2–6 ADU column-to-column
   scatter instead of ~1. Without the dark: 0.8–1.2 ADU with any estimator (median, clipped mean, the existing one).
   Fix: **86226cf** — the EDPS workflow gives `science_polarimetry` and `standard_star_pol` a dark only when the
   frames are not nodded (dynamic parameter `nodded` from `SEQ.NODPOS`). `cr2res_obs_pol` refuses unequal numbers
   of A and B frames anyway.

Ruled out on the way: beam positions (within 0.2–0.7 px of the hard-coded J-band offsets, 2–4.5 px on 12-03; the
metrology ran), the extraction window placement, the release 1.6.14 (same behaviour with the same inputs).

## Results

![combined LSD](fig1_lsd_combined.png)

**Fig. 1** — Combined LSD profiles. V agrees closely; the new I is slightly deeper (0.938 vs 0.942), most in the
red wing (+15 to +45 km/s), which moves the I centroid from +4.7 to +7.1 km/s (not explained yet; the nod A − B
centroid offset of ~4 km/s is present in both).

| combined | paper | new |
|---|---|---|
| B_l | +268 ± 24 G | **+254 ± 21 G** |
| N_l | −16 ± 24 G | −29 ± 21 G |
| FAP(V) | 5.3e-75 | 2.6e-91 |
| LSD V error per bin | 1.97e-4 | 1.85e-4 |
| χ²_r of V / N outside the line | 1.73 / 0.93 | 1.70 / 1.09 |
| single nods DD / MD / ND | 1 / 5 / 14 | 2 / 4 / 14 |
| nods with B_l > 0 | 20 / 20 | 20 / 20 |
| χ² of the 20 B_l about the combined value (19 dof) | 13.5 | 11.0 |

![B_l per nod](fig2_bl_per_nod.png)

**Fig. 2** — B_l and N_l per nod. All 20 nods agree within ~1σ between the reductions; the largest change is the
outlier 2025-11-23 00:43 A (+641 ± 255 → +463 ± 161 G). Still no significant rotational modulation (per-sequence
sinusoid F-test p = 0.15, paper 0.02). N_l per nod: χ² 18.1/19 about a constant, but a sinusoid gives F-test
p = 0.03 — marginal, worth watching.

![noise](fig3_noise.png)

**Fig. 3** — Left: B_l errors per nod are 0.87 (median, 0.63–1.00) of the paper's, LSD V errors 0.95.
Right: null-spectrum noise per segment, new/paper, median 0.93 over 500 segment-nods; the gain grows to the red
(~0.97 at 1.12–1.17 µm, ~0.88 beyond 1.25 µm). Formal errors are equally good in both (noise/error 0.91 vs 0.92).

![wavelengths](fig4_wavelength.png)

**Fig. 4** — Wavelength solutions against SkyCalc telluric lines. The paper's detector 2 is tilted by about
±1 km/s across its orders (2:09 −1.10, 2:08 −0.63, 2:02 +0.85 km/s); the new one is within ±0.15 km/s. Detectors 1
and 3 agree within ~0.4 km/s in both. With the corrected detector 2, vipere fits 2:02 (1314 nm) cleanly: 7 → 0
flagged nods, 95 instead of 107 flagged segment-nods overall.

![A/B flux](fig5_ab_flux.png)

**Fig. 5** — Nod A/B flux ratio per detector, which must be the same on all three. Both reductions are consistent.
2025-12-03 03:27 stands out (A/B ≈ 1.5–1.6): the beams drift 2.4–3.0 px (A) and 4.1–4.6 px (B) from the hard-coded
positions there, and the 20 px extraction window loses part of nod B. EDPS's default 32 px window gives 1.33. The
ratio method cancels this to first order, so it costs S/N, not V.

![spectra](fig6_spectra.png)

**Fig. 6** — Example spectra: 2025-12-03 03:27, detector 2, order 5. The emission-like spike at 1228.7 nm (also at
1225.8 nm) is in both reductions and both nods, at the same columns: a detector/flat artefact, worth masking.

## Open points

- the +2.4 km/s shift of the I centroid (Fig. 1): the ZDI used it as its rest frame until 2026-12-29 (now +1.0 km/s,
  where V and the FeH lines are centred: `../analysis/zdi/README.md`);
- the excess V outside the line (χ²_r 1.7) is in both reductions, so it is not a reduction artefact;
- the extraction height: 20 px (paper's choice, kept here for the comparison) vs 32 px (EDPS default), which
  matters for drifting sequences such as 2025-12-03 03:27;
- the ZDI and the letter's table and figures have not been redone with the new profiles.

## Where things are

| | |
|---|---|
| `../data/reduced/*/` | new demodulated tables (25 segments), with the extraction's SOF and logs |
| `../analysis/lsd/LP944-20_vipere/` | new LSD run: `summary.txt`, `phase/`, profiles per nod |
| `../data/vipere/` | new vipere fits and QC (`qc_summary.txt`) |
| `~/lp94420-crires/data/LP944_edps/run2/` | EDPS run (calibrations, `cr2res_obs_pol` products) |
| `~/lp94420-crires/data/LP944_edps/polmf/` | per-beam extractions (`--save_group=1`) and demodulation, 26 segments |
| `~/lp94420-crires-papervip/` | control: paper tables, same vipere and pyLSD |
| `~/pipes/cr2re-builds/bpm_outoforder/` | the build (esorex wrapper `esorex_bpm_outoforder`) |
| `~/vipere-uppsala/`, `~/pyLSD/` | the analysis tools, each with its own `.venv` |

`../analysis/lsd/tell_vipere.py` has one change: vipere b2b7526 stores `NN_01_TELL` as a single-row vector, so
`import_tell()` takes row 0 when the column is 2-D.

To redo the analysis (from `../analysis/lsd`, as in the main README):
`PATH=~/vipere-uppsala/.venv/bin:$PATH uv run tell_vipere.py <sets>`, `uv run qc_vipere.py`,
`PATH=~/pyLSD/.venv/bin:$PATH uv run lsd_bd.py --target LP944-20 --vipere`, `uv run phase_lp944.py`,
then `uv run make_comparison.py` here.
