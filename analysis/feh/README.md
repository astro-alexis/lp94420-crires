# FeH in the Stokes V spectrum of LP 944-20

The J1228 spectra contain the 0-1 band of the F4Delta-X4Delta system of FeH (1.19-1.24 um). Its lines show circular
polarisation, at a higher S/N than the atomic lines of the letter. The data are those of the letter: the 20 nod
spectra of `../lsd/LP944-20_vipere/` and their mean.

## Result

![LSD profiles of the atomic and FeH lines, and the mean spectrum around five FeH lines](figures/feh_lsd_lines.png)

Left, the LSD profiles of the mean spectrum; middle and right, the mean spectrum itself around three Q4 and two P4
lines (smoothed to 12 km/s, no model): the individual FeH lines show Zeeman signatures.

| | atoms | FeH |
|---|---|---|
| S/N of the LSD Stokes V signal, mean spectrum (null) | 20 (3) | 35 (5) |
| nods with a definite / marginal / no detection | 2 / 4 / 14 (letter's own LSD: 4 / 5 / 11) | 15 / 2 / 3 |
| B_l, first moment, mean spectrum | +237 +- 16 G (letter: +239 +- 14 G) | +433 +- 25 G |
| variation of V with the rotation | 29 +- 8 %, strongest at phase 0.06 +- 0.05 | 39 +- 5 %, at phase 0.09 +- 0.02 |

All are computed over the letter's window, +-60 km/s around +1.0 km/s, since 2026-12-29; it was +-80 km/s around
the I centroid before (B_l +252 and +473 G, S/N 18 and 35 over +-45 km/s, 1 / 5 / 14 and 15 / 1 / 4 detections).

A ZDI map from the FeH profiles alone (`../zdi/`, `runs/feh`; the letter's Fig. C.2) has the geometry of the atomic
map and a 1.6 times stronger field, as B_l.

## Field strength: not a precise value

- FeH gives a stronger B_l than the atomic LSD profile. The reason is not settled here.
- B_l is normalised by the equivalent width of the LSD I profile. For FeH its depth follows from the relative depths
  of the mask lines, and it is measured against a pseudo-continuum: a mask with too shallow lines gives too strong a
  field. The layer that sets the depths matters: 461-481 G at 1200 K for peak optical depths of 2-6 and depth cuts of
  0.03-0.1, 528 G at 1600 K and 640 G at 2200 K (`lsd_feh.py`; over the earlier window, +-80 km/s around the I
  centroid).

## Method

`feh_lines.py` has the line list, the Lande factors and the depths of the mask lines; `lsd_feh.py` runs LSD for two
mean profiles at once, so blends between atomic and FeH lines are shared out between them. Details are in the
docstrings. Three choices matter:

- **Lande factors**: Afram et al. (2008, A&A 482, 387), measured in sunspot spectra. The factors computed from the
  polynomials of their Table 1 do not reproduce the effective factors of their Table 3 for the P and R lines (P4(8.5):
  0.59 against 0.85). The table is used, with the signs of the polynomials.
- **Vibrational levels**: the factors were measured in the 0-0 band and for R lines of the 0-1 band, and are used here
  for all lines of all bands.
- **Depths of the mask lines**: LTE line strengths at 1200 K in a single absorbing layer with a peak optical depth of
  3 (`feh_lines.depths`). They only select and weight the lines. 1200 K matched the relative depths of the FeH lines
  in the observed Stokes I best among 1000-2500 K; it is not the temperature of the photosphere.

Branch names follow Afram et al.: the index is Omega + 1/2, so Q4 has Omega = 7/2.

## Files

| File | What it does |
|---|---|
| `feh_lines.py` | lines, Lande factors and depths of the mask lines; run on its own, it checks the factors against Tables 2 and 3 of Afram et al. |
| `lsd_feh.py` | mask, pyLSD runs (the `pylsd` command, as `../lsd/lsd_bd.py`) and `lsd/summary.txt`; about 7 s |
| `plot_feh.py` | the figure -> `figures/feh_lsd_lines.{pdf,png}`; `--letter` -> `../../paper/figures/lp944_feh_lsd_lines.pdf` (the letter's Fig. C.1) |
| `lsd/` | masks, and for the mean spectrum and each nod the configurations, profiles and logs; each `.lsd` file has two profiles, atoms first, FeH second |
| `linelist/` | MoLLIST line list of 56Fe1H in ExoMol format, unchanged from [Zenodo 5362929](https://doi.org/10.5281/zenodo.5362929), **CC-BY 4.0** (Dulick et al. 2003; Wende et al. 2010; Bernath 2020) |

Run them with `uv run <script>`, in the order of the table.
