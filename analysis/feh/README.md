# FeH in the Stokes V spectrum of LP 944-20

The J1228 spectra contain the 0-1 band of the F4Delta-X4Delta system of FeH (1.19-1.24 um). Its lines show circular
polarisation, at a higher S/N than the atomic lines of the letter. The data are those of the letter: the 20 nod
spectra of `../lsd/LP944-20_vipere/` and their mean.

## Result

![FeH in the LSD profiles and in the mean spectrum](figures/feh_lsd_lines.png)

| | atoms | FeH |
|---|---|---|
| S/N of the LSD Stokes V signal, mean spectrum (null) | 18 (3) | 35 (1) |
| nods with a definite / marginal / no detection | 1 / 5 / 14 (letter's own LSD: 2 / 4 / 14) | 15 / 1 / 4 |
| B_l, first moment over +-80 km/s, mean spectrum | +252 +- 23 G (letter: +254 +- 21 G) | +473 +- 36 G |
| variation of V with the rotation | 28 +- 8 %, strongest at phase 0.05 +- 0.06 | 40 +- 6 %, at phase 0.09 +- 0.02 |

Without LSD (`direct.txt`), fitting the FeH model to the mean V spectrum away from the atomic lines gives B_l = 360 to
410 G for the layers that match Stokes I best (1000-1600 K), 37 times the formal error and 13-14 times the scatter of
the same fit at wrong velocity shifts; the null gives 7-18 G. Hotter layers match I less well and give up to 480 G. Of
13 features of Zeeman shape seen by eye in the mean V spectrum, the model reproduces the sign and shape of 12; the one
at 12276.5 A is not explained.

## Field strength: about 400 G, not a precise value

- The two methods differ (360-410 G and 473 G), and so do the branches when they are fitted separately: 314 G (R4) to
  694 G (P3), far more than their formal errors. The relative line depths of a single layer and the Lande factors are
  both approximate.
- The depth of the FeH lines is measured against a pseudo-continuum. A model with too shallow lines gives too strong
  a field.
- FeH gives a stronger B_l than the atomic LSD profile. The reason is not settled here.

## Method

`feh_lines.py` has the line list, the Lande factors and the one-layer model; `lsd_feh.py` runs LSD for two mean
profiles at once, so blends between atomic and FeH lines are shared out between them; `direct_feh.py` fits the mean V
spectrum. Details are in the docstrings. Three choices matter:

- **Lande factors**: Afram et al. (2008, A&A 482, 387), measured in sunspot spectra. The factors computed from the
  polynomials of their Table 1 do not reproduce the effective factors of their Table 3 for the P and R lines (P4(8.5):
  0.59 against 0.85). The table is used, with the signs of the polynomials. Both versions match V about equally well.
- **Vibrational levels**: the factors were measured in the 0-0 band and for R lines of the 0-1 band, and are used here
  for all lines of all bands.
- **Temperature of the layer** (1200 K in the LSD mask): the best match to the relative line depths in Stokes I. It is
  not the temperature of the photosphere.

Branch names follow Afram et al.: the index is Omega + 1/2, so Q4 has Omega = 7/2.

## Files

| File | What it does |
|---|---|
| `feh_lines.py` | lines, Lande factors and model; run on its own, it checks the factors against Tables 2 and 3 of Afram et al. |
| `lsd_feh.py` | mask, pyLSD runs (the `pylsd` command, as `../lsd/lsd_bd.py`) and `lsd/summary.txt`; about 7 s |
| `direct_feh.py` | fit of the mean V spectrum -> `direct.txt` |
| `plot_feh.py` | the figure -> `figures/feh_lsd_lines.{pdf,png}` |
| `lsd/` | masks, and for the mean spectrum and each nod the configurations, profiles and logs; each `.lsd` file has two profiles, atoms first, FeH second |
| `linelist/` | MoLLIST line list of 56Fe1H in ExoMol format, unchanged from [Zenodo 5362929](https://doi.org/10.5281/zenodo.5362929), **CC-BY 4.0** (Dulick et al. 2003; Wende et al. 2010; Bernath 2020) |

Run them with `uv run <script>`, in the order of the table.
