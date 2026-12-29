# LP 944-20: a large-scale magnetic field from CRIRES+ spectropolarimetry

Analysis and letter for the detection of circular polarisation in the atomic lines of the brown dwarf
LP 944-20. The data are the ten public Stokes V sequences of ESO programme 116.2918 (CRIRES+, J1228, 0.4" slit),
taken on five nights from 2025-11-23 to 2025-12-03.

## Layout

| Path | Contents |
|---|---|
| `data/reduced/` | the 20 pol sequences, calibrated with EDPS, extracted with a development version of cr2res (`tmarquar-dev` 86226cf, which reports itself as 2.0.0) and demodulated with CRIRES-POL-MF (see `comparison/README.md`): `cr2res_obs_pol_demodulated.fits` (I, V/I and N/I per nod), `rawhdr/` (headers of the eight raw frames), pipeline logs and SOF |
| `data/vipere/` | telluric fits per sequence and nod: `tell_{A,B}.fits` (model and corrected I), `qc_{A,B}.txt` and `qc_summary.txt` (QC per segment), vipere's own inputs, outputs and logs |
| `analysis/lsd/` | telluric correction, LSD, longitudinal field, rotation phases: scripts, VALD list (`t2500g4.5.sel`), SkyCalc cache (`telluric/`), the LSD run (`LP944-20_vipere/`) and the mean observed I, V and N spectra in ASCII (`LP944-20_vipere/mean/`, from `mean_spectrum.py`) |
| `analysis/feh/` | circular polarisation in the FeH lines of the same spectra: LSD of atomic and FeH lines together, and a direct fit, see `analysis/feh/README.md` |
| `analysis/zdi/` | Zeeman-Doppler imaging with ZDIpy-UR: code, set-up, runs and results, see `analysis/zdi/README.md` |
| `paper/` | the letter (A&A): `lp944-20_letter.tex` (Observations, LSD and Results written; the abstract, Introduction, Discussion and both appendices are empty headings), bibliography, tables, `figures/` with `make_figures.py` and `make_telluric_figure.py`, `compile.sh`; `notes/` has the ESO archive survey and the target properties |

